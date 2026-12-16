# -*- coding: utf-8 -*-
"""
Numerical certificates for ratio bounds under box tolerances, and a certified Dinkelbach iteration.
Additional analysis f uses it to certify the ratio bounds of the original analysis; additional
analyses b and g also import it.

Notation
  Weights w with sum w = 1; one-sided limits 0 <= w_i <= Γ/N; two-sided limits 1/(ΛN) <= w_i <= Λ/N.
  Call this set S. Fit constraints lo <= G^T w <= hi, with G centred at the reference values and
  divided by the standard errors (N x K).
Weak duality (holds for any numerical λ in R^K; λ need not be optimal)
  max_w c^T w <= max_{w∈S} (c − Gλ)^T w + Σ_k max(λ_k lo_k, λ_k hi_k)
  min_w c^T w >= min_{w∈S} (c − Gλ)^T w + Σ_k min(λ_k lo_k, λ_k hi_k)
  The inner max or min over S is computed exactly by sorting (fractional knapsack), so the
  certificate does not depend on solver convergence.
Ratio R(w) = a^T w / b^T w with b^T w > 0
  At any t, F(t) = max (a − t b)^T w <= F̄  ==>  max R <= t + max(F̄, 0) / D_min,
  where D_min <= min b^T w (a linear program on the same set, certified with the lower bound above).
  Lower end by symmetry: F̲ <= min (a − t b)^T w  ==>  min R >= t + min(F̲, 0) / D_min.
Solver: the interior-point method in code/ad_qsp/ipmlp.py (imported unchanged). It supplies the
multipliers λ; the certificate values are recomputed independently here.
Imported by other scripts; no command line.
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True

import time  # noqa: E402

import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))  # archive code/ folder
import paths  # noqa: E402
OUT = paths.RES_EXT
COHORT = paths.AD_POOL
sys.path.insert(0, paths.CODE_AD)
import vpop  # noqa: E402
from ipmlp import IPMBound  # noqa: E402

HEAD = ("cond", "IL13+IL22", 24, "dupilumab", 24)


# ------------------------------------------------------------------ problem and targets
def load_cohort(n_sub=None):
    C = vpop.Cohort(COHORT)
    if n_sub and n_sub < C.N:
        C.subset(np.arange(n_sub))
    T = vpop.build_targets(C, fixed=vpop.load_tolerance_table())     # standard errors and tolerances from the fixed table
    return C, T


def target_vec(C, tg):
    """Return (numerator a, denominator b); b is None for a linear target. Same definition as bounds_runner._vec."""
    kind = tg[0]
    if kind == "pop":
        _, scen, week, typ = tg
        thr = {"r75": 75.0, "r50": 50.0, "r90": 90.0}[typ]
        return 100.0 * C.resp(scen, week, thr), None
    if kind == "popdiff":
        _, sa, sb, week, typ = tg
        thr = {"r75": 75.0, "r50": 50.0, "r90": 90.0}[typ]
        return 100.0 * (C.resp(sa, week, thr) - C.resp(sb, week, thr)), None
    if kind == "cond":
        _, scen, week, cscen, cweek = tg
        nr = 1.0 - C.resp(cscen, cweek)
        return 100.0 * C.resp(scen, week) * nr, nr
    raise ValueError(tg)


# ------------------------------------------------------------------ exact dual function
def _bounds(N, gamma, two_sided):
    if gamma is None or not np.isfinite(gamma):
        return 0.0, np.inf
    if two_sided:
        return 1.0 / (gamma * N), gamma / N
    return 0.0, gamma / N


def knap_max(s, gamma, two_sided):
    """max_{w∈S} s^T w with S = {sum w = 1, lb <= w_i <= ub}, computed exactly by sorting."""
    s = np.asarray(s, dtype=np.float64)
    N = s.shape[0]
    lb, ub = _bounds(N, gamma, two_sided)
    if not np.isfinite(ub):
        return float(s.max())
    R = 1.0 - N * lb
    cap = ub - lb
    m = min(int(np.floor(R / cap)), N)
    ss = np.sort(s)[::-1]
    val = lb * float(np.sum(s)) + cap * float(np.sum(ss[:m]))
    rem = R - m * cap
    if m < N and rem > 0:
        val += rem * float(ss[m])
    return float(val)


def knap_min(s, gamma, two_sided):
    return -knap_max(-np.asarray(s, dtype=np.float64), gamma, two_sided)


def dual_upper(A, lo, hi, c, lam, gamma, two_sided):
    """Upper bound on max c^T w (valid for any λ). A = G^T (K x N)."""
    lam = np.asarray(lam, dtype=np.float64)
    s = c - A.T @ lam
    return knap_max(s, gamma, two_sided) + float(np.sum(np.maximum(lam * lo, lam * hi)))


def dual_lower(A, lo, hi, c, lam, gamma, two_sided):
    """Lower bound on min c^T w (valid for any λ)."""
    lam = np.asarray(lam, dtype=np.float64)
    s = c - A.T @ lam
    return knap_min(s, gamma, two_sided) + float(np.sum(np.minimum(lam * lo, lam * hi)))


def best_upper(A, lo, hi, c, lam, gamma, two_sided):
    cands = [lam, -lam] if lam is not None else []
    vals = [dual_upper(A, lo, hi, c, l_, gamma, two_sided) for l_ in cands]
    return min(vals) if vals else np.inf


def best_lower(A, lo, hi, c, lam, gamma, two_sided):
    cands = [lam, -lam] if lam is not None else []
    vals = [dual_lower(A, lo, hi, c, l_, gamma, two_sided) for l_ in cands]
    return max(vals) if vals else -np.inf


def violation(A, lo, hi, w, gamma, two_sided):
    """Largest violations of weights w: fit constraints (SE units), weight limits (units of 1/N), and sum to 1."""
    N = w.shape[0]
    r = A @ w
    fit = float(np.max(np.maximum(np.maximum(lo - r, r - hi), 0.0)))
    lb, ub = _bounds(N, gamma, two_sided)
    cap = float(max(np.max(w) - ub, lb - np.min(w), 0.0)) * N if np.isfinite(ub) else float(max(-np.min(w), 0.0)) * N
    return dict(fit_se=fit, cap_rel=cap, sum_err=float(abs(w.sum() - 1.0)))


# ------------------------------------------------------------------ solving and certificates
class Problem:
    """A set of constraints (G, lo, hi) with one plausibility limit (Γ or Λ)."""

    def __init__(self, G, lo, hi, gamma, two_sided):
        self.S = IPMBound(G.T, lo, hi)          # IPMBound stores A = G^T (K x N)
        self.A = self.S.A
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = np.asarray(hi, dtype=np.float64)
        self.gamma = float(gamma)
        self.two = bool(two_sided)
        self.kw = dict(omin=1.0 / self.gamma) if self.two else {}

    def lp(self, c, sense):
        t0 = time.time()
        r = self.S.extreme(c, self.gamma, sense, **self.kw)
        r["sec"] = time.time() - t0
        return r

    def upper(self, c, lam):
        return best_upper(self.A, self.lo, self.hi, c, lam, self.gamma, self.two)

    def lower(self, c, lam):
        return best_lower(self.A, self.lo, self.hi, c, lam, self.gamma, self.two)

    def viol(self, w):
        return violation(self.A, self.lo, self.hi, w, self.gamma, self.two)

    def linear_cert(self, c, sense):
        """Bound for a linear target: inner value (at the solver's primal point) and certified outer value."""
        r = self.lp(c, sense)
        if not r.get("feasible", False):
            return dict(ok=False, status=r.get("status"), sec=r["sec"])
        lam = r["y"]
        outer = self.upper(c, lam) if sense == "max" else self.lower(c, lam)
        w = r["w"]
        return dict(ok=True, inner=float(c @ w), outer=float(outer), lam=lam, w=w, status=r["status"],
                    iters=r["iters"], sec=r["sec"], viol=self.viol(w))

    def dmin(self, b):
        """Minimum of the denominator over the feasible set: certified lower bound D_min and inner value."""
        return self.linear_cert(b, "min")

    def ratio_step(self, a, b, t, sense, Dmin, Dmax=None):
        """Solve F(t) = max/min (a − t b)^T w at t; return the certified outer value and the ratio of this step's population.

        Dmin <= min b^T w and Dmax >= max b^T w (both certified). Upper end: if F̄ >= 0 the outer value is
        t + F̄/Dmin; if F̄ < 0 the true value is below t and the outer value is t + F̄/Dmax (t when Dmax is
        not given). Lower end by symmetry.
        """
        c = a - t * b
        r = self.lp(c, sense)
        if not r.get("feasible", False):
            return dict(ok=False, status=r.get("status"), sec=r["sec"], t=t)
        lam = r["y"]
        if sense == "max":
            Fb = self.upper(c, lam)
            outer = t + Fb / Dmin if Fb >= 0 else (t + Fb / Dmax if Dmax else t)
        else:
            Fb = self.lower(c, lam)
            outer = t + Fb / Dmin if Fb <= 0 else (t + Fb / Dmax if Dmax else t)
        w = r["w"]
        den = float(b @ w)
        ratio = float(a @ w) / den if den > 0 else np.nan
        return dict(ok=True, t=t, F_primal=float(c @ w), F_dual=float(Fb), outer=float(outer), ratio=ratio,
                    w=w, lam=lam, status=r["status"], iters=r["iters"], sec=r["sec"], viol=self.viol(w), den=den)


def repair(w, gamma, two_sided):
    """Map solver weights exactly back into the weight limits and sum to 1: clip, then add (or remove) the shortfall (or excess) in proportion to the remaining room (or excess)."""
    N = w.shape[0]
    lb, ub = _bounds(N, gamma, two_sided)
    x = np.maximum(w, lb)
    if np.isfinite(ub):
        x = np.minimum(x, ub)
    s = float(x.sum())
    if s < 1.0:
        room = (ub - x) if np.isfinite(ub) else np.ones_like(x)
        x = x + (1.0 - s) * room / float(room.sum())
    elif s > 1.0:
        ex = x - lb
        x = x - (s - 1.0) * ex / float(ex.sum())
    return x


def clip_rate(x):
    return float(min(max(x, 0.0), 100.0))


def cert_dinkelbach(prob, a, b, sense, Dmin, t0, tol_pp=0.005, max_iter=10, viol_tol=1e-4, log=None, Dmax=None):
    """Certified Dinkelbach iteration: every step gives a certified outer value; the inner value is the best
    ratio among steps whose violation is at most viol_tol.

    t0 is the starting point (may be a warm start; need not be attainable). Stops when outer minus inner
    <= tol_pp (percentage points), when the inner value has not improved for two steps, when t no longer
    changes, or at max_iter. Ratios are in percent (a is already multiplied by 100); the outer value is
    clipped to [0, 100].
    When the solver stops at its numerical precision with weights slightly outside the limits, repair()
    first maps them back exactly, and the fit violation then decides whether the step counts as an inner
    value. The next t is the ratio of the current solution (standard Dinkelbach).
    """
    t = float(t0)
    inner, w_in = None, None
    outer = np.inf if sense == "max" else -np.inf
    hist = []
    stall = 0
    for k in range(1, max_iter + 1):
        st = prob.ratio_step(a, b, t, sense, Dmin, Dmax)
        if not st["ok"]:
            hist.append(dict(k=k, t=t, ok=False, status=st["status"], sec=round(st["sec"], 2)))
            break
        outer = min(outer, st["outer"]) if sense == "max" else max(outer, st["outer"])
        acc = lambda v: v["fit_se"] <= viol_tol and v["cap_rel"] <= 1e-6 and v["sum_err"] <= 1e-8  # noqa: E731
        w_k, v_k, r_k, repaired = st["w"], st["viol"], st["ratio"], False
        if not acc(v_k):                                   # at the solver's precision limit, map weights back into the limits before checking
            w_r = repair(st["w"], prob.gamma, prob.two)
            v_r = prob.viol(w_r)
            if acc(v_r):
                d_r = float(b @ w_r)
                w_k, v_k, r_k, repaired = w_r, v_r, (float(a @ w_r) / d_r if d_r > 0 else np.nan), True
        feas = acc(v_k)
        improved = False
        if feas and np.isfinite(r_k):
            if inner is None:
                inner, w_in, improved = r_k, w_k, True
            else:
                delta = (r_k - inner) if sense == "max" else (inner - r_k)
                if delta > 0:
                    inner, w_in = r_k, w_k
                improved = delta > 1e-6
        hist.append(dict(k=k, t=t, F_primal=st["F_primal"], F_dual=st["F_dual"], outer=st["outer"], ratio=st["ratio"],
                         fit_viol_se=st["viol"]["fit_se"], cap_rel=st["viol"]["cap_rel"], sum_err=st["viol"]["sum_err"],
                         accepted=bool(feas), repaired=repaired, status=st["status"], ipm_iters=st["iters"],
                         sec=round(st["sec"], 2)))
        if log:
            print(f"      step {k}: t={t:.6f} F_primal={st['F_primal']:.3e} F_dual={st['F_dual']:.3e} outer={st['outer']:.6f} "
                  f"step ratio={st['ratio']:.6f} fit viol={st['viol']['fit_se']:.1e} cap viol={st['viol']['cap_rel']:.1e} "
                  f"{'accepted' if feas else 'rejected'}{' (repaired)' if repaired else ''} {st['status']} {st['sec']:.1f}s", file=log, flush=True)
        if inner is not None:
            gap = (outer - inner) if sense == "max" else (inner - outer)
            if gap <= tol_pp:
                break
        stall = 0 if improved else stall + 1
        if stall >= 2:
            break
        # standard Dinkelbach: next t is the ratio of this step's solution (accepted or not; the certificate holds for any t)
        t_new = st["ratio"] if np.isfinite(st["ratio"]) else (inner if inner is not None else t)
        if abs(t_new - t) <= 1e-12 * max(1.0, abs(t)):
            break
        t = float(t_new)
    res = dict(inner=inner, outer=outer, iters=len(hist), hist=hist)
    if inner is not None:
        res["outer_clipped"] = clip_rate(outer)
        res["gap"] = (clip_rate(outer) - inner) if sense == "max" else (inner - clip_rate(outer))
    return res, w_in
