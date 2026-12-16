# -*- coding: utf-8 -*-
"""Numerical certificate for the single-population Q_min(Gamma) (additional analysis f1).

Problem: Q_min = min { e(w)' C^{-1} e(w) : e(w) = G' w, a/N <= w_i <= b/N, sum w = 1 }.
The original analysis (DualBound.gof_min in code/calibration/dualbound.py) solves it by duality:
the dual value gd is a lower bound and the primal point gp (greedy weights at u) is an upper bound.
It uses gp when the two agree within 1e-3 (1 + gd) and gd otherwise; using gd can underestimate
Q_min and make the bounds too narrow.

For each Q_min this module returns
  UB: Q of a feasible solution, found with Wolfe's minimum-norm-point algorithm (the linear
      minimization step is solved exactly by sorting, as in dualbound.topk_weights); Q(w) is
      recomputed from its definition.
  LB: the larger of (i) the dual value gd of the original code and (ii) a separating-hyperplane
      bound: for the final point x and linear-minimization vertex s, if <x, s> > 0 then
      Q_min >= (<x, s> / ||x||)^2 in whitened coordinates.
  the relative gap (UB - LB) / UB.
Imported by other scripts (no command line). Running it directly performs a self-test:
  python3 -I code/extensions/f/f1_qmin_cert.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))  # archive code/ folder
import paths  # noqa: E402
for _sub in ("calibration", "ad_qsp", "pcsk9"):
    _p = os.path.join(paths.CODE, _sub)
    if _p not in sys.path:
        sys.path.append(_p)
from dualbound import DualBound, topk_weights  # noqa: E402


def whitener(C):
    """Return R with C^{-1} = R' R, so that e' C^{-1} e = ||R e||^2."""
    C = np.asarray(C, dtype=np.float64)
    if C.ndim == 1:
        C = np.diag(C)
    Cinv = np.linalg.inv(C)
    Cinv = 0.5 * (Cinv + Cinv.T)
    L = np.linalg.cholesky(Cinv)
    return L.T


def _affine_min(Pm):
    """Coefficients alpha (sum alpha = 1) of the minimum-norm point in the affine hull of the columns of Pm (K, m)."""
    m = Pm.shape[1]
    if m == 1:
        return np.ones(1)
    M = np.zeros((m + 1, m + 1))
    M[:m, :m] = Pm.T @ Pm
    M[:m, m] = 1.0
    M[m, :m] = 1.0
    rhs = np.zeros(m + 1)
    rhs[m] = 1.0
    sol = np.linalg.lstsq(M, rhs, rcond=None)[0]
    al = sol[:m]
    s = al.sum()
    return al / s if abs(s) > 1e-14 else np.full(m, 1.0 / m)


def wolfe_mnp(G, R, a, b, w_starts, max_major=3000, eps_rel=1e-12):
    """Minimum-norm point of {R G' w : w in the weighted simplex} (Wolfe 1976).
    Returns (feasible weights w, x = R G' w, final linear-minimization point s, iterations, converged flag)."""
    N = G.shape[0]
    GR = G @ R.T                                     # (N, K): whitened residual contribution of patient i
    img = lambda w: GR.T @ w

    def lmo(x):
        return topk_weights(-(GR @ x), a, b)        # vertex minimizing <x, R G' w>

    starts = [np.asarray(w, dtype=np.float64) for w in w_starts if w is not None]
    norms = [float(np.dot(img(w), img(w))) for w in starts]
    w0 = starts[int(np.argmin(norms))]
    W = [w0]
    Pm = img(w0)[:, None]
    lam = np.ones(1)
    x = Pm @ lam
    it = 0
    conv = False
    s_w = None
    while it < max_major:
        it += 1
        s_w = lmo(x)
        s = img(s_w)
        xx = float(x @ x)
        if xx - float(x @ s) <= eps_rel * max(1.0, xx):
            conv = True
            break
        # stop if the vertex is already in the active set (numerically converged)
        if any(np.allclose(s, Pm[:, j], rtol=0, atol=1e-14 * (1 + np.abs(s).max())) for j in range(Pm.shape[1])):
            conv = True
            break
        W.append(s_w)
        Pm = np.column_stack([Pm, s])
        lam = np.append(lam, 0.0)
        for _minor in range(200):
            al = _affine_min(Pm)
            if np.all(al > 1e-15):
                lam = al
                x = Pm @ lam
                break
            neg = al <= 1e-15
            denom = lam[neg] - al[neg]
            with np.errstate(divide="ignore", invalid="ignore"):
                ratios = np.where(denom > 0, lam[neg] / denom, np.inf)
            theta = float(min(1.0, np.min(ratios))) if ratios.size else 1.0
            lam = theta * al + (1.0 - theta) * lam
            keep = lam > 1e-15
            if keep.sum() == 0:
                keep[np.argmax(lam)] = True
            W = [W[j] for j in range(len(W)) if keep[j]]
            Pm = Pm[:, keep]
            lam = lam[keep]
            lam = lam / lam.sum()
            x = Pm @ lam
    w = np.zeros(N)
    for c, wj in zip(lam, W):
        w += c * wj
    return w, img(w), (img(s_w) if s_w is not None else None), it, conv


def certify(G, C=None, a=0.0, b=1.0, D=None, max_major=3000):
    """Certificate for the single-population Q_min. G: (N, K) standardized residuals; C: covariance
    (standardized units); a, b: lower and upper weight limits (scaled by N).
    D: optional existing DualBound (its gof_min result is taken as the value used by the original code).
    Returns a dict: used (value the original code uses), code_primal, code_dual, ok_flag (the code's own
    check), UB, LB, LB_sep, rel_gap, used_minus_UB, iters, converged, w (weights attaining UB)."""
    G = np.ascontiguousarray(np.atleast_2d(G), dtype=np.float64)
    K = G.shape[1]
    if C is None:
        C = np.eye(K)
    C = np.asarray(C, dtype=np.float64)
    if C.ndim == 1:
        C = np.diag(C)
    if D is None:
        D = DualBound(G, C)
    return certify_gm(D, a, b, D.gof_min(a, b), max_major=max_major)


def certify_gm(D, a, b, gm, max_major=3000):
    """As certify, but takes a DualBound object D and the original gof_min result gm (used by patched reruns)."""
    G, C = D.G, D.C
    N, K = G.shape
    used = float(gm["gof"])
    gp = float(gm.get("gof_primal", gm["gof"]))
    gd = float(gm.get("gof_dual", gm["gof"]))
    ok_flag = abs(gp - gd) <= 1e-3 * (1.0 + gd)
    if K == 0 or b <= 1.0 + 1e-12:
        w = np.full(N, 1.0 / N)
        q = D.gof(w) if K else 0.0
        return dict(used=used, code_primal=gp, code_dual=gd, ok_flag=True, UB=q, LB=q, LB_sep=q, rel_gap=0.0,
                    used_minus_UB=used - q, iters=0, converged=True, w=w)
    R = whitener(C)
    starts = [np.full(N, 1.0 / N)]
    u = gm.get("u")
    if u is not None:
        starts.append(topk_weights(-(G @ np.asarray(u)), a, b))
    if gm.get("w") is not None:
        starts.append(np.asarray(gm["w"]))
    w, x, s, it, conv = wolfe_mnp(G, R, a, b, starts, max_major=max_major)
    # feasibility check (box constraints and sum to 1)
    assert abs(w.sum() - 1.0) < 1e-9, w.sum()
    assert w.min() >= a / N - 1e-12 and w.max() <= b / N + 1e-12
    UB = float(D.gof(w))
    xx = float(x @ x)
    LB_sep = 0.0
    if s is not None and xx > 0:
        xs = float(x @ s)
        if xs > 0:
            LB_sep = (xs / np.sqrt(xx)) ** 2
    LB = max(gd, LB_sep)
    LB = min(LB, UB)
    rel_gap = (UB - LB) / UB if UB > 1e-12 else 0.0
    return dict(used=used, code_primal=gp, code_dual=gd, ok_flag=bool(ok_flag), UB=UB, LB=float(LB), LB_sep=float(LB_sep),
                rel_gap=float(rel_gap), used_minus_UB=float(used - UB), iters=int(it), converged=bool(conv), w=w)


def strip(c):
    """Drop the weight vector so the result can be written to JSON."""
    return {k: v for k, v in c.items() if k != "w"}


if __name__ == "__main__":
    # Self-test on random problems: compare with the exact value for K = 1 (exact by sorting); for K > 1 check that the bounds are tight
    rng = np.random.default_rng(0)
    for (N, K, gam) in ((3000, 1, 3.0), (3000, 3, 2.0), (5000, 5, 5.0), (5000, 9, 1.5)):
        G = rng.standard_normal((N, K)) + 0.8
        c = certify(G, None, 0.0, gam)
        if K == 1:
            g = G[:, 0]
            lo = float(topk_weights(-g, 0.0, gam) @ g); hi = float(topk_weights(g, 0.0, gam) @ g)
            exact = 0.0 if lo <= 0 <= hi else min(lo * lo, hi * hi)
            print(f"N={N} K={K} Γ={gam}: exact {exact:.10g} UB {c['UB']:.10g} LB {c['LB']:.10g} used {c['used']:.10g} iters {c['iters']}")
        else:
            print(f"N={N} K={K} Γ={gam}: UB {c['UB']:.10g} LB {c['LB']:.10g} gap {c['rel_gap']:.2e} used {c['used']:.10g} "
                  f"(code primal {c['code_primal']:.10g}, dual {c['code_dual']:.10g}, ok {c['ok_flag']}) iters {c['iters']} conv {c['converged']}")
