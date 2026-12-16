# -*- coding: utf-8 -*-
"""
Core routines for the virtual population (VPop) identified set and sharp bounds
(library module; inputs in data/ad_qsp/reference/).

Notation
  Cohort: N plausible patients drawn from the reference distribution P0 (equal weights).
  Virtual population: weights w on the cohort (nonnegative, summing to 1).
  Calibration constraints: K summaries, lo_k <= sum_i w_i g_k(i) <= hi_k.
  Plausibility constraint: w_i <= Gamma / N (density ratio to P0 at most Gamma).
  Prediction target: psi(w) = sum_i w_i h(i), or a ratio of two such sums (response rate in a subgroup).
Sharp bounds = minimum and maximum of psi over this set, solved by linear programming (HiGHS).
"""
import json
import os
import sys

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))  # archive code/ folder
import paths  # noqa: E402

BASE_FACTORS = ["EASI", "Th1", "Th2", "Th17", "Th22", "IL4", "IL13", "IL17", "IL22", "IL31", "IFNg", "TSLP", "OX40L"]
# column of each factor in the state vector Y0 (EASI computed separately)
_STATE_COL = {"Th1": 2, "Th2": 3, "Th17": 4, "Th22": 5, "IL4": 6, "IL13": 7, "IL17": 8, "IL22": 9,
              "IL31": 10, "IFNg": 11, "TSLP": 12, "OX40L": 13}
CAL_DRUGS = ["placebo", "dupilumab", "nemolizumab", "tezepelumab", "GBR830", "fezakinumab", "secukinumab",
             "rIFNg", "tralokinumab", "lebrikizumab"]
# Table 1 of the model paper: placebo / drug arm sizes
ARM_N = {"dupilumab": (264, 270), "lebrikizumab": (52, 75), "tralokinumab": (126, 252), "secukinumab": (14, 27),
         "fezakinumab": (20, 40), "nemolizumab": (72, 143), "tezepelumab": (56, 55), "GBR830": (16, 46),
         "rIFNg": (43, 40)}
N_PBO_REF = 264          # placebo arm size of the reference trial (dupilumab)
EASI0_REF = 29.3         # mean baseline EASI of the reference trial


def f75(e):
    """Regression from Figure S3 of the model paper: normalized EASI-75 (percent) from normalized %improved EASI."""
    return 0.0104 * e ** 2 + 0.0187 * e + 0.4157


def df75(e):
    return 0.0208 * e + 0.0187


class Cohort:
    """Load the output of run_cohort.py into arrays for analysis."""

    def __init__(self, path, keep_only_ok=True):
        z = np.load(path, allow_pickle=False)
        ok = z["ok"]
        sel = ok if keep_only_ok else np.ones_like(ok)
        self.logX = z["logX"][sel].astype(np.float64)
        self.Y0 = z["Y0"][sel].astype(np.float64)
        self.Ecal = z["Ecal"][sel].astype(np.float64)     # (N, 10, Tc)
        self.Ehyp = z["Ehyp"][sel].astype(np.float64)     # (N, Sh, Th)
        self.scen = [str(s) for s in z["scen_names"]]
        self.t_cal = z["t_cal"].astype(float)
        self.t_hyp = z["t_hyp"].astype(float)
        self.param_names = [str(s) for s in z["param_names"]]
        self.meta = json.loads(str(z["meta"]))
        self.N = self.Y0.shape[0]
        self.n_cal = self.Ecal.shape[1]
        self.e0 = 36.0 * (self.Y0[:, 1] + 1.0 - self.Y0[:, 0])            # baseline EASI
        self.imp_cal = 100.0 * (self.e0[:, None, None] - self.Ecal) / self.e0[:, None, None]
        self.imp_hyp = 100.0 * (self.e0[:, None, None] - self.Ehyp) / self.e0[:, None, None]
        self.base = np.column_stack([self.e0] + [self.Y0[:, _STATE_COL[f]] for f in BASE_FACTORS[1:]])

    def subset(self, idx):
        """Keep only the patients with indices idx (in place)."""
        for name in ("logX", "Y0", "Ecal", "Ehyp", "e0", "imp_cal", "imp_hyp", "base"):
            setattr(self, name, getattr(self, name)[idx])
        self.N = self.Y0.shape[0]
        return self

    # ---- results of one scenario at one week
    def tidx_cal(self, week):
        i = np.nonzero(np.isclose(self.t_cal, week))[0]
        if len(i) == 0:
            raise KeyError(f"week {week} is not in the calibration time grid")
        return int(i[0])

    def tidx_hyp(self, week):
        i = np.nonzero(np.isclose(self.t_hyp, week))[0]
        if len(i) == 0:
            raise KeyError(f"week {week} is not in the hypothetical-scenario time grid")
        return int(i[0])

    def imp(self, scen, week):
        """%improved EASI for one scenario and week (one value per patient)."""
        s = self.scen.index(scen)
        if s < self.n_cal:
            return self.imp_cal[:, s, self.tidx_cal(week)]
        return self.imp_hyp[:, s - self.n_cal, self.tidx_hyp(week)]

    def easi(self, scen, week):
        s = self.scen.index(scen)
        if s < self.n_cal:
            return self.Ecal[:, s, self.tidx_cal(week)]
        return self.Ehyp[:, s - self.n_cal, self.tidx_hyp(week)]

    def resp(self, scen, week, thr=75.0):
        return (self.imp(scen, week) > thr).astype(np.float64)


def load_reference():
    """Return (baseline list, efficacy list)."""
    import csv
    base, eff = [], []
    with open(os.path.join(paths.DATA_AD_REF, "reference_baseline.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            base.append(dict(factor=r["factor"], mean=float(r["mean"]), cv=float(r["cv_percent"])))
    with open(os.path.join(paths.DATA_AD_REF, "reference_efficacy_normalized.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            eff.append(dict(drug=r["drug"], week=float(r["week"]), e=float(r["e_imp_easi"])))
    return base, eff


def se_e(drug, sd_imp):
    """Sampling standard error (percentage points) of a normalized %improved EASI reference value.

    Normalized value = (drug arm - own placebo arm) + reference-trial placebo arm; the three
    terms are independent, so the variance is sd^2 * (1/n_drug + 1/n_pbo + 1/n_pbo_ref).
    Placebo and dupilumab come from the reference trial itself and have one term only.
    """
    if drug == "placebo":
        return sd_imp / np.sqrt(N_PBO_REF)
    n_pbo, n_drug = ARM_N[drug]
    if drug == "dupilumab":
        return sd_imp / np.sqrt(n_drug)
    return sd_imp * np.sqrt(1.0 / n_drug + 1.0 / n_pbo + 1.0 / N_PBO_REF)


# ------------------------------------------------------------------ linear programming
class BoundProblem:
    """Extremes of a linear or ratio objective over lo <= G^T w <= hi, sum w = 1, 0 <= w <= Gamma/N."""

    def __init__(self, G, lo, hi, labels=None):
        self.G = np.ascontiguousarray(G, dtype=np.float64)      # (N, K)
        self.N, self.K = self.G.shape
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = np.asarray(hi, dtype=np.float64)
        self.labels = labels
        # equality block: [G^T  -I] [w; v] = 0, [1^T 0] [w; v] = 1
        top = sp.hstack([sp.csr_matrix(self.G.T), -sp.identity(self.K, format="csr")], format="csr")
        bot = sp.hstack([sp.csr_matrix(np.ones((1, self.N))), sp.csr_matrix((1, self.K))], format="csr")
        self.A_eq = sp.vstack([top, bot], format="csr")
        self.b_eq = np.concatenate([np.zeros(self.K), [1.0]])

    def _bounds(self, gamma):
        ub = None if (gamma is None or np.isinf(gamma)) else gamma / self.N
        return [(0.0, ub)] * self.N + list(zip(self.lo, self.hi))

    def extreme(self, c, gamma, sense="max", method="highs"):
        """Extreme of the linear objective c^T w. Returns (value, weights w, status). Value is nan if infeasible."""
        sign = -1.0 if sense == "max" else 1.0
        cc = np.concatenate([sign * np.asarray(c, dtype=np.float64), np.zeros(self.K)])
        res = linprog(cc, A_eq=self.A_eq, b_eq=self.b_eq, bounds=self._bounds(gamma), method=method)
        if res.status != 0:
            return np.nan, None, res.status
        return sign * res.fun, res.x[:self.N], 0

    def bounds(self, c, gamma, method="highs"):
        lo, _, s1 = self.extreme(c, gamma, "min", method)
        hi, _, s2 = self.extreme(c, gamma, "max", method)
        return lo, hi

    def feasible(self, gamma):
        v, w, s = self.extreme(np.zeros(self.N), gamma, "min")
        return s == 0, w

    def ratio_extreme(self, c_num, c_den, gamma, sense="max"):
        """Extreme of the ratio (c_num^T w)/(c_den^T w) (c_den >= 0), via the Charnes-Cooper transform to an LP.

        Variables y = t*w, t > 0: max c_num^T y, s.t. c_den^T y = 1, lo*t <= G^T y <= hi*t, 1^T y = t, 0 <= y <= (Gamma/N) t.
        """
        N, K = self.N, self.K
        sign = -1.0 if sense == "max" else 1.0
        # variable order: y (N), t (1)
        cc = np.concatenate([sign * np.asarray(c_num, dtype=np.float64), [0.0]])
        A_eq = sp.vstack([
            sp.hstack([sp.csr_matrix(np.asarray(c_den, dtype=np.float64)[None, :]), sp.csr_matrix((1, 1))]),
            sp.hstack([sp.csr_matrix(np.ones((1, N))), sp.csr_matrix([[-1.0]])]),
        ], format="csr")
        b_eq = np.array([1.0, 0.0])
        GT = sp.csr_matrix(self.G.T)
        A_ub = [sp.hstack([GT, sp.csr_matrix(-self.hi[:, None])]),          # G^T y - hi t <= 0
                sp.hstack([-GT, sp.csr_matrix(self.lo[:, None])])]          # -G^T y + lo t <= 0
        b_ub = [np.zeros(K), np.zeros(K)]
        if gamma is not None and not np.isinf(gamma):
            A_ub.append(sp.hstack([sp.identity(N, format="csr"), sp.csr_matrix(-np.full((N, 1), gamma / N))]))
            b_ub.append(np.zeros(N))
        A_ub = sp.vstack(A_ub, format="csr"); b_ub = np.concatenate(b_ub)
        res = linprog(cc, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * (N + 1), method="highs")
        if res.status != 0:
            return np.nan, None, res.status
        t = res.x[-1]
        w = res.x[:N] / t if t > 0 else None
        return sign * res.fun, w, 0

    def ratio_bounds(self, c_num, c_den, gamma):
        lo, _, _ = self.ratio_extreme(c_num, c_den, gamma, "min")
        hi, _, _ = self.ratio_extreme(c_num, c_den, gamma, "max")
        return lo, hi


def min_gamma(G, lo, hi):
    """Smallest Gamma for which the constraints are feasible (the flattest feasible virtual population). Returns (Gamma_min, w), or (inf, None) if infeasible."""
    N, K = G.shape
    # variables: w (N), v (K), u (1); min u, s.t. w_i - u <= 0
    A_eq = sp.vstack([
        sp.hstack([sp.csr_matrix(G.T), -sp.identity(K, format="csr"), sp.csr_matrix((K, 1))]),
        sp.hstack([sp.csr_matrix(np.ones((1, N))), sp.csr_matrix((1, K + 1))]),
    ], format="csr")
    b_eq = np.concatenate([np.zeros(K), [1.0]])
    A_ub = sp.hstack([sp.identity(N, format="csr"), sp.csr_matrix((N, K)), sp.csr_matrix(-np.ones((N, 1)))], format="csr")
    c = np.concatenate([np.zeros(N + K), [1.0]])
    bounds = [(0, None)] * N + list(zip(lo, hi)) + [(0, None)]
    res = linprog(c, A_ub=A_ub, b_ub=np.zeros(N), A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if res.status != 0:
        return np.inf, None
    return res.fun * N, res.x[:N]


def min_max_misfit(Gstd, gamma):
    """Chebyshev fit: minimize max_k |sum_i w_i Gstd[i,k]| (Gstd already centered at the target and divided by the SE).

    Returns (tau*, w). tau* is the largest standardized residual that no virtual population
    satisfying the plausibility constraint can go below.
    """
    N, K = Gstd.shape
    # variables: w (N), tau (1)
    GT = sp.csr_matrix(Gstd.T)
    A_ub = sp.vstack([sp.hstack([GT, sp.csr_matrix(-np.ones((K, 1)))]),
                      sp.hstack([-GT, sp.csr_matrix(-np.ones((K, 1)))])], format="csr")
    A_eq = sp.hstack([sp.csr_matrix(np.ones((1, N))), sp.csr_matrix((1, 1))], format="csr")
    ub = None if (gamma is None or np.isinf(gamma)) else gamma / N
    res = linprog(np.concatenate([np.zeros(N), [1.0]]), A_ub=A_ub, b_ub=np.zeros(2 * K), A_eq=A_eq, b_eq=[1.0],
                  bounds=[(0, ub)] * N + [(0, None)], method="highs")
    if res.status != 0:
        return np.nan, None
    return res.fun, res.x[:N]


def ess(w):
    """Effective sample size 1 / sum w_i^2."""
    return 1.0 / np.sum(np.asarray(w) ** 2)


# ------------------------------------------------------------------ calibration targets
def build_targets(C, base_ref=None, eff_ref=None, n_obs_baseline=20, n_easi_baseline=534, fixed=None):
    """Write the 136 reference values of the model paper as linear summaries on the cohort.

    Each target is a dict:
      label   name
      group   'baseline' or intervention name
      kind    'mean' (baseline mean), 'm2' (baseline second moment, for %CV), 'a' (mean EASI), 'b' (EASI-75, percent)
      g       vector of length N; target value = sum_i w_i g_i
      m       reference value
      se      sampling standard error of the reference value (used by scheme S)
      pub     simulated value under the published population (equal weights)
    Baseline %CV is not linear in the weights, so it is replaced by the second moment E[X^2] = mean^2 (1 + cv^2).
    Standard errors:
      efficacy: SE of normalized %improved EASI from se_e(), with the individual sd taken as the
                equal-weight cohort sd for that arm and week; SE of mean EASI = 29.3 * se_e / 100,
                SE of EASI-75 = f75'(e) * se_e (the paper's reference EASI-75 is computed from e by the regression).
      baseline: the paper gives no sample size for the observational studies, so n_obs_baseline
                patients are assumed (default 20); baseline EASI uses the trial size.
    """
    if base_ref is None or eff_ref is None:
        base_ref, eff_ref = load_reference()
    T = []
    for j, r in enumerate(base_ref):
        x = C.base[:, j]
        u, v = r["mean"], r["cv"] / 100.0
        n = n_easi_baseline if r["factor"] == "EASI" else n_obs_baseline
        se_u = u * v / np.sqrt(n)
        se_v = v * np.sqrt((1 + 2 * v * v) / (2 * n))
        m2 = u * u * (1 + v * v)
        se_m2 = np.sqrt((2 * u * (1 + v * v) * se_u) ** 2 + (2 * u * u * v * se_v) ** 2)
        T.append(dict(label=f"baseline mean:{r['factor']}", group="baseline", kind="mean", factor=r["factor"], g=x, m=u, se=se_u,
                      pub=float(x.mean())))
        T.append(dict(label=f"baseline second moment:{r['factor']}", group="baseline", kind="m2", factor=r["factor"], g=x * x, m=m2,
                      se=se_m2, pub=float((x * x).mean())))
    for r in eff_ref:
        d, wk, e = r["drug"], r["week"], r["e"]
        imp = C.imp(d, wk)
        s_e = se_e(d, float(imp.std()))
        ga = C.easi(d, wk); gb = 100.0 * C.resp(d, wk)
        T.append(dict(label=f"meanEASI:{d}@{wk:.0f}", group=d, kind="a", week=wk, g=ga, m=EASI0_REF * (100 - e) / 100,
                      se=EASI0_REF * s_e / 100, pub=float(ga.mean()), e_ref=e, se_e=s_e))
        T.append(dict(label=f"EASI75:{d}@{wk:.0f}", group=d, kind="b", week=wk, g=gb, m=f75(e), se=df75(e) * s_e,
                      pub=float(gb.mean()), e_ref=e, se_e=s_e))
    if fixed is not None:
        # fixed: label -> {se, half}. SEs and scheme-E tolerances come from the large published-population cohort, independent of the current cohort.
        for t in T:
            fx = fixed[t["label"]]
            t["se"] = fx["se"]; t["half_E"] = fx["half"]; t["pub_ref"] = fx["pub"]
    return T


def tolerance_table(T, floor_frac=0.25):
    """Build the fixed tolerance table (scheme E) from the targets on the published-population cohort."""
    return {t["label"]: dict(m=t["m"], se=t["se"], pub=t["pub"], half=max(abs(t["pub"] - t["m"]) / t["se"], floor_frac),
                             group=t["group"], kind=t["kind"], week=t.get("week")) for t in T}


def load_tolerance_table(path=None):
    path = path or os.path.join(paths.DATA_AD_REF, "tolerance_E.json")
    return json.load(open(path, encoding="utf-8"))


def constraint_matrix(T, scheme, z=1.96, floor_frac=0.25, select=None):
    """Build standardized constraints lo <= G^T w <= hi from the target list.

    scheme = 'S': |simulated - reference| <= z * se (sampling error)
    scheme = 'E': |simulated - reference| <= max(|published-population residual|, floor_frac * se)
                  (every target fitted no worse than the published population)
    select: boolean function choosing which targets enter (e.g. to hold out one drug).
    Returns (G, lo, hi, selected targets). Each column of G is centered at the reference value
    and divided by se, so the constraints are unitless.
    """
    sel = [t for t in T if (select is None or select(t))]
    G = np.column_stack([(t["g"] - t["m"]) / t["se"] for t in sel])
    if scheme == "S":
        half = np.full(len(sel), float(z))
    elif scheme == "E":
        half = np.array([t["half_E"] if "half_E" in t else max(abs(t["pub"] - t["m"]) / t["se"], floor_frac) for t in sel])
    else:
        raise ValueError(scheme)
    return G, -half, half, sel
