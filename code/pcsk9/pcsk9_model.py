# -*- coding: utf-8 -*-
"""
Implementation of the semi-mechanistic alirocumab-PCSK9-LDL-C PK/PD model (library
module, imported by run_pcsk9_cohort.py).

Source: Nolain P, Djebli N, Brunet A, Fabre D, Khier S. Eur J Drug Metab Pharmacokinet
2022;47:789-802 (open access, PMC9633469). Equations from Table 3, parameters and
between-subject variability from Table 4, covariate relations from Eqs. 3, 5, 6 (the
three kept in the final model). This is an independent implementation from the
published tables; the paper released no code.

Units: time in days, amounts in nmol, concentrations in nM, volumes in L.
States: Ad (drug at the subcutaneous site), Atot (total drug, central), Ap (free drug,
peripheral), Ptot (total PCSK9, central), L (LDL-C relative to baseline, initial value 1).
Quasi-steady-state approximation: drug-PCSK9 binding is at instant equilibrium,
kss = kD + kclear/kon.
LDL-C: dL/dt = kout0 - kout * (1 - Imax * H(Pfree)) * L, H(x) = x^g/(IC50^g + x^g),
       kout0 = kout * (1 - Imax * H(Pb)). Free PCSK9 inhibits LDL-C clearance; when the
       drug drives free PCSK9 near 0, the maximum LDL-C reduction is Imax * H(Pb).
Notes:
  - The paper gives no molecular weight for converting mg to nmol; 146 kDa (approximate
    label value) is used, with a sensitivity check.
  - The absorption lag time of 0.0283 days (about 40 minutes) is ignored.
  - Percent change in LDL-C does not depend on baseline LDL-C (the equation is linear in L),
    so no baseline LDL-C distribution is needed.
Running the file directly (python3 -I code/pcsk9/pcsk9_model.py) prints a typical
patient under several regimens and a step-size check.
"""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", os.environ.get("VPOP_PROCS", "8"))   # leave CPU for other work
import numpy as np
from numba import njit, prange

MW_KDA = 146.0
# ---- Table 4: population typical values
TH = dict(CL=0.221, kclear=0.127, kdeg=1.34, Q=0.557, Vc=3.20, ka=0.346, F=0.681, kD=0.58, kon=559.0, Vp=2.61,
          kout=0.260, Imax=0.741, IC50=6.03, gamma=11.6, V_STATIN=1.75, Imax_STATIN=0.140, IC50_TBSPCSK=0.930,
          PCSK9_ref=6.99)
# ---- Table 4: between-subject variances (log scale; F and Imax on the logit scale)
OMEGA2 = dict(CL=0.270, kclear=0.0554, kdeg=0.124, Vc=0.0648, ka=0.344, F=0.626, kout=0.256, Imax=0.146, IC50=0.00578)
ETA_NAMES = ["CL", "kclear", "kdeg", "Vc", "ka", "F", "kout", "Imax", "IC50"]
# ---- Table 2: baseline total PCSK9 (nM) in the modeling dataset: mean 7.66, sd 3.06. Taken as log-normal.
PB_MEAN, PB_SD = 7.66, 3.06
PARAM_NAMES = ETA_NAMES + ["logPb"]          # 10 numbers per virtual patient: 9 random effects and log baseline PCSK9


def sample_patients(n, seed, omega_scale=1.0, pb_mean=PB_MEAN, pb_sd=PB_SD):
    """Draw virtual patients from the published population model. Returns (n, 10): the first 9
    columns are the random effects eta, the last is ln(baseline PCSK9).
    pb_mean, pb_sd: mean and sd of baseline total PCSK9 (nM). Defaults are 7.66 and 3.06 from
    the modeling dataset; the paper's validation dataset (almost all on statins) has 8.63 and 3.30."""
    rng = np.random.default_rng(seed)
    sd = np.sqrt(np.array([OMEGA2[k] for k in ETA_NAMES])) * omega_scale
    eta = rng.standard_normal((n, 9)) * sd[None, :]
    s2 = np.log(1.0 + (pb_sd / pb_mean) ** 2)
    logpb = rng.normal(np.log(pb_mean) - 0.5 * s2, np.sqrt(s2) * omega_scale, n)
    return np.column_stack([eta, logpb])


def _logit(p):
    return np.log(p / (1.0 - p))


@njit(cache=True)
def _expit(x):
    return 1.0 / (1.0 + np.exp(-x))


@njit(cache=True)
def _rhs(y, CL, kclear, kdeg, Q, Vc, ka, Vp, kss, kout, kout0, Imax, IC50g, gamma, ksynVc, out):
    Ad, Atot, Ap, Ptot, L = y[0], y[1], y[2], y[3], y[4]
    ca = Atot / Vc; cp = Ptot / Vc
    b = ca - cp - kss
    cfree = 0.5 * (b + np.sqrt(b * b + 4.0 * kss * ca))
    if cfree < 0.0:
        cfree = 0.0
    frac = cfree / (kss + cfree)                 # fraction of PCSK9 bound to drug
    comp = Ptot * frac                           # amount of complex
    pfree = cp * (1.0 - frac)                    # free PCSK9 concentration
    kel = CL / Vc; kcp = Q / Vc; kpc = Q / Vp
    out[0] = -ka * Ad
    out[1] = ka * Ad - (kel + kcp) * cfree * Vc + kpc * Ap - kclear * comp
    out[2] = kcp * cfree * Vc - kpc * Ap
    out[3] = ksynVc - kdeg * Ptot - (kclear - kdeg) * comp
    if pfree <= 0.0:
        H = 0.0
    else:
        pg = pfree ** gamma
        H = pg / (IC50g + pg)
    out[4] = kout0 - kout * (1.0 - Imax * H) * L
    return pfree


@njit(cache=True)
def simulate_one(eta, logpb, dose_mg, interval_d, statin, n_weeks, dt, th, mw_kda, out_L, out_pfree, out_ctot):
    """Simulate one patient under one regimen, recording once a week (predose). th is the array of typical values, in the order of pack_theta()."""
    CL = th[0] * np.exp(eta[0]); kclear = th[1] * np.exp(eta[1]); kdeg = th[2] * np.exp(eta[2]); Q = th[3]
    Vc = th[4] * (th[13] if statin > 0.5 else 1.0) * np.exp(eta[3]); ka = th[5] * np.exp(eta[4])
    F = _expit(np.log(th[6] / (1.0 - th[6])) + eta[5])
    kD = th[7]; kon = th[8]; Vp = th[9]
    kout = th[10] * np.exp(eta[6])
    imax_typ = th[11] + (th[14] if statin > 0.5 else 0.0)
    Imax = _expit(np.log(imax_typ / (1.0 - imax_typ)) + eta[7])
    Pb = np.exp(logpb)
    IC50 = th[12] * (Pb / th[16]) ** th[15] * np.exp(eta[8])
    gamma = th[17]
    kss = kD + kclear / kon
    IC50g = IC50 ** gamma
    H0 = Pb ** gamma / (IC50g + Pb ** gamma)
    kout0 = kout * (1.0 - Imax * H0)
    ksynVc = kdeg * Pb * Vc
    dose_nmol = dose_mg * 1.0e6 / (mw_kda * 1000.0)       # mg -> nmol
    y = np.zeros(5); y[3] = Pb * Vc; y[4] = 1.0
    k1 = np.zeros(5); k2 = np.zeros(5); k3 = np.zeros(5); k4 = np.zeros(5); yt = np.zeros(5)
    steps_per_day = int(round(1.0 / dt))
    n_days = n_weeks * 7
    for day in range(n_days + 1):
        if day % 7 == 0:
            w = day // 7
            out_L[w] = y[4]
            ca = y[1] / Vc; cp = y[3] / Vc; b = ca - cp - kss
            cf = 0.5 * (b + np.sqrt(b * b + 4.0 * kss * ca))
            out_pfree[w] = cp * (1.0 - cf / (kss + cf))
            out_ctot[w] = ca
        if day == n_days:
            break
        if interval_d > 0 and day % interval_d == 0:
            y[0] += dose_nmol * F
        for _ in range(steps_per_day):
            _rhs(y, CL, kclear, kdeg, Q, Vc, ka, Vp, kss, kout, kout0, Imax, IC50g, gamma, ksynVc, k1)
            for i in range(5): yt[i] = y[i] + 0.5 * dt * k1[i]
            _rhs(yt, CL, kclear, kdeg, Q, Vc, ka, Vp, kss, kout, kout0, Imax, IC50g, gamma, ksynVc, k2)
            for i in range(5): yt[i] = y[i] + 0.5 * dt * k2[i]
            _rhs(yt, CL, kclear, kdeg, Q, Vc, ka, Vp, kss, kout, kout0, Imax, IC50g, gamma, ksynVc, k3)
            for i in range(5): yt[i] = y[i] + dt * k3[i]
            _rhs(yt, CL, kclear, kdeg, Q, Vc, ka, Vp, kss, kout, kout0, Imax, IC50g, gamma, ksynVc, k4)
            for i in range(5): y[i] += dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0
            if y[1] < 0.0: y[1] = 0.0


def pack_theta(th=TH):
    return np.array([th["CL"], th["kclear"], th["kdeg"], th["Q"], th["Vc"], th["ka"], th["F"], th["kD"], th["kon"], th["Vp"],
                     th["kout"], th["Imax"], th["IC50"], th["V_STATIN"], th["Imax_STATIN"], th["IC50_TBSPCSK"], th["PCSK9_ref"],
                     th["gamma"]], dtype=np.float64)


@njit(parallel=True, cache=True)
def simulate_cohort(P, regimens, n_weeks, dt, th, mw_kda):
    """P: (n, 10) patient parameters; regimens: (R, 3), each row (dose mg, interval in days, statin yes/no).
    Returns L (n, R, n_weeks+1): LDL-C relative to baseline; pfree and ctot of the same shape (free PCSK9, total drug concentration, nM)."""
    n = P.shape[0]; R = regimens.shape[0]
    L = np.empty((n, R, n_weeks + 1), dtype=np.float32)
    PF = np.empty((n, R, n_weeks + 1), dtype=np.float32)
    CT = np.empty((n, R, n_weeks + 1), dtype=np.float32)
    for i in prange(n):
        oL = np.empty(n_weeks + 1); oP = np.empty(n_weeks + 1); oC = np.empty(n_weeks + 1)
        for r in range(R):
            simulate_one(P[i, :9], P[i, 9], regimens[r, 0], int(regimens[r, 1]), regimens[r, 2], n_weeks, dt, th, mw_kda, oL, oP, oC)
            for w in range(n_weeks + 1):
                L[i, r, w] = oL[w]; PF[i, r, w] = oP[w]; CT[i, r, w] = oC[w]
    return L, PF, CT


if __name__ == "__main__":
    # weekly percent change in LDL-C for a typical patient (random effects 0, baseline PCSK9 6.99 nM) under several regimens
    th = pack_theta()
    P = np.zeros((1, 10)); P[0, 9] = np.log(6.99)
    regs = np.array([[75, 14, 1], [150, 14, 1], [300, 28, 1], [150, 28, 1], [150, 14, 0], [300, 28, 0], [150, 0, 1]], dtype=np.float64)
    for dt in (0.1, 0.05, 0.01):
        L, PF, CT = simulate_cohort(P, regs, 12, dt, th, MW_KDA)
        print(f"step {dt} days: week 12 LDL-C change (%)", np.round(100 * (L[0, :, 12] - 1), 3))
    L, PF, CT = simulate_cohort(P, regs, 12, 0.05, th, MW_KDA)
    names = ["75 Q2W statin", "150 Q2W statin", "300 Q4W statin", "150 Q4W statin", "150 Q2W no statin", "300 Q4W no statin", "no dose"]
    for r, nm in enumerate(names):
        print(f"{nm:14s} weekly LDL-C change (%):", " ".join(f"{100 * (L[0, r, w] - 1):6.1f}" for w in range(13)))
        print(f"{'':14s} free PCSK9 (nM):  ", " ".join(f"{PF[0, r, w]:6.2f}" for w in range(13)))
