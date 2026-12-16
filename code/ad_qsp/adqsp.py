# -*- coding: utf-8 -*-
"""
Independent implementation of the atopic dermatitis (AD) QSP model used for the
virtual population bounds.

Model source: Miyano T, Irvine AD, Tanaka RJ. Allergy 2022;77:582-594 (medRxiv
2021.02.08.21251317). Equations and parameter order were checked line by line
against the public code Tanaka-Group/AD_QSP_model (MIT License, Copyright (c)
2021 Takuya Miyano); this file is a rewrite, not a copy. Differences from the
original code:
  1. Drug action is a vector of inhibition fractions on 8 targets, so any
     combination can be simulated (the original lists 10 interventions).
  2. IFNg inhibition is added (needed for the paper's "inhibit all cytokines"
     scenario; absent from the original code).
  3. An analytic Jacobian is supplied, and output is produced only at the
     time points needed.
Numerical agreement with the original code was checked separately.

State variables (14):
  0 skin barrier integrity s, 1 infiltrated pathogens p, 2 Th1, 3 Th2, 4 Th17,
  5 Th22, 6 IL4, 7 IL13, 8 IL17, 9 IL22, 10 IL31, 11 IFNg, 12 TSLP, 13 OX40L
EASI = 72*(2p + 2(1-s))/4 = 36*(p + 1 - s)

Library module, imported by run_cohort.py; running it directly
(python3 -I code/ad_qsp/adqsp.py) prints the scenario count and a Jacobian check.
"""
import numpy as np
from numba import njit
from scipy.integrate import odeint

# Order of the 51 parameters in vector x (same as the public code, mu.csv, sigma.csv)
PARAM_NAMES = [
    "k1", "k2", "k3", "b1", "b2", "b3", "b4", "b5", "d1", "d2",
    "d3", "b6", "d4", "d5", "d6", "d7", "b7", "b8", "d8", "k5",
    "k9", "d9", "b9", "k6", "k10", "k7", "k8", "k11", "k12", "d10",
    "k13", "k14", "d11", "k15", "k16", "d12", "k17", "k18", "d13", "k19",
    "k20", "d14", "k21", "k22", "d15", "k23", "k24", "d16", "k25", "k26",
    "d17",
]
STATE_NAMES = ["s", "p", "Th1", "Th2", "Th17", "Th22", "IL4", "IL13", "IL17",
               "IL22", "IL31", "IFNg", "TSLP", "OX40L"]
# The 8 positions of the inhibition vector inh
TARGETS = ["IL4", "IL13", "IL17", "IL22", "IL31", "TSLP", "OX40L", "IFNg"]

# Initial values for the baseline steady-state solve (fixed values in the public code)
Y0 = np.array([0.5931, 0.4069, 3.1, 8.7, 2.0, 21.0, 38.0, 40.5, 5.4, 3.0,
               2.0, 1.5, 4.4, 9.7], dtype=np.float64)

R_INH = 0.99          # inhibition fraction of an antibody on its target
EA2 = 0.4396          # tralokinumab reduction factor (public code value; the paper states 0.44)
C_RIFN = 210.0        # increase in skin IFNg level after rIFNg dosing


@njit(cache=True)
def rhs(c, t, x, inh, rifn, k3on):
    """Right-hand side of the ODEs. inh: inhibition fractions on 8 targets; rifn: exogenous IFNg; k3on: 1 means placebo effect on."""
    k1 = x[0]; k2 = x[1]; k3 = x[2] * k3on
    b1 = x[3]; b2 = x[4]; b3 = x[5]; b4 = x[6]; b5 = x[7]
    d1 = x[8]; d2 = x[9]; d3 = x[10]; b6 = x[11]
    d4 = x[12]; d5 = x[13]; d6 = x[14]; d7 = x[15]
    b7 = x[16]; b8 = x[17]; d8 = x[18]
    k5 = x[19]; k9 = x[20]; d9 = x[21]; b9 = x[22]
    k6 = x[23]; k10 = x[24]; k7 = x[25]; k8 = x[26]
    k11 = x[27]; k12 = x[28]; d10 = x[29]
    k13 = x[30]; k14 = x[31]; d11 = x[32]
    k15 = x[33]; k16 = x[34]; d12 = x[35]
    k17 = x[36]; k18 = x[37]; d13 = x[38]
    k19 = x[39]; k20 = x[40]; d14 = x[41]
    k21 = x[42]; k22 = x[43]; d15 = x[44]
    k23 = x[45]; k24 = x[46]; d16 = x[47]
    k25 = x[48]; k26 = x[49]; d17 = x[50]
    k4 = d8

    s = c[0]; p = c[1]
    IL4 = (1.0 - inh[0]) * c[6]
    IL13 = (1.0 - inh[1]) * c[7]
    IL17 = (1.0 - inh[2]) * c[8]
    IL22 = (1.0 - inh[3]) * c[9]
    IL31 = (1.0 - inh[4]) * c[10]
    TSLP = (1.0 - inh[5]) * c[12]
    OX40 = (1.0 - inh[6]) * c[13]
    IFNg = (1.0 - inh[7]) * c[11] + rifn

    out = np.empty(14)
    Dn = (1 + b1 * IL4) * (1 + b2 * IL13) * (1 + b3 * IL17) * (1 + b4 * IL22) * (1 + b5 * IL31)
    out[0] = (1 - s) * (k1 + k2 * IL22 + k3) / Dn - s * (d1 * (1 + d3 * p) + d2 * IL31)
    Q = ((1 + d4 * p) * (1 + d5 * IL17) * (1 + d6 * IL22) * (1 + d7 * IFNg)) / ((1 + b7 * IL4) * (1 + b8 * IL13))
    out[1] = k4 / (1 + b6 * s) - p * (Q + d8)
    S = 4 + k9 * IFNg + k10 * IL4
    el = d9 / (1 + b9 * OX40)
    out[2] = k5 * p * (1 + k9 * IFNg) / S - el * c[2]
    out[3] = k6 * p * (1 + k10 * IL4) / S - el * c[3]
    out[4] = k7 * p / S - el * c[4]
    out[5] = k8 * p / S - el * c[5]
    out[6] = k11 * c[3] + k12 - d10 * c[6]
    out[7] = k13 * c[3] + k14 - d11 * c[7]
    out[8] = k15 * c[4] + k16 - d12 * c[8]
    out[9] = k17 * c[5] + k18 - d13 * c[9]
    out[10] = k19 * c[3] + k20 - d14 * c[10]
    out[11] = k21 * c[2] + k22 - d15 * c[11]
    out[12] = k23 * p + k24 - d16 * c[12]
    out[13] = k25 * TSLP + k26 - d17 * c[13]
    return out


@njit(cache=True)
def jac(c, t, x, inh, rifn, k3on):
    """Analytic Jacobian J[i, j] = d(rhs_i)/d(c_j). Checked by finite differences in test_jacobian()."""
    k1 = x[0]; k2 = x[1]; k3 = x[2] * k3on
    b1 = x[3]; b2 = x[4]; b3 = x[5]; b4 = x[6]; b5 = x[7]
    d1 = x[8]; d2 = x[9]; d3 = x[10]; b6 = x[11]
    d4 = x[12]; d5 = x[13]; d6 = x[14]; d7 = x[15]
    b7 = x[16]; b8 = x[17]; d8 = x[18]
    k5 = x[19]; k9 = x[20]; d9 = x[21]; b9 = x[22]
    k6 = x[23]; k10 = x[24]; k7 = x[25]; k8 = x[26]
    k11 = x[27]; d10 = x[29]
    k13 = x[30]; d11 = x[32]
    k15 = x[33]; d12 = x[35]
    k17 = x[36]; d13 = x[38]
    k19 = x[39]; d14 = x[41]
    k21 = x[42]; d15 = x[44]
    k23 = x[45]; d16 = x[47]
    k25 = x[48]; d17 = x[50]
    k4 = d8

    s = c[0]; p = c[1]
    f4 = 1.0 - inh[0]; f13 = 1.0 - inh[1]; f17 = 1.0 - inh[2]; f22 = 1.0 - inh[3]
    f31 = 1.0 - inh[4]; fT = 1.0 - inh[5]; fO = 1.0 - inh[6]; fG = 1.0 - inh[7]
    IL4 = f4 * c[6]; IL13 = f13 * c[7]; IL17 = f17 * c[8]; IL22 = f22 * c[9]
    IL31 = f31 * c[10]; OX40 = fO * c[13]
    IFNg = fG * c[11] + rifn

    J = np.zeros((14, 14))
    A = k1 + k2 * IL22 + k3
    Dn = (1 + b1 * IL4) * (1 + b2 * IL13) * (1 + b3 * IL17) * (1 + b4 * IL22) * (1 + b5 * IL31)
    R = (1 - s) * A / Dn
    J[0, 0] = -A / Dn - (d1 * (1 + d3 * p) + d2 * IL31)
    J[0, 1] = -s * d1 * d3
    J[0, 6] = -R * b1 * f4 / (1 + b1 * IL4)
    J[0, 7] = -R * b2 * f13 / (1 + b2 * IL13)
    J[0, 8] = -R * b3 * f17 / (1 + b3 * IL17)
    J[0, 9] = (1 - s) * k2 * f22 / Dn - R * b4 * f22 / (1 + b4 * IL22)
    J[0, 10] = -R * b5 * f31 / (1 + b5 * IL31) - s * d2 * f31

    Q = ((1 + d4 * p) * (1 + d5 * IL17) * (1 + d6 * IL22) * (1 + d7 * IFNg)) / ((1 + b7 * IL4) * (1 + b8 * IL13))
    J[1, 0] = -k4 * b6 / (1 + b6 * s) ** 2
    J[1, 1] = -(Q + d8) - p * Q * d4 / (1 + d4 * p)
    J[1, 6] = p * Q * b7 * f4 / (1 + b7 * IL4)
    J[1, 7] = p * Q * b8 * f13 / (1 + b8 * IL13)
    J[1, 8] = -p * Q * d5 * f17 / (1 + d5 * IL17)
    J[1, 9] = -p * Q * d6 * f22 / (1 + d6 * IL22)
    J[1, 11] = -p * Q * d7 * fG / (1 + d7 * IFNg)

    S = 4 + k9 * IFNg + k10 * IL4
    el = d9 / (1 + b9 * OX40)
    dS_g = k9 * fG
    dS_4 = k10 * f4
    del_ox = d9 * b9 * fO / (1 + b9 * OX40) ** 2   # -d(el)/d(c13)
    # Th1
    J[2, 1] = k5 * (1 + k9 * IFNg) / S
    J[2, 2] = -el
    J[2, 6] = -k5 * p * (1 + k9 * IFNg) * dS_4 / S ** 2
    J[2, 11] = k5 * p * dS_g * (S - 1 - k9 * IFNg) / S ** 2
    J[2, 13] = del_ox * c[2]
    # Th2
    J[3, 1] = k6 * (1 + k10 * IL4) / S
    J[3, 3] = -el
    J[3, 6] = k6 * p * dS_4 * (S - 1 - k10 * IL4) / S ** 2
    J[3, 11] = -k6 * p * (1 + k10 * IL4) * dS_g / S ** 2
    J[3, 13] = del_ox * c[3]
    # Th17
    J[4, 1] = k7 / S
    J[4, 4] = -el
    J[4, 6] = -k7 * p * dS_4 / S ** 2
    J[4, 11] = -k7 * p * dS_g / S ** 2
    J[4, 13] = del_ox * c[4]
    # Th22
    J[5, 1] = k8 / S
    J[5, 5] = -el
    J[5, 6] = -k8 * p * dS_4 / S ** 2
    J[5, 11] = -k8 * p * dS_g / S ** 2
    J[5, 13] = del_ox * c[5]
    # cytokines
    J[6, 3] = k11; J[6, 6] = -d10
    J[7, 3] = k13; J[7, 7] = -d11
    J[8, 4] = k15; J[8, 8] = -d12
    J[9, 5] = k17; J[9, 9] = -d13
    J[10, 3] = k19; J[10, 10] = -d14
    J[11, 2] = k21; J[11, 11] = -d15
    J[12, 1] = k23; J[12, 12] = -d16
    J[13, 12] = k25 * fT; J[13, 13] = -d17
    return J


def easi(sol):
    """EASI from a state trajectory of shape (..., 14)."""
    return 36.0 * (sol[..., 1] + 1.0 - sol[..., 0])


# ---------------------------------------------------------------- intervention scenarios
def _inh(**kw):
    v = np.zeros(8)
    for name, val in kw.items():
        v[TARGETS.index(name)] = val
    return v


def build_scenarios():
    """Return (names, inh matrix [S, 8], rifn vector [S], is_cal boolean vector).

    The first 10 are the interventions used for calibration in the paper, in
    the same order as the public code output; the rest are hypothetical
    scenarios (single target, two targets, dupilumab combinations, all
    cytokines).
    """
    names, inh, rifn = [], [], []

    def add(name, vec, r=0.0):
        names.append(name); inh.append(vec); rifn.append(r)

    r = R_INH
    # --- the 10 calibration interventions
    add("placebo", _inh())
    add("dupilumab", _inh(IL4=r, IL13=r))
    add("nemolizumab", _inh(IL31=r))
    add("tezepelumab", _inh(TSLP=r))
    add("GBR830", _inh(OX40L=r))
    add("fezakinumab", _inh(IL22=r))
    add("secukinumab", _inh(IL17=r))
    add("rIFNg", _inh(), C_RIFN)
    add("tralokinumab", _inh(IL13=r * EA2))
    add("lebrikizumab", _inh(IL13=r))
    n_cal = len(names)
    # --- single targets not in the calibration set
    add("anti-IL4", _inh(IL4=r))
    add("anti-IFNg", _inh(IFNg=r))
    # --- two targets: all pairs of the 8 targets, except IL4+IL13 (dupilumab)
    for i in range(8):
        for j in range(i + 1, 8):
            if (TARGETS[i], TARGETS[j]) == ("IL4", "IL13"):
                continue
            v = np.zeros(8); v[i] = r; v[j] = r
            add(f"{TARGETS[i]}+{TARGETS[j]}", v)
    # --- dupilumab plus one target (three targets)
    for tname in ["IL17", "IL22", "IL31", "TSLP", "OX40L"]:
        v = _inh(IL4=r, IL13=r); v[TARGETS.index(tname)] = r
        add(f"dupilumab+{tname}", v)
    add("dupilumab+rIFNg", _inh(IL4=r, IL13=r), C_RIFN)
    # --- inhibit all cytokines (paper: IL-4, IL-13, IL-17A, IL-22, IL-31, IFNg, TSLP)
    add("all7cytokines", _inh(IL4=r, IL13=r, IL17=r, IL22=r, IL31=r, IFNg=r, TSLP=r))
    is_cal = np.zeros(len(names), dtype=bool); is_cal[:n_cal] = True
    return names, np.array(inh), np.array(rifn), is_cal


SCEN_NAMES, SCEN_INH, SCEN_RIFN, SCEN_IS_CAL = build_scenarios()
INH0 = np.zeros(8)

# Output time points (weeks). Calibration interventions use the full grid; hypothetical scenarios use weeks 12, 16, 24 only.
T_CAL = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 24], dtype=np.float64)
T_HYP = np.array([0, 12, 16, 24], dtype=np.float64)

RTOL, ATOL = 1e-8, 1e-6   # same as the public code


def steady_state(x, t_end=1000.0):
    """Integrate to t_end weeks with no intervention and no placebo effect; return the baseline state (14,) and a success flag."""
    sol, info = odeint(rhs, Y0, np.array([0.0, t_end]), args=(x, INH0, 0.0, 0.0), Dfun=jac,
                       rtol=RTOL, atol=ATOL, mxstep=200000, full_output=True)
    ok = info["message"] == "Integration successful." and np.all(np.isfinite(sol[-1]))
    return sol[-1], ok


def simulate_patient(x):
    """Simulate one virtual patient.

    Returns
      y0     : baseline state (14,)
      e_cal  : EASI under the calibration interventions, shape (10, len(T_CAL)-1), week 0 excluded
      e_hyp  : EASI under the hypothetical scenarios, shape (S-10, len(T_HYP)-1)
      ok     : whether all integrations succeeded
    """
    y0, ok = steady_state(x)
    n_cal = int(SCEN_IS_CAL.sum())
    S = len(SCEN_NAMES)
    e_cal = np.full((n_cal, len(T_CAL) - 1), np.nan)
    e_hyp = np.full((S - n_cal, len(T_HYP) - 1), np.nan)
    if not ok:
        return y0, e_cal, e_hyp, False
    for sidx in range(S):
        tg = T_CAL if sidx < n_cal else T_HYP
        sol, info = odeint(rhs, y0, tg, args=(x, SCEN_INH[sidx], SCEN_RIFN[sidx], 1.0), Dfun=jac,
                           rtol=RTOL, atol=ATOL, mxstep=200000, full_output=True)
        if info["message"] != "Integration successful." or not np.all(np.isfinite(sol)):
            ok = False
            continue
        e = easi(sol[1:])
        if sidx < n_cal:
            e_cal[sidx] = e
        else:
            e_hyp[sidx - n_cal] = e
    return y0, e_cal, e_hyp, ok


def simulate_chunk(X):
    """Simulate a batch of patients. X: (n, 51) parameter values on the natural scale (not log)."""
    n = X.shape[0]
    n_cal = int(SCEN_IS_CAL.sum()); S = len(SCEN_NAMES)
    Y0s = np.empty((n, 14)); Ec = np.empty((n, n_cal, len(T_CAL) - 1), dtype=np.float32)
    Eh = np.empty((n, S - n_cal, len(T_HYP) - 1), dtype=np.float32); OK = np.zeros(n, dtype=bool)
    for i in range(n):
        y0, ec, eh, ok = simulate_patient(np.ascontiguousarray(X[i]))
        Y0s[i] = y0; Ec[i] = ec; Eh[i] = eh; OK[i] = ok
    return Y0s, Ec, Eh, OK


def test_jacobian(n_test=200, seed=1):
    """Check the analytic Jacobian by central differences; return the maximum relative error."""
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(n_test):
        x = np.exp(rng.normal(0, 1.5, 51))
        c = np.abs(rng.normal(1, 1, 14)) + 0.05
        c[0] = rng.uniform(0.05, 0.95); c[1] = rng.uniform(0.05, 0.95)
        inh = rng.uniform(0, 1, 8) * (rng.uniform(size=8) < 0.5)
        rifn = 210.0 * (rng.uniform() < 0.3)
        k3on = float(rng.uniform() < 0.5)
        Ja = jac(c, 0.0, x, inh, rifn, k3on)
        Jn = np.empty((14, 14))
        for j in range(14):
            h = 1e-6 * max(1.0, abs(c[j]))
            cp = c.copy(); cm = c.copy(); cp[j] += h; cm[j] -= h
            Jn[:, j] = (rhs(cp, 0.0, x, inh, rifn, k3on) - rhs(cm, 0.0, x, inh, rifn, k3on)) / (2 * h)
        scale = np.maximum(np.abs(Jn), 1e-8 * np.abs(Jn).max() + 1e-12)
        worst = max(worst, float(np.max(np.abs(Ja - Jn) / scale)))
    return worst


if __name__ == "__main__":
    print("number of scenarios:", len(SCEN_NAMES), "of which calibration interventions:", int(SCEN_IS_CAL.sum()))
    print("maximum relative error of the Jacobian:", test_jacobian())
