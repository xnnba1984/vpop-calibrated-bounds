# -*- coding: utf-8 -*-
"""
Analysis E-2: how much the bounds and the single-population prediction change when structural parameters of the
reference model are misspecified (the published model is rebuilt from tables).

Each population typical value of Table 4 of the source paper is perturbed in turn (most parameters ×0.8 and ×1.2;
F and Imax are probabilities and are shifted by ±0.3 on the logit scale). For each perturbation the same virtual
patients (20,000, same seed) are re-simulated and calibrated on the 5 phase 2 Q2W arms. Reported: the uncalibrated
reference prediction, the single calibrated population (box ±1.96, closest to the reference), and the bounds at
Γ = 3 (likelihood ratio z = 1.96), for 300 mg Q4W (week 12) and 600 mg Q12W (week 24) with statin.

Outputs: results/calibration/s3_e_struct_pert.json and results/calibration/s3_e_struct_pert.md.

Run from the archive root:
    python3 -I code/calibration/s3_e_struct_pert.py results/calibration 20000 6
"""
import os
import sys
_threads = sys.argv[3] if len(sys.argv) > 3 else "6"
os.environ["NUMBA_NUM_THREADS"] = _threads
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CODE, "ad_qsp")); sys.path.insert(0, os.path.join(CODE, "pcsk9")); sys.path.append(CODE)
import paths  # noqa: E402
import pcsk9_model as pm
import pk_lib
from dualbound import DualBound
from ipmlp import IPMBound

GAMMA = 3.0; Z = 1.96
REGS = {"50mg_Q2W_statin": (50, 14, 1), "100mg_Q2W_statin": (100, 14, 1), "150mg_Q2W_statin": (150, 14, 1),
        "300mg_Q4W_statin": (300, 28, 1), "600mg_Q12W_statin": (600, 84, 1)}
PERT = ["CL", "kclear", "kdeg", "Q", "Vc", "ka", "F", "kD", "kon", "Vp", "kout", "Imax", "IC50", "gamma", "V_STATIN", "Imax_STATIN"]


def theta_with(name, direction):
    th = dict(pm.TH)
    if name is None:
        return pm.pack_theta(th), "published value"
    if name in ("F", "Imax"):
        p = th[name]; lg = np.log(p / (1 - p)) + 0.3 * direction
        th[name] = float(1 / (1 + np.exp(-lg)))
        if name == "Imax" and th["Imax"] + th["Imax_STATIN"] >= 0.995:
            th["Imax"] = 0.995 - th["Imax_STATIN"]
        tag = f"logit {'+' if direction > 0 else '−'}0.3 ({th[name]:.3f})"
    else:
        f = 1.2 if direction > 0 else 0.8
        th[name] = th[name] * f
        if name == "Imax_STATIN" and th["Imax"] + th["Imax_STATIN"] >= 0.995:
            th["Imax_STATIN"] = 0.995 - th["Imax"]
        tag = f"×{f}"
    return pm.pack_theta(th), tag


def main():
    outdir = sys.argv[1]; os.makedirs(outdir, exist_ok=True)
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    arms = pk_lib.load_arm_data()
    cal = [a for a in arms if a["interval"] == "Q2W" and a["phase"] == "2"]
    names = list(REGS)
    regs = np.array([REGS[k] for k in names], dtype=np.float64)
    P = pm.sample_patients(n, 1)
    t0 = time.time()
    rows = []
    for name in [None] + PERT:
        for direction in ([0] if name is None else [-1, +1]):
            th, tag = theta_with(name, direction)
            L, _, _ = pm.simulate_cohort(P, regs, 24, 0.1, th, pm.MW_KDA)
            pct = lambda r, w: 100.0 * (L[:, names.index(r), w].astype(np.float64) - 1.0)
            G = np.column_stack([(pct(a["regimen"], a["week"]) - a["pct_change"]) / a["se"] for a in cal])
            D = DualBound(G)
            S = IPMBound(G.T, np.full(G.shape[1], -1.96), np.full(G.shape[1], 1.96))
            r0 = S.closest_to_reference(gamma=np.inf, rho=1.0)
            rec = dict(param=name or "(published value)", change=tag, gof_ref=float((G.mean(0) ** 2).sum()), gof_min3=float(D.gof_min(0.0, GAMMA)["gof"]))
            for key, (r, w) in (("300Q4W", ("300mg_Q4W_statin", 12)), ("600Q12W", ("600mg_Q12W_statin", 24))):
                h = pct(r, w)
                rec[key] = dict(ref=float(h.mean()), single=float(h @ r0["w"]) if r0["feasible"] else None,
                                lo=D.extreme(h, 0.0, GAMMA, "min", z=Z)["val"], hi=D.extreme(h, 0.0, GAMMA, "max", z=Z)["val"])
            rows.append(rec)
            print(f"{rec['param']} {tag}: 300Q4W reference {rec['300Q4W']['ref']:.1f} single {rec['300Q4W']['single']:.1f} bounds {rec['300Q4W']['lo']:.1f}–{rec['300Q4W']['hi']:.1f}; "
                  f"600Q12W reference {rec['600Q12W']['ref']:.1f} single {rec['600Q12W']['single']:.1f} bounds {rec['600Q12W']['lo']:.1f}–{rec['600Q12W']['hi']:.1f} ({time.time() - t0:.0f} s)", flush=True)
    md = [f"# E-2 Structural parameter perturbation: stability of the bounds and the single-population prediction ({n} patients, calibrated on 5 phase 2 Q2W arms, Γ = {GAMMA:g}, likelihood ratio z = {Z})\n",
          "| Perturbed parameter | Change | Residual sum of squares of the reference over the 5 calibration arms | 300 mg Q4W: reference / single population / bounds | 600 mg Q12W: reference / single population / bounds |", "|---|---|---|---|---|"]
    for r in rows:
        f = lambda d: f"{d['ref']:.1f} / {d['single']:.1f} / {d['lo']:.1f} to {d['hi']:.1f}"
        md.append(f"| {r['param']} | {r['change']} | {r['gof_ref']:.1f} | {f(r['300Q4W'])} | {f(r['600Q12W'])} |")
    md.append("")
    for key, nm in (("300Q4W", "300 mg Q4W"), ("600Q12W", "600 mg Q12W")):
        ref = [r[key]["ref"] for r in rows]; sg = [r[key]["single"] for r in rows]; lo = [r[key]["lo"] for r in rows]; hi = [r[key]["hi"] for r in rows]
        base = rows[0][key]
        md.append(f"- {nm}: reference prediction range {min(ref):.1f} to {max(ref):.1f} (span {max(ref) - min(ref):.1f}); single population {min(sg):.1f} to {max(sg):.1f} (span {max(sg) - min(sg):.1f}); "
                  f"lower bound {min(lo):.1f} to {max(lo):.1f}, upper bound {min(hi):.1f} to {max(hi):.1f}; union of the bounds over all perturbations {min(lo):.1f} to {max(hi):.1f}, bounds at the published values {base['lo']:.1f} to {base['hi']:.1f}.")
    md.append(f"\nRun time {time.time() - t0:.0f} s.")
    json.dump(rows, open(os.path.join(outdir, "s3_e_struct_pert.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    text = "\n".join(md)
    open(os.path.join(outdir, "s3_e_struct_pert.md"), "w", encoding="utf-8").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
