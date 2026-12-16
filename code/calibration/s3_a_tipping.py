# -*- coding: utf-8 -*-
"""
Analysis A: tipping point Γ† of each decision-relevant conclusion, compared with the conformally calibrated Γ̂ (alirocumab).

For each conclusion, Γ† is the largest grid value such that the conclusion holds for all Γ ≤ Γ† (likelihood-ratio
form, z = 1.96, one-sided Γ). Γ†/Γ̂ is the safety margin of the conclusion. Calibration sets: the 5 phase 2 Q2W arms
pooled, and the 3 Q2W arms of DFI11565 only. Conclusions (with statin, predose): C1 300 mg Q4W lowers less than
150 mg Q2W; C2 300 mg Q4W mean reduction at least 40%; C3 300 mg Q8W below 30%; C4 600 mg Q12W below 30%;
C5 600 mg Q8W below 50%.

Input: pools/pcsk9/pcsk9_pub_n100000_s1.npz (and results/calibration/s3_a_real_calib.json for Γ̂, if present).
Outputs: results/calibration/s3_a_tipping.json and results/calibration/s3_a_tipping.md.

Run from the archive root:
    python3 -I code/calibration/s3_a_tipping.py pools/pcsk9/pcsk9_pub_n100000_s1.npz results/calibration 30000
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import json, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CODE, "ad_qsp")); sys.path.insert(0, os.path.join(CODE, "pcsk9")); sys.path.append(CODE)
import paths  # noqa: E402
import pk_lib
from dualbound import DualBound

Z = 1.96
GRID = [1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0]


def main():
    C = pk_lib.PKCohort(sys.argv[1], int(sys.argv[3]) if len(sys.argv) > 3 else 30000)
    outdir = sys.argv[2]
    arms = pk_lib.load_arm_data()
    q2 = [a for a in arms if a["interval"] == "Q2W" and a["endpoint"] == "trough"]
    sets = {"5 phase 2 Q2W arms (pooled)": [a for a in q2 if a["phase"] == "2"], "the 3 Q2W arms of DFI11565 (within one trial)": [a for a in q2 if a["trial"] == "DFI11565"]}
    P = lambda r, w: C.pct(r, w)
    concl = [("C1 300 mg Q4W lowers less than 150 mg Q2W", P("300mg_Q4W_statin", 12) - P("150mg_Q2W_statin", 12), "min", 0.0, ">"),
             ("C2 300 mg Q4W mean reduction at least 40%", P("300mg_Q4W_statin", 12), "max", -40.0, "<"),
             ("C3 300 mg Q8W mean reduction below 30%", P("300mg_Q8W_statin", 24), "min", -30.0, ">"),
             ("C4 600 mg Q12W mean reduction below 30%", P("600mg_Q12W_statin", 24), "min", -30.0, ">"),
             ("C5 600 mg Q8W mean reduction below 50%", P("600mg_Q8W_statin", 24), "min", -50.0, ">")]
    calib = None
    cp = os.path.join(outdir, "s3_a_real_calib.json")
    if os.path.exists(cp):
        J = json.load(open(cp, encoding="utf-8"))
        calib = (max(v["gstar_comp"] for v in J["problems"].values()), max(v["gstar_in"] for v in J["problems"].values()))
    t0 = time.time()
    md = [f"# A Tipping points Γ† of the conclusions (N = {C.N}, likelihood ratio z = {Z})\n"]
    if calib:
        md.append(f"Γ̂ from conformal calibration (5 extrapolation problems): compatible version {calib[0]:g}, inside version {calib[1]:g}. Γ† above Γ̂ means the conclusion withstands the deviation seen in past extrapolations.\n")
    out = {}
    for sname, cal in sets.items():
        G = np.column_stack([(C.endpoint(a["regimen"], a["week"], a["endpoint"]) - a["pct_change"]) / a["se"] for a in cal])
        D = DualBound(G)
        md.append(f"## Calibration: {sname}\n")
        md.append("| Conclusion | Published population model | Bound at Γ=2 | Bound at Γ=4 | Tipping point Γ† | Γ†/Γ̂ (compatible, inside version) |")
        md.append("|---|---|---|---|---|---|")
        for name, h, sense, thr, op in concl:
            vals = {}
            gdag = None
            for g in GRID:
                v = D.extreme(h, 0.0, g, sense, z=Z)["val"]
                vals[g] = v
                holds = (v > thr) if op == ">" else (v < thr)
                if holds:
                    gdag = g
                else:
                    break
            b2 = (D.extreme(h, 0.0, 2.0, "min", z=Z)["val"], D.extreme(h, 0.0, 2.0, "max", z=Z)["val"])
            b4 = (D.extreme(h, 0.0, 4.0, "min", z=Z)["val"], D.extreme(h, 0.0, 4.0, "max", z=Z)["val"])
            gtxt = "does not hold (already fails at Γ = 1.25)" if gdag is None else (f"≥ {GRID[-1]:g}" if gdag == GRID[-1] else f"{gdag:g}")
            ratio = "–" if (gdag is None or not calib) else f"{gdag / calib[0]:.1f}, {gdag / calib[1]:.1f}"
            md.append(f"| {name} | {h.mean():.1f} | {b2[0]:.1f} to {b2[1]:.1f} | {b4[0]:.1f} to {b4[1]:.1f} | {gtxt} | {ratio} |")
            out[f"{sname}|{name}"] = dict(published=float(h.mean()), gdag=gdag, bound_at=vals, b2=b2, b4=b4)
        md.append("")
        print(f"{sname} done ({time.time() - t0:.0f} s)", flush=True)
    md.append("The tipping point is the largest grid value up to which the conclusion holds continuously from 1.25; grid: " + ", ".join(f"{g:g}" for g in GRID) + ".")
    text = "\n".join(md)
    open(os.path.join(outdir, "s3_a_tipping.md"), "w", encoding="utf-8").write(text + "\n")
    json.dump(out, open(os.path.join(outdir, "s3_a_tipping.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    print(text)


if __name__ == "__main__":
    main()
