# -*- coding: utf-8 -*-
"""
Analysis D3, MSC14864: MSC14864 (US, 300 mg Q4W with statin, on-treatment analysis, never seen by the original model,
no Q2W arm) treated as a new trial without any data. The ITT filter of s3_d_extended.py excludes this trial, so it
is computed here. Calibration as in D3: all other predose data (Q2W and Q4W). Compared with the same regimen in the
CHOICE I statin stratum (-58.0%).

Inputs: pools/pcsk9/pcsk9_pub_n100000_s1.npz and results/calibration/s3_d_extended.json (updated in place; the
Markdown section is appended to results/calibration/s3_d_extended.md). Run after s3_d_extended.py.

Run from the archive root:
    python3 -I code/calibration/s3_d3_msc.py pools/pcsk9/pcsk9_pub_n100000_s1.npz results/calibration 30000
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
import json, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import s3_d_extended as D
import pk_lib
from dualbound import HierBound


def main():
    C = pk_lib.PKCohort(sys.argv[1], int(sys.argv[3]) if len(sys.argv) > 3 else 30000)
    outdir = sys.argv[2]
    rows = D.load_all(0)
    target = "MSC14864"
    cal_rows = [r for r in rows if r["pop"] != target and r["endpoint"] == "trough"]
    pp = sorted(set(r["pop"] for r in cal_rows)) + [target]
    Gs = [np.column_stack([(D.vec(C, r) - r["y"]) / r["se"] for r in cal_rows if r["pop"] == p]) if p != target else np.zeros((C.N, 0)) for p in pp]
    H = HierBound(Gs)
    s = len(pp) - 1
    out = {}
    md = ["## D3 addendum: MSC14864 as a new trial\n", f"Calibration: {H.K} results, {len(pp) - 1} populations.\n",
          "| Target | Observed (95% interval) | Published population model | " + " | ".join(f"two-level Γ0={g0:g}, ΓB={gb:g}" for g0, gb in ((1.5, 1.5), (2.0, 1.5), (1.5, 2.0), (2.0, 2.0))) + " | pooled Γ=3 |",
          "|---|---|---|---|---|---|---|---|"]
    t0 = time.time()
    for r in [x for x in rows if x["pop"] == target and x["interval"] == "Q4W"]:
        h = D.vec(C, r)
        cells = []
        for g0, gb in ((1.5, 1.5), (2.0, 1.5), (1.5, 2.0), (2.0, 2.0), (3.0, 1.0)):
            lo, hi, _, _ = H.bounds(h, s, 0.0, g0, 0.0, gb, z=D.Z)
            v = D.judge(lo, hi, r["y"], r["se"])
            cells.append(f"{lo:.1f} to {hi:.1f}, {v}")
            out[f"{target}|{r['endpoint']}|{g0}|{gb}"] = dict(lo=lo, hi=hi, verdict=v, obs=r["y"], se=r["se"], published=float(h.mean()), regimen=r["regimen"])
        md.append(f"| {r['regimen']} {r['endpoint']} (on-treatment) | {r['y']:.1f} ({r['y'] - D.Z * r['se']:.1f} to {r['y'] + D.Z * r['se']:.1f}) | {h.mean():.1f} | " + " | ".join(cells) + " |")
    md.append(f"\nObserved value for the same regimen in the CHOICE I statin stratum: −58.0 (−60.7 to −55.3). Run time {time.time() - t0:.0f} s.")
    path = os.path.join(outdir, "s3_d_extended.json")
    J = json.load(open(path, encoding="utf-8"))
    J.setdefault("D3", {}).update(out)
    json.dump(J, open(path, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    text = "\n".join(md)
    open(os.path.join(outdir, "s3_d_extended.md"), "a", encoding="utf-8").write("\n" + text + "\n")
    print(text)


if __name__ == "__main__":
    main()
