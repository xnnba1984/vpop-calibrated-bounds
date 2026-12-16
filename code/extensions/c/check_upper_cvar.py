# -*- coding: utf-8 -*-
"""
Check: how far the two-level bound for a new trial without data lies inside the data-free bound set only by the
outer limit Γ0·ΓB (Proposition 4(b): the mean of the 1/(Γ0·ΓB) fraction of the pool with the largest, or
smallest, h). A gap of 0 means that end is fixed by Γ0·ΓB alone, independent of the calibration data.
Covers all new-trial bounds in the cache: NEW| (NIPPON, MSC14864), L7| (the 7 populations of Table E15) and
P22| (the 22 populations used for the Proposition 3 calibration).
Inputs: pools/pcsk9/pcsk9_pub_n100000_s1.npz, results/extensions/c/cache/c_cache.json (no new solves).
Output: results/extensions/c/check_upper_cvar.json.
Run from the archive root after c_twolevel.py:
  python3 -I code/extensions/c/check_upper_cvar.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
sys.path[:0] = [paths.CODE_PCSK9, paths.CODE_CAL]
import numpy as np
import pk_lib
from dualbound import topk_weights

C = pk_lib.PKCohort(paths.PCSK9_POOL, 30000)
CA = json.load(open(paths.ext("c", "cache", "c_cache.json"), encoding="utf-8"))
H = {}


def h_of(label):
    if label not in H:
        pop, reg, wk, ep = label.split("|")
        wk = int(wk[1:])
        if ep == "avg10_12":
            H[label] = C.pct_avg(reg, [10, 12])
        elif ep == "avg9to12":
            H[label] = C.pct_avg(reg, [9, 10, 11, 12])
        else:
            H[label] = C.pct(reg, wk)
    return H[label]


OUTER = {}


def outer(label, g, sense):
    k = (label, g, sense)
    if k not in OUTER:
        h = h_of(label)
        OUTER[k] = float(topk_weights(h if sense == "max" else -h, 0.0, g) @ h)
    return OUTER[k]


rows = []
for key, v in CA.items():
    if not key.startswith(("bnd|P22|", "bnd|NEW|", "bnd|L7|")):
        continue
    parts = key.split("|")
    world, label, pair, sense = "|".join(parts[1:3]), "|".join(parts[3:7]), parts[7], parts[8]
    g0, gb = map(float, pair.split(","))
    o = outer(label, g0 * gb, sense)
    rows.append(dict(world=world, label=label, pair=pair, sense=sense, bound=v["v"], outer=o,
                     gap=(o - v["v"]) if sense == "max" else (v["v"] - o)))   # gap >= 0: how far the data pull the bound inward
summ = {}
for gb in sorted({float(r["pair"].split(",")[1]) for r in rows}):
    for sense in ("max", "min"):
        gs = [r["gap"] for r in rows if float(r["pair"].split(",")[1]) == gb and r["sense"] == sense]
        if gs:
            summ[f"GammaB={gb:g}|{'upper' if sense == 'max' else 'lower'}"] = {"n": len(gs), "max_gap": max(gs), "median_gap": float(np.median(gs)),
                                                                                 "n_gap_below_0.01": sum(abs(x) < 0.01 for x in gs)}
json.dump(dict(note="gap = how far the data pull the bound inside the data-free bound at limit Gamma0*GammaB (percentage points); "
                    "0 means the bound equals the data-free bound", summary=summ, rows=rows),
          open(paths.ext("c", "check_upper_cvar.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(f"{len(rows)} new-trial bounds")
for k, s in summ.items():
    print(f"{k}: {s['n']} bounds, inward pull by the data max {s['max_gap']:.3f}, median {s['median_gap']:.3f}, gap below 0.01 in {s['n_gap_below_0.01']} bounds")
