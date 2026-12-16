# -*- coding: utf-8 -*-
"""Cap-only bounds for the AD single-drug and combination comparisons.

For each comparison, the patient-level difference d_i of week-24 EASI-75 indicators is formed on the 100,000-patient
pool. The bounds over weights with the deviation limit alone (no calibration constraints) have closed forms:
two-sided limit L: weights in [1/(L N), L/N] summing to 1; one-sided limit G: weights in [0, G/N] summing to 1.
Both are solved by sorting. Inputs: pools/ad_qsp/cohort_pub_n100000_s1.npz and results/ad_qsp/e2/
e2d_bounds_E_two.jsonl, e2d_bounds_E_one.jsonl. Output: results/diagnostics/cap_only_bounds.json and a printed
table of the cap-only bounds next to the calibrated bounds.

Run from the archive root: python3 -I code/diagnostics/cap_only_bounds.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))  # archive code/ folder
import paths  # noqa: E402
sys.path.insert(0, paths.CODE_AD)
import vpop  # noqa: E402


def bound_two(d, lam, sense):
    n = len(d)
    lo_w, hi_w = 1.0 / (lam * n), lam / n
    order = np.argsort(d if sense == "min" else -d, kind="mergesort")
    w = np.full(n, lo_w)
    extra = 1.0 - lo_w * n
    cap = hi_w - lo_w
    k = int(extra // cap)
    w[order[:k]] = hi_w
    if k < n:
        w[order[k]] += extra - k * cap
    return float(w @ d)


def bound_one(d, gam, sense):
    n = len(d)
    order = np.argsort(d if sense == "min" else -d, kind="mergesort")
    hi_w = gam / n
    k = int(1.0 // hi_w)
    w = np.zeros(n)
    w[order[:k]] = hi_w
    if k < n:
        w[order[k]] = 1.0 - k * hi_w
    return float(w @ d)


def rows(fname, target):
    out = {}
    with open(os.path.join(paths.RES_AD, "e2", fname)) as fh:
        for line in fh:
            r = json.loads(line)
            if r["target"] == target:
                out.setdefault(float(r["gamma"]), {})[r["sense"]] = r["val"]
    return out


def main():
    C = vpop.Cohort(paths.AD_POOL)
    r = {s: C.resp(s, 24).astype(float) for s in ("lebrikizumab", "dupilumab", "IL13+IL22", "IL13+IL31", "IL13+OX40L", "IL13+TSLP")}
    comps = {
        "IL-22 gain": (r["IL13+IL22"] - r["lebrikizumab"], ["popdiff", "IL13+IL22", "lebrikizumab", 24, "r75"]),
        "IL-31 gain": (r["IL13+IL31"] - r["lebrikizumab"], ["popdiff", "IL13+IL31", "lebrikizumab", 24, "r75"]),
        "OX40L gain": (r["IL13+OX40L"] - r["lebrikizumab"], ["popdiff", "IL13+OX40L", "lebrikizumab", 24, "r75"]),
        "TSLP gain": (r["IL13+TSLP"] - r["lebrikizumab"], ["popdiff", "IL13+TSLP", "lebrikizumab", 24, "r75"]),
        "IL-22 minus IL-31": (r["IL13+IL22"] - r["IL13+IL31"], ["popdiff", "IL13+IL22", "IL13+IL31", 24, "r75"]),
        "dupilumab minus lebrikizumab": (r["dupilumab"] - r["lebrikizumab"], ["popdiff", "dupilumab", "lebrikizumab", 24, "r75"]),
    }
    res = {}
    for name, (d, tgt) in comps.items():
        two = rows("e2d_bounds_E_two.jsonl", tgt)
        one = rows("e2d_bounds_E_one.jsonl", tgt)
        e = dict(ref=100 * d.mean(), share_neg=float((d < 0).mean()), share_pos=float((d > 0).mean()), two={}, one={})
        for g in (1.1, 1.25, 1.5, 2.0, 3.0, 5.0):
            e["two"][g] = dict(cap=(100 * bound_two(d, g, "min"), 100 * bound_two(d, g, "max")),
                               cal=(two.get(g, {}).get("min"), two.get(g, {}).get("max")))
            e["one"][g] = dict(cap=(100 * bound_one(d, g, "min"), 100 * bound_one(d, g, "max")),
                               cal=(one.get(g, {}).get("min"), one.get(g, {}).get("max")))
        res[name] = e
    out = os.path.join(paths.RES_DIAG, "cap_only_bounds.json")
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)

    def f(x):
        return "  –  " if x is None else f"{x:6.2f}"
    for name, e in res.items():
        print(f"\n{name}: reference {e['ref']:.2f}; patients with d<0 {100*e['share_neg']:.2f}%, d>0 {100*e['share_pos']:.2f}%")
        for side in ("two", "one"):
            for g, v in e[side].items():
                print(f"  {side} {g:4}: cap-only {f(v['cap'][0])} to {f(v['cap'][1])} | calibrated {f(v['cal'][0])} to {f(v['cal'][1])}")
    print("\nwritten", out)


if __name__ == "__main__":
    main()
