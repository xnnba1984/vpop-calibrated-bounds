# -*- coding: utf-8 -*-
"""Check of the AD headline bounds against the bounds implied by the deviation limit alone
when the share of dupilumab nonresponders is held at its reference value.

Headline quantity: week-24 EASI-75 under IL-13 + IL-22 blockade among week-24 dupilumab nonresponders.
With p0 the reference value and the nonresponder share fixed, the limit alone gives
  one-sided Gamma:  max(0, 1 - (1 - p0) G)  to  min(1, p0 G)
  two-sided Lambda: max(p0 / L, 1 - (1 - p0) L)  to  min(p0 L, 1 - (1 - p0) / L).
These are exact: within the nonresponders, the cap allows weights in [0, G/N] (or [1/(L N), L/N]) and the nonresponder
mass is fixed, so the combination responders among them can be pushed to their extreme share.
Reported calibrated bounds come from results/ad_qsp/e2/e2a_headline_bounds.jsonl (one-sided) and
e2d_bounds_E_two.jsonl (two-sided); the pool is pools/ad_qsp/cohort_pub_n100000_s1.npz.
Output: results/diagnostics/headline_cap_only.json

Run from the archive root: python3 -I code/diagnostics/headline_cap_only.py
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

TGT = ["cond", "IL13+IL22", 24, "dupilumab", 24]


def reported(fname):
    out = {}
    for line in open(os.path.join(paths.RES_AD, "e2", fname)):
        r = json.loads(line)
        if r["target"] == TGT and r["cset"][0] == "E":
            out.setdefault(float(r["gamma"]), {})[r["sense"]] = dict(val=r["val"], den=r["info"].get("den"), gap=r["info"].get("gap"),
                                                                    status=r["info"].get("status"))
    return out


def main():
    C = vpop.Cohort(paths.AD_POOL)
    dup = C.resp("dupilumab", 24).astype(bool)
    comb = C.resp("IL13+IL22", 24).astype(bool)
    nr = ~dup
    s0 = float(nr.mean())
    p0 = float(comb[nr].mean())
    one = reported("e2a_headline_bounds.jsonl")
    two = reported("e2d_bounds_E_two.jsonl")
    res = dict(p0=100 * p0, s0=100 * s0, share_nr_resp_comb=100 * float((nr & comb).mean()), one={}, two={})
    for g, v in sorted(one.items()):
        res["one"][g] = dict(cap=(100 * max(0.0, 1 - (1 - p0) * g), 100 * min(1.0, p0 * g)),
                             cal=(v.get("min", {}).get("val"), v.get("max", {}).get("val")),
                             den=(v.get("min", {}).get("den"), v.get("max", {}).get("den")),
                             gap=(v.get("min", {}).get("gap"), v.get("max", {}).get("gap")))
    for g, v in sorted(two.items()):
        res["two"][g] = dict(cap=(100 * max(p0 / g, 1 - (1 - p0) * g), 100 * min(p0 * g, 1 - (1 - p0) / g)),
                             cal=(v.get("min", {}).get("val"), v.get("max", {}).get("val")),
                             den=(v.get("min", {}).get("den"), v.get("max", {}).get("den")),
                             gap=(v.get("min", {}).get("gap"), v.get("max", {}).get("gap")))
    out = os.path.join(paths.RES_DIAG, "headline_cap_only.json")
    json.dump(res, open(out, "w"), indent=1)
    print(f"p0 {res['p0']:.3f}%  nonresponder share {res['s0']:.2f}%  nonresponders who respond to IL-13+IL-22 {res['share_nr_resp_comb']:.2f}% of pool")
    for side in ("one", "two"):
        for g, e in res[side].items():
            c, k = e["cal"], e["cap"]
            f = lambda x: "  –  " if x is None else f"{x:6.2f}"
            d = max(abs(c[0] - k[0]) if c[0] is not None else 0, abs(c[1] - k[1]) if c[1] is not None else 0)
            print(f"{side} {g:5}: limit alone {k[0]:6.2f} to {k[1]:6.2f} | calibrated {f(c[0])} to {f(c[1])} | max diff {d:5.2f} | den {e['den']} gap {e['gap']}")
    print("written", out)


if __name__ == "__main__":
    main()
