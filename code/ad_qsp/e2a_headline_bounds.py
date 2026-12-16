# -*- coding: utf-8 -*-
"""
E2a: sharp bounds on the model paper's main predictions (reference distribution =
the published virtual population).

Compatibility scheme E: the virtual population fits each of the 136 calibration
targets no worse than the published population
(|simulated - reference| <= max(published-population residual, 0.25 SE)).
Plausibility constraint: density ratio to the published population at most Gamma;
Gamma = 1 leaves only the published population itself.
Input: pools/ad_qsp/cohort_pub_n100000_s1.npz (optional n_sub uses the first n_sub
patients). Output: results/ad_qsp/e2/e2a_headline_bounds[_n<n_sub>].jsonl and .md.

Run from the archive root:
  python3 -I code/ad_qsp/e2a_headline_bounds.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2 [30000]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bounds_runner as br  # noqa: E402

GAMMAS = [1.1, 1.25, 1.5, 2.0, 3.0, 5.0, 10.0]
CSET = ("E", 1.96, 0.25, None, 0)

POP = [  # (scenario, week, type)
    ("IL13+IL22", 24, "r75"), ("dupilumab+IL22", 24, "r75"), ("IL13+TSLP", 24, "r75"), ("IL13+OX40L", 24, "r75"),
    ("IL13+IL31", 24, "r75"), ("dupilumab+TSLP", 24, "r75"), ("dupilumab+OX40L", 24, "r75"), ("dupilumab+IL31", 24, "r75"),
    ("IL22+IL31", 24, "r75"), ("TSLP+OX40L", 24, "r75"), ("anti-IL4", 24, "r75"), ("all7cytokines", 24, "r75"),
    ("dupilumab", 24, "r75"), ("lebrikizumab", 24, "r75"), ("dupilumab", 16, "r75"), ("GBR830", 24, "r75"),
    ("tezepelumab", 24, "r75"), ("fezakinumab", 24, "r75"),
]
COND = [  # among patients not reaching EASI-75 on dupilumab at week 24
    ("IL13+IL22", 24, "dupilumab", 24), ("dupilumab+IL22", 24, "dupilumab", 24), ("all7cytokines", 24, "dupilumab", 24),
    ("fezakinumab", 24, "dupilumab", 24), ("dupilumab+IL31", 24, "dupilumab", 24), ("dupilumab+OX40L", 24, "dupilumab", 24),
    ("dupilumab+TSLP", 24, "dupilumab", 24),
]


def main():
    cohort, outdir = sys.argv[1], sys.argv[2]
    n_sub = int(sys.argv[3]) if len(sys.argv) > 3 else None
    os.makedirs(outdir, exist_ok=True)
    tasks = []
    for g in GAMMAS:
        for (scen, wk, typ) in POP:
            for sense in ("min", "max"):
                tasks.append(dict(cset=CSET, gamma=g, target=("pop", scen, wk, typ), sense=sense, want_se=True))
        for (scen, wk, cs, cw) in COND:
            for sense in ("min", "max"):
                tasks.append(dict(cset=CSET, gamma=g, target=("cond", scen, wk, cs, cw), sense=sense))
    # whole-population targets first (one LP each), conditional targets (ratios, several LPs) last
    tasks.sort(key=lambda t: 1 if t["target"][0] == "cond" else 0)
    print(f"number of tasks {len(tasks)}", flush=True)
    tag = f"_n{n_sub}" if n_sub else ""
    res = br.run_tasks(cohort, tasks, procs=14, n_sub=n_sub, log=sys.stdout,
                       partial=os.path.join(outdir, f"e2a_headline_bounds{tag}.partial.jsonl"))
    br.save_jsonl(os.path.join(outdir, f"e2a_headline_bounds{tag}.jsonl"), res)
    # summary table
    tab = {}
    for r in res:
        key = (tuple(r["target"]), r["gamma"])
        tab.setdefault(key, {})[r["sense"]] = r["val"]
    lines = ["| Prediction target | " + " | ".join(f"Γ={g}" for g in GAMMAS) + " |", "|---|" + "---|" * len(GAMMAS)]
    for tgt in [("pop",) + p for p in POP] + [("cond",) + c for c in COND]:
        name = f"{tgt[1]} week {tgt[2]} {tgt[3]}" if tgt[0] == "pop" else f"[{tgt[3]} week {tgt[4]} non-responders] {tgt[1]} week {tgt[2]} EASI-75"
        cells = []
        for g in GAMMAS:
            d = tab.get((tuple(tgt), g), {})
            lo, hi = d.get("min"), d.get("max")
            cells.append("infeasible" if (lo is None or hi is None) else f"{lo:.1f}–{hi:.1f}")
        lines.append(f"| {name} | " + " | ".join(cells) + " |")
    md = "\n".join(lines)
    open(os.path.join(outdir, f"e2a_headline_bounds{tag}.md"), "w", encoding="utf-8").write(md + "\n")
    print(md)


if __name__ == "__main__":
    main()
