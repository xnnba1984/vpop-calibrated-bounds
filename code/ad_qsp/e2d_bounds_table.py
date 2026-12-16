# -*- coding: utf-8 -*-
"""
E2d: table of sharp bounds on the main predictions, with a one-sided or two-sided
plausibility constraint, including difference targets (added response of a
combination over a single drug).

  one-sided (--mode one): each virtual patient's weight is at most Γ times its
      published-population weight (may drop to 0); equivalent to any subpopulation
      making up at least 1/Γ of the published population.
  two-sided (--mode two): each weight lies between 1/Λ and Λ times the published weight.
Compatibility: scheme E (--cset E) or S8 (--cset S8).
Input: pools/ad_qsp/cohort_pub_n100000_s1.npz. Output:
results/ad_qsp/e2/e2d_bounds_<cset>_<mode>[_n<N>].jsonl and .md.

Run from the archive root:
  python3 -I code/ad_qsp/e2d_bounds_table.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2 --mode two --cset E
  python3 -I code/ad_qsp/e2d_bounds_table.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2 --mode one --cset E
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bounds_runner as br  # noqa: E402

LEVELS = {"one": [1.1, 1.25, 1.5, 2.0, 3.0, 5.0], "two": [1.1, 1.25, 1.5, 2.0, 3.0, 5.0]}
CSETS = {"E": ("E", 1.96, 0.25, None, 0), "S8": ("S", 1.96, 0.25, None, 8)}
POP = [("IL13+IL22", 24, "r75"), ("dupilumab+IL22", 24, "r75"), ("IL13+TSLP", 24, "r75"), ("IL13+OX40L", 24, "r75"),
       ("IL13+IL31", 24, "r75"), ("IL22+IL31", 24, "r75"), ("TSLP+OX40L", 24, "r75"), ("anti-IL4", 24, "r75"),
       ("all7cytokines", 24, "r75"), ("dupilumab", 24, "r75"), ("lebrikizumab", 24, "r75"), ("fezakinumab", 24, "r75"),
       ("GBR830", 24, "r75"), ("tezepelumab", 24, "r75")]
DIFF = [("IL13+IL22", "lebrikizumab", 24, "r75"), ("IL13+IL31", "lebrikizumab", 24, "r75"), ("IL13+OX40L", "lebrikizumab", 24, "r75"),
        ("IL13+TSLP", "lebrikizumab", 24, "r75"), ("dupilumab+IL22", "dupilumab", 24, "r75"), ("dupilumab+IL31", "dupilumab", 24, "r75"),
        ("dupilumab+OX40L", "dupilumab", 24, "r75"), ("dupilumab+TSLP", "dupilumab", 24, "r75"), ("dupilumab", "lebrikizumab", 24, "r75"),
        ("IL13+IL22", "IL13+IL31", 24, "r75")]
COND = [("IL13+IL22", 24, "dupilumab", 24), ("dupilumab+IL22", 24, "dupilumab", 24), ("all7cytokines", 24, "dupilumab", 24),
        ("fezakinumab", 24, "dupilumab", 24), ("dupilumab+IL31", 24, "dupilumab", 24), ("dupilumab+OX40L", 24, "dupilumab", 24),
        ("dupilumab+TSLP", 24, "dupilumab", 24)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cohort"); ap.add_argument("outdir")
    ap.add_argument("--mode", default="two"); ap.add_argument("--cset", default="E"); ap.add_argument("--n_sub", type=int, default=0)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    cset = CSETS[a.cset]; two = (a.mode == "two")
    tasks = []
    targets = [("pop",) + p for p in POP] + [("popdiff",) + d for d in DIFF] + [("cond",) + c for c in COND]
    for g in LEVELS[a.mode]:
        for tg in targets:
            for sense in ("min", "max"):
                tasks.append(dict(cset=cset, gamma=g, target=tg, sense=sense, two_sided=two, want_se=(tg[0] != "cond")))
    tasks.sort(key=lambda t: 1 if t["target"][0] == "cond" else 0)
    tag = f"_{a.cset}_{a.mode}" + (f"_n{a.n_sub}" if a.n_sub else "")
    print(f"number of tasks {len(tasks)}", flush=True)
    res = br.run_tasks(a.cohort, tasks, procs=14, n_sub=a.n_sub or None, log=sys.stdout,
                       partial=os.path.join(a.outdir, f"e2d_bounds{tag}.partial.jsonl"))
    br.save_jsonl(os.path.join(a.outdir, f"e2d_bounds{tag}.jsonl"), res)
    tab = {}
    for r in res:
        tab.setdefault((tuple(r["target"]), r["gamma"]), {})[r["sense"]] = r["val"]
    sym = "Λ" if two else "Γ"
    lines = [f"Compatible set {a.cset}; {'two-sided' if two else 'one-sided'} plausibility constraint.\n",
             "| Prediction target | " + " | ".join(f"{sym}={g}" for g in LEVELS[a.mode]) + " |", "|---|" + "---|" * len(LEVELS[a.mode])]
    for tg in targets:
        if tg[0] == "pop":
            name = f"{tg[1]}: week {tg[2]} EASI-75"
        elif tg[0] == "popdiff":
            name = f"{tg[1]} minus {tg[2]} EASI-75 (week {tg[3]}, percentage points)"
        else:
            name = f"[{tg[3]} week {tg[4]} non-responders] {tg[1]}: week {tg[2]} EASI-75"
        cells = []
        for g in LEVELS[a.mode]:
            d = tab.get((tuple(tg), g), {})
            lo, hi = d.get("min"), d.get("max")
            cells.append("infeasible" if (lo is None or hi is None) else f"{lo:.1f}–{hi:.1f}")
        lines.append(f"| {name} | " + " | ".join(cells) + " |")
    md = "\n".join(lines)
    open(os.path.join(a.outdir, f"e2d_bounds{tag}.md"), "w", encoding="utf-8").write(md + "\n")
    print(md)


if __name__ == "__main__":
    main()
