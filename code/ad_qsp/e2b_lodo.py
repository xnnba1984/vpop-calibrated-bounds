# -*- coding: utf-8 -*-
"""
E2b: leave one drug out. All calibration targets of one drug are removed from the
constraints, its outcome at the last time point is bounded, and the bound is
compared with the held-out reference value.

Modes:
  pub : every fold uses the published-population cohort (the reference distribution
        carries information on the held-out drug, so this is only a sensitivity analysis)
  wide: each fold uses a cohort whose pathway-strength parameters for the held-out
        drug are widened to the prior range (a clean hold-out); these cohorts are
        pools/ad_qsp/cohort_pubwide_<TAG>_n100000_s1.npz, made by run_cohort.py
Compatibility: fixed scheme-E tolerance table (retained targets fitted no worse than
the published population), data/ad_qsp/reference/tolerance_E.json.
Output: results/ad_qsp/e2/e2b_lodo_<mode>[_n<n_sub>].jsonl and .md.

Run from the archive root:
  python3 -I code/ad_qsp/e2b_lodo.py wide results/ad_qsp/e2 30000
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bounds_runner as br  # noqa: E402
import vpop  # noqa: E402

sys.path.insert(0, os.path.dirname(HERE))  # archive code/ folder
import paths  # noqa: E402
# per drug: last reference time point; widened parameters; cohort file tag
FOLDS = {
    "dupilumab": dict(week=24, widen="b1,b7,k10", tag="IL4"),
    "lebrikizumab": dict(week=16, widen="b2,b8", tag="IL13"),
    "tralokinumab": dict(week=16, widen="b2,b8", tag="IL13"),
    "nemolizumab": dict(week=16, widen="b5,d2", tag="IL31"),
    "tezepelumab": dict(week=16, widen="k25", tag="TSLP"),
    "GBR830": dict(week=12, widen="b9", tag="OX40L"),
    "fezakinumab": dict(week=20, widen="k2,b4,d6", tag="IL22"),
    "secukinumab": dict(week=16, widen="b3,d5", tag="IL17"),
    "rIFNg": dict(week=12, widen="d7,k9", tag="IFNg"),
}
GAMMAS = {"pub": [1.25, 1.5, 2.0, 3.0, 5.0], "wide": [2.0, 3.0, 5.0, 10.0, 20.0]}


def cohort_path(mode, drug):
    if mode == "pub":
        return os.path.join(paths.POOL_AD, "cohort_pub_n100000_s1.npz")
    return os.path.join(paths.POOL_AD, f"cohort_pubwide_{FOLDS[drug]['tag']}_n100000_s1.npz")


def main():
    mode, outdir = sys.argv[1], sys.argv[2]
    n_sub = int(sys.argv[3]) if len(sys.argv) > 3 else None
    os.makedirs(outdir, exist_ok=True)
    tol = vpop.load_tolerance_table()
    allres = []
    # run the folds that share a cohort file together
    by_cohort = {}
    for drug in FOLDS:
        by_cohort.setdefault(cohort_path(mode, drug), []).append(drug)
    for cpath, drugs in by_cohort.items():
        if not os.path.exists(cpath):
            print("cohort file missing, skipped:", cpath, flush=True)
            continue
        tasks = []
        for drug in drugs:
            wk = FOLDS[drug]["week"]
            cset = ("E", 1.96, 0.25, drug, 0)
            for g in GAMMAS[mode]:
                for typ in ("easi", "r75", "imp"):
                    for sense in ("min", "max"):
                        tasks.append(dict(cset=cset, gamma=g, target=("pop", drug, wk, typ), sense=sense, fold=drug))
        print(f"{os.path.basename(cpath)}: {len(tasks)} tasks", flush=True)
        res = br.run_tasks(cpath, tasks, procs=14, n_sub=n_sub, log=sys.stdout)
        allres.extend(res)
    tag = f"_{mode}" + (f"_n{n_sub}" if n_sub else "")
    br.save_jsonl(os.path.join(outdir, f"e2b_lodo{tag}.jsonl"), allres)
    # summary
    tab = {}
    for r in allres:
        tab.setdefault((r["fold"], r["target"][3], r["gamma"]), {})[r["sense"]] = r["val"]
    lines = []
    for typ, name, key in (("easi", "mean EASI", "meanEASI"), ("r75", "EASI-75 (%)", "EASI75")):
        lines.append(f"\n### {name} of the held-out drug at the last time point\n")
        lines.append("| Held-out drug | Week | Reference ± 1.96 SE | Published population | " + " | ".join(f"Γ={g}" for g in GAMMAS[mode]) + " |")
        lines.append("|---|---|---|---|" + "---|" * len(GAMMAS[mode]))
        for drug, fd in FOLDS.items():
            lab = f"{key}:{drug}@{fd['week']}"
            t = tol[lab]
            cells = []
            for g in GAMMAS[mode]:
                d = tab.get((drug, typ, g), {})
                lo, hi = d.get("min"), d.get("max")
                if lo is None or hi is None:
                    cells.append("infeasible")
                else:
                    cover = (lo - 1.96 * t["se"] <= t["m"] <= hi + 1.96 * t["se"])
                    inside = lo <= t["m"] <= hi
                    mark = "●" if inside else ("○" if cover else "✕")
                    cells.append(f"{lo:.1f}–{hi:.1f} {mark}")
            lines.append(f"| {drug} | {fd['week']} | {t['m']:.1f} ± {1.96 * t['se']:.1f} | {t['pub']:.1f} | " + " | ".join(cells) + " |")
    lines.append("\nMarks: ● reference value inside the bounds; ○ reference value outside the bounds, but the bounds intersect its 95% interval; ✕ no intersection.")
    md = "\n".join(lines)
    open(os.path.join(outdir, f"e2b_lodo{tag}.md"), "w", encoding="utf-8").write(md + "\n")
    print(md)


if __name__ == "__main__":
    main()
