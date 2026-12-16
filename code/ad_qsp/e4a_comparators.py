# -*- coding: utf-8 -*-
"""
E4a: intervals from current practice compared with sharp bounds.

Targets: the paper's key finding (week 24 EASI-75 of IL-13+IL-22 among dupilumab poor
responders) and several whole-population predictions. Methods compared:
  A. a single virtual population with repeated simulated trials (the paper's approach:
     1000 virtual patients per trial, 1000 repetitions);
  B. random alternative virtual populations: extremes of random linear targets over the
     compatible set give a set of equally well-fitting populations, and the range of
     their predictions is reported (the "random restarts" approach in the literature);
  C. sharp bounds: minimum and maximum over the same compatible set and Gamma.
Two compatible sets:
  E : every target fitted no worse than the published population.
  S8: efficacy targets from week 8 on and baseline moments within reference ± 1.96 SE.
Input: pools/ad_qsp/cohort_pub_n100000_s1.npz. Arguments: n_sub (default 30000) and the
number of random populations (default 200). Output: results/ad_qsp/e4/e4a_comparators.json and .md.

Run from the archive root:
  python3 -I code/ad_qsp/e4a_comparators.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e4 30000 200
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bounds_runner as br  # noqa: E402
import vpop  # noqa: E402

TARGETS = [("cond", "IL13+IL22", 24, "dupilumab", 24), ("cond", "dupilumab+IL22", 24, "dupilumab", 24),
           ("pop", "IL13+IL22", 24, "r75"), ("pop", "IL13+TSLP", 24, "r75"), ("pop", "IL13+OX40L", 24, "r75")]
NAMES = ["IL-13+IL-22 in poor responders", "dupilumab+fezakinumab in poor responders", "IL-13+IL-22, whole population", "IL-13+TSLP, whole population", "IL-13+OX40L, whole population"]
SETS = {"E": ("E", 1.96, 0.25, None, 0), "S8": ("S", 1.96, 0.25, None, 8)}


def main():
    cohort, outdir = sys.argv[1], sys.argv[2]
    n_sub = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
    n_rand = int(sys.argv[4]) if len(sys.argv) > 4 else 200
    os.makedirs(outdir, exist_ok=True)
    # A. repeated-trial interval from a single population (equal-weight published population)
    C = vpop.Cohort(cohort); C.subset(np.arange(n_sub))
    rng = np.random.default_rng(2026)
    wk = 24.0
    nr = 1.0 - C.resp("dupilumab", wk)
    cols = {"c1": C.resp("IL13+IL22", wk) * nr, "c2": C.resp("dupilumab+IL22", wk) * nr, "nr": nr,
            "p1": C.resp("IL13+IL22", wk), "p2": C.resp("IL13+TSLP", wk), "p3": C.resp("IL13+OX40L", wk)}
    reps = []
    for _ in range(1000):
        idx = rng.integers(0, C.N, 1000)
        reps.append([100 * cols["c1"][idx].sum() / cols["nr"][idx].sum(), 100 * cols["c2"][idx].sum() / cols["nr"][idx].sum(),
                     100 * cols["p1"][idx].mean(), 100 * cols["p2"][idx].mean(), 100 * cols["p3"][idx].mean()])
    reps = np.array(reps)
    single = dict(point=[float(100 * cols["c1"].sum() / nr.sum()), float(100 * cols["c2"].sum() / nr.sum()),
                         float(100 * cols["p1"].mean()), float(100 * cols["p2"].mean()), float(100 * cols["p3"].mean())],
                  ci_lo=np.percentile(reps, 2.5, axis=0).tolist(), ci_hi=np.percentile(reps, 97.5, axis=0).tolist())
    del C

    out = {"n_sub": n_sub, "n_rand": n_rand, "single_vpop": single, "sets": {}}
    for sname, cset in SETS.items():
        gammas = [2.0] if sname == "E" else [5.0, 10.0]
        tasks = []
        for g in gammas:
            for tg in TARGETS:
                for sense in ("min", "max"):
                    tasks.append(dict(cset=cset, gamma=g, target=tg, sense=sense, role="bound"))
            for seed in range(n_rand):
                tasks.append(dict(cset=cset, gamma=g, target=("rand", seed), sense="max", evals=TARGETS, role="rand"))
        print(f"compatible set {sname}: {len(tasks)} tasks", flush=True)
        res = br.run_tasks(cohort, tasks, procs=14, n_sub=n_sub, log=sys.stdout,
                           partial=os.path.join(outdir, f"e4a_{sname}.partial.jsonl"))
        info = {}
        for g in gammas:
            bnd = {}
            for r in res:
                if r["role"] == "bound" and r["gamma"] == g:
                    bnd.setdefault(tuple(r["target"]), {})[r["sense"]] = r["val"]
            ev = np.array([r["evals"] for r in res if r["role"] == "rand" and r["gamma"] == g and r.get("evals")])
            ess = [r["ess_frac"] for r in res if r["role"] == "rand" and r["gamma"] == g and r.get("evals")]
            info[str(g)] = dict(bounds=[[bnd[tuple(t)].get("min"), bnd[tuple(t)].get("max")] for t in TARGETS],
                                rand_min=ev.min(0).tolist() if len(ev) else None, rand_max=ev.max(0).tolist() if len(ev) else None,
                                rand_q05=np.percentile(ev, 5, axis=0).tolist() if len(ev) else None,
                                rand_q95=np.percentile(ev, 95, axis=0).tolist() if len(ev) else None,
                                n_rand_ok=int(len(ev)), rand_ess_median=float(np.median(ess)) if ess else None)
        out["sets"][sname] = info
    json.dump(out, open(os.path.join(outdir, "e4a_comparators.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    md = [f"# E4a intervals from current practice and sharp bounds (N = {n_sub}, {n_rand} random alternative populations)\n"]
    md.append("| Prediction target | Single population (point) | Single population, repeated-trial 95% interval | Compatible set | Γ | Range of random alternative populations | Sharp bounds |")
    md.append("|---|---|---|---|---|---|---|")
    for k, name in enumerate(NAMES):
        for sname, info in out["sets"].items():
            for g, d in info.items():
                rr = "–" if d["rand_min"] is None else f"{d['rand_min'][k]:.1f}–{d['rand_max'][k]:.1f}"
                b = d["bounds"][k]
                bb = "infeasible" if (b[0] is None or b[1] is None) else f"{b[0]:.1f}–{b[1]:.1f}"
                md.append(f"| {name} | {single['point'][k]:.1f} | {single['ci_lo'][k]:.1f}–{single['ci_hi'][k]:.1f} | {sname} | {g} | {rr} | {bb} |")
    text = "\n".join(md)
    open(os.path.join(outdir, "e4a_comparators.md"), "w", encoding="utf-8").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
