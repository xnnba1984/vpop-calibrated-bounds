# -*- coding: utf-8 -*-
"""
E1: reproduce the fit and main findings reported in the model paper using the
published virtual population.

Compares simulated baseline levels and efficacy time courses with the reference
values, computes the goodness-of-fit criteria under two readings of the paper's
formulas, and recomputes the paper's headline results in dupilumab poor responders.
Input: the cohort file pools/ad_qsp/cohort_pub_n100000_s1.npz and the reference
tables in data/ad_qsp/reference/. Output: results/ad_qsp/e1/e1_reproduce.json (all
numbers) and e1_reproduce.md (tables).

Run from the archive root:
  python3 -I code/ad_qsp/e1_reproduce.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e1
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vpop  # noqa: E402


def main():
    path, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    C = vpop.Cohort(path)
    base_ref, eff_ref = vpop.load_reference()
    out = {"cohort": C.meta, "N": C.N}
    md = [f"# E1 reproduction results\n", f"Cohort: {C.meta['spec']}, N = {C.N}, seed {C.meta['seed']}.\n"]

    # ---- A. baseline
    md.append("## A. Baseline levels (mean and %CV)\n")
    md.append("| Factor | Reference mean | Simulated mean | Reference %CV | Simulated %CV |")
    md.append("|---|---|---|---|---|")
    rows = []
    for j, r in enumerate(base_ref):
        x = C.base[:, j]
        m, cv = float(x.mean()), float(100 * x.std() / x.mean())
        rows.append(dict(factor=r["factor"], ref_mean=r["mean"], sim_mean=m, ref_cv=r["cv"], sim_cv=cv))
        md.append(f"| {r['factor']} | {r['mean']} | {m:.2f} | {r['cv']:.0f} | {cv:.1f} |")
    out["baseline"] = rows
    J1 = float(np.sqrt(np.mean([(r["ref_mean"] - r["sim_mean"]) ** 2 for r in rows])))
    J2 = float(np.sqrt(np.mean([(r["ref_cv"] - r["sim_cv"]) ** 2 for r in rows])))

    # ---- B. efficacy time courses
    md.append("\n## B. Mean EASI and EASI-75 by intervention: reference vs simulated\n")
    md.append("| Intervention | Week | Reference mean EASI | Simulated | Difference | Reference EASI-75 | Simulated | Difference |")
    md.append("|---|---|---|---|---|---|---|---|")
    eff_rows = []
    for r in eff_ref:
        a_ref = vpop.EASI0_REF * (100 - r["e"]) / 100
        b_ref = vpop.f75(r["e"])
        a_sim = float(C.easi(r["drug"], r["week"]).mean())
        b_sim = float(100 * C.resp(r["drug"], r["week"]).mean())
        imp_sim = float(C.imp(r["drug"], r["week"]).mean())
        sd_imp = float(C.imp(r["drug"], r["week"]).std())
        eff_rows.append(dict(drug=r["drug"], week=r["week"], e_ref=r["e"], a_ref=a_ref, a_sim=a_sim, b_ref=b_ref,
                             b_sim=b_sim, imp_sim=imp_sim, sd_imp=sd_imp))
        md.append(f"| {r['drug']} | {r['week']:.0f} | {a_ref:.2f} | {a_sim:.2f} | {a_sim - a_ref:+.2f} | {b_ref:.1f} | {b_sim:.1f} | {b_sim - b_ref:+.1f} |")
    out["efficacy"] = eff_rows

    # ---- C. goodness of fit (two readings of equations S21-S24 of the model paper)
    drugs = vpop.CAL_DRUGS
    def rmse(key_ref, key_sim, weighted, variant):
        per_drug = []
        for dname in drugs:
            rr = [x for x in eff_rows if x["drug"] == dname]
            w = np.array([(10.0 if (weighted and x["week"] >= 8) else 1.0) for x in rr])
            dif = np.array([x[key_ref] - x[key_sim] for x in rr])
            if variant == "mean_sq":        # per drug: mean over time points of w*diff^2
                per_drug.append(np.mean(w * dif ** 2))
            else:                            # per drug: mean over time points of w*diff, then squared
                per_drug.append(np.mean(w * dif) ** 2)
        return float(np.sqrt(np.mean(per_drug)))
    fit = {}
    for variant in ("mean_sq", "sq_mean"):
        J3 = rmse("a_ref", "a_sim", True, variant); J4 = rmse("b_ref", "b_sim", True, variant)
        J5 = rmse("a_ref", "a_sim", False, variant); J6 = rmse("b_ref", "b_sim", False, variant)
        fit[variant] = dict(J1=J1, J2=J2, J3=J3, J4=J4, J5=J5, J6=J6, J=10 * J1 + J2 + J3 + J4)
    # another common version: root mean square over all 55 points
    allpts = dict(rmse_meanEASI=float(np.sqrt(np.mean([(x["a_ref"] - x["a_sim"]) ** 2 for x in eff_rows]))),
                  rmse_EASI75=float(np.sqrt(np.mean([(x["b_ref"] - x["b_sim"]) ** 2 for x in eff_rows]))))
    out["fit"] = dict(variants=fit, all_points=allpts, paper=dict(J=27.1, J5_meanEASI=2.1, J6_EASI75=7.4))
    md.append("\n## C. Goodness of fit\n")
    md.append("Paper reports: J = 27.1; RMSE of mean EASI 2.1; RMSE of EASI-75 7.4%. The typesetting of the formulas is ambiguous, so both readings are computed below.\n")
    md.append("| Reading | J1 | J2 | J3 | J4 | J | J5 (mean EASI) | J6 (EASI-75) |")
    md.append("|---|---|---|---|---|---|---|---|")
    for variant, lab in (("mean_sq", "square, then average over time points"), ("sq_mean", "average over time points, then square")):
        f = fit[variant]
        md.append(f"| {lab} | {f['J1']:.2f} | {f['J2']:.1f} | {f['J3']:.2f} | {f['J4']:.2f} | {f['J']:.1f} | {f['J5']:.2f} | {f['J6']:.2f} |")
    md.append(f"\nRoot mean square over all 55 points: mean EASI {allpts['rmse_meanEASI']:.2f}, EASI-75 {allpts['rmse_EASI75']:.2f}.\n")

    # ---- D. main findings of the model paper
    wk = 24.0
    nonresp = 1.0 - C.resp("dupilumab", wk)
    p_nr = float(nonresp.mean())
    def cond(scen):
        return float((C.resp(scen, wk) * nonresp).sum() / nonresp.sum())
    head = {"proportion not reaching EASI-75 at week 24 on dupilumab": dict(sim=100 * p_nr, paper="35% (95%CI 30.0–41.9)")}
    singles = ["nemolizumab", "tezepelumab", "GBR830", "fezakinumab", "secukinumab", "rIFNg", "tralokinumab", "lebrikizumab"]
    single_vals = {s: 100 * cond(s) for s in singles}
    best_single = max(single_vals, key=single_vals.get)
    head["highest monotherapy EASI-75 among dupilumab poor responders"] = dict(sim=single_vals[best_single], which=best_single,
                                                      paper="1.9% (fezakinumab, 95%CI 0.6–3.4)")
    head["dupilumab poor responders: dupilumab+fezakinumab"] = dict(sim=100 * cond("dupilumab+IL22"), paper="23.0% (95%CI 18.4–27.3)")
    head["dupilumab poor responders: inhibit IL-13 and IL-22"] = dict(sim=100 * cond("IL13+IL22"), paper="21.6% (95%CI 17.4–25.5)")
    head["dupilumab poor responders: inhibit all 7 cytokines"] = dict(sim=100 * cond("all7cytokines"), paper="33.8% (95%CI 28.8–38.7)")
    out["headline"] = head
    out["single_in_nonresponders"] = single_vals
    pair_vals = {s: 100 * cond(s) for s in C.scen if "+" in s and not s.startswith("dupilumab")}
    out["pairs_in_nonresponders"] = pair_vals
    md.append("## D. Main findings of the model paper (week 24)\n")
    md.append("| Finding | This simulation (N=100,000) | Paper |")
    md.append("|---|---|---|")
    for k, v in head.items():
        extra = f" ({v['which']})" if "which" in v else ""
        md.append(f"| {k} | {v['sim']:.1f}%{extra} | {v['paper']} |")
    md.append("\nEASI-75 of each monotherapy among dupilumab poor responders: " + ", ".join(f"{k} {v:.1f}%" for k, v in single_vals.items()) + ".\n")
    top = sorted(pair_vals.items(), key=lambda kv: -kv[1])[:8]
    md.append("EASI-75 of two-target inhibition among dupilumab poor responders (top 8): " + ", ".join(f"{k} {v:.1f}%" for k, v in top) + ".\n")

    # ---- E. whole population, all scenarios, weeks 16 and 24
    md.append("## E. Simulated results for all scenarios, whole population\n")
    md.append("| Scenario | Week 16 %improved EASI | Week 16 EASI-75 | Week 24 %improved EASI | Week 24 EASI-75 |")
    md.append("|---|---|---|---|---|")
    scen_rows = []
    for s in C.scen:
        v = dict(scen=s, imp16=float(C.imp(s, 16).mean()), r16=float(100 * C.resp(s, 16).mean()),
                 imp24=float(C.imp(s, 24).mean()), r24=float(100 * C.resp(s, 24).mean()))
        scen_rows.append(v)
        md.append(f"| {s} | {v['imp16']:.1f} | {v['r16']:.1f} | {v['imp24']:.1f} | {v['r24']:.1f} |")
    out["scenarios"] = scen_rows

    json.dump(out, open(os.path.join(outdir, "e1_reproduce.json"), "w"), ensure_ascii=False, indent=1)
    open(os.path.join(outdir, "e1_reproduce.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
