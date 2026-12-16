# -*- coding: utf-8 -*-
"""Summary of additional analysis g.

Reads results/extensions/g/g_pool_free_tol.json and g_fig3a_readings.json and writes the paper-ready summary
results/extensions/g/results.json.
Run from the archive root after g_fig3a_digitize.py and g_pool_free_tol.py:
  python3 -I code/extensions/g/g_make_results.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
OUTD = paths.ext("g")
d = json.load(open(os.path.join(OUTD, "g_pool_free_tol.json"), encoding="utf-8"))
rd = json.load(open(os.path.join(OUTD, "g_fig3a_readings.json"), encoding="utf-8"))
rows = {r["key"]: r for r in d["rows"]}


def ends(r, dn, mode, g):
    """Bound ends: if a refinement record exists, take the better inner value and the tighter outer value of the two runs (both are valid)."""
    out = {}
    for sense in ("min", "max"):
        e = dict(r["bounds"][sense])
        rf = rows.get(json.dumps([dn, mode, g, "refine", sense]))
        if rf is not None and rf.get("inner") is not None:
            if sense == "min":
                e["inner"] = min(e["inner"], rf["inner"]); e["outer"] = max(e["outer"], rf["outer"])
            else:
                e["inner"] = max(e["inner"], rf["inner"]); e["outer"] = min(e["outer"], rf["outer"])
            e["refined"] = True
        out[sense] = e
    return out


info = rows["info"]
DEFN = {
    "primary": "tolerance = 1.96 SE + delta_c on all 136 targets",
    "half_delta": "pre-specified sensitivity value: delta_c halved, all 136 targets",
    "weeks8": ("sensitivity added after the primary result: delta_c as primary, on the 90 targets of set S8 "
               "(26 baseline targets and the efficacy targets from week 8 onward, which the original calibration weighted 10:1)"),
}
out = dict(
    source_script="g_pool_free_tol.py (feasibility, certificates, bounds), g_fig3a_digitize.py (Figure 3a readings); summarized by g_make_results.py",
    pool="cohort_pub_n100000_s1.npz, 100,000 virtual patients, box form",
    tolerance_rule="tau_j = 1.96 SE_j + delta_c(j); SE_j from the fixed table of version 1 (tolerance_E.json)",
    delta=dict(
        mean_EASI_points=info["delta_mean_EASI"],
        EASI75_percentage_points=info["delta_EASI75"],
        baseline_mean_relative=info["rho_mean"],
        baseline_second_moment_relative=info["rho_m2"],
        sources=dict(
            efficacy=("Miyano et al., medRxiv 2021.02.08.21251317 v2, Section 3.2: root mean square errors of mean EASI and EASI-75 "
                      "between simulated and reference data were 2.1 (out of 72) and 7.4%; unweighted versions J5 and J6 of supplement eqs S23-S24"),
            baseline=("same preprint, Figure 3a: simulated (1,000 virtual patients) against reference means and SDs of 13 baseline factors; "
                      "reference values from supplement Table S2; root mean square relative error over the 13 factors"),
        ),
        figure3a_reading=dict(units_per_pixel=rd["axis"]["units_per_px"], axis_fit_max_residual_px=rd["axis"]["fit_resid_px_max"],
                              reference_bar_check=rd["check"]),
        baseline_rows=info["baseline_rows"],
    ),
    tolerance_in_se_units_primary=info["half_quantiles_primary"],
    reference_headline_pct=info["ref_headline"],
    definitions={},
)
for dn, txt in DEFN.items():
    viol = info.get(f"ref_violations_{dn}")
    dd = dict(definition=txt, reference_population_violations=viol, grid={}, smallest_feasible_limit={}, beyond_grid={})
    for mode in ("one", "two"):
        lab = "one-sided Gamma" if mode == "one" else "two-sided Lambda"
        for g in (1.5, 2.0, 3.0, 5.0):
            r = rows.get(json.dumps([dn, mode, g]))
            if r is None:
                continue
            e = dict(feasibility=r["feas"]["cls"], max_violation_lower_bound_se=r["feas"]["max_violation_lb_se"],
                     v1_bounds_set_E_pct=r.get("v1"))
            if "bounds" in r:
                bd = ends(r, dn, mode, g)
                e.update(lower_inner_pct=bd["min"]["inner"], lower_outer_pct=bd["min"]["outer"],
                         upper_inner_pct=bd["max"]["inner"], upper_outer_pct=bd["max"]["outer"],
                         ess_frac_lower=bd["min"]["ess_frac"], ess_frac_upper=bd["max"]["ess_frac"],
                         nonresponder_share_min=r["Dmin"], nonresponder_share_max=r["Dmax"])
            dd["grid"][f"{lab}={g:g}"] = e
        r = rows.get(json.dumps([dn, mode, "gmin"]))
        if r is not None:
            dd["smallest_feasible_limit"][lab] = dict(infeasible_at=r["gmin_lower"], feasible_at=r["gmin_upper"])
        r = rows.get(json.dumps([dn, mode, "beyond"]))
        if r is not None:
            bd = ends(r, dn, mode, r["gamma"])
            dd["beyond_grid"][f"{lab}={r['gamma']:g}"] = dict(
                lower_inner_pct=bd["min"]["inner"], lower_outer_pct=bd["min"]["outer"],
                upper_inner_pct=bd["max"]["inner"], upper_outer_pct=bd["max"]["outer"],
                lower_refined=bool(bd["min"].get("refined")), upper_refined=bool(bd["max"].get("refined")),
                v1_bounds_set_E_pct=r.get("v1"), nonresponder_share_min=r["Dmin"], nonresponder_share_max=r["Dmax"])
    out["definitions"][dn] = dd
out["total_seconds"] = d.get("total_sec")
json.dump(out, open(os.path.join(OUTD, "results.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
for dn, dd in out["definitions"].items():
    print(dn, json.dumps(dd["smallest_feasible_limit"]), json.dumps(dd["beyond_grid"])[:300])
    for k, e in dd["grid"].items():
        print("  ", k, e["feasibility"], {kk: round(v, 2) for kk, v in e.items() if kk.endswith("_pct") and isinstance(v, float)})
