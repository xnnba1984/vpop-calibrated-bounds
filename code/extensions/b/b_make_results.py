# -*- coding: utf-8 -*-
"""Summary of additional analysis b.

Reads results/extensions/b/b_design_3worlds.json and writes the paper-ready summary
results/extensions/b/results.json.
Run from the archive root after b_design_3worlds.py:
  python3 -I code/extensions/b/b_make_results.py
"""
import json
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
OUTD = paths.ext("b")
d = json.load(open(os.path.join(OUTD, "b_design_3worlds.json"), encoding="utf-8"))
base = d["base"]
W0 = base["width_inner"]
out = dict(
    source_script="b_design_3worlds.py (certificate module ../f/f2_cert.py); summarized by b_make_results.py",
    pool="cohort_pub_n100000_s1.npz, 100,000 virtual patients; tolerance set E (fixed table); box form; one-sided Gamma = 2",
    reference_population_meets_all_136_tolerances=True,
    headline_bounds_gamma2_pct=dict(lower_inner=base["lower"]["inner"], lower_outer=base["lower"]["outer"],
                                    upper_inner=base["upper"]["inner"], upper_outer=base["upper"]["outer"], width=W0),
    extreme_populations=dict(ess_frac_lower=base["ess_minus"], ess_frac_upper=base["ess_plus"],
                             share_zero_weight_lower=base["zero_share_minus"],
                             max_abs_diff_scaled_weight_vs_v1_e2c=base["vs_v1_e2c"]),
    worlds="reference population (equal weights), lower extreme population w-, upper extreme population w+ of the headline quantity at Gamma = 2",
    rule=("candidate outcome in world W = its expected value under W; constraint |v(w) - v(W)| <= h added to set E; "
          "worst width = largest headline-bound width over the three worlds; reduction = 1 - worst width / base width"),
    precision=dict(realistic="1.96 standard errors at the sample sizes of e8_design.py (rates: binomial SE at the reference value; products: reference SD / sqrt(80))",
                   ideal="1 percentage point for each rate, 2% of the reference value for each biomarker product"),
    exact_screen=("an end can move only if the base extreme population for that end violates the new constraint; "
                  "if in some world both extreme populations meet it, that world keeps the base width and the worst width equals the base width"),
    n_candidates=d["n_candidates"],
)
secs = []
for mode in ("realistic", "ideal"):
    m = d[mode]
    rows = m["rows"]
    for r in rows:
        for wd in r["worlds"].values():
            for end in ("lo", "hi"):
                if wd[end].get("solved"):
                    secs.append(wd[end].get("sec", 0.0))
    top = []
    for r in rows[:5]:
        top.append(dict(rank=r["rank"], name=r["name"], category=r["category"], reduction_pct=r["reduction_pct"],
                        reduction_pct_conservative=r["reduction_pct_conservative"], worst_width=r["worst_width_inner"],
                        half_width=r["half_width"], v_ref=r["v_ref"], v_minus=r["v_minus"], v_plus=r["v_plus"],
                        worlds={k: (None if v.get("unsolved") else dict(lo=v["lo"]["inner"], hi=v["hi"]["inner"])) for k, v in r["worlds"].items()}))
    out[mode] = dict(
        n_screen_pass=m["n_screen_pass"], n_solved=m.get("n_solve_needed"),
        n_reduction_gt_0=sum(1 for r in rows if r["reduction_pct"] > 1e-6),
        n_reduction_ge_1pct=m["n_reduction_ge_1pct"],
        max_reduction_pct=max(r["reduction_pct"] for r in rows),
        top5=top,
        by_category={k: dict(n=v["n"], max_reduction_pct=v["max_reduction_pct"]) for k, v in m["by_category"].items()},
        ranking=[dict(rank=r["rank"], name=r["name"], reduction_pct=r["reduction_pct"]) for r in rows],
    )
out["seconds_per_solved_end"] = dict(n=len(secs), median=(statistics.median(secs) if secs else None),
                                     max=(max(secs) if secs else None))
out["total_seconds_full_run"] = d.get("total_sec")
json.dump(out, open(os.path.join(OUTD, "results.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
for mode in ("realistic", "ideal"):
    o = out[mode]
    print(mode, {k: v for k, v in o.items() if k not in ("top5", "ranking", "by_category")})
    for t in o["top5"]:
        print("   ", t["rank"], t["name"], round(t["reduction_pct"], 3), round(t["reduction_pct_conservative"], 3), t["worlds"])
    print("   ", {k: round(v["max_reduction_pct"], 3) for k, v in o["by_category"].items()})
print(out["seconds_per_solved_end"])
