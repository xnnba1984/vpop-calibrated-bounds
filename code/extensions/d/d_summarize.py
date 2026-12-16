# -*- coding: utf-8 -*-
"""
Summary of additional analysis d (no new solves).

Reads the base-setting records (results/calibration/s3_a_partial.jsonl, S1 of the original analysis) and
results/extensions/d/cache/v1-v4.jsonl. For each setting it reports, for the bounds (Γ̂ from the inside
criterion) and for the error band: share of truths inside, share of observed estimates inside, median width,
and fallbacks to the grid maximum, all with Monte Carlo standard errors (proportions clustered by replicate;
median width by a 2000-draw bootstrap over replicates with a fixed seed).
Outputs: results/extensions/d/results.json and results/extensions/d/summary_tables.md.
Run from the archive root after d_sim.py:
  python3 -I code/extensions/d/d_summarize.py
"""
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
BASE = os.path.join(paths.RES_CAL, "s3_a_partial.jsonl")
OUTD = paths.ext("d")
GRID = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
Z = 1.96


def jl(path):
    out = {}
    if os.path.exists(path):
        for line in open(path, encoding="utf-8"):
            r = json.loads(line)
            out[r["rep"]] = r
    return out


def key(g):
    return str(g if math.isfinite(g) else GRID[-1])


def rotate(trials):
    """Each trial of a group in turn is the new problem. Returns bounds, error band, truth and observed estimate for each new problem."""
    out = []
    n = len(trials)
    for s in range(n):
        tr = trials[s]
        ghat = max(trials[t]["gstar_in"] for t in range(n) if t != s)
        lo, hi = trials[s]["bnd"][key(ghat)]
        errs = [abs(trials[t]["obs"] - trials[t]["single"]) if trials[t]["single"] is not None else math.inf for t in range(n) if t != s]
        if tr["single"] is not None and all(math.isfinite(e) for e in errs):
            blo, bhi, bnan = tr["single"] - max(errs), tr["single"] + max(errs), False
        else:
            blo, bhi, bnan = -math.inf, math.inf, True
        out.append(dict(truth=tr["truth"], obs=tr["obs"], se=tr["se"], b=(lo, hi), band=(blo, bhi), fallback=not math.isfinite(ghat),
                        band_undefined=bnan, ghat=ghat if math.isfinite(ghat) else GRID[-1]))
    return out


def metrics(per_rep, K):
    """per_rep: {replicate: [new problem, ...]}."""
    reps = sorted(per_rep)
    R = len(reps)
    res = dict(K=K, guarantee=K / (K + 1), replicates=R, new_problems=sum(len(per_rep[r]) for r in reps))
    rng = np.random.default_rng(20261206)
    boot = [rng.integers(0, R, R) for _ in range(2000)]
    for m in ("b", "band"):
        ind = {"true_inside": [], "obs_inside": []}
        widths = []
        for r in reps:
            ti = [p[m][0] - 1e-9 <= p["truth"] <= p[m][1] + 1e-9 for p in per_rep[r]]
            oi = [p[m][0] <= p["obs"] <= p[m][1] for p in per_rep[r]]
            ind["true_inside"].append(ti); ind["obs_inside"].append(oi)
            widths.append([p[m][1] - p[m][0] for p in per_rep[r]])
        o = {}
        for f, lists in ind.items():
            allv = [x for l in lists for x in l]
            o[f] = 100 * float(np.mean(allv))
            o[f + "_mcse"] = 100 * float(np.std([np.mean(l) for l in lists], ddof=1) / math.sqrt(R))
        allw = [x for l in widths for x in l]
        o["median_width"] = float(np.median(allw))
        o["median_width_mcse"] = float(np.std([np.median([x for i in b for x in widths[i]]) for b in boot], ddof=1))
        if m == "b":
            fb = [p["fallback"] for r in reps for p in per_rep[r]]
            o["fallback_to_grid_max"] = int(sum(fb))
            o["median_ghat"] = float(np.median([p["ghat"] for r in reps for p in per_rep[r]]))
        else:
            o["band_undefined"] = int(sum(p["band_undefined"] for r in reps for p in per_rep[r]))
        res["bounds" if m == "b" else "error_band"] = o
    return res


OUT = dict(source_scripts=["d_sim.py", "d_summarize.py"], base_records="results/calibration/s3_a_partial.jsonl (S1, read-only)",
           settings={})
base = {}
for line in open(BASE, encoding="utf-8"):
    r = json.loads(line)
    if r["scen"] == 0:
        base[r["rep"]] = r
OUT["settings"]["base_S1_K5_n30"] = metrics({r: rotate(base[r]["trials"]) for r in base}, 5)

# v1: farther new problem (600 mg Q12W, week 24); past problems stay 300 mg Q4W
v1 = jl(os.path.join(OUTD, "cache", "v1.jsonl"))
if v1:
    per = {}
    for rep, rec in v1.items():
        bt = base[rep]["trials"]
        lst = []
        for s, t in enumerate(rec["trials"]):
            errs = [abs(bt[k]["obs"] - bt[k]["single"]) if bt[k]["single"] is not None else math.inf for k in range(len(bt)) if k != s]
            hw = max(errs)
            ok = t["single12"] is not None and math.isfinite(hw)
            lst.append(dict(truth=t["truth12"], obs=t["obs12"], se=t["se12"], b=tuple(t["bnd12"]),
                            band=(t["single12"] - hw, t["single12"] + hw) if ok else (-math.inf, math.inf),
                            fallback=not math.isfinite(t["ghat"]), band_undefined=not ok,
                            ghat=t["ghat"] if math.isfinite(t["ghat"]) else GRID[-1]))
        per[rep] = lst
    OUT["settings"]["v1_far_new_problem_600mg_Q12W"] = metrics(per, 5)
    OUT["settings"]["base_same_replicates_as_v1"] = metrics({r: rotate(base[r]["trials"]) for r in v1}, 5)

v2 = jl(os.path.join(OUTD, "cache", "v2.jsonl"))
if v2:
    OUT["settings"]["v2_structural_error_hill_x0.8"] = metrics({r: rotate(v["trials"]) for r, v in v2.items()}, 5)
    OUT["settings"]["base_same_replicates_as_v2"] = metrics({r: rotate(base[r]["trials"]) for r in v2}, 5)

v3 = jl(os.path.join(OUTD, "cache", "v3.jsonl"))
if v3:
    for K, groups in ((2, [range(3 * i, 3 * i + 3) for i in range(7)]), (5, [range(6 * i, 6 * i + 6) for i in range(3)]),
                      (10, [range(0, 11), range(11, 22)]), (20, [range(0, 21)])):
        per = {r: [p for gidx in groups for p in rotate([v["trials"][i] for i in gidx])] for r, v in v3.items()}
        OUT["settings"][f"v3_K{K}"] = metrics(per, K)

v4 = jl(os.path.join(OUTD, "cache", "v4.jsonl"))
if v4:
    OUT["settings"]["v4_n100_per_arm"] = metrics({r: rotate(v["trials"]) for r, v in v4.items()}, 5)

meta = os.path.join(OUTD, "cache", "struct_hill08.npz")
if os.path.exists(meta):
    OUT["structural_model"] = json.loads(str(np.load(meta)["meta"]))

json.dump(OUT, open(os.path.join(OUTD, "results.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
md = ["| Setting | K (guarantee) | Replicates / new problems | Method | Truth inside % | Observed estimate inside % | Median width | Fallback to Γ=20 |", "|---|---|---|---|---|---|---|---|"]
for name, s in OUT["settings"].items():
    for m, lab in (("bounds", "bounds"), ("error_band", "error band")):
        o = s[m]
        fb = o.get("fallback_to_grid_max", "–") if m == "bounds" else ("–" if not o.get("band_undefined") else f"undefined {o['band_undefined']}")
        md.append(f"| {name} | {s['K']} ({100 * s['guarantee']:.1f}%) | {s['replicates']} / {s['new_problems']} | {lab} | "
                  f"{o['true_inside']:.1f} ± {o['true_inside_mcse']:.1f} | {o['obs_inside']:.1f} ± {o['obs_inside_mcse']:.1f} | "
                  f"{o['median_width']:.1f} ± {o['median_width_mcse']:.1f} | {fb} |")
open(os.path.join(OUTD, "summary_tables.md"), "w", encoding="utf-8").write("# Summary tables for additional analysis d (generated by d_summarize.py; ± gives the Monte Carlo standard error)\n\n" + "\n".join(md) + "\n")
print("\n".join(md))
