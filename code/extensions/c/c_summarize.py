# -*- coding: utf-8 -*-
"""
Summary of additional analysis c (no new solves).

Reads results/extensions/c/c_raw.json, c_e11_raw.json, check_upper_cvar.json and cache/c_cache.json, compares
them with the original results (results/calibration/s3_d_extended.json, s3_c_hierarchical.json), and recomputes
the summaries of main-text Table 3 and Appendices E.3 and E.11 from results/checks/b1_oos_comparison.json and
b5_ghat_sensitivity.json, replacing only the MSC14864 bounds with the new two-level bounds.
Outputs: results/extensions/c/results.json and results/extensions/c/summary_tables.md.
Run from the archive root after c_twolevel.py, c_e11.py and check_upper_cvar.py:
  python3 -I code/extensions/c/c_summarize.py
"""
import json, os, statistics
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
AN = paths.RES_CHECKS
OUTD = paths.ext("c")
R = json.load(open(os.path.join(OUTD, "c_raw.json"), encoding="utf-8"))
OLD_D = json.load(open(os.path.join(paths.RES_CAL, "s3_d_extended.json"), encoding="utf-8"))
OLD_C = json.load(open(os.path.join(paths.RES_CAL, "s3_c_hierarchical.json"), encoding="utf-8"))
B1 = json.load(open(os.path.join(AN, "b1_oos_comparison.json"), encoding="utf-8"))
Z = 1.96
THR = (-40.0, -50.0)
OUT = dict(source_scripts=["c_twolevel.py", "c_summarize.py"], solver="code/calibration/dualbound.HierBound (read-only)",
           setting=dict(form="LR", z=Z, pool="pcsk9_pub_n100000_s1, first 30000", grid_G0=R["meta"]["G0"], grid_GB=R["meta"]["GB"],
                        selection_rule="first pair passing the chi-square test at level 0.05 in the order (Gamma_B, then Gamma_0)"))
MD = []


def pk(g0, gb):
    return f"{g0:g},{gb:g}"


def pp(k):
    a, b = k.split(",")
    return f"({a},{b})"


def verdict(lo, hi, obs, se):
    if lo <= obs <= hi:
        return "inside"
    if lo <= obs + Z * se and hi >= obs - Z * se:
        return "compatible"
    return "incompatible"


def summ(items):
    vs = [verdict(i["lo"], i["hi"], i["obs"], i["se"]) for i in items]
    return dict(n=len(items), inside=sum(v == "inside" for v in vs), compatible=sum(v != "incompatible" for v in vs),
                median_width=statistics.median(i["hi"] - i["lo"] for i in items))


# ---------------------------------------------------------------- 1. extended grid
g = R["grid23"]
old = OLD_D["D2_fit"]
diffs = [abs(g["grid"][pk(float(k.split("|")[0]), float(k.split("|")[1]))]["Q"] - v) for k, v in old.items()]
OUT["grid23"] = dict(K=g["K"], n_populations=g["npop"], chi2_q95=g["q95"], selected_pair=g["sel"],
                     cells={pp(k): v for k, v in g["grid"].items()}, max_abs_diff_vs_v1_cells=max(diffs))
MD.append(f"## 1. Extended grid (25 Q2W summaries, 23 populations; 95% quantile of χ²_25 {g['q95']:.1f})\n")
G0, GB = R["meta"]["G0"], R["meta"]["GB"]
MD.append("| Γ0 | " + " | ".join(f"ΓB={b:g}" for b in GB) + " |")
MD.append("|---|" + "---|" * len(GB))
for a in G0:
    MD.append(f"| {a:g} | " + " | ".join(f"{g['grid'][pk(a, b)]['Q']:.1f} ({g['grid'][pk(a, b)]['P']:.2g})" for b in GB) + " |")
MD.append(f"\nSelected pair: {tuple(g['sel'])}. Largest difference from the 20 cells of the original analysis {max(diffs):.3f}.")
if "chk" in R:
    OUT["grid23"]["independent_check"] = R["chk"]
    MD.append("Independent check (hierarchical solver / single-level solver): " + "; ".join(f"{pp(k)} {v['hier']:.2f}/{v['check']:.2f}" for k, v in R["chk"].items()))

# ---------------------------------------------------------------- 2. selection without NIPPON
g2 = R["grid22xN"]
OUT["grid22_excluding_NIPPON"] = dict(K=g2["K"], n_populations=g2["npop"], chi2_q95=g2["q95"], selected_pair=g2["sel"],
                                      cells={pp(k): v for k, v in g2["grid"].items()})
MD.append(f"\n## 2. Pair selection without NIPPON ({g2['K']} Q2W summaries, {g2['npop']} populations; 95% quantile {g2['q95']:.1f})\n")
MD.append("| Γ0 | " + " | ".join(f"ΓB={b:g}" for b in GB) + " |")
MD.append("|---|" + "---|" * len(GB))
for a in G0:
    MD.append(f"| {a:g} | " + " | ".join(f"{g2['grid'][pk(a, b)]['Q']:.1f} ({g2['grid'][pk(a, b)]['P']:.2g})" for b in GB) + " |")
MD.append(f"\nSelected pair: {tuple(g2['sel'])}.")

# ---------------------------------------------------------------- new trials
def newtab(key, name):
    blk = R[key]["pairs"]
    out = {}
    for k, v in blk.items():
        out[pp(k)] = dict(Qmin=v["Qmin"], K=v["K"], items=[dict(label=i["label"], obs=i["obs"], se=i["se"], lo=i["lo"], hi=i["hi"],
                                                                width=i["hi"] - i["lo"], verdict=i["verdict"]) for i in v["items"]])
    return out


OUT["new_trial_NIPPON"] = newtab("new_NIPPON", "NIPPON")
OUT["new_trial_MSC14864"] = newtab("new_MSC", "MSC14864")
old15 = {("NIPPON", "trough"): OLD_D["D3"]["NIPPON|trough|1.5|1.5"], ("NIPPON", "avg10_12"): OLD_D["D3"]["NIPPON|avg10_12|1.5|1.5"],
         ("MSC14864", "trough"): OLD_D["D3"]["MSC14864|trough|1.5|1.5"]}
rep = []
for (tg, ep), o in old15.items():
    blk = OUT["new_trial_NIPPON" if tg == "NIPPON" else "new_trial_MSC14864"]["(1.5,1.5)"]["items"]
    it = [i for i in blk if i["label"].endswith("|" + ep)][0]
    rep.append(max(abs(it["lo"] - o["lo"]), abs(it["hi"] - o["hi"])))
OUT["new_trial_reproduction_of_v1_at_1.5_1.5_max_abs_diff"] = max(rep)
MD.append("\n## 3. NIPPON and MSC14864 as new trials\n")
MD.append("| Pair | NIPPON trough | NIPPON mean of weeks 10 and 12 | MSC14864 trough |")
MD.append("|---|---|---|---|")
keys = sorted(set(OUT["new_trial_NIPPON"]) | set(OUT["new_trial_MSC14864"]), key=lambda s: tuple(map(float, s.strip("()").split(",")))[::-1])
for k in keys:
    cells = []
    for tg, ep in (("NIPPON", "trough"), ("NIPPON", "avg10_12"), ("MSC14864", "trough")):
        blk = OUT["new_trial_NIPPON" if tg == "NIPPON" else "new_trial_MSC14864"].get(k)
        if not blk:
            cells.append("–"); continue
        it = [i for i in blk["items"] if i["label"].endswith("|" + ep)][0]
        cells.append(f"{it['lo']:.1f} to {it['hi']:.1f} ({it['width']:.1f}), {it['verdict']}")
    MD.append(f"| {k} | " + " | ".join(cells) + " |")
MD.append(f"\nLargest difference from the original analysis at (1.5,1.5): {max(rep):.3f}.")

# ---------------------------------------------------------------- 4. leave one trial out (7 populations)
L = R["l7fixed"]
fixed = {}
for p, blk in L.items():
    for k, v in blk.items():
        if k.startswith("_"):
            continue
        fixed.setdefault(k, dict(items=[], above=0, folds=0))
        fixed[k]["items"] += v["items"]
        fixed[k]["folds"] += 1
        fixed[k]["above"] += v["Qmin"] > v["q95"]
chk_e15 = None
if "2,1.25" in L["DFI11565"]:
    newv = L["DFI11565"]["2,1.25"]["items"]
    oldv = OLD_C["loto_new_trial"]["two-level Γ0=2, ΓB=1.25"]
    pairs_e15 = [(a, b) for a in newv for b in oldv if b["label"] == a["label"]]   # the DFI11565 labels are identical in both files
    assert len(pairs_e15) == len(newv) == 2
    chk_e15 = max(max(abs(a["lo"] - b["lo"]), abs(a["hi"] - b["hi"])) for a, b in pairs_e15)
OUT["loto_new_trial_seven_populations"] = {pp(k): dict(per_outcome=v["items"], folds_with_Qmin_above_q95=v["above"], **summ(v["items"]))
                                           for k, v in fixed.items() if v["folds"] == 5}
OUT["loto_check_reproduces_E15_at_2_1.25_max_abs_diff"] = chk_e15
inf_items, inf_pairs = [], {}
for p, v in R["l7infold"].items():
    k = pk(*v["sel"])
    inf_pairs[p] = dict(selected_pair=v["sel"], K_selection=v["K_sel"], n_populations_selection=v["npop_sel"],
                        evaluated={pp(kk): vv for kk, vv in v["evaluated"].items()}, Qmin_fold=v["bounds"][k]["Qmin"],
                        q95_fold=v["bounds"][k]["q95"], items=v["bounds"][k]["items"])
    inf_items += v["bounds"][k]["items"]
OUT["loto_new_trial_seven_populations_infold_reselection"] = dict(
    folds=inf_pairs, folds_with_Qmin_above_q95=sum(v["Qmin_fold"] > v["q95_fold"] for v in inf_pairs.values()), **summ(inf_items))
MD.append("\n## 4. Leave-one-trial-out check (as in Table E15, 7 populations)\n")
MD.append("| Method | Inside | Inside or compatible | Median width | Folds with Q_min above the 95% quantile |")
MD.append("|---|---|---|---|---|")
for k, v in OUT["loto_new_trial_seven_populations"].items():
    MD.append(f"| fixed pair {k} | {v['inside']}/9 | {v['compatible']}/9 | {v['median_width']:.1f} | {v['folds_with_Qmin_above_q95']}/5 |")
vi = OUT["loto_new_trial_seven_populations_infold_reselection"]
MD.append(f"| in-fold reselection | {vi['inside']}/9 | {vi['compatible']}/9 | {vi['median_width']:.1f} | {vi['folds_with_Qmin_above_q95']}/5 |")
MD.append("\nPairs selected in fold: " + "; ".join(f"{p} {tuple(v['selected_pair'])}" for p, v in inf_pairs.items()))
MD.append("\nBy outcome (fixed pairs and in-fold reselection):\n")
hdr = list(OUT["loto_new_trial_seven_populations"].keys())
MD.append("| Held-out outcome | Observed (95% interval) | " + " | ".join(f"fixed {k}" for k in hdr) + " | in-fold reselection |")
MD.append("|---|---|" + "---|" * (len(hdr) + 1))
for it in inf_items:
    cells = []
    for k in hdr:
        j = [x for x in OUT["loto_new_trial_seven_populations"][k]["per_outcome"] if x["label"] == it["label"]][0]
        cells.append(f"{j['lo']:.1f} to {j['hi']:.1f}, {j['verdict']}")
    cells.append(f"{it['lo']:.1f} to {it['hi']:.1f}, {it['verdict']}")
    MD.append(f"| {it['label']} | {it['obs']:.1f} ({it['obs'] - Z * it['se']:.1f} to {it['obs'] + Z * it['se']:.1f}) | " + " | ".join(cells) + " |")
if chk_e15 is not None:
    MD.append(f"\nRecomputed Table E15 bounds of DFI11565 at (2,1.25): largest difference from the original analysis {chk_e15:.3f}.")

# ---------------------------------------------------------------- Table E13, added row
if "e13" in R:
    e = R["e13"]
    k = pk(*e["pair"])
    s = summ(e["bounds"][k]["items"])
    OUT["E13_row_selected_pair"] = dict(pair=e["pair"], Qmin_9=e["cal"]["Q"], P_9=e["cal"]["P"], Qmin_18=e["all"]["Q"], P_18=e["all"]["P"],
                                        heldout_inside=s["inside"], heldout_compatible=s["compatible"], median_width=s["median_width"],
                                        per_outcome=e["bounds"][k]["items"])
    MD.append(f"\n## Table E13, added row {pp(k)}: Q_min (9 summaries) {e['cal']['Q']:.1f} (P={e['cal']['P']:.2g}); Q_min (18 summaries) {e['all']['Q']:.1f} (P={e['all']['P']:.2g}); "
              f"9 held-out outcomes: inside {s['inside']}, inside or compatible {s['compatible']}, median width {s['median_width']:.1f}.")

# ---------------------------------------------------------------- 5. calibration by Proposition 3
if "p22" in R:
    p = R["p22"]
    OUT["prop3_calibrated_pair"] = dict(
        design="each of the 5 past problems in turn is a new trial; calibration data = pre-dose summaries of the other 21 of the 22 "
               "populations that exclude NIPPON and MSC14864 (the NIPPON setting); inside criterion; pairs scanned downward in the "
               "selection order; Gamma*_k = smallest pair at and above which every held-out outcome of problem k is inside",
        K_summaries=p["K"], n_populations=p["npop"], first_failure=p["first_fail"], gamma_star=p["gstar"], gamma_hat=p["ghat"],
        guarantee="Pr(observed estimate of the new trial inside the bounds at the calibrated pair) >= 5/6 if the 6 limits are exchangeable")
    MD.append("\n## 5. Calibration of the pair by Proposition 3 (past data of 22 populations)\n")
    MD.append("First pair outside and smallest required pair Γ*_k for each past problem: " + "; ".join(
        f"{q} first failure {tuple(p['first_fail'][q]) if q in p['first_fail'] else 'none'}, Γ* = {tuple(p['gstar'][q]) if p['gstar'][q] else '∞'}" for q in p["gstar"]))
    MD.append(f"\nΓ̂ (largest in the order of the selection rule) = {tuple(p['ghat']) if p['ghat'] else '∞'}.")
if "p22_bounds" in R:
    pb = {}
    for q, blk in R["p22_bounds"].items():
        for k, v in blk.items():
            pb.setdefault(k, dict(items=[], above=0))
            pb[k]["items"] += v["items"]
            pb[k]["above"] += v["Qmin"] > v["q95"]
    OUT["loto_new_trial_22_populations"] = {pp(k): dict(per_outcome=v["items"], folds_with_Qmin_above_q95=v["above"], **summ(v["items"]))
                                            for k, v in pb.items()}
    MD.append("\nLeave-one-out check with calibration on 22 populations: " + "; ".join(
        f"{k} inside {v['inside']}/9, inside or compatible {v['compatible']}/9, median width {v['median_width']:.1f}" for k, v in OUT["loto_new_trial_22_populations"].items()))


# ---------------------------------------------------------------- 6. main-text Table 3 and Appendix E.3: only the MSC14864 bounds replaced
def dec_iv(lo, hi, t):
    return "R" if hi <= t else ("N" if lo > t else "U")


def dec_pt(x, t):
    return "R" if x <= t else "N"


def t3(outs):
    res = {}
    for key, grp in (("never_used_7", [o for o in outs if o["trial"] not in ("DFI11565", "CL-1003")]),
                     ("used_to_build_5", [o for o in outs if o["trial"] in ("DFI11565", "CL-1003")]), ("all_12", outs)):
        r = {}
        for m in ("bounds", "band_single", "band_published"):
            ins = comp = st = wr = 0; ws = []
            for o in grp:
                lo, hi = (o["lo"], o["hi"]) if m == "bounds" else tuple(o[m])
                v = verdict(lo, hi, o["obs"], o["se"]); ins += v == "inside"; comp += v != "incompatible"; ws.append(hi - lo)
                for t in THR:
                    d = dec_iv(lo, hi, t)
                    if d != "U":
                        st += 1; wr += d != dec_pt(o["obs"], t)
            r[m] = dict(inside=ins, compatible=comp, mean_width=sum(ws) / len(ws), settled=st, wrong=wr)
        r["bounds_narrower_than_single_band"] = sum((o["hi"] - o["lo"]) < (o["band_single"][1] - o["band_single"][0]) for o in grp)
        res[key] = r
    return res


base = t3(B1["outcomes"])
for key in ("never_used_7", "used_to_build_5", "all_12"):
    for m in ("bounds", "band_single", "band_published"):
        src = B1["summary"]["oos7" if key == "never_used_7" else ("inmodel5" if key == "used_to_build_5" else "all12")][m]
        assert base[key][m]["inside"] == src["inside"] and base[key][m]["settled"] == src["settled"] and base[key][m]["wrong"] == src["wrong"]
        assert abs(base[key][m]["mean_width"] - src["mean_width"]) < 1e-9
T3 = {"v1 (MSC14864 at (1.5,1.5))": base}
msc_pairs = OUT["new_trial_MSC14864"]
cands = [tuple(R["grid23"]["sel"])]
if "p22" in R and R["p22"]["ghat"]:
    cands.append(tuple(R["p22"]["ghat"]))
for c in cands:
    k = pp(pk(*c))
    if k not in msc_pairs:
        continue
    it = msc_pairs[k]["items"][0]
    outs = [dict(o) for o in B1["outcomes"]]
    for o in outs:
        if o["trial"] == "MSC14864":
            o["lo"], o["hi"] = it["lo"], it["hi"]
    T3[f"MSC14864 at {k}"] = t3(outs)
OUT["table3_E3_recomputed"] = T3
MD.append("\n## 6. Main-text Table 3 and Appendix E.3 (only the MSC14864 bounds replaced)\n")
MD.append("| MSC14864 bounds | Group | Bounds: inside / mean width / decisions settled / wrong | Single-population band | Published-model band | Number of bounds narrower than the single-population band |")
MD.append("|---|---|---|---|---|---|")
for name, r in T3.items():
    for key, lab in (("never_used_7", "4 trials never used, 7 outcomes"), ("used_to_build_5", "2 trials used to build the model, 5 outcomes"), ("all_12", "all 12 outcomes")):
        f = lambda d: f"{d['inside']} / {d['mean_width']:.1f} / {d['settled']} / {d['wrong']}"
        MD.append(f"| {name} | {lab} | {f(r[key]['bounds'])} | {f(r[key]['band_single'])} | {f(r[key]['band_published'])} | {r[key]['bounds_narrower_than_single_band']} |")

# ---------------------------------------------------------------- 7. Appendix E.11 (sets of past problems): only the MSC14864 bounds replaced
B5 = json.load(open(os.path.join(AN, "b5_ghat_sensitivity.json"), encoding="utf-8"))
OBS = {o["label"]: o for o in B1["outcomes"]}
E11 = {}
for c in [None] + cands:
    name = "v1 (MSC14864 at (1.5,1.5))" if c is None else f"MSC14864 at {pp(pk(*c))}"
    if c is not None and pp(pk(*c)) not in msc_pairs:
        continue
    res_v = {}
    for v, r in B5.items():
        rows = [dict(x) for x in r["rows"]]
        if c is not None:
            it = msc_pairs[pp(pk(*c))]["items"][0]
            for x in rows:
                if x["trial"] == "MSC14864":
                    x["lo"], x["hi"] = it["lo"], it["hi"]
        oos = [x for x in rows if x["trial"] not in ("DFI11565", "CL-1003")]
        vs = lambda xs: [verdict(x["lo"], x["hi"], OBS[x["label"]]["obs"], OBS[x["label"]]["se"]) for x in xs]
        res_v[v] = dict(never_used_inside=sum(s == "inside" for s in vs(oos)), never_used_compatible=sum(s != "incompatible" for s in vs(oos)),
                        never_used_mean_width=statistics.mean(x["hi"] - x["lo"] for x in oos),
                        all12_inside=sum(s == "inside" for s in vs(rows)), all12_compatible=sum(s != "incompatible" for s in vs(rows)))
        if c is None:
            assert abs(res_v[v]["never_used_mean_width"] - r["oos_mean_width"]) < 1e-9 and res_v[v]["never_used_inside"] == r["oos_inside"]
    E11[name] = res_v
OUT["E11_problem_sets_recomputed"] = E11
MD.append("\n## 7. Appendix E.11 sets of past problems (only the MSC14864 bounds replaced): mean width of the 7 never-used outcomes\n")
MD.append("| MSC14864 bounds | " + " | ".join(B5.keys()) + " |")
MD.append("|---|" + "---|" * len(B5))
for name, rv in E11.items():
    MD.append(f"| {name} | " + " | ".join(f"{rv[v]['never_used_mean_width']:.2f} (inside {rv[v]['never_used_inside']}/7, all {rv[v]['all12_inside']}/12)" for v in B5) + " |")

# ---------------------------------------------------------------- 8. Proposition 3: first outcome outside for each past problem, with its bound (from the c_twolevel cache; no new solves)
CACHE = json.load(open(os.path.join(OUTD, "cache", "c_cache.json"), encoding="utf-8"))
if "p22" in R and "p22_bounds" in R:
    p = R["p22"]
    order = p["order"]
    why = {}
    for q in p["gstar"]:
        tgs = next(iter(R["p22_bounds"][q].values()))["items"]          # targets in the same order as in the st_p22 scan
        bnd = lambda lab, k, s: CACHE[f"bnd|P22|{q}|{lab}|{k}|{s}"]["v"]
        i_fail = order.index(pk(*p["first_fail"][q])) if q in p["first_fail"] else -1
        # check: at every pair above the first pair outside (in selection order), all outcomes are inside
        for k in order[i_fail + 1:]:
            for it in tgs:
                assert bnd(it["label"], k, "min") <= it["obs"] <= bnd(it["label"], k, "max"), (q, k, it["label"])
        assert p["gstar"][q] is not None and pk(*p["gstar"][q]) == order[i_fail + 1], q
        if i_fail < 0:
            why[q] = dict(pair=None)
            continue
        k = order[i_fail]
        hit = None
        for it in tgs:
            hi = bnd(it["label"], k, "max")                                 # the scan checks the upper end first
            if it["obs"] > hi:
                hit = dict(label=it["label"], obs=it["obs"], se=it["se"], end="upper", bound=hi, distance=it["obs"] - hi)
                break
            lo = bnd(it["label"], k, "min")
            if it["obs"] < lo:
                hit = dict(label=it["label"], obs=it["obs"], se=it["se"], end="lower", bound=lo, distance=lo - it["obs"])
                break
        assert hit is not None, q
        why[q] = dict(pair=p["first_fail"][q], **hit)
    OUT["prop3_calibrated_pair"]["scan_order"] = order
    OUT["prop3_calibrated_pair"]["first_outside"] = why
    MD.append("\n## 8. Proposition 3: first outcome outside for each past problem (from the cache)\n")
    for q, w in why.items():
        MD.append(f"- {q}: at {pp(pk(*w['pair']))}, {w['label']} observed {w['obs']}, "
                  f"{'above the upper end' if w['end'] == 'upper' else 'below the lower end'} {w['bound']:.3f}, difference {w['distance']:.3f} points; Γ* = {tuple(p['gstar'][q])}")

# ---------------------------------------------------------------- 9. gap between new-trial bounds and data-free bounds (check_upper_cvar.json)
CU = json.load(open(os.path.join(OUTD, "check_upper_cvar.json"), encoding="utf-8"))
DF = {}
for r in CU["rows"]:
    if r["world"] in ("NEW|NIPPON", "NEW|MSC14864"):
        DF.setdefault(pp(r["pair"]), []).append(r)
OUT["new_trial_gap_to_data_free_bound"] = {}
for k, rows in DF.items():
    g0, gb = map(float, k.strip("()").split(","))
    assert min(r["gap"] for r in rows) > -1e-6, k                        # bounds never exceed the data-free bounds
    OUT["new_trial_gap_to_data_free_bound"][k] = dict(
        note=CU["note"], limit_G0_times_GB=g0 * gb, n_ends=len(rows), max_gap=max(r["gap"] for r in rows),
        max_gap_upper=max(r["gap"] for r in rows if r["sense"] == "max"),
        max_gap_lower=max(r["gap"] for r in rows if r["sense"] == "min"),
        rows=[dict(label=r["label"], sense=r["sense"], bound=r["bound"], data_free=r["outer"], gap=r["gap"]) for r in rows])
MD.append("\n## 9. Gap between new-trial bounds and data-free bounds (limit Γ0ΓB)\n")
for k, v in OUT["new_trial_gap_to_data_free_bound"].items():
    MD.append(f"- {k} (Γ0ΓB = {v['limit_G0_times_GB']:g}): {v['n_ends']} ends, largest gap {v['max_gap']:.3f} points"
              f" (upper {v['max_gap_upper']:.3f}, lower {v['max_gap_lower']:.3f})")

# ---------------------------------------------------------------- 10. Appendix E.11, strict consistency: two-level pair recalibrated on each set's own past problems
E11P = os.path.join(OUTD, "c_e11_raw.json")
if os.path.exists(E11P):
    X = json.load(open(E11P, encoding="utf-8"))
    assert set(X["sets"]) == set(B5), (sorted(X["sets"]), sorted(B5))
    assert tuple(X["sets"]["base"]["pair"]) == tuple(R["p22"]["ghat"])
    E11R = {}
    for v, r in B5.items():
        pr = X["sets"][v]["pair"]
        blk = X["msc"][pk(*pr)]
        it = blk["items"][0]
        rows = [dict(x) for x in r["rows"]]
        for x in rows:
            if x["trial"] == "MSC14864":
                assert x["label"] == it["label"]
                x["lo"], x["hi"] = it["lo"], it["hi"]
        vd = lambda x: verdict(x["lo"], x["hi"], OBS[x["label"]]["obs"], OBS[x["label"]]["se"])
        oos = [x for x in rows if x["trial"] not in ("DFI11565", "CL-1003")]
        E11R[v] = dict(pair=pr, problems=X["sets"][v]["problems"], n_problems=len(X["sets"][v]["problems"]),
                       msc=dict(label=it["label"], obs=it["obs"], se=it["se"], lo=it["lo"], hi=it["hi"], width=it["hi"] - it["lo"],
                                verdict=verdict(it["lo"], it["hi"], it["obs"], it["se"]), Qmin=blk["Qmin"], K=blk["K"], q95=blk["q95"]),
                       never_used_inside=sum(vd(x) == "inside" for x in oos),
                       never_used_compatible=sum(vd(x) != "incompatible" for x in oos),
                       never_used_mean_width=statistics.mean(x["hi"] - x["lo"] for x in oos),
                       all12_inside=sum(vd(x) == "inside" for x in rows), all12_compatible=sum(vd(x) != "incompatible" for x in rows),
                       not_inside=[x["label"] for x in rows if vd(x) != "inside"])
    nip = {k: v for k, v in X["nippon"].items() if k != "scan"}
    nip["n_pairs_scanned"] = len(X["nippon"]["scan"])
    OUT["E11_problem_sets_recalibrated"] = dict(note=X["note"], merged_choice_I=X["merged_choice_I"], nippon=nip,
                                                 nippon_scan=X["nippon"]["scan"], sets=E11R)
    MD.append("\n## 10. Appendix E.11, strict consistency: two-level pair recalibrated on each set's own past problems (c_e11.py)\n")
    MD.append(f"NIPPON as a sixth problem: first outside {nip['first_outside']}, Γ*_NIPPON = {tuple(nip['gstar'])} ({nip['n_pairs_scanned']} pairs scanned).\n")
    MD.append("| Set | Pair | MSC14864 bounds | 7 never-used outcomes: inside / compatible / mean width | All 12 outcomes: inside / compatible |")
    MD.append("|---|---|---|---|---|")
    for v, e in E11R.items():
        MD.append(f"| {v} | {tuple(e['pair'])} | {e['msc']['lo']:.2f} to {e['msc']['hi']:.2f} ({e['msc']['verdict']}) | "
                  f"{e['never_used_inside']} / {e['never_used_compatible']} / {e['never_used_mean_width']:.2f} | "
                  f"{e['all12_inside']} / {e['all12_compatible']} |")

json.dump(OUT, open(os.path.join(OUTD, "results.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
open(os.path.join(OUTD, "summary_tables.md"), "w", encoding="utf-8").write("# Summary tables for additional analysis c (generated by c_summarize.py)\n\n" + "\n".join(MD) + "\n")
print("\n".join(MD))
