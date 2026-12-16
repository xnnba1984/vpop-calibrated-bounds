#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Summary of additional analysis a.

Reads results/extensions/a/a_design_corr.partial.json, checks the original-rule cells against
results/checks/b2_design_replay.json, and writes results/extensions/a/results.json and
results/extensions/a/a_design_b2format.json (same structure as b2_design_replay.json, with the
design part from the new rule).
Run from the archive root after a_design_corr.py:
  python3 -I code/extensions/a/a_report.py
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
import sys  # noqa: E402
sys.path.insert(0, str(HERE.parent.parent))  # archive code/ folder
import paths  # noqa: E402
AN = Path(paths.RES_CHECKS)
OUTD = Path(paths.ext("a"))
r = json.loads((OUTD / "a_design_corr.partial.json").read_text(encoding="utf-8"))
b2 = json.loads((AN / "b2_design_replay.json").read_text(encoding="utf-8"))
assert r.get("done"), "a_design_corr.py has not finished"

EN_START = {"DFI11565 one Q2W arm (150 mg)": "one Q2W arm (150 mg) of DFI11565",
            "DFI11565 three Q2W arms (50, 100, 150 mg)": "three Q2W arms (50, 100, 150 mg) of DFI11565"}
EN_TARGET = {"T1 300 mg Q4W, week 12 predose": "300 mg Q4W, week 12", "T2 600 mg Q12W, week 24 predose": "600 mg Q12W, week 24"}
EN_CAND = {"one 200 mg Q4W arm (week 12 predose)": "Q4W 200 mg", "one 150 mg Q4W arm (week 12 predose)": "Q4W 150 mg",
           "single dose 150 mg (weeks 4, 6, 8)": "Single dose", "one 300 mg Q8W arm (week 24 predose)": "Q8W 300 mg"}
RULES = {"v1_indep_refsd": "version 1 rule: standard error from the reference-population SD, time points independent",
         "new_worldcov": "new rule (main analysis): covariance weighted over the worlds, with within-patient correlation across time points",
         "decomp_refcov": "for decomposition: covariance from the reference population (equal weights), with correlation (differs only for single-dose studies with multiple time points)"}
NS = [30, 100, 300]

# ---------- check against the original analysis
repro = 0.0
for k, v in r["cells"].items():
    if v["rule"] != "v1_indep_refsd":
        continue
    s, t, c, n, _ = k.split("|")
    repro = max(repro, abs(b2["design"][f"{s}|{t}|{c}|{n}"]["worst"] - v["worst"]))
base_repro = max(abs(b2["design"][k + "|base"]["width"] - v["width"]) for k, v in r["base"].items())


def cell(s, t, c, n, rule):
    if rule == "decomp_refcov" and EN_CAND[c] != "Single dose":
        rule = "v1_indep_refsd"
    return r["cells"][f"{s}|{t}|{c}|{n}|{rule}"]


tables = {}
best = {}
for s in EN_START:
    for t in EN_TARGET:
        key = f"{EN_START[s]} | {EN_TARGET[t]}"
        base = r["base"][f"{s}|{t}"]
        tables[key] = dict(base_width=base["width"], base_bounds=[base["lo"], base["hi"]], candidates={})
        for rule in RULES:
            for c in EN_CAND:
                row = []
                for n in NS:
                    v = cell(s, t, c, n, rule)
                    per = {wn: dict(lo=pw["lo"], hi=pw["hi"], width=pw["width"], qmin=pw["cert"]["used"]) for wn, pw in v["per_world"].items()}
                    worst_world = max(per, key=lambda wn: per[wn]["width"])
                    row.append(dict(n=n, worst=v["worst"], shrink=v["shrink"], worst_world=worst_world, per_world=per))
                tables[key]["candidates"].setdefault(EN_CAND[c], {})[rule] = row
            bb = {}
            for i, n in enumerate(NS):
                ws = {EN_CAND[c]: cell(s, t, c, n, rule)["worst"] for c in EN_CAND}
                b = min(ws, key=ws.get)
                bb[str(n)] = dict(best=b, worst=ws[b], shrink=1 - ws[b] / base["width"])
            best.setdefault(key, {})[rule] = bb

# ---------- design ranking (Supporting Information E.7): start from one Q2W arm, target 600 mg Q12W
s1 = "DFI11565 one Q2W arm (150 mg)"; t2 = "T2 600 mg Q12W, week 24 predose"
fig4d = {}
for rule in ("v1_indep_refsd", "new_worldcov"):
    base = r["base"][f"{s1}|{t2}"]["width"]
    design = {}
    for c in ["one 300 mg Q8W arm (week 24 predose)", "single dose 150 mg (weeks 4, 6, 8)", "one 150 mg Q4W arm (week 12 predose)",
              "one 200 mg Q4W arm (week 12 predose)"]:
        ws = [cell(s1, t2, c, n, rule)["worst"] for n in NS]
        design[EN_CAND[c]] = dict(worst=ws, shrink=[1 - w / base for w in ws])
    fig4d[rule] = dict(base_T2=base, ns=NS, design=design)

# ---------- numbers quoted in the main text
def shrinks(s, t, c, rule):
    return [cell(s, t, c, n, rule)["shrink"] for n in NS]


s3 = "DFI11565 three Q2W arms (50, 100, 150 mg)"; t1 = "T1 300 mg Q4W, week 12 predose"
q4 = ["one 200 mg Q4W arm (week 12 predose)", "one 150 mg Q4W arm (week 12 predose)"]
text = {}
for rule in ("v1_indep_refsd", "new_worldcov"):
    d = {}
    d["one_arm_T1_Q4W200_shrink_n30_100_300"] = shrinks(s1, t1, q4[0], rule)
    d["one_arm_T1_base_width"] = r["base"][f"{s1}|{t1}"]["width"]
    d["one_arm_T2_base_width"] = r["base"][f"{s1}|{t2}"]["width"]
    d["one_arm_T2_Q8W_shrink_n30_100_300"] = shrinks(s1, t2, "one 300 mg Q8W arm (week 24 predose)", rule)
    d["one_arm_T2_single_dose_shrink_n30_100_300"] = shrinks(s1, t2, "single dose 150 mg (weeks 4, 6, 8)", rule)
    d["one_arm_T2_Q4W_max_shrink"] = max(max(shrinks(s1, t2, c, rule)) for c in q4)
    d["one_arm_T2_Q8W_n30_beats_Q4W_n300"] = shrinks(s1, t2, "one 300 mg Q8W arm (week 24 predose)", rule)[0] > d["one_arm_T2_Q4W_max_shrink"]
    ch = [100 * (cell(s3, t2, c, n, rule)["worst"] / r["base"][f"{s3}|{t2}"]["width"] - 1) for c in q4 for n in NS]
    d["three_arms_T2_Q4W_width_change_pct_range"] = [min(ch), max(ch)]
    d["three_arms_T2_Q4W_max_abs_change_pct"] = max(abs(x) for x in ch)
    d["three_arms_T2_Q4W_n30_widening_pct"] = sorted(100 * (cell(s3, t2, c, 30, rule)["worst"] / r["base"][f"{s3}|{t2}"]["width"] - 1) for c in q4)
    d["three_arms_T2_single_dose_shrink_n30_100_300"] = shrinks(s3, t2, "single dose 150 mg (weeks 4, 6, 8)", rule)
    d["three_arms_T2_Q8W_shrink_n30_100_300"] = shrinks(s3, t2, "one 300 mg Q8W arm (week 24 predose)", rule)
    text[rule] = d
text["decomp_refcov"] = dict(one_arm_T2_single_dose_shrink_n30_100_300=shrinks(s1, t2, "single dose 150 mg (weeks 4, 6, 8)", "decomp_refcov"),
                             three_arms_T2_single_dose_shrink_n30_100_300=shrinks(s3, t2, "single dose 150 mg (weeks 4, 6, 8)", "decomp_refcov"),
                             one_arm_T1_single_dose_shrink_n30_100_300=shrinks(s1, t1, "single dose 150 mg (weeks 4, 6, 8)", "decomp_refcov"),
                             three_arms_T1_single_dose_shrink_n30_100_300=shrinks(s3, t1, "single dose 150 mg (weeks 4, 6, 8)", "decomp_refcov"))

# ---------- correlation across time points of the single-dose study
corr = {}
for k, cc in r["corr"].items():
    s, t, c = k.split("|")
    corr[f"{EN_START[s]} | {EN_TARGET[t]}"] = {wn: dict(sd=d["sd"], corr=d["corr"]) for wn, d in cc.items()}

# ---------- certificates
n_inst = 0; gap = 0.0; n_ub = 0; dmax = 0.0
for v in list(r["cells"].values()):
    dmax = max(dmax, abs(v["worst_cert"] - v["worst"]))
    for pw in v["per_world"].values():
        n_inst += 1; gap = max(gap, pw["cert"]["rel_gap"]); n_ub += pw["cert"]["UB"] > pw["cert"]["used"] + 1e-9
for v in r["base"].values():
    n_inst += 1; gap = max(gap, v["cert"]["rel_gap"]); n_ub += v["cert"]["UB"] > v["cert"]["used"] + 1e-9

out = dict(source_scripts=["code/extensions/a/a_design_corr.py", "code/extensions/a/a_report.py", "code/extensions/f/f1_qmin_cert.py"],
           setting=dict(pool="pools/pcsk9/pcsk9_pub_n100000_s1.npz, first 30,000", form="LR, z = 1.96", gamma=5.0, ns=NS,
                        worlds="single calibrated population; extreme populations minimizing / maximizing the target at Gamma = 5",
                        measurement_error_term="none (the v1 rule had none)"),
           rules=RULES, reproduction_vs_v1=dict(max_abs_diff_worst=repro, max_abs_diff_base=base_repro, v1_file="results/checks/b2_design_replay.json"),
           tables=tables, best_by_n=best, figure4d=fig4d, text_numbers=text, single_dose_sd_and_corr=corr, world_notes=r["world_notes"],
           qmin_certificate=dict(n_instances=n_inst, max_rel_gap=gap, n_ub_above_used=n_ub, max_change_worst_width_with_certified_radius=dmax))
(OUTD / "results.json").write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")

# ---------- file with the same structure as b2_design_replay.json (new rule), the data source for the design ranking of Supporting Information E.7
# The replay part uses observed data and is copied unchanged; the design part holds the new-rule (new_worldcov) results.
dnew = {}
for k, v in r["base"].items():
    dnew[k + "|base"] = dict(lo=v["lo"], hi=v["hi"], width=v["width"])
for k, v in r["cells"].items():
    s, t, c, n, rule = k.split("|")
    if rule != "new_worldcov":
        continue
    dnew[f"{s}|{t}|{c}|{n}"] = dict(start=s, target=t, cand=c, n=int(n), worst=v["worst"], base=v["base"], shrink=v["shrink"],
                                    per_world={wn: [pw["lo"], pw["hi"]] for wn, pw in v["per_world"].items()}, worlds=list(v["per_world"]))
assert set(dnew) == set(b2["design"]), "keys differ from b2_design_replay.json"
b2fmt = dict(note="Computation a: design rule recomputed with covariance weighted over the worlds (with within-patient correlation across time points); "
                  "same structure as b2_design_replay.json; replay copied from the original file (uses observed data, unaffected); design holds the results of the new rule. Source scripts: a_design_corr.py, a_report.py.",
             replay=b2["replay"], design=dnew, world_notes=b2.get("world_notes"), done=True)
(OUTD / "a_design_b2format.json").write_text(json.dumps(b2fmt, ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps(dict(repro=repro, base_repro=base_repro, best=best, text=text, fig4d=fig4d["new_worldcov"], cert=out["qmin_certificate"]), ensure_ascii=False, indent=1))
