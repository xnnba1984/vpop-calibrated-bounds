#!/usr/bin/env python3
"""B5: sensitivity of out-of-sample coverage to how Γ̂ is set.

Reads existing results only (results/calibration/s3_a_real_calib.json and
s3_d_extended.json); no solver is rerun. Γ* always follows the main rule (point estimate
inside). For each target outcome, the "earlier problems" are chosen by one of the variants
below, Γ̂ = the largest Γ* over them, and the precomputed bounds at that Γ̂ are looked up.
  base      the prespecified rule: leave one of the 5 problems out at a time (the two CHOICE I
            strata count as separate problems); NIPPON uses all 5 problems.
  merged    the two CHOICE I strata merged into one problem (Γ* = the larger of the two), a true
            leave-one-trial-out.
  drop      drop DFI11565 and CL-1003, which were used to build the original model.
  drop_m    drop these two and merge CHOICE I.
  arms      use only problems with the same number of calibration arms (DFI11565 has 3, all
            others 1; NIPPON also 1).
  k6        add NIPPON as a sixth problem (affects only the leave-one-out for the CHOICE trials).
MSC14864 uses the two-level model (Γ0 = ΓB = 1.5, fitted to between-trial differences), is not
affected by these variants, and enters with its original value.
Output: results/checks/b5_ghat_sensitivity.md and .json.

Run from the archive root: python3 -I code/checks/b5_ghat_sensitivity.py
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
import sys  # noqa: E402
sys.path.insert(0, str(HERE.parent))  # archive code/ folder
import paths  # noqa: E402
RES = Path(paths.RES_CAL)
OUTD = Path(paths.RES_CHECKS)
A = json.loads((RES / "s3_a_real_calib.json").read_text(encoding="utf-8"))
E = json.loads((RES / "s3_d_extended.json").read_text(encoding="utf-8"))
Z = 1.96
GRID = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
IN_MODEL = {"DFI11565", "CL-1003"}
TRIAL = {"DFI11565": "DFI11565", "CL-1003": "CL-1003", "CHOICE I statin stratum": "CHOICE I", "CHOICE I no-statin stratum": "CHOICE I", "CHOICE II": "CHOICE II"}


def judge(lo, hi, y, se):
    if lo <= y <= hi:
        return "inside"
    return "compatible" if not (y + Z * se < lo or y - Z * se > hi) else "incompatible"


gstar = {p: v["gstar_in"] for p, v in A["problems"].items()}
ncal = {p: v["n_cal"] for p, v in A["problems"].items()}
gstar["NIPPON"] = E["nippon_gstar"]["inside"]          # Γ* for the trough; Γ* for the mean of weeks 10 and 12 below
g_nip_avg = E["D1"]["0|avg10_12"]["gstar_in"]
gstar_nip = max(gstar["NIPPON"], g_nip_avg)             # both items of a problem must be inside
ncal["NIPPON"] = 1

targets = []
for p, v in A["problems"].items():
    for it in v["items"]:
        targets.append(dict(problem=p, trial=TRIAL[p], label=it["label"], obs=it["obs"], se=it["se"], bnd=it["bnd"]))
for ep in ("trough", "avg10_12"):
    d = E["D1"][f"0|{ep}"]
    targets.append(dict(problem="NIPPON", trial="NIPPON", label=f"NIPPON|150mg_Q4W_nostatin|w12|{ep}", obs=d["obs"], se=d["se"], bnd=d["bnd"]))
msc = E["D3"]["MSC14864|trough|1.5|1.5"]


def pool(variant, target_problem):
    """Return the earlier problems and their Γ* (dict)."""
    probs = {p: g for p, g in gstar.items() if p != "NIPPON"}
    if variant in ("merged", "drop_m"):
        probs.pop("CHOICE I statin stratum"); probs.pop("CHOICE I no-statin stratum")
        probs["CHOICE I"] = max(gstar["CHOICE I statin stratum"], gstar["CHOICE I no-statin stratum"])
    if variant in ("drop", "drop_m"):
        for p in IN_MODEL:
            probs.pop(p)
    if variant == "k6" and target_problem != "NIPPON":
        probs["NIPPON"] = gstar_nip
    me = target_problem
    if variant in ("merged", "drop_m") and target_problem.startswith("CHOICE I "):
        me = "CHOICE I"
    probs.pop(me, None)
    if variant == "arms":
        same = {p: g for p, g in probs.items() if ncal.get(p) == ncal[target_problem]}
        probs = same if same else probs          # DFI11565 has no problem with the same number of arms; fall back to all
    return probs


VARIANTS = [("base", "prespecified rule"), ("merged", "CHOICE I merged"), ("drop", "drop the two trials used by the original model"),
            ("drop_m", "drop the two and merge CHOICE I"), ("arms", "group by number of calibration arms"), ("k6", "add NIPPON (K = 6)")]
res = {}
md = ["# B5 sensitivity to Γ̂\n",
      "Script: `code/checks/b5_ghat_sensitivity.py` (reads existing results only). Γ* follows the main rule (point estimate inside). MSC14864 uses the two-level model and is the same under every variant.\n",
      "| Variant | 7 out-of-sample items: inside / compatible | Mean out-of-sample width | All 12 items: inside / compatible | Items outside the bounds (Γ̂) | Γ̂ by target |", "|---|---|---|---|---|---|"]
for v, name in VARIANTS:
    rows = []
    for t in targets:
        pr = pool(v, t["problem"])
        g = max(pr.values()) if pr else GRID[-1]
        lo, hi = t["bnd"][str(float(g))]
        rows.append(dict(label=t["label"], trial=t["trial"], ghat=g, K=len(pr), lo=lo, hi=hi, verdict=judge(lo, hi, t["obs"], t["se"])))
    rows.append(dict(label="MSC14864|300mg_Q4W_statin|w12|trough", trial="MSC14864", ghat=None, K=None, lo=msc["lo"], hi=msc["hi"],
                     verdict=judge(msc["lo"], msc["hi"], msc["obs"], msc["se"])))
    oos = [r for r in rows if r["trial"] not in IN_MODEL]
    ins = lambda rs: sum(r["verdict"] == "inside" for r in rs)
    comp = lambda rs: sum(r["verdict"] != "incompatible" for r in rs)
    miss = [f"{r['trial']} {r['label'].split('|')[1]} {r['label'].split('|')[3]} ({r['ghat']:g}, {r['verdict']})" for r in rows if r["verdict"] != "inside"]
    gl = "; ".join(f"{r['trial']} {r['label'].split('|')[1].split('_')[0]} {r['label'].split('|')[3]} {r['ghat']:g}" for r in rows if r["ghat"] is not None)
    mw = sum(r["hi"] - r["lo"] for r in oos) / len(oos)
    md.append(f"| {name} | {ins(oos)}/7 / {comp(oos)}/7 | {mw:.1f} | {ins(rows)}/12 / {comp(rows)}/12 | {', '.join(miss) if miss else 'none'} | {gl} |")
    res[v] = dict(rows=rows, oos_inside=ins(oos), oos_comp=comp(oos), all_inside=ins(rows), all_comp=comp(rows), oos_mean_width=mw)

md += ["\n## Reading\n",
       f"- Under the prespecified rule, {res['base']['oos_inside']}/7 out-of-sample items are inside. Merging CHOICE I or adding NIPPON does not change this: Γ̂ is set by the Γ* = {gstar['DFI11565']:g} of DFI11565.",
       f"- Dropping the two trials used by the original model, or grouping by number of calibration arms: {res['drop']['oos_inside']}/7 and {res['arms']['oos_inside']}/7 out-of-sample items inside; "
       f"the item that drops out is the CHOICE I statin stratum, whose observed value is within sampling error (compatible {res['drop']['oos_comp']}/7, {res['arms']['oos_comp']}/7); the bounds narrow accordingly (mean {res['drop']['oos_mean_width']:.1f}, {res['arms']['oos_mean_width']:.1f}, versus {res['base']['oos_mean_width']:.1f}).",
       "- Implication: the 7/7 result depends on the prespecified rule counting DFI11565 among the earlier problems; 7/7 is the result under the prespecified rule.",
       "- K/(K+1): prespecified rule K = 5 (83%); CHOICE I merged K = 4 (80%); NIPPON added K = 6 (86%)."]
(OUTD / "b5_ghat_sensitivity.md").write_text("\n".join(md) + "\n", encoding="utf-8")
(OUTD / "b5_ghat_sensitivity.json").write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
print("\n".join(md))
