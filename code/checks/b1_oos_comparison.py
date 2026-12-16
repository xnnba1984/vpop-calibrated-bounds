#!/usr/bin/env python3
"""B1: fair out-of-sample comparison of the bounds with error bands.

Comparing bounds whose limit was calibrated on earlier trials with point predictions
that carry no error is not a fair comparison. The fair comparator is the point
prediction ± the largest absolute error over earlier problems (a split conformal
interval). Both are calibrated on other trials, both give the K/(K+1) marginal guarantee
(under exchangeability, for the observed estimate), and both may leave a decision open.

Reads existing results only; no solver is rerun:
  results/calibration/s3_a_real_calib.json (5 extrapolation problems, leave-one-trial-out Γ̂)
  results/calibration/s3_d_extended.json (D1 for NIPPON, D3 for MSC14864)
Γ̂ for the bounds always follows the main rule (point estimate inside): each of the 5
problems uses the largest Γ* of the other 4; NIPPON uses the largest Γ* of the 5 problems
(fixed before seeing its Q4W results); MSC14864 uses the two-level model Γ0 = ΓB = 1.5.
Two kinds of point prediction are compared: the published parameter table, and the single
calibrated population (the population closest to the reference population that fits the
trial's calibration arms). MSC14864 has no data from its own trial, so by the same
definition its single calibrated population is the reference population.
Output: results/checks/b1_oos_comparison.md and .json.

Run from the archive root: python3 -I code/checks/b1_oos_comparison.py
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
THR = (-40.0, -50.0)
IN_MODEL = {"DFI11565", "CL-1003"}          # the two trials used to build the original model
TRIAL = {"DFI11565": "DFI11565", "CL-1003": "CL-1003", "CHOICE I statin stratum": "CHOICE I", "CHOICE I no-statin stratum": "CHOICE I",
         "CHOICE II": "CHOICE II"}


def judge(lo, hi, y, se):
    if lo <= y <= hi:
        return "inside"
    return "compatible" if not (y + Z * se < lo or y - Z * se > hi) else "incompatible"


def dec_interval(lo, hi, thr):
    return "reached" if hi <= thr else ("not reached" if lo > thr else "undetermined")


def dec_point(x, thr):
    return "reached" if x <= thr else "not reached"


problems = list(A["problems"])
loto = {L["label"]: L for L in A["loto"]}
ghat5_in = max(v["gstar_in"] for v in A["problems"].values())

# ---------- collect the 12 outcomes
out = []
for p in problems:
    for it in A["problems"][p]["items"]:
        g = loto[it["label"]]["ghat_in"]
        lo, hi = it["bnd"][str(float(g))]
        out.append(dict(trial=TRIAL[p], problem=p, label=it["label"], obs=it["obs"], se=it["se"], published=it["published"],
                        single=it["single"], single_note="", lo=lo, hi=hi, rule=f"leave-one-trial-out Γ̂ = {g:g}",
                        past=[q for q in problems if q != p]))
for ep in ("trough", "avg10_12"):
    d = E["D1"][f"0|{ep}"]
    lo, hi = d["bnd"][str(float(ghat5_in))]
    out.append(dict(trial="NIPPON", problem="NIPPON", label=f"NIPPON|150mg_Q4W_nostatin|w12|{ep}", obs=d["obs"], se=d["se"],
                    published=d["published"], single=d["single"], single_note="", lo=lo, hi=hi,
                    rule=f"Γ̂ = {ghat5_in:g} set from 5 problems (set before seeing the results)", past=list(problems)))
d = E["D3"]["MSC14864|trough|1.5|1.5"]
out.append(dict(trial="MSC14864", problem="MSC14864", label=f"MSC14864|{d['regimen']}|w12|trough", obs=d["obs"], se=d["se"],
                published=d["published"], single=d["published"], single_note="no data from this trial; single population = reference population",
                lo=d["lo"], hi=d["hi"], rule="two-level model Γ0 = ΓB = 1.5", past=list(problems)))


# ---------- comparator intervals: point ± largest absolute error over earlier problems
def items_of(p):
    return A["problems"][p]["items"]


for o in out:
    for key in ("published", "single"):
        errs = [(abs(it["obs"] - it[key]), q, it["label"]) for q in o["past"] for it in items_of(q)]
        q, qp, ql = max(errs)
        o[f"q_{key}"] = q
        o[f"q_{key}_from"] = ql
        o[f"band_{key}"] = (o[key] - q, o[key] + q)

METHODS = [("bounds", "bounds"), ("band_single", "single population ± largest past error"), ("band_published", "parameter-table prediction ± largest past error"),
           ("point_single", "single-population point prediction (no error)"), ("point_published", "parameter-table point prediction (no error)")]


def interval(o, m):
    if m == "bounds":
        return (o["lo"], o["hi"])
    if m.startswith("band_"):
        return o[m]
    return None


def summarize(rows):
    s = {}
    for m, _ in METHODS:
        r = dict(n=len(rows), calls=2 * len(rows), inside=0, compatible=0, width=[], settled=0, wrong=0)
        for o in rows:
            iv = interval(o, m)
            for thr in THR:
                truth = "reached" if o["obs"] <= thr else "not reached"
                if iv is None:
                    dv = dec_point(o[m.split("_", 1)[1]], thr)
                else:
                    dv = dec_interval(iv[0], iv[1], thr)
                if dv != "undetermined":
                    r["settled"] += 1
                    r["wrong"] += dv != truth
            if iv is not None:
                v = judge(iv[0], iv[1], o["obs"], o["se"])
                r["inside"] += v == "inside"
                r["compatible"] += v != "incompatible"
                r["width"].append(iv[1] - iv[0])
        if r["width"]:
            r["mean_width"] = sum(r["width"]) / len(r["width"])
        s[m] = r
    return s


sets = {"oos7": [o for o in out if o["trial"] not in IN_MODEL],
        "all12": out,
        "inmodel5": [o for o in out if o["trial"] in IN_MODEL]}
summ = {k: summarize(v) for k, v in sets.items()}
oos = sets["oos7"]
narrower_single = sum((o["hi"] - o["lo"]) < (o["band_single"][1] - o["band_single"][0]) for o in oos)
narrower_pub = sum((o["hi"] - o["lo"]) < (o["band_published"][1] - o["band_published"][0]) for o in oos)

# ---------- check against hand calculations
exp_w = [27.7, 21.2, 30.0, 12.8, 38.3, 22.2, 28.3]      # hand calculation used rounded end points; exact value for the CHOICE I statin stratum is 27.77
got_w = [round(o["hi"] - o["lo"], 1) for o in oos]
assert all(abs((o["hi"] - o["lo"]) - e) < 0.1 for o, e in zip(oos, exp_w)), (got_w, exp_w)
assert all(abs((o["band_published"][1] - o["band_published"][0]) - 33.2) < 0.06 for o in oos)
assert summ["oos7"]["bounds"]["settled"] == 3 and summ["oos7"]["bounds"]["wrong"] == 0
assert summ["oos7"]["band_published"]["settled"] == 2
assert summ["oos7"]["point_published"]["wrong"] == 1
assert narrower_single == narrower_pub == 6

# ---------- write results
f1 = lambda x: f"{x:.1f}"
md = ["# B1 fair out-of-sample comparison\n",
      "Script: `code/checks/b1_oos_comparison.py` (reads existing results only; no solver is rerun).",
      "Comparator: point prediction ± the largest absolute error over earlier problems (split conformal interval); like the bounds it is calibrated on other trials, gives the same K/(K+1) guarantee, and may leave a decision open.",
      "Γ̂ for the bounds follows the main rule (point estimate inside). Threshold calls: a call is settled only when the whole interval is past the threshold; the actual outcome is judged by the observed point estimate, so items near the threshold are unstable.\n"]

S = summ["oos7"]
md += ["## 1. Findings (4 trials not used by the original model, 7 Q4W outcomes)\n",
       f"- Coverage: bounds {S['bounds']['inside']}/7; single population ± largest past error {S['band_single']['inside']}/7; parameter-table prediction ± largest past error {S['band_published']['inside']}/7.",
       f"- Width: the comparator interval is {f1(oos[0]['band_single'][1] - oos[0]['band_single'][0])} percentage points for all 7 items (largest past error {f1(oos[0]['q_single'])}, from {oos[0]['q_single_from'].split('|')[0]} {oos[0]['q_single_from'].split('|')[1]}). "
       f"Bound widths {', '.join(f1(w) for w in got_w)}, mean {f1(S['bounds']['mean_width'])}; {narrower_single} of 7 are narrower than the comparator (only the NIPPON trough is wider).",
       f"- 14 threshold calls (whether a 40% or 50% reduction is reached): bounds settle {S['bounds']['settled']}, wrong {S['bounds']['wrong']}; "
       f"single population ± error settles {S['band_single']['settled']}, wrong {S['band_single']['wrong']}; parameter table ± error settles {S['band_published']['settled']}, wrong {S['band_published']['wrong']}. "
       f"Point predictions without error: single population wrong {S['point_single']['wrong']}, parameter table wrong {S['point_published']['wrong']} (NIPPON mean of weeks 10 and 12, 50%)."]
S12 = summ["all12"]
md += ["\n## 2. All 12 outcomes (6 trials, each calibrated on the other trials)\n",
       f"- Coverage: bounds {S12['bounds']['inside']}/12 point estimate inside, {S12['bounds']['compatible']}/12 compatible; single population ± error {S12['band_single']['inside']}/12 inside, {S12['band_single']['compatible']}/12 compatible; "
       f"parameter table ± error {S12['band_published']['inside']}/12 inside, {S12['band_published']['compatible']}/12 compatible.",
       f"- Mean width: bounds {f1(S12['bounds']['mean_width'])}; single population ± error {f1(S12['band_single']['mean_width'])}; parameter table ± error {f1(S12['band_published']['mean_width'])}.",
       f"- 24 threshold calls: bounds settle {S12['bounds']['settled']}, wrong {S12['bounds']['wrong']}; single population ± error settles {S12['band_single']['settled']}, wrong {S12['band_single']['wrong']}; "
       f"parameter table ± error settles {S12['band_published']['settled']}, wrong {S12['band_published']['wrong']}. Point predictions without error: single population wrong {S12['point_single']['wrong']}, parameter table wrong {S12['point_published']['wrong']}.",
       "- The difference is concentrated in CL-1003: when it is held out, the largest error on the other trials is only 7.2 (single population) or 9.1 (parameter table) percentage points, and the comparator intervals miss all 3 items; the bounds have only one calibration arm, are 42 to 50 percentage points wide, and contain all 3. "
       "The one item the bounds miss is DFI11565 300 mg (observed −47.7, upper end −48.4, within sampling error)."]

md += ["\n## 3. Results by item\n",
       "| Trial | Outcome | Observed (SE) | Γ̂ rule | Bounds | Single population ± error | Parameter table ± error | Bound width / comparator width |",
       "|---|---|---|---|---|---|---|---|"]
for o in out:
    bs, bp = o["band_single"], o["band_published"]
    md.append(f"| {o['trial']}{' (used by the original model)' if o['trial'] in IN_MODEL else ''} | {o['label'].split('|')[1]} {o['label'].split('|')[3]} | {f1(o['obs'])} ({o['se']:g}) | {o['rule']} | "
              f"{f1(o['lo'])} to {f1(o['hi'])}, {judge(o['lo'], o['hi'], o['obs'], o['se'])} | "
              f"{f1(bs[0])} to {f1(bs[1])}, {judge(*bs, o['obs'], o['se'])}{('; ' + o['single_note']) if o['single_note'] else ''} | "
              f"{f1(bp[0])} to {f1(bp[1])}, {judge(*bp, o['obs'], o['se'])} | {f1(o['hi'] - o['lo'])} / {f1(bs[1] - bs[0])} |")

md += ["\n## 4. Threshold calls by item\n", "| Trial | Outcome | Threshold | Actual | Bounds | Single population ± error | Parameter table ± error | Single-population point | Parameter-table point |", "|---|---|---|---|---|---|---|---|---|"]
for o in out:
    for thr in THR:
        truth = "reached" if o["obs"] <= thr else "not reached"
        cells = []
        for m, _ in METHODS:
            iv = interval(o, m)
            dv = dec_point(o[m.split("_", 1)[1]], thr) if iv is None else dec_interval(iv[0], iv[1], thr)
            cells.append(dv + (" ✗" if dv not in ("undetermined", truth) else ""))
        md.append(f"| {o['trial']} | {o['label'].split('|')[1]} {o['label'].split('|')[3]} | {-thr:.0f}% | {truth} | " + " | ".join(cells) + " |")

md += ["\n## 5. Interpretation\n",
       "- In the fair comparison, with error bands set from other trials by the same method, the single calibrated population also covers 7/7, but 6 of the 7 bands are wider than the bounds; "
       "of the 14 threshold calls the bounds settle 3 and the single population with an error band settles 1, with no errors. Under the same guarantee, the bounds are narrower.",
       "- Over all 12 items (including the two trials used by the original model), the fixed-width error band misses all 3 CL-1003 items while the bounds cover them, because the width of the bounds adapts to how strongly the data constrain the prediction. "
       "This comparison does not depend on the published parameter table.",
       "- Limitation: on the 7 out-of-sample items, the single-population point prediction without error makes no wrong call; the advantage of the bounds is a guaranteed and narrower interval, not that point predictions err."]

(OUTD / "b1_oos_comparison.md").write_text("\n".join(md) + "\n", encoding="utf-8")
(OUTD / "b1_oos_comparison.json").write_text(json.dumps(dict(outcomes=out, summary=summ, narrower_single=narrower_single,
                                                             narrower_published=narrower_pub), ensure_ascii=False, indent=1, default=float),
                                             encoding="utf-8")
print("\n".join(md[:16]))
