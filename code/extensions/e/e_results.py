#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Summary of additional analysis e.

Reads results/extensions/e/e1_struct_pert_g5.partial.json and e2_pool100k.partial.json, compares with the
original results (results/calibration/s3_e_struct_pert.json, results/diagnostics/struct_shift_summary.json,
results/calibration/e3_BASE/s3_a_real_calib.json, results/checks/b5_ghat_sensitivity.json), and writes
results/extensions/e/results.json. If e2 has not finished, only the e1 part is written.
Run from the archive root after e1_struct_pert_g5.py and e2_pool100k.py:
  python3 -I code/extensions/e/e_results.py
"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
import sys  # noqa: E402
sys.path.insert(0, str(HERE.parent.parent))  # archive code/ folder
import paths  # noqa: E402
RES_CAL = Path(paths.RES_CAL)
OUTD = Path(paths.ext("e"))
Q95 = float(chi2.ppf(0.95, 5))
TGTS = ("300Q4W", "600Q12W")
out = dict(source_scripts=["code/extensions/e/e1_struct_pert_g5.py", "code/extensions/e/e2_pool100k.py", "code/extensions/e/e_results.py",
                           "code/extensions/f/f1_qmin_cert.py"])

# =====================================================================  e1
e1 = json.loads((OUTD / "e1_struct_pert_g5.partial.json").read_text(encoding="utf-8"))
assert e1.get("_done"), "e1 has not finished"
v1 = json.loads((RES_CAL / "s3_e_struct_pert.json").read_text(encoding="utf-8"))
v1sum = json.loads((Path(paths.RES_DIAG) / "struct_shift_summary.json").read_text(encoding="utf-8"))
base = e1["BASE"]
struct = [v for k, v in e1.items() if not k.startswith("_") and v["kind"] == "struct"]
alts = [v for k, v in e1.items() if not k.startswith("_") and v["kind"] == "alt"]
assert len(struct) == 32 and len(alts) == 3

# --- check against the original analysis (Γ = 3), matched by parameter name and change label
v1map = {(r["param"], r["change"]): r for r in v1}
reg = dict(n=0, max_abs_diff_qmin3=0.0, max_abs_diff_ref=0.0, max_abs_diff_single=0.0, max_abs_diff_bounds_gamma3=0.0)
for v in [base] + struct:
    r = v1map[(v["param"], v["change"])]
    reg["n"] += 1
    reg["max_abs_diff_qmin3"] = max(reg["max_abs_diff_qmin3"], abs(r["gof_min3"] - v["qmin"]["3.0"]))
    for t in TGTS:
        reg["max_abs_diff_ref"] = max(reg["max_abs_diff_ref"], abs(r[t]["ref"] - v[t]["ref"]))
        reg["max_abs_diff_single"] = max(reg["max_abs_diff_single"], abs(r[t]["single"] - v[t]["single"]))
        reg["max_abs_diff_bounds_gamma3"] = max(reg["max_abs_diff_bounds_gamma3"], abs(r[t]["lo"] - v[t]["3.0"]["lo"]), abs(r[t]["hi"] - v[t]["3.0"]["hi"]))


def shifts(rows, g, use_cert=False):
    """Same metrics as struct_shift_summary.py: largest shift of the bound ends from BASE, and of the two point predictions."""
    lk, hk = ("lo_cert", "hi_cert") if use_cert else ("lo", "hi")
    res = {}
    for t in TGTS:
        b = base[t]
        ends = [(max(abs(r[t][g][lk] - b[g][lk]), abs(r[t][g][hk] - b[g][hk])), r["param"], r["change"]) for r in rows]
        ref = [(abs(r[t]["ref"] - b["ref"]), r["param"], r["change"]) for r in rows]
        sng = [(abs(r[t]["single"] - b["single"]), r["param"], r["change"]) for r in rows if r[t]["single"] is not None]
        res[t] = dict(max_end_shift=max(ends) if ends else None, max_ref_shift=max(ref) if ref else None, max_single_shift=max(sng) if sng else None)
    return res


def compat(v, g):
    return v["qmin"][g] <= Q95


def row_out(v):
    return dict(param=v["param"], change=v["change"], gof_ref=v["gof_ref"], qmin_gamma3=v["qmin"]["3.0"], qmin_gamma5=v["qmin"]["5.0"],
                compatible_gamma5=compat(v, "5.0"), compatible_gamma3=compat(v, "3.0"),
                **{t: dict(ref=v[t]["ref"], single=v[t]["single"], bounds_gamma3=[v[t]["3.0"]["lo"], v[t]["3.0"]["hi"]],
                           bounds_gamma5=[v[t]["5.0"]["lo"], v[t]["5.0"]["hi"]],
                           shift_ends_gamma5=max(abs(v[t]["5.0"]["lo"] - base[t]["5.0"]["lo"]), abs(v[t]["5.0"]["hi"] - base[t]["5.0"]["hi"])))
                   for t in TGTS})


ok5 = [v for v in struct if compat(v, "5.0")]
bad5 = [v for v in struct if not compat(v, "5.0")]
ok3 = [v for v in struct if compat(v, "3.0")]
alt_ok5 = [v for v in alts if compat(v, "5.0")]
certs = [c for v in e1.values() if isinstance(v, dict) and "cert" in v for c in v["cert"].values()]
cert_change = 0.0
for v in [base] + struct + alts:
    for t in TGTS:
        for g in ("3.0", "5.0"):
            cert_change = max(cert_change, abs(v[t][g]["lo_cert"] - v[t][g]["lo"]), abs(v[t][g]["hi_cert"] - v[t][g]["hi"]))
out["e1"] = dict(
    setting=dict(pool="pcsk9_model.sample_patients(20000, 1), the pool of the v1 structural analysis (s3_e_struct_pert.py)",
                 calibration="five Q2W arms of the phase 2 trials (DFI11565 x3, CL-1003, DFI11566), LR form, z = 1.96",
                 gamma_main=5.0, gamma_v1=3.0, targets=["300 mg Q4W week 12 with statin", "600 mg Q12W week 24 with statin"],
                 incompatibility="Q_min at the stated Gamma above the 95% quantile of chi-square with 5 df",
                 chi2_5_q95=Q95, metric="max(|lo - lo_0|, |hi - hi_0|) against the published parameter table, as in struct_shift_summary.py",
                 alternatives={v["param"]: v["change"] for v in alts}),
    regression_vs_v1_gamma3=reg,
    base=row_out(base),
    struct_gamma5=dict(n_changes=len(struct), n_compatible=len(ok5), incompatible=[row_out(v) for v in bad5],
                       max_qmin5_compatible=max(v["qmin"]["5.0"] for v in ok5),
                       compatible_only=shifts(ok5, "5.0"), including_incompatible=shifts(struct, "5.0")),
    struct_gamma3_rerun=dict(n_compatible=len(ok3), compatible_only=shifts(ok3, "3.0"), v1_summary=v1sum),
    alternatives_gamma5=dict(rows=[row_out(v) for v in alts], n_compatible=len(alt_ok5), shifts_each={v["param"]: shifts([v], "5.0") for v in alts},
                             shifts_all_three=shifts(alts, "5.0")),
    combined_gamma5_struct_and_alternatives_compatible=shifts(ok5 + alt_ok5, "5.0"),
    rows=[row_out(v) for v in [base] + struct + alts],
    qmin_certificate=dict(n_instances=len(certs), max_rel_gap=max(c["rel_gap"] for c in certs),
                          n_ub_above_used=int(sum(c["UB"] > c["used"] + 1e-9 for c in certs)),
                          max_change_bound_end_with_certified_radius=cert_change))

# =====================================================================  e2
e2p = OUTD / "e2_pool100k.partial.json"
e2 = json.loads(e2p.read_text(encoding="utf-8")) if e2p.exists() else {}
if e2.get("done"):
    S = e2["summary"]
    calib_e3 = json.loads((RES_CAL / "e3_BASE" / "s3_a_real_calib.json").read_text(encoding="utf-8"))
    b5 = json.loads((Path(paths.RES_CHECKS) / "b5_ghat_sensitivity.json").read_text(encoding="utf-8"))
    pc = e2["pool_check"]

    def brief(s):
        return dict(gstar_inside=s["gstar_in"], gstar_compatible=s["gstar_comp"], ghat_inside=s["ghat_in"], ghat_compatible=s["ghat_comp"],
                    all12=s["all12"], oos7=s["oos7"], inmodel5=s["inmodel5"],
                    rows=[dict(trial=r["trial"], label=r["label"], ghat_used=r["ghat"], lo=r["lo"], hi=r["hi"], obs=r["obs"], verdict=r["verdict"]) for r in s["rows"]])

    n100c = e2["n100000|calib"]
    dfi = [it for it in n100c["DFI11565"]["items"] if "300mg_Q4W" in it["label"]][0]
    certs2 = []
    for tag in ("n30000", "n100000"):
        for p, d in e2[f"{tag}|calib"].items():
            certs2 += list(d["certs"].values())
        for ep, d in e2[f"{tag}|nippon"].items():
            certs2 += list(d["certs"].values())
    out["e2"] = dict(
        pool_check=dict(main_pool_N=pc["main_N"], v1_30k_is_first_30000=e2["v1_compare"],
                        regenerated_pool_identical_columns=[pc["param_names"][j] for j in pc["identical_columns_base_vs_main30k"]],
                        regenerated_pool_differing_columns={pc["param_names"][j]: pc["max_abs_diff_by_col"][j]
                                                            for j in range(len(pc["param_names"])) if j not in pc["identical_columns_base_vs_main30k"]},
                        main_meta=pc["main_meta"], regenerated_meta=pc["base_meta"]),
        n30000=brief(S["n30000"]), n100000=brief(S["n100000"]),
        n30000_certified=dict(ghat_inside=S["n30000_cert"]["ghat_in"], all12=S["n30000_cert"]["all12"], oos7=S["n30000_cert"]["oos7"]),
        n100000_certified=dict(ghat_inside=S["n100000_cert"]["ghat_in"], all12=S["n100000_cert"]["all12"], oos7=S["n100000_cert"]["oos7"]),
        dfi11565_300q4w_upper_end_by_gamma_n100000={g: dfi["bnd"][g]["hi"] for g in ("3.0", "4.0", "5.0")},
        dfi11565_observed=dfi["obs"],
        regenerated_pool_ghat=dict(source="results/calibration/e3_BASE/s3_a_real_calib.json (not in b5_ghat_sensitivity.json)",
                                   gstar_inside={p: v["gstar_in"] for p, v in calib_e3["problems"].items()},
                                   ghat_inside=max(v["gstar_in"] for v in calib_e3["problems"].values()),
                                   b5_keys=list(b5.keys())),
        msc14864_two_level={tag: e2[f"{tag}|msc"] for tag in ("n30000", "n100000")},
        qmin_certificate=dict(n_instances=len(certs2), max_rel_gap=max(c["rel_gap"] for c in certs2),
                              n_ub_above_used=int(sum(c["UB"] > c["used"] + 1e-9 for c in certs2))))
else:
    out["e2"] = dict(status="e2_pool100k.py has not finished; rerun e_results.py after it finishes")


(OUTD / "results.json").write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
e = out["e1"]
print(json.dumps(dict(reg=e["regression_vs_v1_gamma3"], n_ok5=e["struct_gamma5"]["n_compatible"],
                      bad5=[(r["param"], r["change"], r["qmin_gamma5"]) for r in e["struct_gamma5"]["incompatible"]],
                      max_q5_ok=e["struct_gamma5"]["max_qmin5_compatible"], base=e["base"],
                      s5=e["struct_gamma5"]["compatible_only"], s5all=e["struct_gamma5"]["including_incompatible"],
                      s3=e["struct_gamma3_rerun"]["compatible_only"],
                      alts=[(r["param"], r["qmin_gamma5"], r["compatible_gamma5"], r["300Q4W"]["shift_ends_gamma5"], r["600Q12W"]["shift_ends_gamma5"],
                             r["300Q4W"]["bounds_gamma5"], r["600Q12W"]["bounds_gamma5"]) for r in e["alternatives_gamma5"]["rows"]],
                      alt_all=e["alternatives_gamma5"]["shifts_all_three"], comb=e["combined_gamma5_struct_and_alternatives_compatible"],
                      cert=e["qmin_certificate"], e2=("done" if "status" not in out["e2"] else "pending")), ensure_ascii=False, indent=1, default=float))
