# -*- coding: utf-8 -*-
"""Summary of the structural-parameter changes in the alirocumab model (Section 4.1, Supporting Information E.9).

Reads results/calibration/s3_e_struct_pert.json (20,000 virtual patients, LR form with z = 1.96, bounds fitted to
the five Q2W arms of DFI11565, CL-1003 and DFI11566 at Gamma = 3). Entry 0 is the published parameter table; the
other 32 entries change one of 16 structural parameters in either direction. A change is incompatible with the
calibration data when Q_min at Gamma = 3 exceeds the 95% quantile of chi-square with 5 degrees of freedom.
Output: results/diagnostics/struct_shift_summary.json

Run from the archive root: python3 -I code/diagnostics/struct_shift_summary.py
"""
import json
import os

from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
import sys  # noqa: E402
sys.path.insert(0, os.path.dirname(HERE))  # archive code/ folder
import paths  # noqa: E402
SRC = os.path.join(paths.RES_CAL, "s3_e_struct_pert.json")
OUT = os.path.join(paths.RES_DIAG, "struct_shift_summary.json")

rows = json.load(open(SRC, encoding="utf-8"))
base, changes = rows[0], rows[1:]
q95 = float(chi2.ppf(0.95, 5))
params = sorted({r["param"] for r in changes})
bad = [r for r in changes if r["gof_min3"] is not None and r["gof_min3"] > q95]
ok = [r for r in changes if r not in bad]
res = dict(n_params=len(params), params=params, n_changes=len(changes), chi2_5_q95=q95,
           incompatible=[dict(param=r["param"], change=r["change"], qmin_gamma3=r["gof_min3"]) for r in bad],
           max_qmin_compatible=max(r["gof_min3"] for r in ok), n_compatible=len(ok))
for tgt in ("300Q4W", "600Q12W"):
    b = base[tgt]
    ends = [(max(abs(r[tgt]["lo"] - b["lo"]), abs(r[tgt]["hi"] - b["hi"])), r["param"], r["change"]) for r in ok]
    ref = [(abs(r[tgt]["ref"] - b["ref"]), r["param"], r["change"]) for r in ok]
    single = [(abs(r[tgt]["single"] - b["single"]), r["param"], r["change"]) for r in ok]
    res[tgt] = dict(base=b, max_end_shift=max(ends), max_ref_shift=max(ref), max_single_shift=max(single))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
json.dump(res, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(res, ensure_ascii=False)[:1500])
