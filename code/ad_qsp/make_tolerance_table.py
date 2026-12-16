# -*- coding: utf-8 -*-
"""Build the fixed table of standard errors and scheme-E tolerances from the large
published-population cohort.

Input: pools/ad_qsp/cohort_pub_n100000_s1.npz and data/ad_qsp/reference/*.csv.
Output: data/ad_qsp/reference/tolerance_E.json.
Run from the archive root:
  python3 -I code/ad_qsp/make_tolerance_table.py pools/ad_qsp/cohort_pub_n100000_s1.npz
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vpop
C = vpop.Cohort(sys.argv[1])
T = vpop.build_targets(C)
tab = vpop.tolerance_table(T)
out = os.path.join(vpop.paths.DATA_AD_REF, "tolerance_E.json")
json.dump(tab, open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("wrote", out, "with", len(tab), "targets; cohort N =", C.N)
big = sorted(tab.items(), key=lambda kv: -kv[1]["half"])[:8]
for k, v in big:
    print(f"  {k:28s} reference {v['m']:8.2f} published population {v['pub']:8.2f} SE {v['se']:6.2f} tolerance (SE multiples) {v['half']:.2f}")
