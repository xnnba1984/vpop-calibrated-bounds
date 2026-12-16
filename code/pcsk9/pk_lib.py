# -*- coding: utf-8 -*-
"""Load the alirocumab cohort and the arm-level LDL-C data (shared by the alirocumab and
calibration scripts). Inputs: a pool such as pools/pcsk9/pcsk9_pub_n100000_s1.npz and
data/pcsk9/arm_data_ldl.csv. Library module; not run directly."""
import csv, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # archive code/ folder
import paths  # noqa: E402


class PKCohort:
    def __init__(self, path, n_sub=None):
        z = np.load(path, allow_pickle=False)
        sl = slice(None) if n_sub is None else slice(0, n_sub)
        self.P = z["P"][sl].astype(np.float64)            # (N, 10): 9 random effects + ln(baseline PCSK9)
        self.L = z["L"][sl].astype(np.float64)            # (N, R, 25): LDL-C relative to baseline
        self.PF = z["PF"][sl].astype(np.float64)          # free PCSK9 (nM), keep_weeks only
        self.CT = z["CT"][sl].astype(np.float64)          # total drug concentration (nM), keep_weeks only
        self.regimens = [str(s) for s in z["regimens"]]
        self.keep_weeks = [int(w) for w in z["keep_weeks"]]
        self.param_names = [str(s) for s in z["param_names"]]
        self.meta = json.loads(str(z["meta"]))
        self.N = self.P.shape[0]

    def pct(self, regimen, week):
        """Percent change in LDL-C for one regimen and week (predose), one value per patient."""
        return 100.0 * (self.L[:, self.regimens.index(regimen), int(week)] - 1.0)

    def pct_avg(self, regimen, weeks):
        r = self.regimens.index(regimen)
        return 100.0 * (self.L[:, r, list(weeks)].mean(axis=1) - 1.0) if False else 100.0 * (self.L[:, r, :][:, list(weeks)].mean(axis=1) - 1.0)

    def endpoint(self, regimen, week, endpoint="trough"):
        if endpoint == "avg9to12":
            return self.pct_avg(regimen, [9, 10, 11, 12])
        return self.pct(regimen, week)

    def pfree(self, regimen, week):
        return self.PF[:, self.regimens.index(regimen), self.keep_weeks.index(int(week))]

    def ctot(self, regimen, week):
        return self.CT[:, self.regimens.index(regimen), self.keep_weeks.index(int(week))]


def load_arm_data():
    rows = list(csv.DictReader(open(os.path.join(paths.DATA_PCSK9, "arm_data_ldl.csv"), encoding="utf-8")))
    for r in rows:
        for k in ("pct_change", "se"):
            r[k] = float(r[k])
        r["week"] = int(r["week"]); r["n"] = int(r["n"]); r["statin"] = int(r["statin"])
        r["label"] = f"{r['trial']}|{r['regimen']}|w{r['week']}|{r['endpoint']}"
    return rows
