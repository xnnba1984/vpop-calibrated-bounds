#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Additional analysis a: the design rule recomputed with within-patient correlation across time points.

The original design replay (code/checks/b2_design_replay.py, part 2) uses three worlds (the single
calibrated population and the two extreme populations that minimize or maximize the target at
Γ̂ = 5), adds one summary per measurement time of the candidate study with standard error
sd_ref(x)/sqrt(n) (reference-population SD) as independent terms, and takes the widest Γ = 5 bound
over the worlds. This script recomputes the rule with the covariance of the candidate study's time
points weighted by each world (new_worldcov, main analysis), next to the original rule
(v1_indep_refsd) and a decomposition rule with the reference-population covariance (decomp_refcov).
It also gives a numerical certificate for each Q_min (f/f1_qmin_cert.py) and the certified outer bound.
Settings as in b2: first 30,000 patients of the pool, z = 1.96, Γ = 5, two starting designs, two
targets, four candidate studies, 30, 100 or 300 patients per arm.
Inputs: pools/pcsk9/pcsk9_pub_n100000_s1.npz, data/pcsk9/arm_data_ldl.csv.
Output: results/extensions/a/a_design_corr.partial.json (written cell by cell; reruns skip finished cells).
Run from the archive root:
  python3 -I code/extensions/a/a_design_corr.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))  # archive code/ folder
import paths  # noqa: E402
AN = Path(paths.RES_CHECKS)
OUTF = Path(paths.CODE_EXT) / "f"
for sub in (paths.CODE_CAL, paths.CODE_AD, paths.CODE_PCSK9):
    sys.path.append(sub)
sys.path.append(str(OUTF))
import pk_lib  # noqa: E402
from dualbound import DualBound  # noqa: E402
from ipmlp import IPMBound  # noqa: E402
from f1_qmin_cert import certify_gm, strip  # noqa: E402

Z = 1.96
GAMMA = 5.0
COH = Path(paths.PCSK9_POOL)
PART = Path(paths.ext("a", "a_design_corr.partial.json"))
t0 = time.time()
C = pk_lib.PKCohort(str(COH), 30000)
arms = pk_lib.load_arm_data()
ARM = {(a["trial"], a["regimen"], a["endpoint"]): a for a in arms}
col = lambda a: (C.endpoint(a["regimen"], a["week"], a["endpoint"]) - a["pct_change"]) / a["se"]
res = json.loads(PART.read_text(encoding="utf-8")) if PART.exists() else {}
res.setdefault("cells", {})
res.setdefault("base", {})
res.setdefault("world_notes", {})
res.setdefault("corr", {})


def save():
    tmp = PART.with_suffix(".tmp")
    tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    tmp.replace(PART)


def solve(G, Cm, h):
    """Γ = 5 bound by the standard algorithm (the same DualBound code as the original analysis), plus the Q_min certificate and the certified outer bound."""
    D = DualBound(G, Cm)
    lo = D.extreme(h, 0.0, GAMMA, "min", z=Z)["val"]
    hi = D.extreme(h, 0.0, GAMMA, "max", z=Z)["val"]
    gm = D.gof_min(0.0, GAMMA)
    cert = certify_gm(D, 0.0, GAMMA, gm)
    q_cert = max(cert["used"], cert["UB"])
    if q_cert > cert["used"] + 1e-12:
        r = float(np.sqrt(q_cert + Z * Z))
        lo_c = D.extreme(h, 0.0, GAMMA, "min", r=r)["val"]
        hi_c = D.extreme(h, 0.0, GAMMA, "max", r=r)["val"]
    else:
        lo_c, hi_c = lo, hi
    return dict(lo=float(lo), hi=float(hi), width=float(hi - lo), lo_cert=float(lo_c), hi_cert=float(hi_c),
                width_cert=float(hi_c - lo_c), cert=strip(cert))


def world_w(D, h, sense):
    """Identical to world_w in b2_design_replay.py."""
    e = D.extreme(h, 0.0, GAMMA, sense, z=Z, want_w=True)
    if e.get("w") is not None:
        return e["w"], "feasible point returned by extreme"
    sign = 1.0 if sense == "max" else -1.0
    r = float(np.sqrt(D.gof_min(0.0, GAMMA)["gof"] + Z * Z))
    _, _, w = D._bound_dual(sign * np.asarray(h, dtype=np.float64), 0.0, GAMMA, r)
    gof = lambda v: float((D.G.T @ v) @ D.Cinv @ (D.G.T @ v))
    if gof(w) <= r * r:
        return w, "dual greedy weights (feasible)"
    u = np.full(D.N, 1.0 / D.N)
    if gof(u) < r * r:
        lo, hi = 0.0, 1.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if gof((1 - mid) * w + mid * u) <= r * r:
                hi = mid
            else:
                lo = mid
        return (1 - hi) * w + hi * u, f"dual greedy weights mixed with the reference population (reference share {hi:.2e})"
    return w, f"dual greedy weights (residual norm exceeds the radius by {np.sqrt(gof(w)) - r:.2e}, not corrected)"


def wcov(X, w):
    """X: (N, m); w: weights summing to 1. Returns (weighted mean, weighted covariance)."""
    w = np.asarray(w, dtype=np.float64)
    mu = X.T @ w
    Xc = X - mu[None, :]
    S = (Xc * w[:, None]).T @ Xc
    return mu, 0.5 * (S + S.T)


STARTS = {
    "DFI11565 one Q2W arm (150 mg)": ["150mg_Q2W_statin"],
    "DFI11565 three Q2W arms (50, 100, 150 mg)": ["50mg_Q2W_statin", "100mg_Q2W_statin", "150mg_Q2W_statin"],
}
TARGETS = {"T1 300 mg Q4W, week 12 predose": C.pct("300mg_Q4W_statin", 12),
           "T2 600 mg Q12W, week 24 predose": C.pct("600mg_Q12W_statin", 24)}
CAND = {
    "one 200 mg Q4W arm (week 12 predose)": [C.pct("200mg_Q4W_statin", 12)],
    "one 150 mg Q4W arm (week 12 predose)": [C.pct("150mg_Q4W_statin", 12)],
    "single dose 150 mg (weeks 4, 6, 8)": [C.pct("150mg_single_statin", w) for w in (4, 6, 8)],
    "one 300 mg Q8W arm (week 24 predose)": [C.pct("300mg_Q8W_statin", 24)],
}
NS = (30, 100, 300)
RULES = ("v1_indep_refsd", "new_worldcov", "decomp_refcov")
ONES = np.full(C.N, 1.0 / C.N)

for sname, regs in STARTS.items():
    G0 = np.column_stack([col(ARM[("DFI11565", r, "trough")]) for r in regs])
    J0 = G0.shape[1]
    S0 = IPMBound(G0.T, np.full(J0, -Z), np.full(J0, Z))
    w_single = S0.closest_to_reference(gamma=np.inf, rho=1.0)["w"]
    D0 = DualBound(G0)
    for tname, h in TARGETS.items():
        bkey = f"{sname}|{tname}"
        if bkey not in res["base"]:
            res["base"][bkey] = solve(G0, None, h)
            save()
        base_w = res["base"][bkey]["width"]
        worlds = {"single": w_single}
        for sense in ("min", "max"):
            worlds[sense], wnote = world_w(D0, h, sense)
            res["world_notes"][f"{bkey}|{sense}"] = wnote
        for cname, xs in CAND.items():
            X = np.column_stack(xs)
            m = X.shape[1]
            # weighted correlation of the candidate study's time points in each world (for the report)
            if m > 1 and f"{bkey}|{cname}" not in res["corr"]:
                cc = {}
                for wn, w in list(worlds.items()) + [("reference", ONES)]:
                    _, S = wcov(X, w)
                    sd = np.sqrt(np.diag(S))
                    cc[wn] = dict(sd=sd.tolist(), corr=(S / np.outer(sd, sd)).tolist())
                res["corr"][f"{bkey}|{cname}"] = cc
                save()
            for n in NS:
                for rule in RULES:
                    if rule == "decomp_refcov" and m == 1:
                        continue
                    key = f"{bkey}|{cname}|{n}|{rule}"
                    if key in res["cells"]:
                        continue
                    per = {}
                    for wn, w in worlds.items():
                        mu_w, S_w = wcov(X, w)
                        if rule == "v1_indep_refsd":
                            se = X.std(axis=0) / np.sqrt(n)              # as in b2: np.std (equal weights, ddof = 0)
                            Rb = np.eye(m)
                        else:
                            Sx = S_w if rule == "new_worldcov" else wcov(X, ONES)[1]
                            Sn = Sx / n
                            se = np.sqrt(np.diag(Sn))
                            Rb = Sn / np.outer(se, se)
                        cols = [(X[:, k] - mu_w[k]) / se[k] for k in range(m)]
                        G = np.column_stack([G0] + cols)
                        Cm = np.eye(J0 + m)
                        Cm[J0:, J0:] = Rb
                        out = solve(G, Cm, h)
                        out["se"] = se.tolist()
                        out["corr_block"] = Rb.tolist()
                        per[wn] = out
                    worst = max(v["width"] for v in per.values())
                    worst_c = max(v["width_cert"] for v in per.values())
                    res["cells"][key] = dict(start=sname, target=tname, cand=cname, n=n, rule=rule, worst=worst, worst_cert=worst_c,
                                             base=base_w, base_cert=res["base"][bkey]["width_cert"], shrink=1 - worst / base_w,
                                             shrink_cert=1 - worst_c / res["base"][bkey]["width_cert"], per_world=per)
                    save()
                    print(f"{key}: worst-case width {worst:.2f} (before {base_w:.2f}, reduction {100 * (1 - worst / base_w):.1f}%) {time.time() - t0:.0f} s", flush=True)

res["done"] = True
res["seconds_last_run"] = time.time() - t0
save()
print("done", flush=True)
