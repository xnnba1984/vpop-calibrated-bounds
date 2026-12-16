#!/usr/bin/env python3
"""B2: replay the design example under the final calibration rule.

The rule is the likelihood-ratio form: residual sum of squares <= minimum residual sum of
squares + 1.96² (DualBound, z = 1.96), with the limit set by calibration (Γ̂ = 5 from the 5
extrapolation problems; leave-one-out gives 5 for CL-1003 and 3 for DFI11565). The original
design analysis used interval constraints (±1.96 SE per item) and Γ = 3.
Part 1, look-back on real data: the registry Q4W arms are added to the calibration one at a
time, showing how the bounds for 300 mg Q4W narrow.
Part 2, prospective ranking: for each candidate study and each of three "true worlds" (the
single calibrated population, the population minimizing the target, the population maximizing
it), the candidate data take their expected value under that population with an SE from the
sample size; the bounds are recomputed and the worst width is kept.
Cohort: first 30,000 patients of pools/pcsk9/pcsk9_pub_n100000_s1.npz.
Resumable: results are written cell by cell to results/checks/b2_design_replay.json, and
finished cells are skipped on restart.

Run from the archive root: python3 -I code/checks/b2_design_replay.py
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # archive code/ folder
import paths  # noqa: E402
for sub in (paths.CODE_CAL, paths.CODE_AD, paths.CODE_PCSK9):
    sys.path.insert(0, sub)
import pk_lib
from dualbound import DualBound
from ipmlp import IPMBound

Z = 1.96
COH = Path(paths.PCSK9_POOL)
OUT = Path(paths.RES_CHECKS) / "b2_design_replay.json"
t0 = time.time()
C = pk_lib.PKCohort(str(COH), 30000)
arms = pk_lib.load_arm_data()
ARM = {(a["trial"], a["regimen"], a["endpoint"]): a for a in arms}
col = lambda a: (C.endpoint(a["regimen"], a["week"], a["endpoint"]) - a["pct_change"]) / a["se"]
res = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else {}


def save():
    OUT.write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding="utf-8")


def judge(lo, hi, y, se):
    if lo <= y <= hi:
        return "inside"
    return "compatible" if not (y + Z * se < lo or y - Z * se > hi) else "incompatible"


def bnd(G, h, g):
    D = DualBound(G)
    lo = D.extreme(h, 0.0, g, "min", z=Z); hi = D.extreme(h, 0.0, g, "max", z=Z)
    return lo["val"], hi["val"], lo, hi


# ---------- Part 1: look-back on real data
SEQ = {
    "CL-1003": (["150mg_Q2W_statin", "150mg_Q4W_statin", "200mg_Q4W_statin"], 1),
    "CL-1003 (200 mg added first)": (["150mg_Q2W_statin", "200mg_Q4W_statin", "150mg_Q4W_statin"], 1),
    "DFI11565": (["50mg_Q2W_statin", "100mg_Q2W_statin", "150mg_Q2W_statin", "200mg_Q4W_statin"], 3),
}
res.setdefault("replay", {})
for name, (regs, n0) in SEQ.items():
    trial = name.split(" (")[0]
    tgt = ARM[(trial, "300mg_Q4W_statin", "trough")]
    h = C.endpoint(tgt["regimen"], tgt["week"], tgt["endpoint"])
    for k in range(n0, len(regs) + 1):
        for g in (3.0, 5.0):
            key = f"{name}|{'+'.join(regs[:k])}|{g}"
            if key in res["replay"]:
                continue
            G = np.column_stack([col(ARM[(trial, r, "trough")]) for r in regs[:k]])
            lo, hi, _, _ = bnd(G, h, g)
            res["replay"][key] = dict(trial=trial, cal=regs[:k], gamma=g, lo=lo, hi=hi, width=hi - lo, obs=tgt["pct_change"], se=tgt["se"],
                                      verdict=judge(lo, hi, tgt["pct_change"], tgt["se"]))
            save()
            print(f"look-back {key}: {lo:.1f} to {hi:.1f} (width {hi - lo:.1f}) {time.time() - t0:.0f} s", flush=True)

def world_w(D, h, sense):
    """Weights of the population minimizing / maximizing the target. extreme() returns no weights when it finds
    no strictly feasible center point (the dual bound itself is unaffected); then the greedy weights from the dual
    are used, and if their residual slightly exceeds the radius they are mixed with the reference population
    (equal weights) in the smallest proportion that makes them feasible."""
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


# ---------- Part 2: prospective ranking (Γ = 5, final rule)
GAMMA = 5.0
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
res.setdefault("design", {})
for sname, regs in STARTS.items():
    G0 = np.column_stack([col(ARM[("DFI11565", r, "trough")]) for r in regs])
    S0 = IPMBound(G0.T, np.full(G0.shape[1], -Z), np.full(G0.shape[1], Z))
    w_single = S0.closest_to_reference(gamma=np.inf, rho=1.0)["w"]
    for tname, h in TARGETS.items():
        bkey = f"{sname}|{tname}|base"
        if bkey not in res["design"]:
            lo, hi, rlo, rhi = bnd(G0, h, GAMMA)
            res["design"][bkey] = dict(lo=lo, hi=hi, width=hi - lo)
            save()
        base_w = res["design"][bkey]["width"]
        # three true worlds: single calibrated population, population minimizing / maximizing the target (within the Γ = 5 likelihood-ratio set)
        D0 = DualBound(G0)
        worlds = {"single": w_single}
        for sense in ("min", "max"):
            worlds[sense], wnote = world_w(D0, h, sense)
            res.setdefault("world_notes", {})[f"{sname}|{tname}|{sense}"] = wnote
        for cname, xs in CAND.items():
            for n in NS:
                key = f"{sname}|{tname}|{cname}|{n}"
                if key in res["design"]:
                    continue
                worst, per = 0.0, {}
                for wn, w in worlds.items():
                    cols = [(x - float(x @ w)) / (float(x.std()) / np.sqrt(n)) for x in xs]
                    lo, hi, _, _ = bnd(np.column_stack([G0] + cols), h, GAMMA)
                    per[wn] = (lo, hi)
                    worst = max(worst, hi - lo)
                res["design"][key] = dict(start=sname, target=tname, cand=cname, n=n, worst=worst, base=base_w,
                                          shrink=1 - worst / base_w, per_world=per, worlds=list(worlds))
                save()
                print(f"design {key}: worst width {worst:.1f} (before {base_w:.1f}, reduction {100 * (1 - worst / base_w):.0f}%) {time.time() - t0:.0f} s", flush=True)

res["done"] = True
res["seconds"] = time.time() - t0
save()
print("done", flush=True)
