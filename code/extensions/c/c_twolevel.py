# -*- coding: utf-8 -*-
"""
Additional analysis c: pair selection for the two-level model, leave-one-trial-out checks, and calibration of
the pair by Proposition 3.

Uses the solver dualbound.HierBound and the data functions of s3_d_extended and s3_c_hierarchical in
code/calibration (unchanged). Settings as in the original analysis: LR form, z = 1.96, first 30,000 patients
of pools/pcsk9/pcsk9_pub_n100000_s1.npz.

Grid: Γ0 in {1, 1.25, 1.5, 2, 3, 5}, ΓB in {1, 1.25, 1.5, 2, 3}.
Pair-selection rule (Section 2.3): take the smallest ΓB for which some Γ0 passes the χ² test (level 0.05,
degrees of freedom = number of summaries), then the smallest such Γ0; i.e., the first passing pair in the
lexicographic order (ΓB, Γ0).

Steps (solver results are cached in results/extensions/c/cache/c_cache.json; rerunning resumes):
  grid23    25 Q2W predose results of 23 populations; Q_min and P for all 30 pairs; selected pair sel1.
  chk       independent check of the grid edges: Γ0 = 1 (trials separate) and ΓB = 1 (one common population).
  grid22xN  selection without NIPPON: 24 Q2W results of the other 22 populations; selected pair sel2.
  new       NIPPON and MSC14864 as new trials (same calibration data as the original analysis: 32 predose
            summaries of the other 22 populations for NIPPON, 34 of 23 populations for MSC14864), at (1.5,1.5),
            sel1 and its neighbours, and sel2 (NIPPON only).
  l7fixed   leave-one-trial-out check as in Table E15 (the original 7 populations; the held-out trial is a new
            trial without data) at sel1 and (1.5,1.5), plus one value of Table E15 recomputed as a check.
  l7infold  in-fold reselection: each fold drops the held-out population from the selection data, reruns the
            rule, and computes its bounds at the fold's pair.
  e13       the sel1 row of Table E13 (7 populations, borrowing the trial's own Q2W arms).
  p22       calibration of the pair by Proposition 3: each of the 5 past problems is a new trial calibrated on the
            other 21 of the 22 past populations (NIPPON and MSC14864 excluded); scanning pairs downward in the
            selection order gives the smallest pair Γ*_k at and above which all held-out outcomes are inside;
            Γ̂ = the largest Γ*_k in that order.
  final     NIPPON and MSC14864 bounds at Γ̂; full bounds of the past problems at sel1.
Output: results/extensions/c/c_raw.json.
Run from the archive root (no step names = all steps in the order above):
  python3 -I code/extensions/c/c_twolevel.py [step ...]
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
sys.path[:0] = [paths.CODE_CAL, paths.CODE_AD, paths.CODE_PCSK9]
import numpy as np
from scipy.stats import chi2
import pk_lib
import s3_d_extended as D
from s3_c_hierarchical import pop_of, POPS
from dualbound import HierBound

NPZ = paths.PCSK9_POOL
NSUB = 30000
Z = 1.96
G0 = [1.0, 1.25, 1.5, 2.0, 3.0, 5.0]
GB = [1.0, 1.25, 1.5, 2.0, 3.0]
PAIRS = sorted(((g0, gb) for g0 in G0 for gb in GB), key=lambda p: (p[1], p[0]))     # order of the pair-selection rule
FOLDS = ["DFI11565", "CL-1003", "CHOICE I statin stratum", "CHOICE I no-statin stratum", "CHOICE II"]
CACHE = paths.ext("c", "cache", "c_cache.json")
RAW = paths.ext("c", "c_raw.json")
T0 = time.time()


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')} +{time.time() - T0:.0f}s] {msg}", flush=True)


def pk(p):
    return f"{p[0]:g},{p[1]:g}"


def lexkey(p):
    return (p[1], p[0])


class Cache:
    def __init__(self, path):
        self.path = path
        os.makedirs(os.path.dirname(path), exist_ok=True)
        self.d = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else {}

    def get(self, k):
        return self.d.get(k)

    def put(self, k, v):
        self.d[k] = v
        tmp = self.path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.d, f, ensure_ascii=False)
        os.replace(tmp, self.path)


CA = Cache(CACHE)


def judge(lo, hi, obs, se):
    if lo <= obs <= hi:
        return "inside"
    if not (obs + Z * se < lo or obs - Z * se > hi):
        return "compatible"
    return "incompatible"


class World:
    """One set of calibration data (a standardized residual matrix per population) with optional prediction targets."""

    def __init__(self, name, Gs, pops, s=None, targets=()):
        self.name, self.pops, self.s = name, pops, s
        self.H = HierBound(Gs)
        self.K = self.H.K
        self.npop = sum(g.shape[1] > 0 for g in self.H.G)
        self.targets = list(targets)

    def gof(self, p):
        k = f"gof|{self.name}|{pk(p)}"
        key = tuple(round(v, 12) for v in (0.0, p[0], 0.0, p[1]))
        v = CA.get(k)
        if v is None:
            t = time.time()
            val = float(self.H.gof_min(0.0, p[0], 0.0, p[1])["gof"])
            CA.put(k, dict(v=val, K=self.K, t=round(time.time() - t, 2)))
            log(f"Q_min {self.name} ({pk(p)}) = {val:.3f}, K={self.K}, {time.time() - t:.1f} s")
            return val
        if key not in self.H._gof:                       # on resume, put cached Q_min back into the solver to avoid recomputation
            self.H._gof[key] = dict(gof=v["v"])
        return v["v"]

    def side(self, tg, p, sense):
        k = f"bnd|{self.name}|{tg['label']}|{pk(p)}|{sense}"
        v = CA.get(k)
        if v is None:
            self.gof(p)
            t = time.time()
            r = self.H.extreme(tg["h"], tg.get("s", self.s), 0.0, p[0], 0.0, p[1], sense=sense, z=Z)
            CA.put(k, dict(v=float(r["val"]), t=round(time.time() - t, 2)))
            log(f"bound {self.name} {tg['label']} ({pk(p)}) {sense} = {r['val']:.3f}, {time.time() - t:.1f} s")
            return float(r["val"])
        return v["v"]

    def bounds(self, tg, p):
        return self.side(tg, p, "min"), self.side(tg, p, "max")


# ------------------------------------------------------------------ data
log("loading pool")
C = pk_lib.PKCohort(NPZ, NSUB)
ROWS = D.load_all(0)                       # original 6 trials + extended table; NIPPON as no statin
Q2 = [r for r in ROWS if r["interval"] == "Q2W" and r["endpoint"] == "trough"]
ARMS = pk_lib.load_arm_data()
HELD = [a for a in ARMS if a["interval"] == "Q4W"]
TROUGH7 = [a for a in ARMS if a["endpoint"] == "trough"]
CAL7 = [a for a in ARMS if a["interval"] == "Q2W" and a["endpoint"] == "trough"]
ALL18 = TROUGH7 + [a for a in ARMS if a["endpoint"] != "trough" and a["interval"] == "Q4W"]
assert len(Q2) == 25 and len(set(r["pop"] for r in Q2)) == 23
assert len(HELD) == 9 and len(CAL7) == 9 and len(ALL18) == 18


def lab_row(r):
    return f"{r['pop']}|{r['regimen']}|w{r['week']}|{r['endpoint']}"


def lab_arm(a):
    return f"{pop_of(a)}|{a['regimen']}|w{a['week']}|{a['endpoint']}"


def g_rows(rows, pops):
    return [np.column_stack([(D.vec(C, r) - r["y"]) / r["se"] for r in rows if r["pop"] == p])
            if any(r["pop"] == p for r in rows) else np.zeros((C.N, 0)) for p in pops]


def g_arms(arms, pops):
    col = lambda a: (C.endpoint(a["regimen"], a["week"], a["endpoint"]) - a["pct_change"]) / a["se"]
    return [np.column_stack([col(a) for a in arms if pop_of(a) == p]) if any(pop_of(a) == p for a in arms)
            else np.zeros((C.N, 0)) for p in pops]


def world_q2w(name, excl=()):
    rows = [r for r in Q2 if r["pop"] not in excl]
    pops = sorted(set(r["pop"] for r in rows))
    return World(name, g_rows(rows, pops), pops)


def world_new(name, target, excl=()):
    """target as a new trial without data, calibrated on all predose summaries (Q2W and Q4W) of the other populations (excluding excl)."""
    excl = set(excl) | {target}
    cal = [r for r in ROWS if r["pop"] not in excl and r["endpoint"] == "trough"]
    pops = sorted(set(r["pop"] for r in cal)) + [target]
    tg = [dict(label=lab_row(r), h=D.vec(C, r), obs=r["y"], se=r["se"])
          for r in ROWS if r["pop"] == target and r["interval"] == "Q4W"]
    return World(name, g_rows(cal, pops), pops, s=len(pops) - 1, targets=tg)


def world_l7(p):
    """As in Table E15: the original 7 populations; held-out population p is a new trial calibrated on all predose summaries of the others."""
    rows = [a for a in TROUGH7 if pop_of(a) != p]
    pops = [q for q in POPS if q != p] + [p]
    tg = [dict(label=lab_arm(a), h=C.endpoint(a["regimen"], a["week"], a["endpoint"]), obs=a["pct_change"], se=a["se"])
          for a in HELD if pop_of(a) == p]
    return World("L7|" + p, g_arms(rows, pops), pops, s=len(pops) - 1, targets=tg)


def select(W, full=False):
    """Select a pair in the order of the selection rule; full=True first evaluates all 30 pairs. Returns (pair or None, {pair: Q_min})."""
    thr = chi2.ppf(0.95, W.K)
    ev = {}
    if full:
        for p in PAIRS:
            ev[pk(p)] = W.gof(p)
    for gb in GB:                                           # evaluate the whole row for each ΓB so as not to rely on monotonicity
        passed = []
        for g0 in G0:
            v = ev[pk((g0, gb))] if pk((g0, gb)) in ev else W.gof((g0, gb))
            ev[pk((g0, gb))] = v
            if v <= thr:
                passed.append(g0)
        if passed:
            return (min(passed), gb), ev
    return None, ev


def neighbours(p):
    g0, gb = p
    i, j = G0.index(g0), GB.index(gb)
    out = [p]
    if i + 1 < len(G0):
        out.append((G0[i + 1], gb))
    if j + 1 < len(GB):
        out.append((g0, GB[j + 1]))
    if i + 1 < len(G0) and j + 1 < len(GB):
        out.append((G0[i + 1], GB[j + 1]))
    return out


# ------------------------------------------------------------------ steps
RES = json.load(open(RAW, encoding="utf-8")) if os.path.exists(RAW) else {}


def save_raw():
    tmp = RAW + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(RES, f, ensure_ascii=False, indent=1)
    os.replace(tmp, RAW)


def tgt_block(W, pairs):
    out = {}
    for p in pairs:
        items = []
        for tg in W.targets:
            lo, hi = W.bounds(tg, p)
            items.append(dict(label=tg["label"], obs=tg["obs"], se=tg["se"], lo=lo, hi=hi, width=hi - lo,
                              verdict=judge(lo, hi, tg["obs"], tg["se"])))
        out[pk(p)] = dict(Qmin=W.gof(p), K=W.K, q95=float(chi2.ppf(0.95, W.K)), items=items)
    return out


def st_grid23():
    W = world_q2w("Q2W23")
    sel, ev = select(W, full=True)
    RES["grid23"] = dict(K=W.K, npop=W.npop, q95=float(chi2.ppf(0.95, W.K)), sel=list(sel),
                         grid={k: dict(Q=v, P=float(chi2.sf(v, W.K))) for k, v in ev.items()})
    save_raw()
    log(f"grid23 done: selected {sel}")


def st_chk():
    """Independent check of the edges: at Γ0 = 1 the problem splits by trial (sum of per-trial Q_min at Γ = ΓB); at ΓB = 1 it is one common population (Γ = Γ0)."""
    from dualbound import DualBound
    pops = sorted(set(r["pop"] for r in Q2))
    Gs = g_rows(Q2, pops)
    out = {}
    for gb in GB:
        s = sum(float(DualBound(g).gof_min(0.0, gb)["gof"]) for g in Gs)
        out[f"1,{gb:g}"] = dict(check=s, hier=RES["grid23"]["grid"][pk((1.0, gb))]["Q"])
    Gall = np.column_stack(Gs)
    for g0 in G0:
        v = float(DualBound(Gall).gof_min(0.0, g0)["gof"])
        out[f"{g0:g},1"] = dict(check=v, hier=RES["grid23"]["grid"][pk((g0, 1.0))]["Q"])
    RES["chk"] = out
    save_raw()
    log("chk done: " + "; ".join(f"{k} {v['hier']:.2f}/{v['check']:.2f}" for k, v in out.items()))


def st_grid22xN():
    W = world_q2w("Q2W22xNIPPON", excl={"NIPPON"})
    sel, ev = select(W, full=True)
    RES["grid22xN"] = dict(K=W.K, npop=W.npop, q95=float(chi2.ppf(0.95, W.K)), sel=list(sel),
                           grid={k: dict(Q=v, P=float(chi2.sf(v, W.K))) for k, v in ev.items()})
    save_raw()
    log(f"grid22xN done: selected {sel}")


def st_new():
    sel1 = tuple(RES["grid23"]["sel"]); sel2 = tuple(RES["grid22xN"]["sel"])
    pairs = [(1.5, 1.5)] + [p for p in neighbours(sel1) if p != (1.5, 1.5)]
    Wn = world_new("NEW|NIPPON", "NIPPON", excl={"MSC14864"})
    assert Wn.K == 32 and Wn.npop == 22 and len(Wn.targets) == 2, (Wn.K, Wn.npop)
    RES["new_NIPPON"] = dict(K=Wn.K, npop=Wn.npop, pairs=tgt_block(Wn, pairs + ([sel2] if sel2 not in pairs else [])))
    save_raw()
    Wm = world_new("NEW|MSC14864", "MSC14864")
    assert Wm.K == 34 and Wm.npop == 23 and len(Wm.targets) == 1, (Wm.K, Wm.npop)
    RES["new_MSC"] = dict(K=Wm.K, npop=Wm.npop, pairs=tgt_block(Wm, pairs))
    save_raw()
    log("new done")


def st_l7fixed():
    sel1 = tuple(RES["grid23"]["sel"])
    out = {}
    for p in FOLDS:
        W = world_l7(p)
        prs = [sel1] + ([(1.5, 1.5)] if sel1 != (1.5, 1.5) else [])
        if p == "DFI11565":
            prs.append((2.0, 1.25))                       # recompute a value of Table E15 as a check
        out[p] = tgt_block(W, prs)
        out[p]["_K"] = W.K
    RES["l7fixed"] = out
    save_raw()
    log("l7fixed done")


def st_l7infold():
    out = {}
    for p in FOLDS:
        Ws = world_q2w("Q2W23x" + p, excl={p})
        sel, ev = select(Ws)
        W = world_l7(p)
        blk = tgt_block(W, [sel]) if sel is not None else {}
        out[p] = dict(sel=list(sel) if sel else None, K_sel=Ws.K, npop_sel=Ws.npop, q95_sel=float(chi2.ppf(0.95, Ws.K)),
                      evaluated={k: dict(Q=v, P=float(chi2.sf(v, Ws.K))) for k, v in ev.items()}, bounds=blk, K_l7=W.K)
        RES["l7infold"] = out
        save_raw()
        log(f"l7infold {p} done: selected {sel}")


def st_e13():
    sel1 = tuple(RES["grid23"]["sel"])
    Wc = World("E13cal", g_arms(CAL7, POPS), POPS,
               targets=[dict(label=lab_arm(a), h=C.endpoint(a["regimen"], a["week"], a["endpoint"]), obs=a["pct_change"],
                             se=a["se"], s=POPS.index(pop_of(a))) for a in HELD])
    Wa = World("E13all", g_arms(ALL18, POPS), POPS)
    assert Wc.K == 9 and Wa.K == 18
    blk = tgt_block(Wc, [sel1])
    qa = Wa.gof(sel1)
    RES["e13"] = dict(pair=list(sel1), cal=dict(Q=Wc.gof(sel1), P=float(chi2.sf(Wc.gof(sel1), 9))),
                      all=dict(Q=qa, P=float(chi2.sf(qa, 18))), bounds=blk)
    save_raw()
    log("e13 done")


def p22_worlds():
    return {p: world_new("P22|" + p, p, excl={"NIPPON", "MSC14864"}) for p in FOLDS}


def st_p22():
    Ws = p22_worlds()
    desc = PAIRS[::-1]
    alive = list(FOLDS)
    first_fail = {}
    for pr in desc:
        for p in list(alive):
            W = Ws[p]
            ok = True
            for tg in W.targets:
                hi = W.side(tg, pr, "max")
                if tg["obs"] > hi:
                    ok = False; break
                lo = W.side(tg, pr, "min")
                if tg["obs"] < lo:
                    ok = False; break
            if not ok:
                alive.remove(p); first_fail[p] = pr
                log(f"p22 {p}: first outside at ({pk(pr)})")
        if not alive:
            break
    gstar = {}
    for p in FOLDS:
        if p not in first_fail:
            gstar[p] = list(desc[-1])                      # even the smallest pair of the grid is inside
        else:
            i = desc.index(first_fail[p])
            gstar[p] = None if i == 0 else list(desc[i - 1])   # None means Γ* = ∞
    finite = [tuple(g) for g in gstar.values() if g is not None]
    ghat = None if len(finite) < len(FOLDS) else list(max(finite, key=lexkey))
    RES["p22"] = dict(K={p: Ws[p].K for p in FOLDS}, npop={p: Ws[p].npop for p in FOLDS},
                      first_fail={p: list(v) for p, v in first_fail.items()}, gstar=gstar, ghat=ghat,
                      order=[pk(p) for p in PAIRS])
    save_raw()
    log(f"p22 done: Γ* = {gstar}, Γ̂ = {ghat}")


def st_final():
    sel1 = tuple(RES["grid23"]["sel"])
    ghat = RES["p22"]["ghat"]
    Ws = p22_worlds()
    prs = [sel1] + ([tuple(ghat)] if ghat is not None and tuple(ghat) != sel1 else [])
    RES["p22_bounds"] = {p: tgt_block(Ws[p], prs) for p in FOLDS}
    save_raw()
    if ghat is not None:
        g = tuple(ghat)
        Wn = world_new("NEW|NIPPON", "NIPPON", excl={"MSC14864"})
        Wm = world_new("NEW|MSC14864", "MSC14864")
        RES["new_NIPPON"]["pairs"].update(tgt_block(Wn, [g]))
        RES["new_MSC"]["pairs"].update(tgt_block(Wm, [g]))
    RES["done"] = True
    RES["elapsed_s_last_run"] = round(time.time() - T0)
    save_raw()
    log("final done. All done")


STAGES = dict(grid23=st_grid23, chk=st_chk, grid22xN=st_grid22xN, new=st_new, l7fixed=st_l7fixed, l7infold=st_l7infold, e13=st_e13,
              p22=st_p22, final=st_final)

if __name__ == "__main__":
    todo = sys.argv[1:] or list(STAGES)
    RES.setdefault("meta", dict(N=C.N, z=Z, G0=G0, GB=GB, order="lexicographic (ΓB, then Γ0)", pool=os.path.basename(NPZ),
                                script="c_twolevel.py"))
    for s in todo:
        log(f"start {s}")
        STAGES[s]()
