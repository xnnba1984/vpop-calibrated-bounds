#!/usr/bin/env python3
"""B3, B4: additional checks on the atopic dermatitis model.

B4a  Check with HiGHS the two rows reported infeasible at Γ = 1.5 on the 30,000-patient pool
     (whole-population EASI-75 of dupilumab+OX40L, and EASI-75 among dupilumab non-responders),
     with Γ = 1.25 and 2 for comparison; Γ = 1.5 is also re-solved by the interior-point method.
B3a  Leave one drug out (wide mode, clean hold-out) at Γ = 1.1, 1.25, 1.5, to be combined with
     the Γ >= 2 results of E2b; Γ* and the leave-one-out Γ̂ are found under both the
     "point estimate inside" and the "compatible" criteria.
B3b  Strict fit: tolerance equal to the published population's own residual, without the
     0.25 SE floor (100,000-patient pool); bounds on the headline result (EASI-75 of IL-13 + IL-22
     among dupilumab non-responders) at Γ = 1.25, 1.5, 2, 3. The fixed tolerance table stores the
     0.25 floor in half_E, so the task's floor parameter has no effect; the tolerances are
     rewritten in the worker processes instead.
B4b  Redo the 200 random restarts on the 100,000-patient pool (Γ = 2, scheme E) and recompute the
     headline bounds on the same pool, so the two are on the same footing.
Resumable: each part writes its own JSON when done and is skipped on restart; within a part,
bounds_runner's partial file resumes the work. Inputs: pools/ad_qsp/cohort_pub_n100000_s1.npz
and pools/ad_qsp/cohort_pubwide_<TAG>_n100000_s1.npz. Outputs in results/checks/.

Run from the archive root (B4a single-threaded; VPOP_PROCS sets the number of processes):
  python3 -I code/checks/b34_ad_checks.py b4a
  python3 -I code/checks/b34_ad_checks.py b3a b3b b4b
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))  # archive code/ folder
import paths  # noqa: E402
sys.path.insert(0, paths.CODE_AD)
OUTD = Path(paths.RES_CHECKS)
import numpy as np
import bounds_runner as br
import vpop

CACHE = Path(paths.POOL_AD)
PUB = str(CACHE / "cohort_pub_n100000_s1.npz")
CSET = ("E", 1.96, 0.25, None, 0)
HEAD = ("cond", "IL13+IL22", 24, "dupilumab", 24)
HEAD_POP = ("pop", "IL13+IL22", 24, "r75")
FOLDS = {"dupilumab": (24, "IL4"), "lebrikizumab": (16, "IL13"), "tralokinumab": (16, "IL13"), "nemolizumab": (16, "IL31"),
         "tezepelumab": (16, "TSLP"), "GBR830": (12, "OX40L"), "fezakinumab": (20, "IL22"), "secukinumab": (16, "IL17"), "rIFNg": (12, "IFNg")}
PROCS = int(os.environ.get("VPOP_PROCS", "5"))
t0 = time.time()


def log(msg):
    print(f"[{time.time() - t0:7.0f} s] {msg}", flush=True)


def done(name):
    return (OUTD / name).exists()


def dump(name, obj):
    (OUTD / name).write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=float), encoding="utf-8")


# ---------------------------------------------------------------- B4a: HiGHS check
def highs_linear(A, lo, hi, c, gamma, sense):
    """Extreme of c'w subject to w >= 0, sum w = 1, N w_i <= gamma, lo <= A w <= hi (HiGHS). Returns (value, weights, status)."""
    import scipy.sparse as sp
    from scipy.optimize import linprog
    K, N = A.shape
    sgn = -1.0 if sense == "max" else 1.0
    I = sp.identity(K, format="csr")
    A_eq = sp.vstack([sp.hstack([sp.csr_matrix(A), -I]), sp.hstack([sp.csr_matrix(np.ones((1, N))), sp.csr_matrix((1, K))])], format="csc")
    r = linprog(np.concatenate([sgn * c, np.zeros(K)]), A_eq=A_eq, b_eq=np.concatenate([np.zeros(K), [1.0]]),
                bounds=[(0, gamma / N)] * N + list(zip(lo, hi)), method="highs")
    if r.status != 0:
        return None, None, r.status
    return sgn * r.fun, r.x[:N], r.status


def highs_extreme(A, lo, hi, num, den, gamma, sense, rho0=None):
    """Linear targets are solved directly; ratio targets num'w / den'w by Dinkelbach iteration, each step solving for the extreme of (num - rho den)'w."""
    if den is None:
        v, _, st = highs_linear(A, lo, hi, num, gamma, sense)
        return v, st, 1
    v, w, st = highs_linear(A, lo, hi, np.zeros_like(num), gamma, "max")      # any feasible point
    if v is None:
        return None, st, 0
    rho = float(num @ w) / float(den @ w) if rho0 is None else float(rho0)
    for k in range(1, 30):
        val, w, st = highs_linear(A, lo, hi, num - rho * den, gamma, sense)
        if val is None:
            return None, st, k
        new = float(num @ w) / float(den @ w)
        if abs(new - rho) < 1e-9 * max(1.0, abs(new)) or abs(val) < 1e-12:
            return new, st, k
        rho = new
    return rho, st, k


def part_b4a():
    if done("b4a_highs.json"):
        return
    log("B4a: HiGHS check started (30,000-patient pool)")
    part = OUTD / "b4a_highs.partial.json"
    out = json.loads(part.read_text(encoding="utf-8")) if part.exists() else {}
    br._init(PUB, 30000)
    S, labels = br._solver(CSET)
    A, lo, hi = np.asarray(S.A), np.asarray(S.lo, dtype=float), np.asarray(S.hi, dtype=float)
    for tg in (("pop", "dupilumab+OX40L", 24, "r75"), ("cond", "dupilumab+OX40L", 24, "dupilumab", 24), HEAD):
        num, den = br._vec(tg)
        num = np.asarray(num, float); den = None if den is None else np.asarray(den, float)
        for g in (1.25, 1.5, 2.0):
            for sense in ("min", "max"):
                key = f"{json.dumps(tg, ensure_ascii=False)}|{g}|{sense}"
                if key in out:
                    continue
                ipm = None
                if g == 1.5 or den is not None:
                    r = S.extreme(num, g, sense) if den is None else S.ratio_extreme(num, den, g, sense)
                    ipm = dict(val=None if not r.get("feasible", True) else float(r["val"]), feasible=bool(r.get("feasible", True)), status=str(r.get("status")))
                rho0 = ipm["val"] if (ipm and ipm["val"] is not None and den is not None) else None
                v, st, iters = highs_extreme(A, lo, hi, num, den, g, sense, rho0=rho0)
                out[key] = dict(target=tg, gamma=g, sense=sense, highs=v, highs_status=int(st), iters=iters, ipm_rerun=ipm)
                part.write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
                log(f"  {tg[1]} {tg[0]} Γ={g} {sense}: HiGHS {v} (status {st}, {iters} steps)" + (f"; interior-point re-solve {ipm}" if ipm else ""))
    br._G.clear()
    dump("b4a_highs.json", out)
    part.unlink()


# ---------------------------------------------------------------- B3a: leave one drug out at small Γ
def part_b3a():
    if done("b3a_lodo_small.json"):
        return
    log("B3a: leave-one-drug-out at Γ = 1.1, 1.25, 1.5 started")
    allres = []
    by_tag = {}
    for drug, (wk, tag) in FOLDS.items():
        by_tag.setdefault(tag, []).append(drug)
    for tag, drugs in by_tag.items():
        cpath = str(CACHE / f"cohort_pubwide_{tag}_n100000_s1.npz")
        fj = OUTD / f"b3a_{tag}.json"
        if fj.exists():
            allres.extend(json.loads(fj.read_text(encoding="utf-8")))
            continue
        tasks = [dict(cset=("E", 1.96, 0.25, d, 0), gamma=g, target=("pop", d, FOLDS[d][0], typ), sense=s, fold=d)
                 for d in drugs for g in (1.1, 1.25, 1.5) for typ in ("easi", "r75") for s in ("min", "max")]
        res = br.run_tasks(cpath, tasks, procs=PROCS, n_sub=30000, log=sys.stdout, partial=str(OUTD / f"b3a_{tag}.partial.jsonl"))
        dump(fj.name, res)
        allres.extend(res)
        log(f"  {tag} ({', '.join(drugs)}) done")
    dump("b3a_lodo_small.json", allres)


# ---------------------------------------------------------------- B3b: strict fit (tolerances rewritten in the workers)
def _init_strict(cohort_path, n_sub):
    br._init(cohort_path, n_sub)
    for t in br._G["T"]:
        t["half_E"] = abs(t["pub_ref"] - t["m"]) / t["se"]


def run_strict(tasks, partial):
    from multiprocessing import get_context
    os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"; os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
    done_rows = {}
    if os.path.exists(partial):
        for line in open(partial, encoding="utf-8"):
            try:
                r = json.loads(line)
                done_rows[json.dumps([r["gamma"], r["target"], r["sense"]])] = r
            except ValueError:
                pass
    todo = [dict(t, _i=i) for i, t in enumerate(tasks) if json.dumps([t["gamma"], list(t["target"]), t["sense"]]) not in done_rows]
    res = {json.dumps([t["gamma"], list(t["target"]), t["sense"]]): done_rows.get(json.dumps([t["gamma"], list(t["target"]), t["sense"]])) for t in tasks}
    if todo:
        with get_context("spawn").Pool(min(PROCS, len(todo)), initializer=_init_strict, initargs=(PUB, None)) as pool, open(partial, "a", encoding="utf-8") as fh:
            for r in pool.imap_unordered(br._run, todo, chunksize=1):
                r.pop("_i", None)
                fh.write(json.dumps(r, ensure_ascii=False) + "\n"); fh.flush()
                res[json.dumps([r["gamma"], list(r["target"]), r["sense"]])] = r
                log(f"  strict fit Γ={r['gamma']} {r['target'][0]} {r['sense']}: {r['val']} ({r['sec']} s)")
    return list(res.values())


def part_b3b():
    if done("b3b_strict.json"):
        return
    log("B3b: strict fit started (100,000-patient pool)")
    cs = ("E", 1.96, 0.0, None, 0)            # floor 0 is only a marker; the actual tolerances are rewritten in _init_strict
    tasks = [dict(cset=cs, gamma=g, target=tg, sense=s) for g in (1.25, 1.5, 2.0, 3.0) for tg in (HEAD_POP, HEAD) for s in ("min", "max")]
    tasks.sort(key=lambda t: 1 if t["target"][0] == "cond" else 0)
    res = run_strict(tasks, str(OUTD / "b3b_strict.partial.jsonl"))
    # whether the published population (equal weights) itself satisfies all constraints under the strict tolerances
    br._init(PUB, None)
    T = br._G["T"]
    G = np.column_stack([(t["g"] - t["m"]) / t["se"] for t in T])
    half = np.array([abs(t["pub_ref"] - t["m"]) / t["se"] for t in T])
    viol = np.abs(G.mean(0)) - half
    br._G.clear()
    dump("b3b_strict.json", dict(rows=res, uniform_max_violation=float(viol.max()), n_zero_half=int((half < 1e-9).sum()),
                                 half_min=float(half.min()), half_median=float(np.median(half))))


# ---------------------------------------------------------------- B4b: 200 random restarts on the 100,000-patient pool
def part_b4b():
    if done("b4b_restarts_100k.json"):
        return
    log("B4b: random restarts on the 100,000-patient pool started")
    tasks = [dict(cset=CSET, gamma=2.0, target=HEAD, sense=s, role="bound") for s in ("min", "max")]
    tasks += [dict(cset=CSET, gamma=2.0, target=HEAD_POP, sense=s, role="bound") for s in ("min", "max")]
    tasks += [dict(cset=CSET, gamma=2.0, target=("rand", seed), sense="max", evals=[HEAD, HEAD_POP], role="rand") for seed in range(200)]
    res = br.run_tasks(PUB, tasks, procs=PROCS, n_sub=None, log=sys.stdout, partial=str(OUTD / "b4b_restarts.partial.jsonl"))
    dump("b4b_restarts_100k.json", res)


if __name__ == "__main__":
    parts = sys.argv[1:] or ["b4a", "b3a", "b3b", "b4b"]
    for name in parts:
        {"b4a": part_b4a, "b3a": part_b3a, "b3b": part_b3b, "b4b": part_b4b}[name]()
    log("all done: " + " ".join(parts))
