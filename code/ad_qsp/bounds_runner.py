# -*- coding: utf-8 -*-
"""
Compute a batch of sharp-bound tasks in parallel (library module used by the
e2*/e4a/e8 scripts and by code/checks).

A task is a dict:
  cset    constraint set, tuple (scheme, z, floor_frac, leave_out, min_week)
            scheme     'E': every target fitted no worse than the published population;
                       'S': sampling error, |residual| <= z*se
            leave_out  name of a held-out intervention (none of its targets enter), or None
            min_week   use only efficacy targets at or after this week (0 = all)
  gamma   upper limit on the density ratio
  target  prediction target:
            ('pop', scen, week, type)                 whole population; type 'r75'/'r50'/'r90' is a
                                                      response rate, 'imp' mean %improved EASI, 'easi' mean EASI
            ('cond', scen, week, cond_scen, cond_week)
                                                      EASI-75 rate under scen among patients who do not
                                                      reach EASI-75 under cond_scen at cond_week
            ('cal', label)                            a calibration target itself (for hold-out checks)
            ('popdiff', scenA, scenB, week, type)     difference between two scenarios (same patients)
            ('rand', seed)                            random linear target (to generate alternative populations)
  extras  optional list of added constraints [(target, lower, upper), ...], used to assess
          the value of one more data item
  sense   'min' or 'max'
Each worker loads the cohort once; linear algebra libraries run single-threaded
(with many processes, multithreading slows them down).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

_G = {}


def _init(cohort_path, n_sub):
    import numpy as np
    import vpop
    C = vpop.Cohort(cohort_path)
    if n_sub and n_sub < C.N:
        C.subset(np.arange(n_sub))          # first n_sub patients (the cohort is an i.i.d. sample)
    T = vpop.build_targets(C, fixed=vpop.load_tolerance_table())     # standard errors and tolerances from the fixed table, independent of the cohort
    _G.update(C=C, T=T, idx=None, solvers={}, np=np, vpop=vpop)


def _solver(cset, extras=()):
    from ipmlp import IPMBound
    key = (cset, extras)
    if key in _G["solvers"]:
        return _G["solvers"][key]
    scheme, z, floor_frac, leave_out, min_week = cset
    T = _G["T"]; vpop = _G["vpop"]; idx = _G["idx"]

    def select(t):
        if leave_out is not None and t["group"] == leave_out:
            return False
        if t["group"] != "baseline" and t.get("week", 99) < min_week:
            return False
        return True
    G, lo, hi, sel = vpop.constraint_matrix(T, scheme, z=z, floor_frac=floor_frac, select=select)
    if idx is not None:
        G = G[idx]
    labels = [t["label"] for t in sel]
    np = _G["np"]
    cols, los, his = [G], [lo], [hi]
    for (tg, a, b) in extras:
        num, den = _vec(tuple(tg))
        if den is None:
            cols.append(num[:, None]); los.append([a]); his.append([b]); labels.append("extra:" + str(tg))
        else:
            # a <= E[num]/E[den] <= b  <=>  E[num - a*den] >= 0 and E[num - b*den] <= 0
            cols.append((num - a * den)[:, None]); los.append([0.0]); his.append([1e6]); labels.append("extra lower:" + str(tg))
            cols.append((num - b * den)[:, None]); los.append([-1e6]); his.append([0.0]); labels.append("extra upper:" + str(tg))
    G = np.hstack(cols); lo = np.concatenate([np.asarray(v, dtype=float) for v in los]); hi = np.concatenate([np.asarray(v, dtype=float) for v in his])
    S = IPMBound(G.T, lo, hi)
    _G["solvers"][key] = (S, labels)
    if len(_G["solvers"]) > 6:                       # limit memory: keep only the most recent solvers
        _G["solvers"].pop(next(iter(_G["solvers"])))
    return S, labels


def _vec(target):
    C = _G["C"]; np = _G["np"]; idx = _G["idx"]
    kind = target[0]
    if kind == "pop":
        _, scen, week, typ = target
        if typ == "imp":
            v = C.imp(scen, week)
        elif typ == "easi":
            v = C.easi(scen, week)
        else:
            thr = {"r75": 75.0, "r50": 50.0, "r90": 90.0}[typ]
            v = 100.0 * C.resp(scen, week, thr)
        return (v if idx is None else v[idx]), None
    if kind == "popdiff":
        # difference of two scenarios at the same week: ('popdiff', scenA, scenB, week, type), e.g. added response of a combination over a single drug
        _, sa, sb, week, typ = target
        if typ == "imp":
            v = C.imp(sa, week) - C.imp(sb, week)
        else:
            thr = {"r75": 75.0, "r50": 50.0, "r90": 90.0}[typ]
            v = 100.0 * (C.resp(sa, week, thr) - C.resp(sb, week, thr))
        return v, None
    if kind == "cond":
        _, scen, week, cscen, cweek = target
        nr = 1.0 - C.resp(cscen, cweek)
        num = 100.0 * C.resp(scen, week) * nr
        if idx is not None:
            num = num[idx]; nr = nr[idx]
        return num, nr
    if kind == "cal":
        t = [t for t in _G["T"] if t["label"] == target[1]][0]
        v = t["g"]
        return (v if idx is None else v[idx]), None
    if kind == "rand":
        # random linear target: random linear combination of standardized log parameters (mimics alternative virtual populations from random restarts)
        _, seed = target
        rng = np.random.default_rng(int(seed))
        Z = (C.logX - C.logX.mean(0)) / np.maximum(C.logX.std(0), 1e-12)
        return Z @ rng.standard_normal(Z.shape[1]), None
    raise ValueError(target)


def _evaluate(w, target):
    """Value of a prediction target under the given weights."""
    np = _G["np"]
    num, den = _vec(tuple(target))
    if den is None:
        return float(num @ w)
    return float(num @ w) / float(den @ w)


def _run(task):
    np = _G["np"]
    t0 = time.time()
    extras = tuple((tuple(e[0]), float(e[1]), float(e[2])) for e in task.get("extras", ()))
    S, labels = _solver(tuple(task["cset"]), extras)
    num, den = _vec(tuple(task["target"]))
    val_dual = None
    kw = {}
    if task.get("two_sided"):                 # two-sided constraint: 1/gamma <= N w_i <= gamma
        kw["omin"] = 1.0 / task["gamma"]
    if den is None:
        r = S.extreme(num, task["gamma"], task["sense"], **kw)
        val = r["val"]; val_dual = r["val_dual"]
        info = dict(kind="linear", iters=r["iters"], status=r["status"], slack=r["slack"], gap=r["gap"], pres=r["pres"])
        y = r["y"]
        if task.get("want_se") and r["feasible"]:
            # Simulation standard error of the bound (the cohort is a finite sample from P0), from the
            # influence function given by the dual solution:
            #   upper bound = min_{eta,lam} eta + sigma_C(lam) + Gamma * E0[(h - eta - lam'g)_+]
            # At the optimal dual solution, the asymptotic sd of N^{1/2}(estimate - truth) is Gamma * sd0[(h - eta - lam'g)_+]
            sign = 1.0 if task["sense"] == "max" else -1.0
            resid = sign * num - (S.A.T @ (sign * r["y"])) - sign * r["y0"]
            gam = task["gamma"]
            if gam is not None and np.isfinite(gam):
                # two-sided weights lie in [1/gam, gam]: influence function gam*(resid)_+ - (1/gam)*(resid)_-
                lo_w = (1.0 / gam) if task.get("two_sided") else 0.0
                infl = gam * np.maximum(resid, 0.0) - lo_w * np.maximum(-resid, 0.0)
                info["sim_se"] = float(infl.std(ddof=1) / np.sqrt(len(infl)))
    else:
        r = S.ratio_extreme(num, den, task["gamma"], task["sense"], **kw)
        val = r["val"]
        info = dict(kind="ratio", iters=r.get("iters"), status=r.get("status"), den=r.get("den"), gap=r.get("gap"))
        y = r.get("y")
    fin = lambda v: None if (v is None or not np.isfinite(v)) else float(v)
    out = dict(task)
    out.update(val=fin(val), val_dual=fin(val_dual), info=info, sec=round(time.time() - t0, 1))
    if task.get("evals") and r.get("w") is not None and (r.get("feasible", True)):
        out["evals"] = [_evaluate(r["w"], tg) for tg in task["evals"]]
        w = r["w"]
        out["ess_frac"] = float(1.0 / (len(w) * np.sum(w ** 2)))
    if task.get("want_duals") and y is not None:
        # constraints with the largest shadow prices
        order = np.argsort(-np.abs(y))[:15]
        out["top_duals"] = [(labels[i], float(y[i]), float(S.hi[i] - S.lo[i]) / 2) for i in order]
        # contribution of each constraint to the bound = |shadow price| * tolerance half-width (standardized units), summed by drug
        contrib = np.abs(y) * (S.hi - S.lo) / 2
        grp = {}
        for i, lab in enumerate(labels):
            g_ = lab.split(":")[1].split("@")[0] if ":" in lab else lab
            if lab.startswith("baseline"):
                g_ = "baseline"
            grp[g_] = grp.get(g_, 0.0) + float(contrib[i])
        out["dual_contrib_by_group"] = grp
    return out


def run_tasks(cohort_path, tasks, procs=14, n_sub=None, log=None, partial=None):
    """Run the tasks in parallel; return the results in task order."""
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
    # leave CPU for other work: at most VPOP_PROCS processes (default 8), run at low priority
    procs = max(1, min(procs, int(os.environ.get("VPOP_PROCS", "8"))))
    try:
        os.nice(max(0, 15 - os.nice(0)))
    except OSError:
        pass
    from multiprocessing import get_context
    ctx = get_context("spawn")
    t0 = time.time()
    res = [None] * len(tasks)
    # ---- Resume: if a previous run was interrupted, the partial file holds finished results, which are skipped.
    #      The partial file is deleted after a complete run, so it exists only after an interruption.
    #      Set VPOP_FRESH=1 to start from scratch.
    key_of = lambda t: json.dumps([t.get(k) for k in ("cset", "gamma", "target", "sense", "two_sided", "extras", "config", "fold", "role", "evals")],
                                  ensure_ascii=False, sort_keys=True, default=list)
    n_resumed = 0
    if partial and os.path.exists(partial) and os.environ.get("VPOP_FRESH") != "1":
        done = {}
        for line in open(partial, encoding="utf-8"):
            try:
                r = json.loads(line)
            except ValueError:
                continue                              # an interruption may leave a half-written line
            done[key_of(r)] = r
        for i, t in enumerate(tasks):
            k = key_of(t)
            if k in done:
                res[i] = done[k]; n_resumed += 1
        if log and n_resumed:
            print(f"  resume: {n_resumed} tasks finished in the previous run, skipped", file=log, flush=True)
    elif partial and os.path.exists(partial):
        os.remove(partial)
    indexed = [dict(t, _i=i) for i, t in enumerate(tasks) if res[i] is None]
    part = open(partial, "a", encoding="utf-8") if partial else None
    if indexed:
        with ctx.Pool(procs, initializer=_init, initargs=(cohort_path, n_sub)) as pool:
            for k, r in enumerate(pool.imap_unordered(_run, indexed, chunksize=1)):
                i = r.pop("_i")
                res[i] = r
                if part:                                  # write each result at once so nothing is lost on interruption
                    part.write(json.dumps(r, ensure_ascii=False) + "\n"); part.flush(); os.fsync(part.fileno())
                if log and ((k + 1) % max(1, len(indexed) // 20) == 0 or k + 1 == len(indexed)):
                    print(f"  done {k + 1 + n_resumed}/{len(tasks)}, {time.time() - t0:.0f} s", file=log, flush=True)
    if part:
        part.close()
        os.remove(partial)                            # all done: the caller writes the results; the partial file is no longer needed
    return res


def save_jsonl(path, rows):
    with open(path, "w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")
