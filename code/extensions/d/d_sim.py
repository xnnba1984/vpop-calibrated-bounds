# -*- coding: utf-8 -*-
"""
Additional analysis d: focused extensions of the calibration simulation.

Base setting = scenario S1 (random directions) of the original calibration simulation: reference population =
first 20,000 patients of pools/pcsk9/pcsk9_pub_n100000_s1.npz; each trial has three Q2W arms (50, 100, 150 mg,
with statin, week 12 predose) and one 300 mg Q4W arm, 30 patients per arm; 6 trials per replicate, each in turn
the new problem (K = 5); LR form z = 1.96; Γ grid 1, 1.25, 1.5, 2, 2.5, 3, 4, 5, 7, 10, 20; inside criterion;
fallback to the Γ = 20 bound when no grid value qualifies. Error band = single-population point prediction ±
the largest |observed estimate − point prediction| over the K past problems. Base-setting records are read from
results/calibration/s3_a_partial.jsonl (S1, 200 replicates), not recomputed.
Four variants, each changing one thing:
  v1 non-exchangeable: past problems stay 300 mg Q4W (week 12); the new problem is the farther 600 mg Q12W
     (week 24). Reuses the 200 base replicates (regenerated from the same seeds and checked against the
     records) and draws one 30-patient Q12W arm per trial from an independent stream.
  v2 structural error: truths come from the model with the Hill coefficient γ multiplied by 0.8; bounds and
     the single population still use the reference-model pool. Same seeds as the base setting.
  v3 K = 2, 5, 10, 20: 22 trials per replicate, split into 7 disjoint groups of 3, 3 of 6, 2 of 11, or 1 of 21.
  v4 100 patients per arm.
Results are appended to results/extensions/d/cache/v*.jsonl; rerunning the same command resumes.
Run from the archive root (replicates for v1, v2, v3, v4; "time" only reports timings):
  python3 -I code/extensions/d/d_sim.py 200 200 100 200
  python3 -I code/extensions/d/d_sim.py time
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ["NUMBA_CACHE_DIR"] = os.path.join(HERE, "numba_cache")
import sys, json, time
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
sys.path[:0] = [HERE, paths.CODE_CAL, paths.CODE_AD, paths.CODE_PCSK9]
import numpy as np
import pk_lib
import s3_a_conformal_sim as A                   # read only: its constants and trial_weights (same random-number order as the original analysis)
from dualbound import DualBound
from ipmlp import IPMBound

NPZ = paths.PCSK9_POOL
BASE = os.path.join(paths.RES_CAL, "s3_a_partial.jsonl")
CACHE = paths.ext("d", "cache")
GRID, Z, N_A = A.GRID, A.Z, A.N_A
FAR = ("600mg_Q12W_statin", 24)
HILL = 0.8
N_V3 = 22
T0 = time.time()


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')} +{time.time() - T0:.0f}s] {msg}", flush=True)


# ------------------------------------------------------------------ data (as in s3_a_conformal_sim._init, without the S3 populations)
C = pk_lib.PKCohort(NPZ, N_A)
Y = np.column_stack([C.pct(r, 12) for r in A.CAL])
H4 = C.pct(*A.TGT)
H12 = C.pct(*FAR)
X = (C.P - C.P.mean(0)) / C.P.std(0)
A._W.update(Y=Y, h=H4, X=X)


def struct_arrays():
    """Three Q2W arms and 300 mg Q4W (week 12) for the same 20,000 virtual patients under the model with 0.8 times the Hill coefficient. Saved to disk for resuming."""
    path = os.path.join(CACHE, "struct_hill08.npz")
    if os.path.exists(path):
        z = np.load(path)
        return z["Yp"], z["hp"], json.loads(str(z["meta"]))
    import pcsk9_model as pm                    # the PCSK9 model (numba cache written to this folder)
    regs = np.array([[50, 14, 1], [100, 14, 1], [150, 14, 1], [300, 28, 1]], dtype=np.float64)
    P = C.P.copy()
    t = time.time()
    L0, _, _ = pm.simulate_cohort(P, regs, 12, 0.1, pm.pack_theta(), pm.MW_KDA)
    t_ref = time.time() - t
    th = dict(pm.TH); th["gamma"] = th["gamma"] * HILL
    L1, _, _ = pm.simulate_cohort(P, regs, 12, 0.1, pm.pack_theta(th), pm.MW_KDA)
    y0 = 100.0 * (L0[:, :, 12].astype(np.float64) - 1.0)
    y1 = 100.0 * (L1[:, :, 12].astype(np.float64) - 1.0)
    chk = float(np.max(np.abs(y0[:, :3] - Y))), float(np.max(np.abs(y0[:, 3] - H4)))
    # Modified-model outcome = reference outcome in the pool + difference of the two re-simulations. If the
    # re-simulation matches the pool (chk = 0) this is y1 itself; otherwise only the structural change is carried
    # over and numerical differences are not counted as structural error.
    Yp = Y + (y1[:, :3] - y0[:, :3])
    hp = H4 + (y1[:, 3] - y0[:, 3])
    meta = dict(hill_factor=HILL, gamma_ref=pm.TH["gamma"], gamma_new=th["gamma"], max_abs_diff_ref_resim_Q2W=chk[0],
                max_abs_diff_ref_resim_target=chk[1], sim_seconds_ref=round(t_ref, 1),
                ref_means=[float(v) for v in Y.mean(0)] + [float(H4.mean())], new_means=[float(v) for v in Yp.mean(0)] + [float(hp.mean())])
    np.savez_compressed(path, Yp=Yp, hp=hp, meta=json.dumps(meta))
    log(f"structural-error model simulated: {meta}")
    return Yp, hp, meta


def bounds_at(D, h, gammas):
    out = {}
    for gam in gammas:
        if gam <= 1.0:
            v = float(h.mean()); out[str(gam)] = [v, v]
        else:
            out[str(gam)] = [float(D.extreme(h, 0.0, gam, "min", z=Z)["val"]), float(D.extreme(h, 0.0, gam, "max", z=Z)["val"])]
    return out


def first_ok(flags):
    gs = np.inf
    for k in range(len(GRID) - 1, -1, -1):
        if flags[k]:
            gs = GRID[k]
        else:
            break
    return gs


def single_w(G):
    S = IPMBound(G.T, np.full(G.shape[1], -1.96), np.full(G.shape[1], 1.96))
    r0 = S.closest_to_reference(gamma=np.inf, rho=1.0)
    return r0["w"] if r0["feasible"] else None


def draw_trial(rng, n_arm, Ysrc, hsrc):
    """Same random-number order as s3_a_conformal_sim.one_rep: true population first, then the three Q2W arms, then the Q4W arm."""
    w, g = A.trial_weights(rng, 0)
    m = np.empty(3); se = np.empty(3)
    for j in range(3):
        x = Ysrc[rng.choice(N_A, size=n_arm, p=w), j]
        m[j] = x.mean(); se[j] = x.std(ddof=1) / np.sqrt(n_arm)
    xt = hsrc[rng.choice(N_A, size=n_arm, p=w)]
    return w, g, m, se, float(xt.mean()), float(xt.std(ddof=1) / np.sqrt(n_arm))


def full_trial(rng, n_arm, Ysrc, hsrc):
    """Full record of one trial: bounds on the Γ grid (reference-model pool), Γ* (inside / compatible), single-population point prediction, truth and observed estimate."""
    w, g, m, se, obs, se_t = draw_trial(rng, n_arm, Ysrc, hsrc)
    G = (Y - m) / se
    D = DualBound(G)
    bnd = bounds_at(D, H4, GRID)
    jj = [A.judge(*bnd[str(gm)], obs, se_t) for gm in GRID]
    w0 = single_w(G)
    return dict(gtrue=g, truth=float(hsrc @ w), obs=obs, se=se_t, bnd=bnd, gstar_in=first_ok([j[0] for j in jj]),
                gstar=first_ok([j[1] for j in jj]), single=float(H4 @ w0) if w0 is not None else None)


# ------------------------------------------------------------------ one replicate of each variant
BASE_ROWS = None


def base_rows():
    global BASE_ROWS
    if BASE_ROWS is None:
        BASE_ROWS = {}
        for line in open(BASE, encoding="utf-8"):
            r = json.loads(line)
            if r["scen"] == 0:
                BASE_ROWS[r["rep"]] = r
    return BASE_ROWS


def seed_base(rep):
    return 7_000_001 * 0 + 13 * rep + 5             # same as S1 of the original analysis


def rep_v1(rep):
    b = base_rows()[rep]["trials"]
    rng = np.random.default_rng(seed_base(rep))
    gst = [t["gstar_in"] for t in b]
    out = []
    for t in range(len(b)):
        w, g, m, se, obs, se_t = draw_trial(rng, A.N_ARM, Y, H4)
        assert abs(obs - b[t]["obs"]) < 1e-9 and abs(se_t - b[t]["se"]) < 1e-9 and abs(float(H4 @ w) - b[t]["truth"]) < 1e-9, (rep, t)
        r12 = np.random.default_rng([seed_base(rep), t, 1212])
        x12 = H12[r12.choice(N_A, size=A.N_ARM, p=w)]
        ghat = max(gst[k] for k in range(len(b)) if k != t)
        gam = ghat if np.isfinite(ghat) else GRID[-1]
        G = (Y - m) / se
        bnd = bounds_at(DualBound(G), H12, [gam])
        w0 = single_w(G)
        s4 = float(H4 @ w0) if w0 is not None else None
        assert s4 is None or b[t]["single"] is None or abs(s4 - b[t]["single"]) < 1e-6, (rep, t, s4, b[t]["single"])
        out.append(dict(truth12=float(H12 @ w), obs12=float(x12.mean()), se12=float(x12.std(ddof=1) / np.sqrt(A.N_ARM)),
                        ghat=ghat, bnd12=bnd[str(gam)], single12=float(H12 @ w0) if w0 is not None else None, single4=s4))
    return dict(rep=rep, seed=seed_base(rep), trials=out)


STRUCT = None


def rep_v2(rep):
    global STRUCT
    if STRUCT is None:
        STRUCT = struct_arrays()
    Yp, hp, _ = STRUCT
    rng = np.random.default_rng(seed_base(rep))
    return dict(rep=rep, seed=seed_base(rep), trials=[full_trial(rng, A.N_ARM, Yp, hp) for _ in range(6)])


def rep_v3(rep):
    seed = 50_000_017 + 13 * rep
    rng = np.random.default_rng(seed)
    return dict(rep=rep, seed=seed, trials=[full_trial(rng, A.N_ARM, Y, H4) for _ in range(N_V3)])


def rep_v4(rep):
    rng = np.random.default_rng(seed_base(rep))
    return dict(rep=rep, seed=seed_base(rep), n_arm=100, trials=[full_trial(rng, 100, Y, H4) for _ in range(6)])


RUN = dict(v1=rep_v1, v2=rep_v2, v3=rep_v3, v4=rep_v4)


def done_reps(v):
    p = os.path.join(CACHE, f"{v}.jsonl")
    s = set()
    if os.path.exists(p):
        for line in open(p, encoding="utf-8"):
            try:
                s.add(json.loads(line)["rep"])
            except Exception:
                pass
    return s


def append(v, rec):
    with open(os.path.join(CACHE, f"{v}.jsonl"), "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False, default=float) + "\n")
        f.flush(); os.fsync(f.fileno())


def timing():
    t = time.time(); rec = rep_v1(0); t1 = time.time() - t
    log(f"v1 one replicate (6 trials, bounds only at Γ̂) {t1:.1f} s")
    t = time.time(); rng = np.random.default_rng(1); full_trial(rng, A.N_ARM, Y, H4); tf = time.time() - t
    log(f"one full trial (bounds at 11 Γ values + single population) {tf:.1f} s")
    t = time.time(); st = struct_arrays(); ts = time.time() - t
    log(f"structural-error model simulated and saved {ts:.1f} s; {st[2]}")


if __name__ == "__main__":
    os.makedirs(CACHE, exist_ok=True)
    if sys.argv[1:] == ["time"]:
        timing(); sys.exit()
    plan = dict(v1=int(sys.argv[1]), v2=int(sys.argv[2]), v3=int(sys.argv[3]), v4=int(sys.argv[4]))
    log(f"planned replicates {plan}")
    done = {v: done_reps(v) for v in plan}
    for rep in range(max(plan.values())):
        for v in ("v1", "v4", "v2", "v3"):
            if rep < plan[v] and rep not in done[v]:
                t = time.time()
                append(v, RUN[v](rep))
                log(f"{v} replicate {rep} done ({time.time() - t:.0f} s)")
    log("all done")
