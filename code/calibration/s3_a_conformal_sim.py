# -*- coding: utf-8 -*-
"""
Analysis A: simulation with known truth (alirocumab model) of calibrating Γ from past extrapolation problems (conformal calibration).

For each past problem t (short-interval Q2W arms, later a long-interval Q4W result), Γ*_t is the smallest Γ whose
bound from the Q2W data is compatible with the later Q4W result. For a new problem, Γ̂ is the maximum of Γ*_t over
the K past problems; under exchangeability the new bound is compatible with its long-interval result with
probability at least K/(K+1) (rank argument, as in conformal prediction).
Setup: reference population = first 20,000 patients of the published-model pool (equal weights); each trial population
is a bounded tilt of the reference (scenarios S1 random direction, S2 common direction, S3 common unseen direction);
each trial has three Q2W arms (50, 100, 150 mg with statin, week 12) and one 300 mg Q4W arm, 30 patients per arm;
6 trials per replicate, each held out in turn (K = 5, guarantee 5/6). Bounds use the likelihood-ratio form with z = 1.96.
Compared: conformal Γ̂, fixed Γ = 2 and 3, the oracle Γ, the earlier-stage rules B and C, and the single calibrated
virtual population; decision: mean reduction with 300 mg Q4W reaches 50%.

Input: pools/pcsk9/pcsk9_pub_n100000_s1.npz. Outputs: results/calibration/s3_a_conformal_sim.md,
results/calibration/s3_a_conformal_sim.json, and the checkpoint file results/calibration/s3_a_partial.jsonl (resumable).

Run from the archive root:
    python3 -I code/calibration/s3_a_conformal_sim.py pools/pcsk9/pcsk9_pub_n100000_s1.npz results/calibration 200 6
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import json, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CODE, "ad_qsp")); sys.path.insert(0, os.path.join(CODE, "pcsk9")); sys.path.append(CODE)
import paths  # noqa: E402

N_A = 20000
N_ARM = 30
N_TRIALS = 6
FRAC = 0.30
Z = 1.96
GRID = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
CAL = ["50mg_Q2W_statin", "100mg_Q2W_statin", "150mg_Q2W_statin"]
TGT = ("300mg_Q4W_statin", 12)
THRESH = -50.0
LF_GAMMA = 4.0
SCEN = ["S1 random direction", "S2 common direction", "S3 common unseen direction"]
_W = {}


def _init(cohort_path):
    import pk_lib
    from ipmlp import IPMBound
    C = pk_lib.PKCohort(cohort_path, N_A)
    Y = np.column_stack([C.pct(r, 12) for r in CAL])
    h = C.pct(*TGT)
    X = (C.P - C.P.mean(0)) / C.P.std(0)
    pn = C.param_names
    drug = X[:, pn.index("CL")] + X[:, pn.index("kdeg")] + X[:, pn.index("logPb")]
    # Unseen direction for S3: arm means equal the reference means; at Γ = 4 the population with the weakest 300 mg Q4W effect (largest value)
    G = (Y - Y.mean(0)) / (Y.std(0) / np.sqrt(N_ARM))
    S = IPMBound(G.T, np.full(3, -0.01), np.full(3, 0.01))
    r = S.extreme(h, LF_GAMMA, "max")
    wlf = np.maximum(r["w"], 0); wlf /= wlf.sum()
    _W.update(Y=Y, h=h, X=X, drug=drug / drug.std(), wlf=wlf)


def trial_weights(rng, scen):
    N = N_A
    if scen == 2:
        a = rng.uniform()
        return (1 - a) * np.full(N, 1.0 / N) + a * _W["wlf"], 1.0 + a * (LF_GAMMA - 1.0)
    g = float(np.exp(rng.uniform(0, np.log(3.0))))
    if scen == 0:
        u = rng.standard_normal(_W["X"].shape[1]); u /= np.linalg.norm(u)
        s = _W["X"] @ u
    else:
        s = rng.choice([-1.0, 1.0]) * (_W["drug"] + 0.3 * (_W["X"] @ rng.standard_normal(_W["X"].shape[1])) / np.sqrt(_W["X"].shape[1]))
    top = s >= np.quantile(s, 1 - FRAC)
    w = np.where(top, g, (1 - FRAC * g) / (1 - FRAC))
    return w / w.sum(), g


def judge(lo, hi, obs, se):
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return False, False
    return (lo <= obs <= hi), not (obs + Z * se < lo or obs - Z * se > hi)


def one_rep(args):
    from dualbound import DualBound
    from ipmlp import IPMBound
    scen, rep, seed = args
    rng = np.random.default_rng(seed)
    Y, h = _W["Y"], _W["h"]
    trials = []
    for t in range(N_TRIALS):
        w, g = trial_weights(rng, scen)
        m = np.empty(3); se = np.empty(3)
        for j in range(3):
            x = Y[rng.choice(N_A, size=N_ARM, p=w), j]
            m[j] = x.mean(); se[j] = x.std(ddof=1) / np.sqrt(N_ARM)
        xt = h[rng.choice(N_A, size=N_ARM, p=w)]
        mt, set_ = xt.mean(), xt.std(ddof=1) / np.sqrt(N_ARM)
        G = (Y - m) / se
        D = DualBound(G)
        bnd = {}
        for gam in GRID:
            if gam <= 1.0:
                v = float(h.mean()); bnd[gam] = (v, v)          # Γ = 1: the reference population only
            else:
                bnd[gam] = (D.extreme(h, 0.0, gam, "min", z=Z)["val"], D.extreme(h, 0.0, gam, "max", z=Z)["val"])
        def first_ok(flags):
            gs = np.inf                          # all larger Γ on the grid satisfy the condition from here on
            for k in range(len(GRID) - 1, -1, -1):
                if flags[k]:
                    gs = GRID[k]
                else:
                    break
            return gs
        gstar = first_ok([judge(*bnd[gam], mt, set_)[1] for gam in GRID])        # compatible version
        gstar_in = first_ok([judge(*bnd[gam], mt, set_)[0] for gam in GRID])     # point value inside the bound
        S = IPMBound(G.T, np.full(3, -1.96), np.full(3, 1.96))
        r0 = S.closest_to_reference(gamma=np.inf, rho=1.0)
        single = float(h @ r0["w"]) if r0["feasible"] else np.nan
        rec_t = dict(gtrue=g, truth=float(h @ w), obs=float(mt), se=float(set_), bnd={str(k): v for k, v in bnd.items()},
                     gstar=gstar, gstar_in=gstar_in, single=single)
        if t == 0:
            # Earlier-stage rule B: hold out one calibration arm and require the bound from the others to contain its point value; take the maximum over the three arms
            gB = []
            for j in range(3):
                Dj = DualBound(G[:, [k for k in range(3) if k != j]])
                inc = []
                for gam in GRID:
                    if gam <= 1.0:
                        inc.append(False); continue
                    lo_j = Dj.extreme(Y[:, j], 0.0, gam, "min", z=Z)["val"]; hi_j = Dj.extreme(Y[:, j], 0.0, gam, "max", z=Z)["val"]
                    inc.append(lo_j <= m[j] <= hi_j)
                gj = np.inf
                for k in range(len(GRID) - 1, -1, -1):
                    if inc[k]:
                        gj = GRID[k]
                    else:
                        break
                gB.append(gj)
            # Rule C: smallest Γ needed to fit all three arms within ±1 SE (box), rounded up to the grid
            S1 = IPMBound(G.T, np.full(3, -1.0), np.full(3, 1.0))
            gC = np.inf
            for gam in GRID[1:]:
                if S1.solve(np.zeros(N_A), gam)["feasible"]:
                    gC = gam; break
            rec_t["ruleB"] = max(gB); rec_t["ruleC"] = gC
        trials.append(rec_t)
    return dict(scen=scen, rep=rep, trials=trials)


def evaluate(rows):
    """Treat each trial in turn as the new problem."""
    out = {}
    for r in rows:
        T = r["trials"]
        for s in range(len(T)):
            ghat = max(T[t]["gstar"] for t in range(len(T)) if t != s)
            ghat_in = max(T[t]["gstar_in"] for t in range(len(T)) if t != s)
            tr = T[s]
            g_or = next((x for x in GRID if x >= tr["gtrue"] - 1e-9), GRID[-1])     # oracle: true Γ_t rounded up to the grid
            rec = out.setdefault(r["scen"], dict(n=0, ghat=[], ghat_in=[], gtrue=[], m={}))
            rec["n"] += 1; rec["ghat"].append(ghat); rec["ghat_in"].append(ghat_in); rec["gtrue"].append(tr["gtrue"])
            truth_go = tr["truth"] <= THRESH
            for name, gam in (("conformal Γ̂ (compatible version)", ghat), ("conformal Γ̂ (inside version)", ghat_in), ("fixed Γ=2", 2.0), ("fixed Γ=3", 3.0), ("oracle: true Γ_t", g_or)):
                key = str(gam if np.isfinite(gam) else GRID[-1])
                if key not in tr["bnd"]:
                    key = str(GRID[-1])
                lo, hi = tr["bnd"][key]
                inside, comp = judge(lo, hi, tr["obs"], tr["se"])
                cover = lo - 1e-9 <= tr["truth"] <= hi + 1e-9
                dec = "go" if hi <= THRESH else ("nogo" if lo > THRESH else "uncertain")
                wrong = (dec == "go" and not truth_go) or (dec == "nogo" and truth_go)
                mm = rec["m"].setdefault(name, dict(cover=0, comp=0, inside=0, width=[], wrong=0, unc=0))
                mm["cover"] += cover; mm["comp"] += comp; mm["inside"] += inside; mm["width"].append(hi - lo)
                mm["wrong"] += wrong; mm["unc"] += (dec == "uncertain")
            if s == 0 and "ruleB" in tr:
                for name, gam in (("rule B (earlier stage)", tr["ruleB"]), ("rule C (earlier stage)", tr["ruleC"])):
                    key = str(gam if np.isfinite(gam) else GRID[-1])
                    lo, hi = tr["bnd"][key]
                    inside, comp = judge(lo, hi, tr["obs"], tr["se"])
                    cover = lo - 1e-9 <= tr["truth"] <= hi + 1e-9
                    mm = rec.setdefault("rules", {}).setdefault(name, dict(n=0, cover=0, comp=0, inside=0, width=[], gam=[]))
                    mm["n"] += 1; mm["cover"] += cover; mm["comp"] += comp; mm["inside"] += inside; mm["width"].append(hi - lo); mm["gam"].append(gam)
            sv = tr["single"]
            mm = rec["m"].setdefault("single population", dict(cover=0, comp=0, inside=0, width=[], wrong=0, unc=0, err=[]))
            if np.isfinite(sv):
                mm["comp"] += (abs(sv - tr["obs"]) <= Z * tr["se"]); mm["err"].append(sv - tr["truth"])
                mm["wrong"] += ((sv <= THRESH) != truth_go)
    return out


def main():
    cohort, outdir = sys.argv[1], sys.argv[2]
    reps = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    procs = min(int(sys.argv[4]) if len(sys.argv) > 4 else 8, int(os.environ.get("VPOP_PROCS", "8")))
    os.makedirs(outdir, exist_ok=True)
    partial = os.path.join(outdir, "s3_a_partial.jsonl")
    _init(cohort)
    done = set()
    if os.path.exists(partial) and os.environ.get("VPOP_FRESH") != "1":
        for line in open(partial, encoding="utf-8"):
            try:
                r = json.loads(line); done.add((r["scen"], r["rep"]))
            except Exception:
                pass
    tasks = [(sc, rep, 7_000_001 * sc + 13 * rep + 5) for sc in range(len(SCEN)) for rep in range(reps) if (sc, rep) not in done]
    print(f"total {len(SCEN) * reps} runs, done {len(done)}, this run {len(tasks)}, processes {procs}", flush=True)
    t0 = time.time()
    if tasks:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(procs) as pool, open(partial, "a", encoding="utf-8") as f:
            for i, rec in enumerate(pool.imap_unordered(one_rep, tasks, chunksize=2), 1):
                f.write(json.dumps(rec, ensure_ascii=False, default=float) + "\n"); f.flush(); os.fsync(f.fileno())
                if i % 20 == 0:
                    print(f"  {i}/{len(tasks)}, {time.time() - t0:.0f} s", flush=True)
    rows = [json.loads(l) for l in open(partial, encoding="utf-8")]
    out = evaluate(rows)
    md = [f"# A Simulation of conformal calibration of Γ ({N_TRIALS} trials per replicate, each held out in turn; {reps} replicates per scenario, {reps * N_TRIALS} new problems in total)\n",
          f"Bounds: likelihood-ratio form, z = {Z}. Decision threshold: mean reduction with 300 mg Q4W reaches {-THRESH:.0f}%. Theoretical guarantee (probability of compatibility with the long-interval result under exchangeability) ≥ 5/6 = 83.3%.\n"]
    summ = {}
    for sc in sorted(out):
        rec = out[sc]; n = rec["n"]
        gh = np.array(rec["ghat"]); gt = np.array(rec["gtrue"])
        md.append(f"## {SCEN[sc]}\n")
        ghi = np.array(rec["ghat_in"])
        md.append(f"Conformal Γ̂ (compatible version): median {np.median(gh):.2f} (quartiles {np.quantile(gh, 0.25):.2f}–{np.quantile(gh, 0.75):.2f}); "
                  f"inside version {np.median(ghi):.2f} ({np.quantile(ghi, 0.25):.2f}–{np.quantile(ghi, 0.75):.2f}); true Γ_t: median {np.median(gt):.2f}.\n")
        md.append("| Method | Compatible with observed long-interval result | Observed value inside bound | Bound contains true mean | Median bound width | Wrong decision | Judged undetermined |")
        md.append("|---|---|---|---|---|---|---|")
        summ[SCEN[sc]] = {}
        for name, mm in rec["m"].items():
            if name == "single population":
                err = np.array(mm["err"])
                md.append(f"| single population (point prediction) | {100 * mm['comp'] / n:.1f}% | – | – | – | {100 * mm['wrong'] / n:.1f}% | – |")
                summ[SCEN[sc]][name] = dict(comp=mm["comp"] / n, wrong=mm["wrong"] / n, rmse=float(np.sqrt(np.mean(err ** 2))), bias=float(err.mean()))
                continue
            md.append(f"| {name} | {100 * mm['comp'] / n:.1f}% | {100 * mm['inside'] / n:.1f}% | {100 * mm['cover'] / n:.1f}% | {np.median(mm['width']):.1f} | {100 * mm['wrong'] / n:.1f}% | {100 * mm['unc'] / n:.1f}% |")
            summ[SCEN[sc]][name] = dict(comp=mm["comp"] / n, inside=mm["inside"] / n, cover=mm["cover"] / n, width=float(np.median(mm["width"])), wrong=mm["wrong"] / n, unc=mm["unc"] / n)
        md.append(f"\nSingle-population point prediction: RMSE {summ[SCEN[sc]]['single population']['rmse']:.1f}, mean error {summ[SCEN[sc]]['single population']['bias']:+.1f} (relative to the true mean).\n")
        if "rules" in rec:
            md.append("The two earlier-stage rules (Γ set from the new problem's own Q2W data only; only the first trial of each replicate is evaluated):\n")
            md.append("| Rule | Median Γ | Compatible with long-interval result | Observed value inside bound | Bound contains true mean | Median bound width |")
            md.append("|---|---|---|---|---|---|")
            for name, mm in rec["rules"].items():
                gm_ = np.array([g if np.isfinite(g) else GRID[-1] for g in mm["gam"]])
                md.append(f"| {name} | {np.median(gm_):.2f} | {100 * mm['comp'] / mm['n']:.1f}% | {100 * mm['inside'] / mm['n']:.1f}% | {100 * mm['cover'] / mm['n']:.1f}% | {np.median(mm['width']):.1f} |")
                summ[SCEN[sc]][name] = dict(gamma_median=float(np.median(gm_)), comp=mm["comp"] / mm["n"], inside=mm["inside"] / mm["n"], cover=mm["cover"] / mm["n"], width=float(np.median(mm["width"])))
            md.append("")
    md.append(f"Run time {time.time() - t0:.0f} s (this run).")
    json.dump(summ, open(os.path.join(outdir, "s3_a_conformal_sim.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    text = "\n".join(md)
    open(os.path.join(outdir, "s3_a_conformal_sim.md"), "w", encoding="utf-8").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
