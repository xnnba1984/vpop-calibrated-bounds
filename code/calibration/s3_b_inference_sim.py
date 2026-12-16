# -*- coding: utf-8 -*-
"""
Analysis B: coverage simulation of the inference methods (alirocumab model).

The nominal guarantee targets the least favorable true population, one lying exactly on the bound. Such true
populations are constructed (LF+ and LF-: arm means equal to the reference means, target maximized or minimized at
Γ = 2; REF: the reference population itself), and four methods are compared: M1 box (each arm ±1.96 SE),
M2 likelihood-ratio form with z = 1.96, M3 likelihood-ratio form with z = 1.645, M4 projection (chi-square(3) 95%
quantile). Calibration data: three Q2W arms (50, 100, 150 mg with statin, week 12 predose), n = 30 or 100 per arm;
targets 300 mg Q4W (week 12) and 600 mg Q12W (week 24); reference = first 20,000 patients of the pool.

Input: pools/pcsk9/pcsk9_pub_n100000_s1.npz. Outputs: results/calibration/s3_b_inference_sim.json,
results/calibration/s3_b_inference_sim.md, and the checkpoint file results/calibration/s3_b_partial.jsonl (resumable).

Run from the archive root:
    python3 -I code/calibration/s3_b_inference_sim.py pools/pcsk9/pcsk9_pub_n100000_s1.npz results/calibration 500 8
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
GAMMA = 2.0
CAL = ["50mg_Q2W_statin", "100mg_Q2W_statin", "150mg_Q2W_statin"]
TARGETS = {"300Q4W": ("300mg_Q4W_statin", 12), "600Q12W": ("600mg_Q12W_statin", 24)}
DESIGNS = {"n30": 30, "n100": 100}
CHI2_3_95 = 7.814727903251178

_W = {}


def _init(cohort_path):
    import pk_lib
    C = pk_lib.PKCohort(cohort_path, N_A)
    _W["Y"] = np.column_stack([C.pct(r, 12) for r in CAL])
    _W["H"] = {k: C.pct(r, w) for k, (r, w) in TARGETS.items()}


def truths(Y, H):
    """Build the true populations. Returns {name: (weights, target the coverage check refers to, direction)}."""
    from ipmlp import IPMBound
    mu = Y.mean(axis=0)
    sd = Y.std(axis=0)
    G = (Y - mu) / (sd / np.sqrt(30.0))          # in units of the n = 30 SE; tolerance ±0.01, i.e. means exactly equal
    S = IPMBound(G.T, np.full(3, -0.01), np.full(3, 0.01))   # interior-point method gives a feasible primal solution (primal recovery from the dual is unreliable here)
    out = {"REF": (np.full(Y.shape[0], 1.0 / Y.shape[0]), None, None)}
    for tk, h in H.items():
        for sense, tag in (("max", "LF+"), ("min", "LF-")):
            r = S.extreme(h, GAMMA, sense)
            assert r["feasible"], (tk, sense, r["status"])
            w = np.maximum(r["w"], 0.0); w = w / w.sum()
            out[f"{tag} {tk}"] = (w, tk, sense)
    return out


def one_rep(args):
    from dualbound import DualBound
    from ipmlp import IPMBound
    tname, design, rep, seed = args
    Y, H = _W["Y"], _W["H"]
    w_true, tk, sense = _W["truths"][tname]
    n = DESIGNS[design]
    rng = np.random.default_rng(seed)
    m = np.empty(3); se = np.empty(3)
    for j in range(3):
        idx = rng.choice(Y.shape[0], size=n, replace=True, p=w_true)
        x = Y[idx, j]
        m[j] = x.mean(); se[j] = x.std(ddof=1) / np.sqrt(n)
    G = (Y - m) / se
    keys = [tk] if tk is not None else list(H.keys())
    rec = dict(truth=tname, design=design, rep=rep, res={})
    D = DualBound(G)
    S = IPMBound(G.T, np.full(3, -1.96), np.full(3, 1.96))
    gm = D.gof_min(0.0, GAMMA)
    rec["gof_min"] = float(gm["gof"])
    for k in keys:
        h = H[k]
        th = float(h @ w_true)
        rr = dict(truth_val=th)
        for meth in ("box", "lr196", "lr1645", "proj"):
            lo = hi = np.nan
            if meth == "box":
                a = S.extreme(h, GAMMA, "min"); b = S.extreme(h, GAMMA, "max")
                if a["feasible"] and b["feasible"]:
                    lo, hi = a["val_dual"], b["val_dual"]
            elif meth == "proj":
                rad = np.sqrt(CHI2_3_95)
                if gm["gof_dual"] <= rad * rad:
                    lo = D.extreme(h, 0.0, GAMMA, "min", r=rad)["val"]; hi = D.extreme(h, 0.0, GAMMA, "max", r=rad)["val"]
            else:
                z = 1.96 if meth == "lr196" else 1.645
                lo = D.extreme(h, 0.0, GAMMA, "min", z=z)["val"]; hi = D.extreme(h, 0.0, GAMMA, "max", z=z)["val"]
            rr[meth] = [float(lo), float(hi)]
        rec["res"][k] = rr
    return rec


def main():
    cohort, outdir = sys.argv[1], sys.argv[2]
    reps = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    procs = min(int(sys.argv[4]) if len(sys.argv) > 4 else 8, int(os.environ.get("VPOP_PROCS", "8")))
    os.makedirs(outdir, exist_ok=True)
    partial = os.path.join(outdir, "s3_b_partial.jsonl")
    _init(cohort)
    T = truths(_W["Y"], _W["H"])
    _W["truths"] = T
    info = {}
    for nm, (w, tk, sense) in T.items():
        ess = 1.0 / (N_A * np.sum(w ** 2))
        info[nm] = dict(max_ratio=float(N_A * w.max()), ess_frac=float(ess),
                        cal_means=[float(v) for v in _W["Y"].T @ w], target_vals={k: float(h @ w) for k, h in _W["H"].items()})
    print("true populations:", json.dumps(info, ensure_ascii=False, indent=1), flush=True)
    done = set()
    if os.path.exists(partial) and os.environ.get("VPOP_FRESH") != "1":
        for line in open(partial, encoding="utf-8"):
            try:
                r = json.loads(line); done.add((r["truth"], r["design"], r["rep"]))
            except Exception:
                pass
    tasks = []
    for ti, tn in enumerate(T):
        for di, dn in enumerate(DESIGNS):
            for rep in range(reps):
                if (tn, dn, rep) not in done:
                    tasks.append((tn, dn, rep, 1_000_003 * ti + 10_007 * di + rep))
    print(f"total {len(T) * len(DESIGNS) * reps} runs, done {len(done)}, this run {len(tasks)}, processes {procs}", flush=True)
    t0 = time.time()
    if tasks:
        import multiprocessing as mp
        ctx = mp.get_context("fork")            # fork: workers inherit the true populations already built
        with ctx.Pool(procs) as pool, open(partial, "a", encoding="utf-8") as f:
            for i, rec in enumerate(pool.imap_unordered(one_rep, tasks, chunksize=4), 1):
                f.write(json.dumps(rec, ensure_ascii=False) + "\n"); f.flush(); os.fsync(f.fileno())
                if i % 100 == 0:
                    print(f"  {i}/{len(tasks)}, {time.time() - t0:.0f} s", flush=True)
    # summary
    rows = [json.loads(l) for l in open(partial, encoding="utf-8")]
    summ = {}
    for r in rows:
        for k, rr in r["res"].items():
            key = (r["truth"], r["design"], k)
            s = summ.setdefault(key, {m: dict(cov=0, n=0, width=[]) for m in ("box", "lr196", "lr1645", "proj")})
            th = rr["truth_val"]
            w_, tk, sense = T[r["truth"]]
            for m in ("box", "lr196", "lr1645", "proj"):
                lo, hi = rr[m]
                s[m]["n"] += 1
                if not (np.isfinite(lo) and np.isfinite(hi)):
                    continue                    # an empty set counts as not covering
                if sense == "max":
                    ok = hi >= th - 1e-9
                elif sense == "min":
                    ok = lo <= th + 1e-9
                else:
                    ok = lo - 1e-9 <= th <= hi + 1e-9
                s[m]["cov"] += int(ok); s[m]["width"].append(hi - lo)
    names = {"box": "box ±1.96", "lr196": "likelihood ratio z=1.96", "lr1645": "likelihood ratio z=1.645", "proj": "projection chi-square(3)"}
    md = [f"# B Coverage of the inference methods (Γ = {GAMMA}, reference population {N_A} patients, {reps} replicates per cell)\n",
          "Coverage: LF+ rows check whether the upper bound is not below the true value (one-sided), LF− rows whether the lower bound is not above it (one-sided), REF rows whether the interval contains it.",
          "For LF± the true value lies exactly on the bound without sampling error, the least favorable case targeted by the nominal level. An empty set counts as not covering.\n",
          "| True population | Patients per arm | Target | True value | " + " | ".join(f"{names[m]}: coverage / median width" for m in names) + " |",
          "|---|---|---|---|" + "---|" * len(names)]
    out = []
    for (tn, dn, k), s in sorted(summ.items()):
        th = info[tn]["target_vals"][k]
        cells = []
        for m in names:
            n_ = s[m]["n"]; cov = s[m]["cov"] / n_ if n_ else np.nan
            wid = float(np.median(s[m]["width"])) if s[m]["width"] else np.nan
            cells.append(f"{100 * cov:.1f}% / {wid:.1f}")
            out.append(dict(truth=tn, design=dn, target=k, method=m, coverage=cov, median_width=wid, n=n_, empty=n_ - len(s[m]["width"])))
        md.append(f"| {tn} | {DESIGNS[dn]} | {k} | {th:.2f} | " + " | ".join(cells) + " |")
    md.append(f"\nRun time {time.time() - t0:.0f} s (this run).")
    json.dump(dict(info=info, summary=out), open(os.path.join(outdir, "s3_b_inference_sim.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    text = "\n".join(md)
    open(os.path.join(outdir, "s3_b_inference_sim.md"), "w", encoding="utf-8").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
