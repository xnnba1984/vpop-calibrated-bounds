# -*- coding: utf-8 -*-
"""
Two additions to the simulation study, computed from the stored per-problem results
without rerunning the model:
  1) the paper's own error-band comparator: point prediction of a single calibrated
     population ± the largest absolute error over the previous K problems (same definition
     as the error band in Section 2.2 and Table 3: ŷ_{K+1} ± max_k |Y_k − ŷ_k|, with Y the
     observed estimate);
  2) Monte Carlo standard errors for the proportions in Table 2: the 6 rotating new problems
     within a replicate are not independent, so SEs are clustered by replicate (mean over the
     6 new problems per replicate, then sd across the 200 replicates / sqrt(200)); rules B and
     C are evaluated once per replicate and use binomial SEs.
The original Table 2 numbers are first recomputed item by item (same decisions as evaluate()
in code/calibration/s3_a_conformal_sim.py) and checked before the new numbers are given.
Input: results/calibration/s3_a_partial.jsonl (600 rows = 3 scenarios x 200 replicates) and
results/calibration/s3_a_conformal_sim.json.
Output: results/diagnostics/sim_band_mcse.json and .md

Run from the archive root: python3 -I code/diagnostics/sim_band_mcse.py
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import json, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))  # archive code/ folder
import paths  # noqa: E402
SRC = os.path.join(paths.RES_CAL, "s3_a_partial.jsonl")
SUMM = os.path.join(paths.RES_CAL, "s3_a_conformal_sim.json")
OUT = paths.RES_DIAG
GRID = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
Z = 1.96
THRESH = -50.0
SCEN = ["S1 random direction", "S2 common direction", "S3 common unseen direction"]


def judge(lo, hi, obs, se):
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return False, False
    return (lo <= obs <= hi), not (obs + Z * se < lo or obs - Z * se > hi)


def decide(lo, hi):
    return "go" if hi <= THRESH else ("nogo" if lo > THRESH else "uncertain")


def cluster_se(per_rep):
    """per_rep: mean within each replicate (for proportions only, not for median widths)."""
    a = np.asarray(per_rep, float)
    return float(a.std(ddof=1) / np.sqrt(len(a)))


def main():
    rows = [json.loads(l) for l in open(SRC, encoding="utf-8")]
    summ = json.load(open(SUMM, encoding="utf-8"))
    res = {}
    for sc in range(3):
        R = [r for r in rows if r["scen"] == sc]
        assert len(R) == 200, (sc, len(R))
        methods = ["conformal Γ̂ (inside version)", "conformal Γ̂ (compatible version)", "fixed Γ=2", "fixed Γ=3", "oracle: true Γ_t", "error band (single population)"]
        rec = {m: dict(inside=[], comp=[], cover=[], width=[], wrong=[], unc=[]) for m in methods}
        rules = {m: dict(inside=[], comp=[], cover=[], width=[], wrong=[], unc=[], gam=[]) for m in ("rule B (earlier stage)", "rule C (earlier stage)")}
        truth_go_all, ghat_inf, ghat_in_inf, band_nan = [], 0, 0, 0
        for r in R:
            T = r["trials"]
            per = {m: dict(inside=[], comp=[], cover=[], wrong=[], unc=[]) for m in methods}
            for s in range(len(T)):
                tr = T[s]
                ghat = max(T[t]["gstar"] for t in range(len(T)) if t != s)
                ghat_in = max(T[t]["gstar_in"] for t in range(len(T)) if t != s)
                ghat_inf += not np.isfinite(ghat); ghat_in_inf += not np.isfinite(ghat_in)
                g_or = next((x for x in GRID if x >= tr["gtrue"] - 1e-9), GRID[-1])
                truth_go = tr["truth"] <= THRESH
                truth_go_all.append(truth_go)
                cand = [("conformal Γ̂ (inside version)", ghat_in), ("conformal Γ̂ (compatible version)", ghat), ("fixed Γ=2", 2.0), ("fixed Γ=3", 3.0), ("oracle: true Γ_t", g_or)]
                ivals = {}
                for name, gam in cand:
                    key = str(gam if np.isfinite(gam) else GRID[-1])
                    if key not in tr["bnd"]:
                        key = str(GRID[-1])
                    ivals[name] = tuple(tr["bnd"][key])
                # error band: single calibrated population's point prediction ± max |observed estimate − point prediction| over the previous 5 problems
                errs = [abs(T[t]["obs"] - T[t]["single"]) for t in range(len(T)) if t != s]
                if np.isfinite(tr["single"]) and all(np.isfinite(errs)):
                    hw = max(errs)
                    ivals["error band (single population)"] = (tr["single"] - hw, tr["single"] + hw)
                else:
                    band_nan += 1
                    ivals["error band (single population)"] = (-np.inf, np.inf)
                for name in methods:
                    lo, hi = ivals[name]
                    inside, comp = judge(lo, hi, tr["obs"], tr["se"])
                    cover = lo - 1e-9 <= tr["truth"] <= hi + 1e-9
                    dec = decide(lo, hi)
                    wrong = (dec == "go" and not truth_go) or (dec == "nogo" and truth_go)
                    for k, v in (("inside", inside), ("comp", comp), ("cover", cover), ("wrong", wrong), ("unc", dec == "uncertain")):
                        rec[name][k].append(bool(v)); per[name][k].append(bool(v))
                    rec[name]["width"].append(hi - lo)
                if s == 0 and "ruleB" in tr:
                    for name, gam in (("rule B (earlier stage)", tr["ruleB"]), ("rule C (earlier stage)", tr["ruleC"])):
                        key = str(gam if np.isfinite(gam) else GRID[-1])
                        lo, hi = tr["bnd"][key]
                        inside, comp = judge(lo, hi, tr["obs"], tr["se"])
                        cover = lo - 1e-9 <= tr["truth"] <= hi + 1e-9
                        dec = decide(lo, hi)
                        wrong = (dec == "go" and not truth_go) or (dec == "nogo" and truth_go)
                        for k, v in (("inside", inside), ("comp", comp), ("cover", cover), ("wrong", wrong), ("unc", dec == "uncertain")):
                            rules[name][k].append(bool(v))
                        rules[name]["width"].append(hi - lo); rules[name]["gam"].append(gam)
            for name in methods:
                for k in ("inside", "comp", "cover", "wrong", "unc"):
                    rec[name].setdefault("rep_" + k, []).append(float(np.mean(per[name][k])))
        out = {}
        for name in methods:
            d = rec[name]; n = len(d["inside"])
            o = dict(n=n, median_width=float(np.median(d["width"])))
            for k in ("inside", "comp", "cover", "wrong", "unc"):
                o[k] = 100 * float(np.mean(d[k]))
                o[k + "_mcse"] = 100 * cluster_se(d["rep_" + k])
                o[k + "_naive_se"] = 100 * float(np.sqrt(np.mean(d[k]) * (1 - np.mean(d[k])) / n))
            # Monte Carlo SE of the median width: 2000 bootstrap draws of replicates, fixed seed
            W = np.asarray(d["width"]).reshape(200, 6)
            rng = np.random.default_rng(20261206)
            bs = [np.median(W[rng.integers(0, 200, 200)].ravel()) for _ in range(2000)]
            o["median_width_mcse"] = float(np.std(bs, ddof=1))
            out[name] = o
        for name, d in rules.items():
            n = len(d["inside"]); o = dict(n=n, median_width=float(np.median(d["width"])), gamma_median=float(np.median(d["gam"])))
            for k in ("inside", "comp", "cover", "wrong", "unc"):
                p = float(np.mean(d[k])); o[k] = 100 * p; o[k + "_mcse"] = 100 * float(np.sqrt(p * (1 - p) / n))
            rng = np.random.default_rng(20261207)
            w = np.asarray(d["width"])
            o["median_width_mcse"] = float(np.std([np.median(w[rng.integers(0, n, n)]) for _ in range(2000)], ddof=1))
            out[name] = o
        out["_info"] = dict(truth_go_share=100 * float(np.mean(truth_go_all)), ghat_compatible_inf=ghat_inf, ghat_inside_inf=ghat_in_inf,
                            band_undefined=band_nan, n_new=len(truth_go_all))
        # check item by item against the original summary
        S = summ[SCEN[sc]]
        chk = []
        for name in ("conformal Γ̂ (inside version)", "conformal Γ̂ (compatible version)", "fixed Γ=2", "fixed Γ=3", "oracle: true Γ_t"):
            for k in ("inside", "comp", "cover", "wrong", "unc"):
                chk.append(abs(out[name][k] - 100 * S[name][k]) < 1e-9)
            chk.append(abs(out[name]["median_width"] - S[name]["width"]) < 1e-9)
        for name in ("rule B (earlier stage)", "rule C (earlier stage)"):
            for k in ("inside", "comp", "cover"):
                chk.append(abs(out[name][k] - 100 * S[name][k]) < 1e-9)
            chk.append(abs(out[name]["median_width"] - S[name]["width"]) < 1e-9)
            chk.append(abs(out[name]["gamma_median"] - S[name]["gamma_median"]) < 1e-9)
        out["_info"]["matches_original_summary"] = bool(all(chk))
        out["_info"]["n_checks"] = len(chk)
        res[SCEN[sc]] = out
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, "sim_band_mcse.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    md = ["# Simulation study: error-band comparator and Monte Carlo standard errors (from stored per-problem results; model not rerun)\n",
          f"Source: {os.path.relpath(SRC, paths.ROOT)}\n",
          "Monte Carlo SEs of proportions are clustered by replicate (200 replicates, 6 rotating new problems each); rules B and C have one new problem per replicate and use binomial SEs. SEs of median widths are from a bootstrap over replicates (2000 draws).\n"]
    for sc, out in res.items():
        md.append(f"\n## {sc}\n")
        md.append(f"Info: {json.dumps(out['_info'], ensure_ascii=False)}\n")
        md.append("| Method | n | Observed estimate inside % (SE) | Compatible % (SE) | Truth inside % (SE) | Median width (SE) | Wrong decision % (SE) | Undetermined % (SE) |")
        md.append("|---|---|---|---|---|---|---|---|")
        for name, o in out.items():
            if name.startswith("_"):
                continue
            md.append(f"| {name} | {o['n']} | {o['inside']:.1f} ({o['inside_mcse']:.2f}) | {o['comp']:.1f} ({o['comp_mcse']:.2f}) | {o['cover']:.1f} ({o['cover_mcse']:.2f}) | "
                      f"{o['median_width']:.2f} ({o['median_width_mcse']:.2f}) | {o['wrong']:.1f} ({o['wrong_mcse']:.2f}) | {o['unc']:.1f} ({o['unc_mcse']:.2f}) |")
    open(os.path.join(OUT, "sim_band_mcse.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
