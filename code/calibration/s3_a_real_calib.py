# -*- coding: utf-8 -*-
"""
Analysis A (real data): calibrate Γ from the short-to-long interval experience of other alirocumab trials (conformal calibration).

Five extrapolation problems (trials or strata with Q4W results): DFI11565, CL-1003, CHOICE I statin stratum,
CHOICE I no-statin stratum, CHOICE II. For problem t, only its own Q2W predose arms are used for calibration and
its Q4W results are bounded (likelihood-ratio form, z = 1.96); Γ*_t is the smallest grid value from which all
larger Γ make every Q4W result compatible with the bound (a "point value inside the bound" version is also given).
Leave one trial out: Γ̂_{-s} = maximum of Γ*_t over the other 4 problems, used to predict problem s.
Decisions at thresholds 40% and 50% mean reduction are compared for the published model, the single calibrated
population and the bounds.

Input: pools/pcsk9/pcsk9_pub_n100000_s1.npz and the arm data read by pk_lib. Outputs:
results/calibration/s3_a_real_calib.json and results/calibration/s3_a_real_calib.md.

Run from the archive root:
    python3 -I code/calibration/s3_a_real_calib.py pools/pcsk9/pcsk9_pub_n100000_s1.npz results/calibration 30000
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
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
import pk_lib
from dualbound import DualBound
from ipmlp import IPMBound
from s3_c_hierarchical import pop_of

Z = 1.96
GRID = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
PROBS = ["DFI11565", "CL-1003", "CHOICE I statin stratum", "CHOICE I no-statin stratum", "CHOICE II"]


def main():
    C = pk_lib.PKCohort(sys.argv[1], int(sys.argv[3]) if len(sys.argv) > 3 else 30000)
    outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
    arms = pk_lib.load_arm_data()
    t0 = time.time()
    col = lambda a: (C.endpoint(a["regimen"], a["week"], a["endpoint"]) - a["pct_change"]) / a["se"]
    P = {}
    for p in PROBS:
        cal = [a for a in arms if pop_of(a) == p and a["interval"] == "Q2W" and a["endpoint"] == "trough"]
        tg = [a for a in arms if pop_of(a) == p and a["interval"] == "Q4W"]
        G = np.column_stack([col(a) for a in cal])
        D = DualBound(G)
        S = IPMBound(G.T, np.full(G.shape[1], -1.96), np.full(G.shape[1], 1.96))
        r0 = S.closest_to_reference(gamma=np.inf, rho=1.0)
        items = []
        for a in tg:
            h = C.endpoint(a["regimen"], a["week"], a["endpoint"])
            bnd = {}
            for g in GRID:
                bnd[g] = (float(h.mean()), float(h.mean())) if g <= 1 else (D.extreme(h, 0.0, g, "min", z=Z)["val"], D.extreme(h, 0.0, g, "max", z=Z)["val"])
            items.append(dict(label=a["label"], regimen=a["regimen"], endpoint=a["endpoint"], obs=a["pct_change"], se=a["se"],
                              published=float(h.mean()), single=float(h @ r0["w"]), bnd=bnd))
        def gstar(kind):
            ok = []
            for g in GRID:
                good = True
                for it in items:
                    lo, hi = it["bnd"][g]
                    if kind == "compatible":
                        good &= not (it["obs"] + Z * it["se"] < lo or it["obs"] - Z * it["se"] > hi)
                    else:
                        good &= lo <= it["obs"] <= hi
                ok.append(good)
            gs = np.inf
            for k in range(len(GRID) - 1, -1, -1):
                if ok[k]:
                    gs = GRID[k]
                else:
                    break
            return gs
        P[p] = dict(n_cal=len(cal), items=items, gstar_comp=gstar("compatible"), gstar_in=gstar("inside"))
        print(f"{p}: {len(cal)} calibration arms, Γ* (compatible) = {P[p]['gstar_comp']}, Γ* (inside) = {P[p]['gstar_in']} ({time.time() - t0:.0f} s)", flush=True)

    md = [f"# A Real data: Γ calibrated from the extrapolation experience of other trials (alirocumab, N = {C.N}, likelihood ratio z = {Z})\n",
          "## 1. Γ* needed by each extrapolation problem\n",
          "| Problem | Calibration arms | Q4W results | Γ* (compatible) | Γ* (point value inside bound) |", "|---|---|---|---|---|"]
    for p, d in P.items():
        md.append(f"| {p} | {d['n_cal']} | {len(d['items'])} | {d['gstar_comp']:g} | {d['gstar_in']:g} |")
    md += ["\n## 2. Leave-one-trial-out conformal calibration\n",
           "| Predicted problem | Γ̂ from the other problems (compatible version) | Target | Observed (95% interval) | Bound at Γ̂ | Verdict | Γ̂ (inside version) | Bound at that Γ̂ | Verdict |",
           "|---|---|---|---|---|---|---|---|---|"]
    res = dict(N=C.N, problems={p: dict(n_cal=d["n_cal"], gstar_comp=d["gstar_comp"], gstar_in=d["gstar_in"],
                                       items=[dict(label=i["label"], obs=i["obs"], se=i["se"], published=i["published"], single=i["single"],
                                                   bnd={str(k): v for k, v in i["bnd"].items()}) for i in d["items"]]) for p, d in P.items()}, loto=[])
    tallies = {"compatible version": [0, 0, 0], "inside version": [0, 0, 0]}
    dec_rows = []
    for s in PROBS:
        gh_c = max(P[t]["gstar_comp"] for t in PROBS if t != s)
        gh_i = max(P[t]["gstar_in"] for t in PROBS if t != s)
        for it in P[s]["items"]:
            out_cells = []
            for kind, gh in (("compatible version", gh_c), ("inside version", gh_i)):
                g = gh if np.isfinite(gh) else GRID[-1]
                lo, hi = it["bnd"][g]
                inside = lo <= it["obs"] <= hi
                comp = not (it["obs"] + Z * it["se"] < lo or it["obs"] - Z * it["se"] > hi)
                tallies[kind][0] += 1; tallies[kind][1] += comp; tallies[kind][2] += inside
                out_cells.append((g, lo, hi, "inside" if inside else ("compatible" if comp else "incompatible")))
                if kind == "compatible version":
                    for thr in (-40.0, -50.0):
                        truth = it["obs"] <= thr
                        sv = it["single"]; pub = it["published"]
                        dec_b = "reached" if hi <= thr else ("not reached" if lo > thr else "undetermined")
                        dec_rows.append(dict(problem=s, label=it["label"], thr=thr, obs=it["obs"], se=it["se"], truth=truth,
                                             single=sv, single_dec=sv <= thr, published=pub, pub_dec=pub <= thr, bound=(lo, hi), bound_dec=dec_b))
            res["loto"].append(dict(problem=s, label=it["label"], ghat_comp=gh_c, ghat_in=gh_i, cells=out_cells))
            c1, c2 = out_cells
            md.append(f"| {s} | {gh_c:g} | {it['regimen']} {it['endpoint']} | {it['obs']:.1f} ({it['obs'] - Z * it['se']:.1f} to {it['obs'] + Z * it['se']:.1f}) | "
                      f"{c1[1]:.1f} to {c1[2]:.1f} | {c1[3]} | {gh_i:g} | {c2[1]:.1f} to {c2[2]:.1f} | {c2[3]} |")
    md.append("\nSubtotal: " + "; ".join(f"{k}: of {v[0]} results, compatible {v[1]}, inside {v[2]}" for k, v in tallies.items()) + ".")
    gall_c = max(P[t]["gstar_comp"] for t in PROBS); gall_i = max(P[t]["gstar_in"] for t in PROBS)
    md.append(f"\nΓ̂ from all 5 problems (for the next new problem): compatible version {gall_c:g}, inside version {gall_i:g}. Theoretical guarantee under exchangeability: 5/6 ≈ 83%.\n")
    # decision comparison
    md += ["## 3. Decision comparison (observed point value taken as whether the threshold was actually reached)\n",
           "| Problem | Target | Threshold | Observed | Actually reached? | Published population model | Single population | Bound at Γ̂ | Bound decision |", "|---|---|---|---|---|---|---|---|---|"]
    cnt = dict(pub_wrong=0, single_wrong=0, bound_wrong=0, bound_unc=0, n=0)
    for d in dec_rows:
        cnt["n"] += 1
        cnt["pub_wrong"] += d["pub_dec"] != d["truth"]; cnt["single_wrong"] += d["single_dec"] != d["truth"]
        bw = (d["bound_dec"] == "reached" and not d["truth"]) or (d["bound_dec"] == "not reached" and d["truth"])
        cnt["bound_wrong"] += bw; cnt["bound_unc"] += d["bound_dec"] == "undetermined"
        yn = lambda b: "reached" if b else "not reached"
        md.append(f"| {d['problem']} | {d['label'].split('|')[1]} {d['label'].split('|')[3]} | {-d['thr']:.0f}% | {d['obs']:.1f} | {yn(d['truth'])} | "
                  f"{d['published']:.1f}, {yn(d['pub_dec'])}{'' if d['pub_dec'] == d['truth'] else ' ✗'} | {d['single']:.1f}, {yn(d['single_dec'])}{'' if d['single_dec'] == d['truth'] else ' ✗'} | "
                  f"{d['bound'][0]:.1f} to {d['bound'][1]:.1f} | {d['bound_dec']}{' ✗' if bw else ''} |")
    md.append(f"\nSubtotal ({cnt['n']} decisions): published population model wrong {cnt['pub_wrong']}; single population wrong {cnt['single_wrong']}; bounds wrong {cnt['bound_wrong']}, undetermined {cnt['bound_unc']}.")
    md.append("Note: 'actually reached' is judged from the observed point value, which has sampling error (SE 1.4 to 5.1 percentage points); results close to the threshold are judged unreliably.")
    res["decisions"] = dec_rows; res["decision_counts"] = cnt
    md.append(f"\nRun time {time.time() - t0:.0f} s.")
    json.dump(res, open(os.path.join(outdir, "s3_a_real_calib.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    text = "\n".join(md)
    open(os.path.join(outdir, "s3_a_real_calib.md"), "w", encoding="utf-8").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
