# -*- coding: utf-8 -*-
"""
Analysis C: two-level model in which different trials are different populations (alirocumab, registry data).

Base population Q0 has density ratio at most Γ0 relative to the reference (published population model); each trial
(or stratum) population Q_t has density ratio at most ΓB relative to Q0. ΓB = 1 is pooled calibration (one shared
population); Γ0 = 1 lets each trial deviate separately from the reference. Compatibility uses the joint confidence
region of all standardized residuals (likelihood-ratio form, squared radius = GOF_min + z^2).
Populations (7): DFI11565, CL-1003, DFI11566, MONO, CHOICE I statin stratum, CHOICE I no-statin stratum, CHOICE II.
Calibration: the 9 Q2W predose results; held out: the 9 Q4W results. Reports (1) the minimum attainable residual sum
of squares under each (Γ0, ΓB), (2) held-out checks, (3) leave one trial out as a new trial without data, and
(4) leave out only the Q4W results of the predicted trial (borrowing).

Input: pools/pcsk9/pcsk9_pub_n100000_s1.npz and the arm data read by pk_lib. Outputs:
results/calibration/s3_c_hierarchical.json and results/calibration/s3_c_hierarchical.md.

Run from the archive root:
    python3 -I code/calibration/s3_c_hierarchical.py pools/pcsk9/pcsk9_pub_n100000_s1.npz results/calibration 30000 1.96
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
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CODE, "ad_qsp")); sys.path.insert(0, os.path.join(CODE, "pcsk9")); sys.path.append(CODE)
import paths  # noqa: E402
import pk_lib
from dualbound import HierBound

ZOBS = 1.96


def pop_of(a):
    if a["trial"] == "CHOICE I":
        return "CHOICE I statin stratum" if a["statin"] == 1 else "CHOICE I no-statin stratum"
    return a["trial"]


POPS = ["DFI11565", "CL-1003", "DFI11566", "MONO", "CHOICE I statin stratum", "CHOICE I no-statin stratum", "CHOICE II"]


def configs():
    out = []
    for g in (1.5, 2.0, 3.0, 4.0, 6.0):
        out.append(("pooled", g, 1.0))
    for g in (1.5, 2.0, 3.0, 4.0, 6.0):
        out.append(("separate", 1.0, g))
    for g0 in (1.5, 2.0, 3.0):
        for gb in (1.25, 1.5, 2.0):
            out.append(("two-level", g0, gb))
    return out


def label(kind, g0, gb):
    if kind == "pooled":
        return f"pooled Γ={g0:g}"
    if kind == "separate":
        return f"separate Γ={gb:g}"
    return f"two-level Γ0={g0:g}, ΓB={gb:g}"


def judge(lo, hi, obs, se):
    lo95, hi95 = obs - ZOBS * se, obs + ZOBS * se
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "empty"
    if lo <= obs <= hi:
        return "inside"
    return "compatible" if not (hi95 < lo or lo95 > hi) else "incompatible"


def main():
    C = pk_lib.PKCohort(sys.argv[1], int(sys.argv[3]) if len(sys.argv) > 3 else 30000)
    outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
    z = float(sys.argv[4]) if len(sys.argv) > 4 else 1.96
    arms = pk_lib.load_arm_data()
    cal = [a for a in arms if a["interval"] == "Q2W" and a["endpoint"] == "trough"]
    held = [a for a in arms if a["interval"] == "Q4W"]
    col = lambda a: (C.endpoint(a["regimen"], a["week"], a["endpoint"]) - a["pct_change"]) / a["se"]

    def glist(rows, pops):
        return [np.column_stack([col(a) for a in rows if pop_of(a) == p]) if any(pop_of(a) == p for a in rows) else np.zeros((C.N, 0)) for p in pops]

    t0 = time.time()
    res = dict(N=C.N, z=z, fit={}, heldout={}, loto={})
    # ---------- 1. fit
    H_cal = HierBound(glist(cal, POPS))
    all_rows = cal + [a for a in held if a["endpoint"] == "trough"] + [a for a in held if a["endpoint"] != "trough"][:0]
    all_rows = [a for a in arms if a["endpoint"] == "trough"]                       # all 17 predose results
    all_rows += [a for a in arms if a["endpoint"] != "trough" and a["interval"] == "Q4W"]   # add the CHOICE II Q4W week 9-12 average
    H_all = HierBound(glist(all_rows, POPS))
    K_cal, K_all = H_cal.K, H_all.K
    fit_md = [f"## 1. Fit: minimum attainable residual sum of squares (standardized units)\n",
              f"Chi-square 95% quantile for the {K_cal} calibration results (Q2W) {chi2.ppf(0.95, K_cal):.1f}; for all {K_all} results {chi2.ppf(0.95, K_all):.1f}. Reference population itself (unweighted): calibration {float(sum((g.mean(0) ** 2).sum() for g in H_cal.G)):.1f}, all {float(sum((g.mean(0) ** 2).sum() for g in H_all.G)):.1f}.\n",
              "| Setting | Calibration results | p value | All results | p value |", "|---|---|---|---|---|"]
    for kind, g0, gb in configs() + [("pooled", 10.0, 1.0), ("pooled", 30.0, 1.0), ("two-level", 2.0, 3.0), ("two-level", 3.0, 3.0)]:
        a = H_cal.gof_min(0.0, g0, 0.0, gb)["gof"]; b = H_all.gof_min(0.0, g0, 0.0, gb)["gof"]
        res["fit"][label(kind, g0, gb)] = dict(cal=a, all=b, p_cal=float(chi2.sf(a, K_cal)), p_all=float(chi2.sf(b, K_all)))
        fit_md.append(f"| {label(kind, g0, gb)} | {a:.2f} | {chi2.sf(a, K_cal):.3f} | {b:.2f} | {chi2.sf(b, K_all):.2g} |")
    print("\n".join(fit_md), flush=True)
    print(f"(fit part: {time.time() - t0:.0f} s)", flush=True)

    # ---------- 2. held-out check
    ho_md = [f"\n## 2. Held-out check (calibration on the {K_cal} Q2W results, likelihood-ratio form z = {z})\n"]
    summary = []
    for kind, g0, gb in configs():
        lab = label(kind, g0, gb)
        rows = []
        for a in held:
            s = POPS.index(pop_of(a))
            h = C.endpoint(a["regimen"], a["week"], a["endpoint"])
            lo, hi, _, _ = H_cal.bounds(h, s, 0.0, g0, 0.0, gb, z=z)
            rows.append(dict(label=a["label"], obs=a["pct_change"], se=a["se"], lo=lo, hi=hi, verdict=judge(lo, hi, a["pct_change"], a["se"])))
        res["heldout"][lab] = rows
        n_in = sum(r["verdict"] == "inside" for r in rows); n_ok = sum(r["verdict"] in ("inside", "compatible") for r in rows)
        wid = float(np.median([r["hi"] - r["lo"] for r in rows]))
        summary.append((lab, n_in, n_ok, wid))
        print(f"  {lab}: inside {n_in}/9, inside or compatible {n_ok}/9, median width {wid:.1f} (elapsed {time.time() - t0:.0f} s)", flush=True)
    ho_md += ["| Setting | Inside | Inside or compatible | Median bound width |", "|---|---|---|---|"]
    ho_md += [f"| {lab} | {a}/9 | {b}/9 | {w:.1f} |" for lab, a, b, w in summary]
    # per-result details for representative settings
    pick = [label("pooled", 3.0, 1.0), label("separate", 1.0, 3.0), label("two-level", 2.0, 1.5), label("two-level", 3.0, 1.5)]
    ho_md += ["\nPer-result details (bound, verdict):\n", "| Held-out result | Observed (95% interval) | " + " | ".join(pick) + " |", "|---|---|" + "---|" * len(pick)]
    for i, a in enumerate(held):
        cells = []
        for lab in pick:
            r = res["heldout"][lab][i]
            cells.append(f"{r['lo']:.1f} to {r['hi']:.1f}, {r['verdict']}")
        ho_md.append(f"| {a['trial']} {a['regimen']} {a['endpoint']} | {a['pct_change']:.1f} ({a['pct_change'] - ZOBS * a['se']:.1f} to {a['pct_change'] + ZOBS * a['se']:.1f}) | " + " | ".join(cells) + " |")
    print("\n".join(ho_md), flush=True)

    # ---------- 3, 4. leave one trial out
    LO = []
    # The two endpoints of the same patients are not both used for calibration: the Q4W week 9-12 average is only a prediction target
    trough_rows = [a for a in arms if a["endpoint"] == "trough"]
    CF3 = [("two-level", 2.0, 1.25), ("two-level", 3.0, 1.25), ("two-level", 2.0, 1.5), ("two-level", 3.0, 1.5), ("pooled", 3.0, 1.0)]
    CF4 = [("separate", 1.0, 2.0), ("separate", 1.0, 3.0), ("pooled", 3.0, 1.0), ("pooled", 5.0, 1.0),
           ("two-level", 2.0, 1.25), ("two-level", 3.0, 1.25), ("two-level", 2.0, 1.5), ("two-level", 3.0, 1.5)]
    sections = [
        ("3", "new_trial", "the whole trial treated as a new trial without any data: its Q4W results predicted from all data (Q2W and Q4W) of the other trials", CF3),
        ("4", "borrow", "only the Q4W results of the predicted trial removed: its Q4W results predicted from its own Q2W data plus all data of the other trials", CF4),
    ]
    for sec, mode, title, cfs in sections:
        md_ = [f"\n## {sec}. Leave one trial out ({mode}): {title}\n",
               "| Predicted trial | Target | Observed (95% interval) | " + " | ".join(label(*c) for c in cfs) + " |",
               "|---|---|---|" + "---|" * len(cfs)]
        tally = {}
        for p in ("DFI11565", "CL-1003", "CHOICE I statin stratum", "CHOICE I no-statin stratum", "CHOICE II"):
            if mode == "new_trial":
                rows_c = [a for a in trough_rows if pop_of(a) != p]
            else:
                rows_c = [a for a in trough_rows if not (pop_of(a) == p and a["interval"] == "Q4W")]
            pops = [q for q in POPS if q != p] + [p]
            H = HierBound(glist(rows_c, pops))
            sidx = len(pops) - 1
            gm_note = []
            for a in [x for x in held if pop_of(x) == p]:
                h = C.endpoint(a["regimen"], a["week"], a["endpoint"])
                cells = []
                for kind, g0, gb in cfs:
                    lo, hi, _, _ = H.bounds(h, sidx, 0.0, g0, 0.0, gb, z=z)
                    v = judge(lo, hi, a["pct_change"], a["se"])
                    key = label(kind, g0, gb)
                    tally.setdefault(key, []).append((v, hi - lo))
                    cells.append(f"{lo:.1f} to {hi:.1f}, {v}")
                    res.setdefault(f"loto_{mode}", {}).setdefault(key, []).append(dict(label=a["label"], lo=lo, hi=hi, verdict=v))
                md_.append(f"| {p} | {a['regimen']} {a['endpoint']} | {a['pct_change']:.1f} ({a['pct_change'] - ZOBS * a['se']:.1f} to {a['pct_change'] + ZOBS * a['se']:.1f}) | " + " | ".join(cells) + " |")
            fit = {label(*c): H.gof_min(0.0, c[1], 0.0, c[2])["gof"] for c in cfs}
            res.setdefault(f"loto_{mode}_fit", {})[p] = dict(K=H.K, gof=fit)
            print(f"  [{mode}] predicted {p} ({H.K} calibration results; elapsed {time.time() - t0:.0f} s)", flush=True)
        md_.append("\nSubtotal:\n")
        md_.append("| Setting | Inside | Inside or compatible | Median bound width |")
        md_.append("|---|---|---|---|")
        for k, vs in tally.items():
            md_.append(f"| {k} | {sum(v == 'inside' for v, _ in vs)}/{len(vs)} | {sum(v in ('inside', 'compatible') for v, _ in vs)}/{len(vs)} | {np.median([w for _, w in vs]):.1f} |")
        md_.append("\nMinimum residual sum of squares in each run (number of calibration results; each setting):")
        for p, d in res[f"loto_{mode}_fit"].items():
            md_.append(f"- {p} ({d['K']} results, chi-square 95% quantile {chi2.ppf(0.95, d['K']):.1f}): " + "; ".join(f"{k} {v:.1f}" for k, v in d["gof"].items()))
        print("\n".join(md_), flush=True)
        LO += md_
    md = [f"# C Two-level model: population differences between trials (N = {C.N}, z = {z})\n"] + fit_md + ho_md + LO + [f"\nRun time {time.time() - t0:.0f} s."]
    json.dump(res, open(os.path.join(outdir, "s3_c_hierarchical.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    open(os.path.join(outdir, "s3_c_hierarchical.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
