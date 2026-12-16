# -*- coding: utf-8 -*-
"""
Analysis D: extended registry data - new out-of-sample checks and estimates of between-trial differences (alirocumab).

Data: the 6 original trials (data/pcsk9/arm_data_ldl.csv) plus the adult, ITT, predose rows with known statin status
from data/pcsk9/arm_data_ldl_ext.csv. NIPPON's background therapy is treated as no statin (sensitivity analysis: with
statin). Trials with unknown statin use (DM-INSULIN, CL-1532) are excluded; week 24 results of the same patients are not
reused. NIPPON and MSC14864 were in neither the modeling nor the validation data of the original model.
D1: NIPPON's own Q2W 150 mg arm predicts its Q4W 150 mg arm, using the Γ̂ fixed beforehand by analysis A.
D2: all Q2W predose results in the two-level model; which ΓB fits them jointly. D3: NIPPON or MSC14864 as a new trial
without data, predicted from all other data. D4: NIPPON added as a 6th extrapolation problem (Γ̂ with K = 6).

Inputs: pools/pcsk9/pcsk9_pub_n100000_s1.npz, the arm data, data/pcsk9/arm_data_ldl_ext.csv and
results/calibration/s3_a_real_calib.json. Outputs: results/calibration/s3_d_extended.json and
results/calibration/s3_d_extended.md.

Run from the archive root:
    python3 -I code/calibration/s3_d_extended.py pools/pcsk9/pcsk9_pub_n100000_s1.npz results/calibration 30000
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import csv, json, sys, time
import numpy as np
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CODE, "ad_qsp")); sys.path.insert(0, os.path.join(CODE, "pcsk9")); sys.path.append(CODE)
import paths  # noqa: E402
import pk_lib
from dualbound import DualBound, HierBound
from s3_c_hierarchical import pop_of

Z = 1.96
GRID = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
KEEP = ["COMBO I", "COMBO II", "FH I", "FH II", "HIGH FH", "LONG TERM", "OPTIONS I-A20", "OPTIONS I-A40", "OPTIONS II-R10", "OPTIONS II-R20",
        "ALTERNATIVE", "JAPAN", "NIPPON", "KT", "EAST", "J-IVUS", "MSC14864"]


def load_all(nippon_statin=0):
    rows = []
    for a in pk_lib.load_arm_data():
        if a["endpoint"] != "trough" and a["interval"] == "Q2W":
            continue
        rows.append(dict(pop=pop_of(a), regimen=a["regimen"], week=a["week"], endpoint=a["endpoint"], y=a["pct_change"], se=a["se"],
                         interval=a["interval"], src="original"))
    for r in csv.DictReader(open(os.path.join(paths.DATA_PCSK9, "arm_data_ldl_ext.csv"), encoding="utf-8")):
        # MSC14864 has only on-treatment results; used as a held-out target
        if r["trial"] not in KEEP or (r["analysis"] != "ITT" and r["trial"] != "MSC14864") or r["endpoint"] not in ("trough", "avg10to12"):
            continue
        if r["trial"] != "NIPPON" and r["endpoint"] != "trough":
            continue
        reg = r["regimen"]
        if r["trial"] == "NIPPON":
            reg = reg.replace("mixedstatin", "statin" if nippon_statin else "nostatin")
        elif r["statin"] == "":
            continue
        if int(r["week"]) != 12:                   # week 24 of the same patients is not reused
            continue
        rows.append(dict(pop=r["trial"], regimen=reg, week=int(r["week"]), endpoint="avg10_12" if r["endpoint"] == "avg10to12" else "trough",
                         y=float(r["pct_change"]), se=float(r["se"]), interval=r["interval"], src="extension"))
    return rows


def vec(C, r):
    if r["endpoint"] == "avg10_12":
        return C.pct_avg(r["regimen"], [10, 12])
    if r["endpoint"] == "avg9to12":
        return C.pct_avg(r["regimen"], [9, 10, 11, 12])
    return C.pct(r["regimen"], r["week"])


def judge(lo, hi, y, se):
    inside = lo <= y <= hi
    comp = not (y + Z * se < lo or y - Z * se > hi)
    return "inside" if inside else ("compatible" if comp else "incompatible")


def first_ok(flags):
    gs = np.inf
    for k in range(len(GRID) - 1, -1, -1):
        if flags[k]:
            gs = GRID[k]
        else:
            break
    return gs


def main():
    C = pk_lib.PKCohort(sys.argv[1], int(sys.argv[3]) if len(sys.argv) > 3 else 30000)
    outdir = sys.argv[2]; os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    res = {}
    md = [f"# D Extended data: new out-of-sample checks and between-trial differences (N = {C.N}, likelihood ratio z = {Z})\n"]
    # Γ̂ fixed beforehand from the other 5 extrapolation problems (analysis A)
    calib = json.load(open(os.path.join(outdir, "s3_a_real_calib.json"), encoding="utf-8"))
    gs_c = [v["gstar_comp"] for v in calib["problems"].values()]; gs_i = [v["gstar_in"] for v in calib["problems"].values()]
    ghat_c, ghat_i = max(gs_c), max(gs_i)
    md.append(f"Γ̂ from the 5 extrapolation problems of analysis A: compatible version {ghat_c:g}, inside version {ghat_i:g} (NIPPON and MSC14864 not used in this step).\n")

    # ---------- D1 NIPPON within one trial
    md.append("## D1 NIPPON: its own Q2W 150 mg arm predicts the Q4W 150 mg arm\n")
    md.append("| Background therapy as | Target | Observed (95% interval) | Published population model | Single population | Bound at Γ̂ = " + f"{ghat_c:g} | Bound at Γ̂ = {ghat_i:g} | Γ* (compatible / inside) |")
    md.append("|---|---|---|---|---|---|---|---|")
    d1 = {}
    for nst in (0, 1):
        rows = load_all(nst)
        nip = [r for r in rows if r["pop"] == "NIPPON"]
        cal = [r for r in nip if r["interval"] == "Q2W" and r["endpoint"] == "trough"]
        tg = [r for r in nip if r["interval"] == "Q4W"]
        G = np.column_stack([(vec(C, r) - r["y"]) / r["se"] for r in cal])
        D = DualBound(G)
        from ipmlp import IPMBound
        S = IPMBound(G.T, np.full(G.shape[1], -1.96), np.full(G.shape[1], 1.96))
        w0 = S.closest_to_reference(gamma=np.inf, rho=1.0)["w"]
        for r in tg:
            h = vec(C, r)
            bnd = {g: ((float(h.mean()),) * 2 if g <= 1 else (D.extreme(h, 0.0, g, "min", z=Z)["val"], D.extreme(h, 0.0, g, "max", z=Z)["val"])) for g in GRID}
            gsc = first_ok([judge(*bnd[g], r["y"], r["se"]) != "incompatible" for g in GRID]); gsi = first_ok([judge(*bnd[g], r["y"], r["se"]) == "inside" for g in GRID])
            bc = bnd[ghat_c if np.isfinite(ghat_c) else GRID[-1]]; bi = bnd[ghat_i if np.isfinite(ghat_i) else GRID[-1]]
            md.append(f"| {'with statin' if nst else 'no statin'} | {r['regimen']} {r['endpoint']} | {r['y']:.1f} ({r['y'] - Z * r['se']:.1f} to {r['y'] + Z * r['se']:.1f}) | {h.mean():.1f} | {h @ w0:.1f} | "
                      f"{bc[0]:.1f} to {bc[1]:.1f}, {judge(*bc, r['y'], r['se'])} | {bi[0]:.1f} to {bi[1]:.1f}, {judge(*bi, r['y'], r['se'])} | {gsc:g} / {gsi:g} |")
            d1[f"{nst}|{r['endpoint']}"] = dict(obs=r["y"], se=r["se"], published=float(h.mean()), single=float(h @ w0), bnd={str(k): v for k, v in bnd.items()}, gstar_comp=gsc, gstar_in=gsi)
            if nst == 0 and r["endpoint"] == "trough":
                res["nippon_gstar"] = dict(comp=gsc, inside=gsi)
    res["D1"] = d1
    print("\n".join(md), flush=True)

    # ---------- D2 between-trial differences
    rows = load_all(0)
    q2 = [r for r in rows if r["interval"] == "Q2W" and r["endpoint"] == "trough"]
    pops = sorted(set(r["pop"] for r in q2))
    Gs = [np.column_stack([(vec(C, r) - r["y"]) / r["se"] for r in q2 if r["pop"] == p]) for p in pops]
    H = HierBound(Gs)
    K = H.K
    md2 = [f"\n## D2 Between-trial differences: all Q2W predose data ({K} results, {len(pops)} populations)\n",
           f"95% quantile of chi-square with {K} df: {chi2.ppf(0.95, K):.1f}. Residual sum of squares of the reference population itself (unweighted): {sum(float((g.mean(0) ** 2).sum()) for g in Gs):.1f}.\n",
           "| Γ0 | " + " | ".join(f"ΓB={b:g}" for b in (1.0, 1.25, 1.5, 2.0, 3.0)) + " |", "|---|" + "---|" * 5]
    fit = {}
    for g0 in (1.5, 2.0, 3.0, 5.0):
        cells = []
        for gb in (1.0, 1.25, 1.5, 2.0, 3.0):
            v = H.gof_min(0.0, g0, 0.0, gb)["gof"]; fit[f"{g0}|{gb}"] = v
            cells.append(f"{v:.1f} (p={chi2.sf(v, K):.2g})")
        md2.append(f"| {g0:g} | " + " | ".join(cells) + " |")
        print(f"  D2 Γ0={g0} done ({time.time() - t0:.0f} s)", flush=True)
    # per population: standardized residuals under the reference population (which trials deviate most)
    md2.append("\nStandardized residuals of each population under the reference population (observed minus model value, in SE units):\n")
    md2.append("| Population | Calibration result | Observed | Published population model | Standardized residual |"); md2.append("|---|---|---|---|---|")
    for p in pops:
        for r in [x for x in q2 if x["pop"] == p]:
            m = float(vec(C, r).mean())
            md2.append(f"| {p} | {r['regimen']} week {r['week']} | {r['y']:.1f} | {m:.1f} | {(r['y'] - m) / r['se']:+.1f} |")
    res["D2_fit"] = fit
    print("\n".join(md2), flush=True)

    # ---------- D3 new trial
    md3 = ["\n## D3 NIPPON or MSC14864 as a new trial without any data\n",
           "Calibration: all other predose data (Q2W and Q4W, including the Q4W arms of the 6 original trials).\n",
           "| New trial | Target | Observed (95% interval) | Published population model | " + " | ".join(f"two-level Γ0={g0:g}, ΓB={gb:g}" for g0, gb in ((1.5, 1.5), (2.0, 1.5), (1.5, 2.0), (2.0, 2.0))) + " | pooled Γ=3 |",
           "|---|---|---|---|---|---|---|---|---|"]
    d3 = {}
    for target in ("NIPPON", "MSC14864"):
        cal_rows = [r for r in rows if r["pop"] != target and r["endpoint"] == "trough"]
        pp = sorted(set(r["pop"] for r in cal_rows)) + [target]
        Gs = [np.column_stack([(vec(C, r) - r["y"]) / r["se"] for r in cal_rows if r["pop"] == p]) if p != target else np.zeros((C.N, 0)) for p in pp]
        Ht = HierBound(Gs)
        s = len(pp) - 1
        for r in [x for x in rows if x["pop"] == target and x["interval"] == "Q4W"]:
            h = vec(C, r)
            cells = []
            for g0, gb in ((1.5, 1.5), (2.0, 1.5), (1.5, 2.0), (2.0, 2.0), (3.0, 1.0)):
                lo, hi, _, _ = Ht.bounds(h, s, 0.0, g0, 0.0, gb, z=Z)
                v = judge(lo, hi, r["y"], r["se"])
                cells.append(f"{lo:.1f} to {hi:.1f}, {v}")
                d3[f"{target}|{r['endpoint']}|{g0}|{gb}"] = dict(lo=lo, hi=hi, verdict=v, obs=r["y"], se=r["se"], published=float(h.mean()), regimen=r["regimen"])
            md3.append(f"| {target} | {r['regimen']} {r['endpoint']} | {r['y']:.1f} ({r['y'] - Z * r['se']:.1f} to {r['y'] + Z * r['se']:.1f}) | {h.mean():.1f} | " + " | ".join(cells) + " |")
        print(f"  D3 {target} done ({Ht.K} calibration results; {time.time() - t0:.0f} s)", flush=True)
    res["D3"] = d3
    print("\n".join(md3), flush=True)

    # ---------- D4 conformal calibration with K = 6
    gs6c = gs_c + [res["nippon_gstar"]["comp"]]; gs6i = gs_i + [res["nippon_gstar"]["inside"]]
    md4 = ["\n## D4 NIPPON as a 6th extrapolation problem\n",
           f"Γ* of the 6 problems (compatible version): {', '.join(f'{g:g}' for g in gs6c)}; Γ̂ = {max(gs6c):g}. Inside version: {', '.join(f'{g:g}' for g in gs6i)}; Γ̂ = {max(gs6i):g}.",
           f"Under exchangeability, the next new problem is compatible with its long-interval result (or the point value is inside the bound) with probability at least 6/7 ≈ 85.7%."]
    res["D4"] = dict(gstar_comp=gs6c, gstar_in=gs6i)
    print("\n".join(md4), flush=True)
    text = "\n".join(md + md2 + md3 + md4 + [f"\nRun time {time.time() - t0:.0f} s."])
    open(os.path.join(outdir, "s3_d_extended.md"), "w", encoding="utf-8").write(text + "\n")
    json.dump(res, open(os.path.join(outdir, "s3_d_extended.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)


if __name__ == "__main__":
    main()
