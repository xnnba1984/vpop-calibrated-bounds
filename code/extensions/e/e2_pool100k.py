#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Additional analysis e2: alirocumab calibration on the 30,000-patient pool versus the full 100,000-patient pool.

1. Checks that the 30,000-patient pool of the original analysis is the first 30,000 patients of
   pools/pcsk9/pcsk9_pub_n100000_s1.npz: all bounds of the 5 past problems are recomputed on those patients with
   the logic of code/calibration/s3_a_real_calib.py and compared with results/calibration/s3_a_real_calib.json;
   the parameter columns of the regenerated pool (pools/calibration/pcsk9_BASE_n30000_s1.npz) are compared with
   the first 30,000 patients of the main pool.
2. Recomputes on all 100,000 patients:
   - grid bounds of the 5 past problems, Γ*_k (inside and compatible criteria), Γ̂, and leave-one-trial-out Γ̂;
   - NIPPON (background treated as no statin, as in the main text), calibrated on its 150 mg Q2W arm only;
     Γ̂ = the largest Γ* of the 5 problems;
   - MSC14864: two-level model with Γ0 = ΓB = 1.5 (the original pair, not reselected on the larger pool),
     calibrated on all other predose data (as in code/calibration/s3_d3_msc.py);
   - bounds of the 12 held-out outcomes at their Γ̂: number inside, number compatible, mean width; the 7 outcomes
     from trials not used to build the model are reported separately.
   The same 12-outcome summary is computed on the first 30,000 patients as a check.
Single-population Q_min values come with numerical certificates (f/f1_qmin_cert.py) and certified outer bounds.
Inputs: pools/pcsk9/pcsk9_pub_n100000_s1.npz, pools/calibration/pcsk9_BASE_n30000_s1.npz,
data/pcsk9/arm_data_ldl.csv, data/pcsk9/arm_data_ldl_ext.csv, results/calibration/.
Output: results/extensions/e/e2_pool100k.partial.json (written part by part; reruns resume).
Run from the archive root:
  python3 -I code/extensions/e/e2_pool100k.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))  # archive code/ folder
import paths  # noqa: E402
OUTF = Path(paths.CODE_EXT) / "f"
for sub in (paths.CODE_CAL, paths.CODE_AD, paths.CODE_PCSK9):
    sys.path.append(sub)
sys.path.append(str(OUTF))
import pk_lib  # noqa: E402
from dualbound import DualBound, HierBound  # noqa: E402
from ipmlp import IPMBound  # noqa: E402
from s3_c_hierarchical import pop_of  # noqa: E402
import s3_d_extended as DX  # noqa: E402  (only load_all, vec and judge are used; main is not run)
from f1_qmin_cert import certify_gm, strip  # noqa: E402

Z = 1.96
GRID = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
PROBS = ["DFI11565", "CL-1003", "CHOICE I statin stratum", "CHOICE I no-statin stratum", "CHOICE II"]
IN_MODEL = {"DFI11565", "CL-1003"}
COH = Path(paths.PCSK9_POOL)
PART = Path(paths.ext("e", "e2_pool100k.partial.json"))
t0 = time.time()
res = json.loads(PART.read_text(encoding="utf-8")) if PART.exists() else {}


def save():
    tmp = PART.with_suffix(".tmp")
    tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    tmp.replace(PART)


def first_ok(flags):
    gs = np.inf
    for k in range(len(GRID) - 1, -1, -1):
        if flags[k]:
            gs = GRID[k]
        else:
            break
    return gs


def grid_bounds(D, h):
    """As in the original analysis: reference-population mean for Γ <= 1, otherwise the dual bound of the LR form with z = 1.96; also returns certified outer bounds and certificates."""
    out, certs = {}, {}
    for g in GRID:
        if g <= 1:
            m = float(h.mean())
            out[str(g)] = dict(lo=m, hi=m, lo_cert=m, hi_cert=m)
            continue
        lo = D.extreme(h, 0.0, g, "min", z=Z)["val"]; hi = D.extreme(h, 0.0, g, "max", z=Z)["val"]
        gm = D.gof_min(0.0, g)
        c = certify_gm(D, 0.0, g, gm)
        q_cert = max(c["used"], c["UB"])
        if q_cert > c["used"] + 1e-12:
            r = float(np.sqrt(q_cert + Z * Z))
            loc = D.extreme(h, 0.0, g, "min", r=r)["val"]; hic = D.extreme(h, 0.0, g, "max", r=r)["val"]
        else:
            loc, hic = lo, hi
        out[str(g)] = dict(lo=float(lo), hi=float(hi), lo_cert=float(loc), hi_cert=float(hic))
        certs[str(g)] = strip(c)
    return out, certs


def calib_part(C, tag):
    """Same logic as s3_a_real_calib.py (5 past problems)."""
    key = f"{tag}|calib"
    if key in res:
        return res[key]
    arms = pk_lib.load_arm_data()
    col = lambda a: (C.endpoint(a["regimen"], a["week"], a["endpoint"]) - a["pct_change"]) / a["se"]
    out = {}
    for p in PROBS:
        cal = [a for a in arms if pop_of(a) == p and a["interval"] == "Q2W" and a["endpoint"] == "trough"]
        tg = [a for a in arms if pop_of(a) == p and a["interval"] == "Q4W"]
        G = np.column_stack([col(a) for a in cal])
        D = DualBound(G)
        S = IPMBound(G.T, np.full(G.shape[1], -1.96), np.full(G.shape[1], 1.96))
        r0 = S.closest_to_reference(gamma=np.inf, rho=1.0)
        items, certs = [], None
        for a in tg:
            h = C.endpoint(a["regimen"], a["week"], a["endpoint"])
            bnd, cc = grid_bounds(D, h)
            certs = certs or cc
            items.append(dict(label=a["label"], obs=a["pct_change"], se=a["se"], published=float(h.mean()), single=float(h @ r0["w"]), bnd=bnd))

        def gstar(kind, use_cert=False):
            flags = []
            for g in GRID:
                good = True
                for it in items:
                    b = it["bnd"][str(g)]
                    lo, hi = (b["lo_cert"], b["hi_cert"]) if use_cert else (b["lo"], b["hi"])
                    if kind == "comp":
                        good &= not (it["obs"] + Z * it["se"] < lo or it["obs"] - Z * it["se"] > hi)
                    else:
                        good &= lo <= it["obs"] <= hi
                flags.append(good)
            return first_ok(flags)
        out[p] = dict(n_cal=len(cal), items=items, certs=certs, gstar_in=gstar("in"), gstar_comp=gstar("comp"),
                      gstar_in_cert=gstar("in", True), gstar_comp_cert=gstar("comp", True))
        print(f"[{tag}] {p}: Γ* (inside) {out[p]['gstar_in']:g}, Γ* (compatible) {out[p]['gstar_comp']:g} ({time.time() - t0:.0f} s)", flush=True)
    res[key] = out
    save()
    return out


def nippon_part(C, tag):
    key = f"{tag}|nippon"
    if key in res:
        return res[key]
    rows = DX.load_all(0)
    nip = [r for r in rows if r["pop"] == "NIPPON"]
    cal = [r for r in nip if r["interval"] == "Q2W" and r["endpoint"] == "trough"]
    tg = [r for r in nip if r["interval"] == "Q4W"]
    G = np.column_stack([(DX.vec(C, r) - r["y"]) / r["se"] for r in cal])
    D = DualBound(G)
    out = {}
    for r in tg:
        h = DX.vec(C, r)
        bnd, cc = grid_bounds(D, h)
        out[r["endpoint"]] = dict(obs=r["y"], se=r["se"], published=float(h.mean()), bnd=bnd, certs=cc, regimen=r["regimen"])
    res[key] = out
    save()
    print(f"[{tag}] NIPPON done ({time.time() - t0:.0f} s)", flush=True)
    return out


def msc_part(C, tag):
    key = f"{tag}|msc"
    if key in res:
        return res[key]
    rows = DX.load_all(0)
    target = "MSC14864"
    cal_rows = [r for r in rows if r["pop"] != target and r["endpoint"] == "trough"]
    pp = sorted(set(r["pop"] for r in cal_rows)) + [target]
    Gs = [np.column_stack([(DX.vec(C, r) - r["y"]) / r["se"] for r in cal_rows if r["pop"] == p]) if p != target else np.zeros((C.N, 0)) for p in pp]
    H = HierBound(Gs)
    s = len(pp) - 1
    out = {}
    for r in [x for x in rows if x["pop"] == target and x["interval"] == "Q4W"]:
        h = DX.vec(C, r)
        t1 = time.time()
        lo, hi, elo, ehi = H.bounds(h, s, 0.0, 1.5, 0.0, 1.5, z=Z)
        out[r["endpoint"]] = dict(lo=float(lo), hi=float(hi), obs=r["y"], se=r["se"], published=float(h.mean()), regimen=r["regimen"],
                                  gof_min=float(elo.get("gof_min", np.nan)), K=H.K, n_pops=len(pp) - 1, seconds=time.time() - t1)
    res[key] = out
    save()
    print(f"[{tag}] MSC14864 two-level (1.5, 1.5) done ({time.time() - t0:.0f} s)", flush=True)
    return out


def judge(lo, hi, y, se):
    if lo <= y <= hi:
        return "inside"
    return "compatible" if not (y + Z * se < lo or y - Z * se > hi) else "incompatible"


def summarize(tag, cal, nip, msc, use_cert=False):
    lo_k, hi_k = ("lo_cert", "hi_cert") if use_cert else ("lo", "hi")
    gk = "gstar_in_cert" if use_cert else "gstar_in"
    gck = "gstar_comp_cert" if use_cert else "gstar_comp"
    gstar = {p: cal[p][gk] for p in PROBS}
    ghat = max(gstar.values())
    rows = []
    for p in PROBS:
        g_loo = max(gstar[q] for q in PROBS if q != p)
        g_use = g_loo if np.isfinite(g_loo) else GRID[-1]
        for it in cal[p]["items"]:
            b = it["bnd"][str(float(g_use))]
            rows.append(dict(trial=("CHOICE I" if p.startswith("CHOICE I ") else p), problem=p, label=it["label"],
                             ghat=g_loo, lo=b[lo_k], hi=b[hi_k], obs=it["obs"], se=it["se"], verdict=judge(b[lo_k], b[hi_k], it["obs"], it["se"])))
    g_use = ghat if np.isfinite(ghat) else GRID[-1]
    for ep, d in nip.items():
        b = d["bnd"][str(float(g_use))]
        rows.append(dict(trial="NIPPON", problem="NIPPON", label=f"NIPPON|{d['regimen']}|{ep}", ghat=ghat, lo=b[lo_k], hi=b[hi_k], obs=d["obs"], se=d["se"],
                         verdict=judge(b[lo_k], b[hi_k], d["obs"], d["se"])))
    for ep, d in msc.items():
        rows.append(dict(trial="MSC14864", problem="MSC14864", label=f"MSC14864|{d['regimen']}|{ep}", ghat="two-level 1.5/1.5", lo=d["lo"], hi=d["hi"],
                         obs=d["obs"], se=d["se"], verdict=judge(d["lo"], d["hi"], d["obs"], d["se"])))
    oos = [r for r in rows if r["problem"] not in IN_MODEL]
    ins = lambda rs: sum(r["verdict"] == "inside" for r in rs)
    comp = lambda rs: sum(r["verdict"] != "incompatible" for r in rs)
    mw = lambda rs: float(np.mean([r["hi"] - r["lo"] for r in rs]))
    return dict(gstar_in=gstar, gstar_comp={p: cal[p][gck] for p in PROBS}, ghat_in=ghat,
                ghat_comp=max(cal[p][gck] for p in PROBS), rows=rows,
                all12=dict(n=len(rows), inside=ins(rows), compatible=comp(rows), mean_width=mw(rows)),
                oos7=dict(n=len(oos), inside=ins(oos), compatible=comp(oos), mean_width=mw(oos)),
                inmodel5=dict(n=len(rows) - len(oos), inside=ins([r for r in rows if r not in oos]),
                              compatible=comp([r for r in rows if r not in oos]), mean_width=mw([r for r in rows if r not in oos])))


def main():
    # ---------- 1a. parameter columns of the regenerated 30,000 pool versus the first 30,000 of the main pool
    if "pool_check" not in res:
        zm = np.load(COH, allow_pickle=False)
        zb = np.load(Path(paths.POOL_CAL) / "pcsk9_BASE_n30000_s1.npz", allow_pickle=False)
        Pm, Pb = zm["P"][:30000].astype(np.float64), zb["P"].astype(np.float64)
        same_cols = [int(j) for j in range(Pm.shape[1]) if np.array_equal(Pm[:, j], Pb[:, j])]
        res["pool_check"] = dict(main_N=int(zm["P"].shape[0]), main_meta=json.loads(str(zm["meta"])), base_meta=json.loads(str(zb["meta"])),
                                 param_names=[str(s) for s in zm["param_names"]], identical_columns_base_vs_main30k=same_cols,
                                 max_abs_diff_by_col=[float(np.abs(Pm[:, j] - Pb[:, j]).max()) for j in range(Pm.shape[1])])
        save()
    # ---------- 1b. first 30,000 patients: recompute and compare item by item with the original analysis
    C30 = pk_lib.PKCohort(str(COH), 30000)
    cal30 = calib_part(C30, "n30000")
    nip30 = nippon_part(C30, "n30000")
    if "v1_compare" not in res:
        A = json.loads((Path(paths.RES_CAL) / "s3_a_real_calib.json").read_text(encoding="utf-8"))
        E = json.loads((Path(paths.RES_CAL) / "s3_d_extended.json").read_text(encoding="utf-8"))
        diffs = []
        for p in PROBS:
            for it_v1, it in zip(A["problems"][p]["items"], cal30[p]["items"]):
                assert it_v1["label"] == it["label"]
                for g in GRID:
                    lo1, hi1 = it_v1["bnd"][str(g)]
                    diffs.append(max(abs(lo1 - it["bnd"][str(g)]["lo"]), abs(hi1 - it["bnd"][str(g)]["hi"])))
        nd = []
        for ep in ("trough", "avg10_12"):
            for g in GRID:
                lo1, hi1 = E["D1"][f"0|{ep}"]["bnd"][str(g)]
                b = nip30[ep]["bnd"][str(g)]
                nd.append(max(abs(lo1 - b["lo"]), abs(hi1 - b["hi"])))
        gs_same = all(A["problems"][p]["gstar_in"] == cal30[p]["gstar_in"] and A["problems"][p]["gstar_comp"] == cal30[p]["gstar_comp"] for p in PROBS)
        res["v1_compare"] = dict(max_abs_diff_calib_bounds=float(max(diffs)), max_abs_diff_nippon_bounds=float(max(nd)), gstar_identical=bool(gs_same),
                                 dfi_300q4w_hi_gamma4=[it for it in cal30["DFI11565"]["items"] if "300mg_Q4W" in it["label"]][0]["bnd"]["4.0"]["hi"])
        save()
        print(f"comparison with the original analysis: {res['v1_compare']}", flush=True)
    msc30 = msc_part(C30, "n30000")
    del C30
    # ---------- 2. all 100,000 patients
    C100 = pk_lib.PKCohort(str(COH))
    assert C100.N == 100000
    cal100 = calib_part(C100, "n100000")
    nip100 = nippon_part(C100, "n100000")
    msc100 = msc_part(C100, "n100000")
    res["summary"] = {"n30000": summarize("n30000", cal30, nip30, msc30), "n100000": summarize("n100000", cal100, nip100, msc100),
                      "n30000_cert": summarize("n30000", cal30, nip30, msc30, True), "n100000_cert": summarize("n100000", cal100, nip100, msc100, True)}
    res["done"] = True
    res["seconds_last_run"] = time.time() - t0
    save()
    for k, s in res["summary"].items():
        print(k, "Γ* (inside)", s["gstar_in"], "Γ̂", s["ghat_in"], "all 12:", s["all12"], "out-of-sample 7:", s["oos7"], flush=True)
    print(f"done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
