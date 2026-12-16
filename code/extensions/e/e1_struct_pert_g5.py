#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Additional analysis e1: structural-parameter sensitivity redone at the calibrated limit Γ̂ = 5.

Repeats the setting of code/calibration/s3_e_struct_pert.py (which used Γ = 3), changing only the limit and adding
three alternative reference models:
  - the same 20,000 virtual patients (pcsk9_model.sample_patients(20000, 1)), step 0.1 day, 24 weeks, 5 regimens;
  - each of the 16 structural parameters of Table 4 multiplied by 0.8 and 1.2; F and Imax shifted by ±0.3 on the
    logit scale (same theta_with as the original analysis);
  - three alternative reference models (as in code/calibration/s3_e3_alt_reference.py): ALT1 γ = 5.38,
    kout = 0.215, IC50 × 0.8924; ALT2 kout = 0.215 only; ALT3 γ = 5.38 and IC50 × 0.8924 only;
  - calibration: the five Q2W arms of the phase 2 trials (DFI11565 x3, CL-1003, DFI11566), LR form, z = 1.96;
  - targets: 300 mg Q4W week 12 and 600 mg Q12W week 24 (with statin, predose).
For each setting it reports Q of the reference population, Q_min at Γ = 3 and 5 (with numerical certificates),
the single-population point prediction, the Γ = 3 bounds (check against the original analysis), the Γ = 5
bounds (main result), and the certified outer bounds. Metric (as in code/diagnostics/struct_shift_summary.py):
the largest shift of either bound end from the published parameter table, max(|lo − lo_0|, |hi − hi_0|), over
changes compatible with the calibration data.
Inputs: data/pcsk9/arm_data_ldl.csv. Simulations are cached in pools/extensions_e/e1_cache/; results are written
setting by setting to results/extensions/e/e1_struct_pert_g5.partial.json (reruns resume).
Run from the archive root:
  python3 -I code/extensions/e/e1_struct_pert_g5.py
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
HERE0 = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(HERE0, "e1_numba_cache"))
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(HERE0)
sys.path.insert(0, str(HERE.parent.parent))  # archive code/ folder
import paths  # noqa: E402
OUTF = Path(paths.CODE_EXT) / "f"
for sub in (paths.CODE_CAL, paths.CODE_AD, paths.CODE_PCSK9):
    sys.path.append(sub)
sys.path.append(str(OUTF))
import pcsk9_model as pm  # noqa: E402
import pk_lib  # noqa: E402
from dualbound import DualBound  # noqa: E402
from ipmlp import IPMBound  # noqa: E402
from f1_qmin_cert import certify_gm, strip  # noqa: E402

Z = 1.96
GAMMAS = (3.0, 5.0)
N_PAT = 20000
REGS = {"50mg_Q2W_statin": (50, 14, 1), "100mg_Q2W_statin": (100, 14, 1), "150mg_Q2W_statin": (150, 14, 1),
        "300mg_Q4W_statin": (300, 28, 1), "600mg_Q12W_statin": (600, 84, 1)}
PERT = ["CL", "kclear", "kdeg", "Q", "Vc", "ka", "F", "kD", "kon", "Vp", "kout", "Imax", "IC50", "gamma", "V_STATIN", "Imax_STATIN"]
ALTS = {
    "ALT1": ("back-calculated from Figure 4: γ = 5.38, kout = 0.215, IC50 × 0.892", dict(gamma=5.38, kout=0.215, IC50=6.03 * 0.8924)),
    "ALT2": ("only kout = 0.215 changed", dict(kout=0.215)),
    "ALT3": ("only γ = 5.38, IC50 × 0.892 changed", dict(gamma=5.38, IC50=6.03 * 0.8924)),
}
CACHE = Path(paths.POOL_EXT_E) / "e1_cache"
PART = Path(paths.ext("e", "e1_struct_pert_g5.partial.json"))


def theta_with(name, direction):
    """Identical to theta_with in code/calibration/s3_e_struct_pert.py."""
    th = dict(pm.TH)
    if name is None:
        return pm.pack_theta(th), "published value"
    if name in ("F", "Imax"):
        p = th[name]; lg = np.log(p / (1 - p)) + 0.3 * direction
        th[name] = float(1 / (1 + np.exp(-lg)))
        if name == "Imax" and th["Imax"] + th["Imax_STATIN"] >= 0.995:
            th["Imax"] = 0.995 - th["Imax_STATIN"]
        tag = f"logit {'+' if direction > 0 else '−'}0.3 ({th[name]:.3f})"
    else:
        f = 1.2 if direction > 0 else 0.8
        th[name] = th[name] * f
        if name == "Imax_STATIN" and th["Imax"] + th["Imax_STATIN"] >= 0.995:
            th["Imax_STATIN"] = 0.995 - th["Imax"]
        tag = f"×{f}"
    return pm.pack_theta(th), tag


def settings():
    out = [("BASE", None, 0, "published value", None)]
    for name in PERT:
        for d in (-1, +1):
            out.append((f"{name}_{'m' if d < 0 else 'p'}", name, d, None, None))
    for tag, (desc, change) in ALTS.items():
        out.append((tag, None, 0, desc, change))
    return out


def main():
    t0 = time.time()
    CACHE.mkdir(parents=True, exist_ok=True)
    res = json.loads(PART.read_text(encoding="utf-8")) if PART.exists() else {}
    arms = pk_lib.load_arm_data()
    cal = [a for a in arms if a["interval"] == "Q2W" and a["phase"] == "2"]
    names = list(REGS)
    regs = np.array([REGS[k] for k in names], dtype=np.float64)
    Ppat = pm.sample_patients(N_PAT, 1)
    print(f"calibration arms: {[a['label'] for a in cal]}", flush=True)
    for tag, name, direction, desc, change in settings():
        if tag in res:
            continue
        cpath = CACHE / f"{tag}.npz"
        if cpath.exists():
            z = np.load(cpath)
            G, H = z["G"], z["H"]
            label = str(z["label"])
        else:
            if change is None:
                th, label = theta_with(name, direction)
            else:
                thd = dict(pm.TH); thd.update(change)
                th, label = pm.pack_theta(thd), desc
            t1 = time.time()
            L, _, _ = pm.simulate_cohort(Ppat, regs, 24, 0.1, th, pm.MW_KDA)
            pct = lambda r, w: 100.0 * (L[:, names.index(r), w].astype(np.float64) - 1.0)
            G = np.column_stack([(pct(a["regimen"], a["week"]) - a["pct_change"]) / a["se"] for a in cal])
            H = np.column_stack([pct("300mg_Q4W_statin", 12), pct("600mg_Q12W_statin", 24)])
            assert np.isfinite(G).all() and np.isfinite(H).all()
            np.savez_compressed(cpath, G=G, H=H, label=label)
            print(f"{tag} simulation took {time.time() - t1:.0f} s", flush=True)
        D = DualBound(G)
        S = IPMBound(G.T, np.full(G.shape[1], -Z), np.full(G.shape[1], Z))
        r0 = S.closest_to_reference(gamma=np.inf, rho=1.0)
        rec = dict(tag=tag, param=name or ("(published value)" if tag == "BASE" else tag), change=label, kind=("base" if tag == "BASE" else ("alt" if change else "struct")),
                   gof_ref=float((G.mean(0) ** 2).sum()), single_feasible=bool(r0["feasible"]), qmin={}, cert={})
        for g in GAMMAS:
            gm = D.gof_min(0.0, g)
            c = certify_gm(D, 0.0, g, gm)
            rec["qmin"][str(g)] = float(gm["gof"])
            rec["cert"][str(g)] = strip(c)
        for j, key in enumerate(("300Q4W", "600Q12W")):
            h = H[:, j]
            d = dict(ref=float(h.mean()), single=float(h @ r0["w"]) if r0["feasible"] else None)
            for g in GAMMAS:
                lo = D.extreme(h, 0.0, g, "min", z=Z)["val"]; hi = D.extreme(h, 0.0, g, "max", z=Z)["val"]
                c = rec["cert"][str(g)]
                q_cert = max(c["used"], c["UB"])
                if q_cert > c["used"] + 1e-12:
                    r = float(np.sqrt(q_cert + Z * Z))
                    loc = D.extreme(h, 0.0, g, "min", r=r)["val"]; hic = D.extreme(h, 0.0, g, "max", r=r)["val"]
                else:
                    loc, hic = lo, hi
                d[str(g)] = dict(lo=float(lo), hi=float(hi), lo_cert=float(loc), hi_cert=float(hic))
            rec[key] = d
        res[tag] = rec
        tmp = PART.with_suffix(".tmp")
        tmp.write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
        tmp.replace(PART)
        b3, b5 = rec["300Q4W"], rec["600Q12W"]
        print(f"{tag} {label}: Qmin(3) {rec['qmin']['3.0']:.2f} Qmin(5) {rec['qmin']['5.0']:.2f}; 300Q4W Γ5 {b3['5.0']['lo']:.1f}–{b3['5.0']['hi']:.1f}; "
              f"600Q12W Γ5 {b5['5.0']['lo']:.1f}–{b5['5.0']['hi']:.1f} ({time.time() - t0:.0f} s)", flush=True)
    res["_done"] = True
    PART.write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"done ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
