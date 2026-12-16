# -*- coding: utf-8 -*-
"""
Analysis E-3: replace the pharmacodynamic part of the reference model by a version back-calculated from Figure 4 of
the source paper, and check whether the main conclusions change.

The LDL-C curves in Figure 4 of the source paper do not match the PD parameters of its Table 4: Figure 4 implies
kout ≈ 0.215/day (table 0.260), a much flatter concentration-effect relation than γ = 11.6 (the structural model in
Supplementary Table S1 has γ = 5.38), and IC50 about 3.5-3.9 nM at baseline 5 nM (table 4.42). The implementation
follows Table 4. Three alternative reference models (other parameters unchanged): ALT1 back-calculated from Figure 4
(γ = 5.38, kout = 0.215, IC50 × 0.892); ALT2 only kout = 0.215; ALT3 only γ = 5.38, IC50 × 0.892. For each model and
the Table 4 version (BASE), the same 30,000 virtual patients (seed 1) are simulated; the script reports the residual
sum of squares of the reference population over the 9 Q2W calibration results, the point-prediction errors for the
9 Q4W held-out results, and reruns the real-data conformal calibration of analysis A (s3_a_real_calib.py).

Outputs: pools/calibration/pcsk9_<TAG>_n<n>_s1.npz, results/calibration/e3_<TAG>/ (output of s3_a_real_calib.py),
results/calibration/s3_e3_alt_reference.json and results/calibration/s3_e3_alt_reference.md.

Run from the archive root:
    python3 -I code/calibration/s3_e3_alt_reference.py results/calibration 30000 2
"""
import os
import sys
_threads = sys.argv[3] if len(sys.argv) > 3 else "2"
os.environ["NUMBA_NUM_THREADS"] = _threads
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import json, subprocess, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CODE, "ad_qsp")); sys.path.insert(0, os.path.join(CODE, "pcsk9")); sys.path.append(CODE)
import paths  # noqa: E402
import pcsk9_model as pm
import run_pcsk9_cohort as rc
import pk_lib

ALTS = {
    "BASE": ("source paper Table 4 (used in the earlier stage)", {}),
    "ALT1": ("back-calculated from Figure 4: γ = 5.38, kout = 0.215, IC50 × 0.892", dict(gamma=5.38, kout=0.215, IC50=6.03 * 0.8924)),
    "ALT2": ("only kout = 0.215 changed", dict(kout=0.215)),
    "ALT3": ("only γ = 5.38, IC50 × 0.892 changed", dict(gamma=5.38, IC50=6.03 * 0.8924)),
}


def build(tag, change, n, outpath):
    th = dict(pm.TH); th.update(change)
    P = pm.sample_patients(n, 1)
    regs = np.array([[r[1], r[2], r[3]] for r in rc.REGIMENS], dtype=np.float64)
    L, PF, CT = pm.simulate_cohort(P, regs, rc.N_WEEKS, 0.1, pm.pack_theta(th), pm.MW_KDA)
    ok = np.isfinite(L).all(axis=(1, 2))
    meta = dict(n=n, seed=1, alt=tag, change=change, dt=0.1, n_weeks=rc.N_WEEKS, source="Nolain et al. 2022, Tables 3-4, alternative version with PD parameters back-calculated from Figure 4")
    np.savez_compressed(outpath, P=P.astype(np.float32), L=L, PF=PF[:, :, rc.KEEP_WEEKS], CT=CT[:, :, rc.KEEP_WEEKS], ok=ok,
                        regimens=np.array([r[0] for r in rc.REGIMENS]), reg_table=regs, keep_weeks=np.array(rc.KEEP_WEEKS),
                        param_names=np.array(pm.PARAM_NAMES), meta=json.dumps(meta))
    return int(ok.sum())


def main():
    outdir = sys.argv[1]; os.makedirs(outdir, exist_ok=True)
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 30000
    cdir = paths.POOL_CAL; os.makedirs(cdir, exist_ok=True)
    arms = pk_lib.load_arm_data()
    q2 = [a for a in arms if a["interval"] == "Q2W" and a["endpoint"] == "trough"]
    q4 = [a for a in arms if a["interval"] == "Q4W"]
    t0 = time.time()
    rows = {}
    for tag, (desc, change) in ALTS.items():
        path = os.path.join(cdir, f"pcsk9_{tag}_n{n}_s1.npz")
        if not os.path.exists(path):
            nok = build(tag, change, n, path)
            print(f"{tag} pool: {nok}/{n} patients numerically valid ({time.time() - t0:.0f} s)", flush=True)
        C = pk_lib.PKCohort(path)
        gof = float(sum(((C.endpoint(a["regimen"], a["week"], a["endpoint"]).mean() - a["pct_change"]) / a["se"]) ** 2 for a in q2))
        err = [float(C.endpoint(a["regimen"], a["week"], a["endpoint"]).mean() - a["pct_change"]) for a in q4]
        sub = os.path.join(outdir, f"e3_{tag}")
        os.makedirs(sub, exist_ok=True)
        subprocess.run([sys.executable, "-I", os.path.join(HERE, "s3_a_real_calib.py"), path, sub, str(n)], check=True,
                       stdout=open(os.path.join(sub, "log.txt"), "w"), stderr=subprocess.STDOUT)
        J = json.load(open(os.path.join(sub, "s3_a_real_calib.json"), encoding="utf-8"))
        gs = {p: (v["gstar_comp"], v["gstar_in"]) for p, v in J["problems"].items()}
        comp = sum(1 for r in J["loto"] if r["cells"][0][3] != "incompatible"); ins = sum(1 for r in J["loto"] if r["cells"][0][3] == "inside")
        comp_i = sum(1 for r in J["loto"] if r["cells"][1][3] != "incompatible"); ins_i = sum(1 for r in J["loto"] if r["cells"][1][3] == "inside")
        rows[tag] = dict(desc=desc, gof_q2w=gof, q4w_errors=err, rmse=float(np.sqrt(np.mean(np.square(err)))), mean_err=float(np.mean(err)),
                         gstar=gs, ghat_comp=max(v[0] for v in gs.values()), ghat_in=max(v[1] for v in gs.values()),
                         loto_comp=(comp, ins), loto_in=(comp_i, ins_i), decisions=J["decision_counts"])
        print(f"{tag} done ({time.time() - t0:.0f} s)", flush=True)
    md = [f"# E-3 Do the main conclusions change when the PD part of the reference model is back-calculated from Figure 4? ({n} virtual patients)\n",
          "| Reference model | Residual sum of squares, 9 Q2W results | 9 Q4W results: mean error / RMSE (model minus observed) | Γ* per problem (compatible) | Γ̂ (compatible / inside) | Leave one trial out, compatible version: compatible / inside (of 9) | Inside version: compatible / inside | Decisions: model wrong / single population wrong / bounds wrong / undetermined (of 18) |",
          "|---|---|---|---|---|---|---|---|"]
    for tag, r in rows.items():
        d = r["decisions"]
        md.append(f"| {tag}: {r['desc']} | {r['gof_q2w']:.1f} | {r['mean_err']:+.1f} / {r['rmse']:.1f} | " + ", ".join(f"{v[0]:g}" for v in r["gstar"].values()) +
                  f" | {r['ghat_comp']:g} / {r['ghat_in']:g} | {r['loto_comp'][0]} / {r['loto_comp'][1]} | {r['loto_in'][0]} / {r['loto_in'][1]} | "
                  f"{d['pub_wrong']} / {d['single_wrong']} / {d['bound_wrong']} / {d['bound_unc']} |")
    md.append("\nSign of the errors: negative means the model predicts a larger reduction than observed (overestimates the effect). Problem order: DFI11565, CL-1003, CHOICE I statin stratum, CHOICE I no-statin stratum, CHOICE II.")
    md.append(f"\nRun time {time.time() - t0:.0f} s.")
    text = "\n".join(md)
    open(os.path.join(outdir, "s3_e3_alt_reference.md"), "w", encoding="utf-8").write(text + "\n")
    json.dump(rows, open(os.path.join(outdir, "s3_e3_alt_reference.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    print(text)


if __name__ == "__main__":
    main()
