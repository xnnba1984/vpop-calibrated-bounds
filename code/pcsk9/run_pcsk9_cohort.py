# -*- coding: utf-8 -*-
"""
Generate and simulate a virtual patient cohort of the alirocumab model.

Arguments: <n patients> <seed> <output npz> [omega_scale] [molecular weight kDa]
[baseline PCSK9 mean] [sd]. omega_scale multiplies the between-subject sds (1 = the
published population model; >1 = a widened reference population). Regimens are
(dose mg, dosing interval in days, statin yes/no); interval 9999 means a single dose on
day 0. All regimens are simulated for 24 weeks, recorded once a week (predose).
Output: pools/pcsk9/pcsk9_pub_n100000_s1.npz.

Run from the archive root:
  python3 -I code/pcsk9/run_pcsk9_cohort.py 100000 1 pools/pcsk9/pcsk9_pub_n100000_s1.npz
"""
import os
os.environ.setdefault("NUMBA_NUM_THREADS", os.environ.get("VPOP_PROCS", "8"))   # leave CPU for other work
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import json, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pcsk9_model as pm

REGIMENS = [  # name, dose, interval, statin
    ("50mg_Q2W_statin", 50, 14, 1), ("75mg_Q2W_statin", 75, 14, 1), ("100mg_Q2W_statin", 100, 14, 1), ("150mg_Q2W_statin", 150, 14, 1),
    ("150mg_Q4W_statin", 150, 28, 1), ("200mg_Q4W_statin", 200, 28, 1), ("300mg_Q4W_statin", 300, 28, 1),
    ("300mg_Q8W_statin", 300, 56, 1), ("600mg_Q8W_statin", 600, 56, 1), ("600mg_Q12W_statin", 600, 84, 1),
    ("75mg_Q2W_nostatin", 75, 14, 0), ("150mg_Q2W_nostatin", 150, 14, 0), ("150mg_Q4W_nostatin", 150, 28, 0), ("300mg_Q4W_nostatin", 300, 28, 0),
    ("300mg_Q8W_nostatin", 300, 56, 0), ("600mg_Q12W_nostatin", 600, 84, 0),
    ("150mg_single_nostatin", 150, 9999, 0), ("300mg_single_nostatin", 300, 9999, 0), ("150mg_single_statin", 150, 9999, 1),
]
N_WEEKS = 24
KEEP_WEEKS = [1, 2, 4, 6, 8, 12, 16, 24]      # free PCSK9 and total drug concentration are saved for these weeks only


def main():
    n, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    omega_scale = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    mw = float(sys.argv[5]) if len(sys.argv) > 5 else pm.MW_KDA
    pb_mean = float(sys.argv[6]) if len(sys.argv) > 6 else pm.PB_MEAN
    pb_sd = float(sys.argv[7]) if len(sys.argv) > 7 else pm.PB_SD
    P = pm.sample_patients(n, seed, omega_scale, pb_mean, pb_sd)
    regs = np.array([[r[1], r[2], r[3]] for r in REGIMENS], dtype=np.float64)
    t0 = time.time()
    L, PF, CT = pm.simulate_cohort(P, regs, N_WEEKS, 0.1, pm.pack_theta(), mw)
    el = time.time() - t0
    ok = np.isfinite(L).all(axis=(1, 2))
    meta = dict(n=n, seed=seed, omega_scale=omega_scale, mw_kda=mw, pb_mean=pb_mean, pb_sd=pb_sd, dt=0.1, n_weeks=N_WEEKS, elapsed_sec=round(el, 1),
                source="Nolain et al. 2022, PMC9633469, Tables 3-4")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    np.savez_compressed(out, P=P.astype(np.float32), L=L, PF=PF[:, :, KEEP_WEEKS], CT=CT[:, :, KEEP_WEEKS], ok=ok,
                        regimens=np.array([r[0] for r in REGIMENS]), reg_table=regs, keep_weeks=np.array(KEEP_WEEKS),
                        param_names=np.array(pm.PARAM_NAMES), meta=json.dumps(meta))
    print(f"finished: {n} patients, {len(REGIMENS)} regimens, {int(ok.sum())} numerically valid, {el:.0f} s, output {out}")


if __name__ == "__main__":
    main()
