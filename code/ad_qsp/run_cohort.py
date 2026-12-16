# -*- coding: utf-8 -*-
"""
Generate and simulate a cohort of plausible virtual patients of the AD QSP model;
save baseline states and EASI under each scenario.

Reference distributions (--spec):
  pub      the published virtual population: ln k_n ~ N(mu_n, sigma_n^2), parameters independent
  wideA    widened: ln k_n ~ N(mu_n, (kappa * max(sigma_n, floor))^2), default kappa=1.5, floor=0.2
  pubcorr  published marginals unchanged, with correlation added only between the parameter
           pairs given in --widen (format b2:b4:-0.8)
  pubwide  published population, but the parameters listed in --widen are drawn uniformly over
           the prior search range (used to widen a drug's pathway-strength parameters when that
           drug is held out)
  box      prior search range: for parameters with a mu search interval [a, a+1] in Table S6 of
           the model paper, ln k_n ~ U[a - pad, a + 1 + pad] (default pad=1); for the 11 parameters
           whose mu is set by a half-life, ln k_n ~ N(mu_n, halfsd^2) (default 0.5)
Input: mu.csv and sigma.csv of the public model code (code/third_party/AD_QSP_model).
Output npz (pools/ad_qsp/): logX (n,51) float32, Y0 (n,14) float32 baseline states,
Ecal (n,10,14) float32, Ehyp (n,36,3) float32, ok (n,) bool, plus scenario names, time
points, parameter names and generation settings.

Run from the archive root:
  python3 -I code/ad_qsp/run_cohort.py --spec pub --n 100000 --seed 1 --repo code/third_party/AD_QSP_model --out pools/ad_qsp/cohort_pub_n100000_s1.npz
  widened pools:
  python3 -I code/ad_qsp/run_cohort.py --spec pubwide --widen "<params>" --pad 1.0 --n 100000 --seed 1 --repo code/third_party/AD_QSP_model --out pools/ad_qsp/cohort_pubwide_<TAG>_n100000_s1.npz
"""
import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import adqsp  # noqa: E402

# Table S6 of the model paper: lower end a of the mu search interval [a, a+1]. None means mu is set by a half-life and has no search interval.
MU_RANGE_LO = {
    "k1": 0, "k2": -2, "k3": 2, "k5": 2, "k6": 3, "k7": 2, "k8": 4, "k9": -4, "k10": -6,
    "k11": 5, "k12": 9, "k13": 6, "k14": 8, "k15": 4, "k16": 2, "k17": 1, "k18": 1, "k19": 1,
    "k20": 1, "k21": 0, "k22": 2, "k23": 4, "k24": 4, "k25": 0, "k26": 1,
    "b1": -9, "b2": -4, "b3": -4, "b4": -1, "b5": -3, "b6": 0, "b7": -8, "b8": -4, "b9": -3,
    "d2": -3, "d3": 1, "d4": -2, "d5": -6, "d6": -6, "d7": -9,
    "d1": None, "d8": None, "d9": None, "d10": None, "d11": None, "d12": None, "d13": None,
    "d14": None, "d15": None, "d16": None, "d17": None,
}


def sample_logx(spec, n, seed, mu, sigma, kappa=1.5, floor=0.2, pad=1.0, halfsd=0.5, widen=()):
    rng = np.random.default_rng(seed)
    if spec == "pub":
        return mu[None, :] + rng.standard_normal((n, 51)) * np.abs(sigma)[None, :]
    if spec == "pubcorr":
        # published marginals unchanged; correlation added only between the parameter pairs in widen: format "b2:b4:-0.8"
        zz = rng.standard_normal((n, 51))
        for item in widen:
            n1, n2, r = item.split(":")
            j1, j2, r = adqsp.PARAM_NAMES.index(n1), adqsp.PARAM_NAMES.index(n2), float(r)
            zz[:, j2] = r * zz[:, j1] + np.sqrt(1.0 - r * r) * zz[:, j2]
        return mu[None, :] + zz * np.abs(sigma)[None, :]
    if spec == "pubwide":
        # published population, but the parameters in widen are uniform over the prior search range: ln k ~ U[a - pad, a + 1 + pad]
        out = mu[None, :] + rng.standard_normal((n, 51)) * np.abs(sigma)[None, :]
        for name in widen:
            j = adqsp.PARAM_NAMES.index(name)
            a = MU_RANGE_LO[name]
            if a is None:
                raise ValueError(f"{name} has no prior search interval")
            out[:, j] = rng.uniform(a - pad, a + 1 + pad, n)
        return out
    if spec == "wideA":
        sd = kappa * np.maximum(np.abs(sigma), floor)
        return mu[None, :] + rng.standard_normal((n, 51)) * sd[None, :]
    if spec == "box":
        out = np.empty((n, 51))
        for j, name in enumerate(adqsp.PARAM_NAMES):
            a = MU_RANGE_LO[name]
            if a is None:
                out[:, j] = mu[j] + rng.standard_normal(n) * halfsd
            else:
                out[:, j] = rng.uniform(a - pad, a + 1 + pad, n)
        return out
    raise ValueError(spec)


def _work(X):
    return adqsp.simulate_chunk(X)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--procs", type=int, default=int(os.environ.get("VPOP_PROCS", "8")))   # default 8 processes, leaving CPU for other work
    ap.add_argument("--kappa", type=float, default=1.5)
    ap.add_argument("--floor", type=float, default=0.2)
    ap.add_argument("--pad", type=float, default=1.0)
    ap.add_argument("--halfsd", type=float, default=0.5)
    ap.add_argument("--chunk", type=int, default=250)
    ap.add_argument("--widen", default="", help="for pubwide: comma-separated parameter names")
    a = ap.parse_args()
    widen = tuple(x for x in a.widen.split(",") if x)

    mu = np.loadtxt(os.path.join(a.repo, "mu.csv"), delimiter=",", dtype=float)
    sigma = np.loadtxt(os.path.join(a.repo, "sigma.csv"), delimiter=",", dtype=float)
    logX = sample_logx(a.spec, a.n, a.seed, mu, sigma, a.kappa, a.floor, a.pad, a.halfsd, widen)
    X = np.exp(logX)
    try:
        os.nice(max(0, 15 - os.nice(0)))       # run at low priority
    except OSError:
        pass
    chunks = [X[i:i + a.chunk] for i in range(0, a.n, a.chunk)]
    t0 = time.time()
    res = []
    with Pool(a.procs) as pool:
        for k, r in enumerate(pool.imap(_work, chunks)):
            res.append(r)
            if (k + 1) % max(1, len(chunks) // 10) == 0:
                print(f"  done {min((k + 1) * a.chunk, a.n)}/{a.n}, {time.time() - t0:.0f} s", flush=True)
    Y0 = np.concatenate([r[0] for r in res]).astype(np.float32)
    Ecal = np.concatenate([r[1] for r in res])
    Ehyp = np.concatenate([r[2] for r in res])
    ok = np.concatenate([r[3] for r in res])
    meta = dict(spec=a.spec, n=a.n, seed=a.seed, kappa=a.kappa, floor=a.floor, pad=a.pad, widen=list(widen),
                halfsd=a.halfsd, rtol=adqsp.RTOL, atol=adqsp.ATOL, elapsed_sec=round(time.time() - t0, 1))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    np.savez_compressed(a.out, logX=logX.astype(np.float32), Y0=Y0, Ecal=Ecal, Ehyp=Ehyp, ok=ok,
                        scen_names=np.array(adqsp.SCEN_NAMES), t_cal=adqsp.T_CAL[1:], t_hyp=adqsp.T_HYP[1:],
                        param_names=np.array(adqsp.PARAM_NAMES), state_names=np.array(adqsp.STATE_NAMES),
                        meta=json.dumps(meta))
    print(f"finished: {a.n} patients, {int(ok.sum())} integrated successfully, {time.time() - t0:.0f} s, output {a.out}")


if __name__ == "__main__":
    main()
