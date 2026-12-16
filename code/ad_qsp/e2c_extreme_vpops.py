# -*- coding: utf-8 -*-
"""
E2c: inspect the two extreme virtual populations that attain the bounds - what they
look like and why they are as credible as the published population.

Target: the paper's key finding, EASI-75 under combined IL-13 and IL-22 inhibition
among dupilumab poor responders. For each Gamma, the virtual populations that
minimize and maximize this rate are found, and the script reports:
  1. fit to the 136 calibration targets (target by target, against the published population);
  2. shape of the weights and effective sample size;
  3. shifts of the 51 parameter marginals relative to the published population
     (standardized mean difference, sd ratio);
  4. induced correlations between parameters (independent in the published population);
  5. other predictions under the two populations.
Input: pools/ad_qsp/cohort_pub_n100000_s1.npz. Output: results/ad_qsp/e2/
e2c_extreme_vpops.json, e2c_extreme_vpops.md, e2c_extreme_weights.npz.

Run from the archive root:
  python3 -I code/ad_qsp/e2c_extreme_vpops.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e2
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")   # must be set before importing numpy; leaves CPU for other work
os.environ.setdefault("OMP_NUM_THREADS", "4")
try:
    os.nice(max(0, 15 - os.nice(0)))
except OSError:
    pass
import json
import os
import sys

import numpy as np

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vpop  # noqa: E402
from ipmlp import IPMBound  # noqa: E402


def wstats(x, w):
    m = float(w @ x); v = float(w @ (x - m) ** 2)
    return m, np.sqrt(v)


def main():
    path, outdir = sys.argv[1], sys.argv[2]
    n_sub = int(sys.argv[3]) if len(sys.argv) > 3 else None
    os.makedirs(outdir, exist_ok=True)
    C = vpop.Cohort(path)
    if n_sub:
        C.subset(np.arange(n_sub))
    tol = vpop.load_tolerance_table()
    T = vpop.build_targets(C, fixed=tol)
    G, lo, hi, sel = vpop.constraint_matrix(T, "E")
    S = IPMBound(G.T, lo, hi)
    N = C.N
    wk = 24.0
    nr = 1.0 - C.resp("dupilumab", wk)
    num = 100.0 * C.resp("IL13+IL22", wk) * nr
    w_pub = np.full(N, 1.0 / N)
    Z = (C.logX - C.logX.mean(0)) / np.maximum(C.logX.std(0), 1e-12)
    out = {"N": N, "cohort": C.meta, "gammas": {}}
    md = [f"# E2c extreme virtual populations (N = {N})\n"]
    saved = {}
    for gamma in (1.25, 2.0):
        res = {}
        for sense in ("min", "max"):
            r = S.ratio_extreme(num, nr, gamma, sense)
            w = r["w"]
            saved[f"w_{sense}_g{gamma}"] = w.astype(np.float32)
            vals = G.T @ w                                   # standardized residuals (reference subtracted, divided by SE)
            pubz = G.T @ w_pub
            viol = np.maximum(np.abs(vals) - hi, 0.0)
            eff_a = [i for i, t in enumerate(sel) if t["kind"] == "a"]; eff_b = [i for i, t in enumerate(sel) if t["kind"] == "b"]
            se = np.array([t["se"] for t in sel])
            rm = lambda idx, v: float(np.sqrt(np.mean((v[idx] * se[idx]) ** 2)))
            n_better = int((np.abs(vals) < np.abs(pubz) - 1e-9).sum()); n_equal = int((np.abs(np.abs(vals) - np.abs(pubz)) <= 1e-9).sum())
            om = N * w
            frac0 = float((om < 1e-6).mean()); fracU = float((om > gamma - 1e-6).mean())
            # parameter marginals
            smd, sdr = [], []
            for j, name in enumerate(C.param_names):
                m, sd = wstats(C.logX[:, j], w)
                m0, sd0 = float(C.logX[:, j].mean()), float(C.logX[:, j].std())
                smd.append((m - m0) / max(sd0, 1e-12)); sdr.append(sd / max(sd0, 1e-12))
            smd = np.array(smd); sdr = np.array(sdr)
            # induced correlations
            mz = w @ Z
            Zc = Z - mz
            cov = (Zc * w[:, None]).T @ Zc
            dsd = np.sqrt(np.diag(cov))
            cor = cov / np.outer(dsd, dsd)
            iu = np.triu_indices(51, 1)
            order = np.argsort(-np.abs(cor[iu]))[:10]
            top_cor = [(C.param_names[iu[0][k]], C.param_names[iu[1][k]], float(cor[iu][k])) for k in order]
            top_smd = [(C.param_names[j], float(smd[j]), float(sdr[j])) for j in np.argsort(-np.abs(smd))[:10]]
            # other predictions
            def cond(scen):
                return float(100 * (C.resp(scen, wk) * nr) @ w / (nr @ w))
            other = dict(dup_nonresp=float(100 * nr @ w), cond_IL13_IL22=cond("IL13+IL22"), cond_dup_fez=cond("dupilumab+IL22"),
                         cond_all7=cond("all7cytokines"), cond_fez=cond("fezakinumab"),
                         pop_IL13_IL22=float(100 * C.resp("IL13+IL22", wk) @ w), pop_dup=float(100 * C.resp("dupilumab", wk) @ w),
                         pop_fez=float(100 * C.resp("fezakinumab", wk) @ w), pop_lebri16=float(100 * C.resp("lebrikizumab", 16) @ w))
            res[sense] = dict(value=float(r["val"]), dinkelbach_iters=r["iters"], status=r["status"],
                              max_violation_se=float(viol.max()), rmse_meanEASI=rm(eff_a, vals), rmse_EASI75=rm(eff_b, vals),
                              rmse_meanEASI_pub=rm(eff_a, pubz), rmse_EASI75_pub=rm(eff_b, pubz),
                              n_targets_better_than_pub=n_better, n_targets_equal=n_equal, n_targets=len(sel),
                              ess_frac=float(1.0 / np.mean(om ** 2)), frac_weight_zero=frac0, frac_weight_at_cap=fracU,
                              top_smd=top_smd, max_abs_smd=float(np.abs(smd).max()), sd_ratio_range=[float(sdr.min()), float(sdr.max())],
                              top_induced_corr=top_cor, other=other)
        out["gammas"][str(gamma)] = res
        md.append(f"## Γ = {gamma}\n")
        md.append("| Measure | Published population | Population minimizing the finding | Population maximizing the finding |")
        md.append("|---|---|---|---|")
        pub_other = dict(dup_nonresp=float(100 * nr.mean()), cond=float(100 * (C.resp('IL13+IL22', wk) * nr).sum() / nr.sum()))
        a, b = res["min"], res["max"]
        md.append(f"| EASI-75 of IL-13+IL-22 in poor responders | {pub_other['cond']:.1f}% | {a['value']:.1f}% | {b['value']:.1f}% |")
        md.append(f"| proportion not reaching EASI-75 on dupilumab | {pub_other['dup_nonresp']:.1f}% | {a['other']['dup_nonresp']:.1f}% | {b['other']['dup_nonresp']:.1f}% |")
        md.append(f"| RMSE of the mean EASI fit | {a['rmse_meanEASI_pub']:.2f} | {a['rmse_meanEASI']:.2f} | {b['rmse_meanEASI']:.2f} |")
        md.append(f"| RMSE of the EASI-75 fit | {a['rmse_EASI75_pub']:.2f} | {a['rmse_EASI75']:.2f} | {b['rmse_EASI75']:.2f} |")
        md.append(f"| number of the 136 targets fitted better than the published population | – | {a['n_targets_better_than_pub']} | {b['n_targets_better_than_pub']} |")
        md.append(f"| largest excess over tolerance (SE) | 0 | {a['max_violation_se']:.1e} | {b['max_violation_se']:.1e} |")
        md.append(f"| effective sample size fraction | 100% | {100 * a['ess_frac']:.1f}% | {100 * b['ess_frac']:.1f}% |")
        md.append(f"| proportion of patients with zero weight | 0 | {100 * a['frac_weight_zero']:.1f}% | {100 * b['frac_weight_zero']:.1f}% |")
        md.append(f"| largest shift of a parameter marginal mean (in published-population sd) | 0 | {a['max_abs_smd']:.2f} | {b['max_abs_smd']:.2f} |")
        md.append(f"| range of parameter marginal sd ratios | 1 | {a['sd_ratio_range'][0]:.2f}–{a['sd_ratio_range'][1]:.2f} | {b['sd_ratio_range'][0]:.2f}–{b['sd_ratio_range'][1]:.2f} |")
        for sense, lab in (("min", "minimizing"), ("max", "maximizing")):
            rr = res[sense]
            md.append(f"\nPopulation {lab} the finding: parameters with the largest marginal mean shifts (shift, sd ratio): " + "; ".join(f"{n} {s:+.2f}, {q:.2f}" for n, s, q in rr["top_smd"][:6]))
            md.append(f"\nLargest induced correlations between parameters: " + "; ".join(f"{n1}–{n2} {c:+.2f}" for n1, n2, c in rr["top_induced_corr"][:6]))
        md.append("")
    np.savez_compressed(os.path.join(outdir, "e2c_extreme_weights.npz"), **saved)
    json.dump(out, open(os.path.join(outdir, "e2c_extreme_vpops.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    text = "\n".join(md)
    open(os.path.join(outdir, "e2c_extreme_vpops.md"), "w", encoding="utf-8").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
