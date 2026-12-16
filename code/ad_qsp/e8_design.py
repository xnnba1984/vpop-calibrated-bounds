# -*- coding: utf-8 -*-
"""
E8: which additional data item narrows the bounds most?

Target: the bounds on the paper's key finding (week 24 EASI-75 of IL-13+IL-22 among
dupilumab poor responders) under compatible set E and Γ = 2. A list of candidate data
items that could be measured in practice is written as added constraints on the
virtual population. Each item's observed value is assumed equal to its value under
the published population (the most likely case), with a tolerance from the sampling
error at a given study size; the bounds are recomputed and the reduction in width is
reported. Candidates:
  A. response rate stratified by a baseline biomarker: week 16 EASI-75 of a drug among
     patients whose baseline cytokine is above the published-population median;
  B. product moment of two baseline cytokine levels (equivalent to knowing their correlation);
  C. switching data: EASI-75 of dupilumab non-responders switched to another single drug;
  D. cross-response: proportion of patients responding to both of two drugs;
  E. other response thresholds (EASI-50, EASI-90) of calibrated drugs.
Input: pools/ad_qsp/cohort_pub_n100000_s1.npz. Arguments: n_sub (default 30000), gamma
(default 2.0), and an optional fifth argument "ideal" (near-exact data). Output:
results/ad_qsp/e8/e8_design[_ideal].json and .md.

Run from the archive root:
  python3 -I code/ad_qsp/e8_design.py pools/ad_qsp/cohort_pub_n100000_s1.npz results/ad_qsp/e8 30000 2.0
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

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bounds_runner as br  # noqa: E402
import vpop  # noqa: E402

CSET = ("E", 1.96, 0.25, None, 0)
HEAD = ("cond", "IL13+IL22", 24, "dupilumab", 24)
CYT = ["IL4", "IL13", "IL17", "IL22", "IL31", "IFNg", "TSLP", "OX40L"]


def main():
    cohort, outdir = sys.argv[1], sys.argv[2]
    n_sub = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
    gamma = float(sys.argv[4]) if len(sys.argv) > 4 else 2.0
    # mode: realistic = tolerance from the assumed study size; ideal = near-exact data (proportions ±1 percentage point,
    # product moments ±2%), to see whether such data could help in principle
    mode = sys.argv[5] if len(sys.argv) > 5 else "realistic"
    tag = "" if mode == "realistic" else "_ideal"
    def tolhalf(realistic_half, val, kind="prop"):
        if mode == "realistic":
            return realistic_half
        return 1.0 if kind == "prop" else 0.02 * abs(val)
    os.makedirs(outdir, exist_ok=True)
    C = vpop.Cohort(cohort); C.subset(np.arange(n_sub))
    N = C.N
    cand = []          # (name, category, added-constraint spec, value, half-width, study)

    def prop_se(p, n):
        return 100.0 * np.sqrt(max(p * (1 - p), 1e-4) / n)

    # A. response rate stratified by a baseline biomarker (substudy: n_stratum patients per stratum)
    for drug in ("dupilumab", "lebrikizumab", "fezakinumab", "nemolizumab"):
        r = C.resp(drug, 16)
        for cyt in CYT:
            x = C.base[:, vpop.BASE_FACTORS.index(cyt)]
            thr = float(np.median(x))
            hi = (x > thr).astype(float)
            p_hi = float((r * hi).sum() / hi.sum())
            for n_str, lab in ((50, "50 patients per stratum"),):
                se = prop_se(p_hi, n_str)
                cand.append((f"{drug} week 16 EASI-75, baseline {cyt} above median", "A stratified response rate", ("ratio_custom", drug, 16, cyt, thr), 100 * p_hi, 1.96 * se, lab))
    # C. switching data
    nr = 1.0 - C.resp("dupilumab", 24)
    for drug in ("fezakinumab", "nemolizumab", "GBR830", "tezepelumab", "secukinumab", "rIFNg"):
        p = float((C.resp(drug, 24) * nr).sum() / nr.sum())
        cand.append((f"week 24 EASI-75 in dupilumab non-responders switched to {drug}", "C switching", ("cond", drug, 24, "dupilumab", 24), 100 * p, 1.96 * prop_se(p, 60), "60 patients"))
    # Stratified rates and product moments need custom vectors, so the bounds are computed in the main process (one process, multithreaded)
    from ipmlp import IPMBound
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
    tol = vpop.load_tolerance_table()
    T = vpop.build_targets(C, fixed=tol)
    G, lo, hi_, sel = vpop.constraint_matrix(T, "E")
    num = 100.0 * C.resp("IL13+IL22", 24) * nr
    base_solver = IPMBound(G.T, lo, hi_)
    b0 = base_solver.ratio_extreme(num, nr, gamma, "min")["val"], base_solver.ratio_extreme(num, nr, gamma, "max")["val"]
    print(f"baseline bounds (Γ={gamma}, N={N}): {b0[0]:.1f}–{b0[1]:.1f}", flush=True)
    rows = []

    def with_extra(cols, los, his):
        Gx = np.hstack([G] + [c[:, None] for c in cols])
        S = IPMBound(Gx.T, np.concatenate([lo, los]), np.concatenate([hi_, his]))
        a = S.ratio_extreme(num, nr, gamma, "min"); b = S.ratio_extreme(num, nr, gamma, "max")
        return a["val"], b["val"]

    def ratio_rows(nvec, dvec, center, half):
        """Write a <= E[n]/E[d] <= b as two linear constraints."""
        a, b = center - half, center + half
        return [nvec - a * dvec, nvec - b * dvec], [0.0, -1e6], [1e6, 0.0]

    # A
    for (name, cat, spec, val, half, lab) in cand:
        half = tolhalf(half, val)
        if spec[0] == "ratio_custom":
            _, drug, wk, cyt, thr = spec
            hi = (C.base[:, vpop.BASE_FACTORS.index(cyt)] > thr).astype(float)
            cols, los, his = ratio_rows(100.0 * C.resp(drug, wk) * hi, hi, val, half)
        else:
            _, drug, wk, cdrug, cwk = spec
            cols, los, his = ratio_rows(100.0 * C.resp(drug, wk) * nr, nr, val, half)
        L, U = with_extra(cols, np.array(los), np.array(his))
        rows.append(dict(name=name, category=cat, assumed_value=val, half_width=half, study=lab, lo=L, hi=U))
        print(f"  {name} ({lab}, value {val:.1f}±{half:.1f}): {L:.1f}–{U:.1f}", flush=True)
    # B. product moment of two baseline cytokines, assuming 80 biopsies
    for i in range(len(CYT)):
        for j in range(i + 1, len(CYT)):
            x = C.base[:, vpop.BASE_FACTORS.index(CYT[i])]; y = C.base[:, vpop.BASE_FACTORS.index(CYT[j])]
            xy = x * y
            val = float(xy.mean()); se = float(xy.std() / np.sqrt(80))
            hw = tolhalf(1.96 * se, val, "moment"); se = hw / 1.96
            L, U = with_extra([xy - val], np.array([-1.96 * se]), np.array([1.96 * se]))
            rows.append(dict(name=f"baseline product moment of {CYT[i]} and {CYT[j]}", category="B biomarker correlation", assumed_value=val, half_width=1.96 * se,
                             study="80 biopsies", lo=L, hi=U))
            print(f"  baseline {CYT[i]}×{CYT[j]} (80 patients): {L:.1f}–{U:.1f}", flush=True)
    # D. cross-response proportion (the same patients receive both drugs in turn), assuming 100 patients
    for d2 in ("fezakinumab", "nemolizumab", "GBR830"):
        both = 100.0 * C.resp("dupilumab", 24) * C.resp(d2, 24)
        val = float(both.mean()); se = tolhalf(1.96 * prop_se(val / 100, 100), val) / 1.96
        L, U = with_extra([both - val], np.array([-1.96 * se]), np.array([1.96 * se]))
        rows.append(dict(name=f"proportion responding to both dupilumab and {d2}", category="D cross-response", assumed_value=val, half_width=1.96 * se, study="100-patient crossover", lo=L, hi=U))
        print(f"  responding to both dupilumab and {d2} (100 patients): {L:.1f}–{U:.1f}", flush=True)
    # E. other response thresholds
    for drug in ("dupilumab", "fezakinumab", "lebrikizumab"):
        for thr, nm in ((50.0, "EASI-50"), (90.0, "EASI-90")):
            v = 100.0 * C.resp(drug, 16, thr)
            val = float(v.mean()); n = {"dupilumab": 270, "fezakinumab": 40, "lebrikizumab": 75}[drug]
            se = tolhalf(1.96 * prop_se(val / 100, n), val) / 1.96
            L, U = with_extra([v - val], np.array([-1.96 * se]), np.array([1.96 * se]))
            rows.append(dict(name=f"{drug} week 16 {nm}", category="E other thresholds", assumed_value=val, half_width=1.96 * se, study=f"original trial size {n}", lo=L, hi=U))
            print(f"  {drug} {nm}: {L:.1f}–{U:.1f}", flush=True)
    w0 = b0[1] - b0[0]
    for r in rows:
        r["width"] = r["hi"] - r["lo"]; r["reduction_pct"] = 100 * (1 - r["width"] / w0)
    rows.sort(key=lambda r: r["width"])
    json.dump(dict(gamma=gamma, N=N, base=b0, rows=rows), open(os.path.join(outdir, f"e8_design{tag}.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    md = [f"# E8 which additional data item narrows the bounds most (Γ = {gamma}, N = {N}, mode {mode})\n", f"Baseline bounds: {b0[0]:.1f}%–{b0[1]:.1f}% (width {w0:.1f} percentage points). Rows are sorted by the bound width after adding the item.\n",
          "| Candidate data | Category | Assumed study size | Assumed observed value ± tolerance | Bounds after adding | Width | Reduction |", "|---|---|---|---|---|---|---|"]
    for r in rows[:25]:
        md.append(f"| {r['name']} | {r['category']} | {r['study']} | {r['assumed_value']:.1f} ± {r['half_width']:.1f} | {r['lo']:.1f}–{r['hi']:.1f} | {r['width']:.1f} | {r['reduction_pct']:.0f}% |")
    md.append(f"\n{len(rows)} candidate data items evaluated. {sum(1 for r in rows if r['reduction_pct'] < 5)} of them reduce the width by less than 5%.")
    text = "\n".join(md)
    open(os.path.join(outdir, f"e8_design{tag}.md"), "w", encoding="utf-8").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
