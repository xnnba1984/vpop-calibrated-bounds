# -*- coding: utf-8 -*-
"""
Additional analysis b: the AD design rule recomputed on the full 100,000-patient pool with three worlds.

Setting: pool pools/ad_qsp/cohort_pub_n100000_s1.npz (all 100,000 patients), tolerance set E (fixed
table; the reference population meets all 136 tolerances), one-sided Γ = 2. Headline quantity: week-24
EASI-75 rate under IL-13 + IL-22 blockade among week-24 dupilumab nonresponders (a ratio).
Worlds: the reference population (equal weights) and the lower and upper extreme populations w− and
w+ of the headline quantity at Γ = 2, recomputed here with the certified Dinkelbach iteration
(f/f2_cert.py) and compared with the weights saved by e2c. Candidate studies: the same 75 as in
code/ad_qsp/e8_design.py (stratified response rates 32, baseline product moments 28, switching 6,
cross-response 3, other thresholds 6), with medians and reference values recomputed on the pool.
Tolerances follow the original rule (realistic precision at the e8 sample sizes, 1.96 standard errors;
near-perfect precision: ±1 percentage point for rates, ±2% of the reference value for products).
In world W the candidate outcome is its expected value v(W); the constraint |v(w) − v(W)| <= h is
added and the headline bound recomputed at Γ = 2. The worst width over the three worlds ranks the
candidates; reduction = 1 − worst width / base width.
Exact screen: adding a constraint only shrinks the feasible set, so an end is solved only when the
base extreme population for that end violates the new constraint. Worlds skipped for this reason
are marked "unsolved", not counted as no reduction. Widths use inner values; conservative widths use
outer values.
Inputs: pools/ad_qsp/cohort_pub_n100000_s1.npz, data/ad_qsp/reference/tolerance_E.json,
results/ad_qsp/e2/e2c_extreme_weights.npz.
Outputs (results/extensions/b/): b_design_3worlds.partial.jsonl (written as it runs; reruns resume),
b_design_3worlds.json, b_design_3worlds.md, b_extreme_weights.npz.
Run from the archive root:
  python3 -I code/extensions/b/b_design_3worlds.py [--screen-only]
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "f"))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))  # archive code/ folder
import paths  # noqa: E402
import f2_cert as fc  # noqa: E402  (import first: sets thread counts to 1)
import numpy as np  # noqa: E402

PART = paths.ext("b", "b_design_3worlds.partial.jsonl")
OUTJ = paths.ext("b", "b_design_3worlds.json")
OUTM = paths.ext("b", "b_design_3worlds.md")
WFILE = paths.ext("b", "b_extreme_weights.npz")
GAMMA = 2.0
CYT = ["IL4", "IL13", "IL17", "IL22", "IL31", "IFNg", "TSLP", "OX40L"]          # same as e8_design.py
BIG = 1e3


def prop_se(p, n):
    return 100.0 * np.sqrt(max(p * (1 - p), 1e-4) / n)


def candidates(C):
    """The 75 candidate studies: a list of dict(name, cat, study, kind='lin'|'ratio', vec or (num, den), n or SD rule)."""
    nr = 1.0 - C.resp("dupilumab", 24)
    out = []
    for drug in ("dupilumab", "lebrikizumab", "fezakinumab", "nemolizumab"):
        r = C.resp(drug, 16)
        for cyt in CYT:
            x = C.base[:, fc.vpop.BASE_FACTORS.index(cyt)]
            thr = float(np.median(x))
            hi = (x > thr).astype(float)
            out.append(dict(name=f"{drug} week-16 EASI-75, baseline {cyt} above median", cat="A stratum rate", study="50 per stratum",
                            kind="ratio", num=100.0 * r * hi, den=hi, n=50, rate=True))
    for i in range(len(CYT)):
        for j in range(i + 1, len(CYT)):
            x = C.base[:, fc.vpop.BASE_FACTORS.index(CYT[i])]; y = C.base[:, fc.vpop.BASE_FACTORS.index(CYT[j])]
            out.append(dict(name=f"product of baseline {CYT[i]} and {CYT[j]}", cat="B biomarker product", study="80 biopsies",
                            kind="lin", vec=x * y, n=80, rate=False))
    for drug in ("fezakinumab", "nemolizumab", "GBR830", "tezepelumab", "secukinumab", "rIFNg"):
        out.append(dict(name=f"dupilumab nonresponders switched to {drug}, week-24 EASI-75", cat="C switch", study="60 patients",
                        kind="ratio", num=100.0 * C.resp(drug, 24) * nr, den=nr, n=60, rate=True))
    for d2 in ("fezakinumab", "nemolizumab", "GBR830"):
        out.append(dict(name=f"share responding to both dupilumab and {d2} at week 24", cat="D cross-response", study="100 patients",
                        kind="lin", vec=100.0 * C.resp("dupilumab", 24) * C.resp(d2, 24), n=100, rate=True))
    for drug in ("dupilumab", "fezakinumab", "lebrikizumab"):
        for thr, nm in ((50.0, "EASI-50"), (90.0, "EASI-90")):
            n = {"dupilumab": 270, "fezakinumab": 40, "lebrikizumab": 75}[drug]
            out.append(dict(name=f"{drug} week-16 {nm}", cat="E other threshold", study=f"original trial size {n}",
                            kind="lin", vec=100.0 * C.resp(drug, 16, thr), n=n, rate=True))
    return out


def value(c, w):
    if c["kind"] == "lin":
        return float(c["vec"] @ w)
    return float(c["num"] @ w) / float(c["den"] @ w)


def half_width(c, vref, mode):
    if mode == "ideal":
        return 1.0 if c["rate"] else 0.02 * abs(vref)
    if c["rate"]:
        return 1.96 * prop_se(vref / 100.0, c["n"])
    return 1.96 * float(c["vec"].std()) / np.sqrt(c["n"])


def rows_for(c, center, h):
    """Candidate constraint as standardized columns with lower and upper limits."""
    if c["kind"] == "lin":
        return [(c["vec"] - center) / h], [-1.0], [1.0]
    n_, d_ = c["num"], c["den"]
    lo_c, hi_c = center - h, center + h
    return ([(n_ - lo_c * d_) / 100.0, (n_ - hi_c * d_) / 100.0], [0.0, -BIG], [BIG, 0.0])


def main():
    screen_only = "--screen-only" in sys.argv
    log = sys.stdout
    t00 = time.time()
    done = {}
    if os.path.exists(PART):
        for line in open(PART, encoding="utf-8"):
            try:
                r = json.loads(line)
            except ValueError:
                continue
            done[r["key"]] = r
        print(f"resuming: {len(done)} records found", file=log, flush=True)
    part = open(PART, "a", encoding="utf-8")

    def put(r):
        part.write(json.dumps(r, ensure_ascii=False, default=float) + "\n"); part.flush(); os.fsync(part.fileno())
        done[r["key"]] = r

    C, T = fc.load_cohort()
    G, lo, hi, sel = fc.vpop.constraint_matrix(T, "E")
    a, b = fc.target_vec(C, fc.HEAD)
    N = C.N
    prob0 = fc.Problem(G, lo, hi, GAMMA, False)
    # ---- base: denominator certificate, headline bounds and extreme populations
    if "base" in done and os.path.exists(WFILE):
        base = done["base"]
        z = np.load(WFILE)
        w_lo, w_hi = z["w_minus"], z["w_plus"]
    else:
        dmin, dmax = prob0.dmin(b), prob0.linear_cert(b, "max")
        t_ref = float(a.mean() / b.mean())
        rlo, w_lo = fc.cert_dinkelbach(prob0, a, b, "min", dmin["outer"], t0=t_ref, tol_pp=0.001, max_iter=12, Dmax=dmax["outer"], log=log)
        rhi, w_hi = fc.cert_dinkelbach(prob0, a, b, "max", dmin["outer"], t0=t_ref, tol_pp=0.001, max_iter=12, Dmax=dmax["outer"], log=log)
        np.savez_compressed(WFILE, w_minus=w_lo, w_plus=w_hi)
        # compare with the extreme populations from e2c of the original analysis (read only)
        e2c = np.load(os.path.join(paths.RES_AD, "e2", "e2c_extreme_weights.npz"))
        cmp_ = dict(max_abs_diff_Nw_minus=float(np.max(np.abs(N * (w_lo - e2c["w_min_g2.0"].astype(float))))),
                    max_abs_diff_Nw_plus=float(np.max(np.abs(N * (w_hi - e2c["w_max_g2.0"].astype(float))))))
        base = dict(key="base", Dmin=dmin["outer"], Dmax=dmax["outer"], ref=t_ref,
                    lower=dict(inner=rlo["inner"], outer=rlo["outer_clipped"], gap=rlo["gap"], iters=rlo["iters"]),
                    upper=dict(inner=rhi["inner"], outer=rhi["outer_clipped"], gap=rhi["gap"], iters=rhi["iters"]),
                    width_inner=rhi["inner"] - rlo["inner"], width_outer=rhi["outer_clipped"] - rlo["outer_clipped"],
                    ess_minus=float(1 / (N * np.sum(w_lo ** 2))), ess_plus=float(1 / (N * np.sum(w_hi ** 2))),
                    zero_share_minus=float(np.mean(w_lo * N < 1e-6)), vs_v1_e2c=cmp_,
                    viol_minus=prob0.viol(w_lo), viol_plus=prob0.viol(w_hi))
        put(base)
    L0, U0 = base["lower"]["inner"], base["upper"]["inner"]
    L0o, U0o = base["lower"]["outer"], base["upper"]["outer"]
    W0 = U0 - L0
    print(f"base bounds (Γ=2, N={N}): {L0:.4f}–{U0:.4f} (outer {L0o:.4f}–{U0o:.4f}), width {W0:.4f}", file=log, flush=True)
    w_ref = np.full(N, 1.0 / N)
    cands = candidates(C)
    print(f"candidate studies: {len(cands)} in total", file=log, flush=True)
    for mode in ("realistic", "ideal"):
        for ci, c in enumerate(cands):
            k = json.dumps([mode, ci])
            if k in done:
                continue
            v_ref, v_m, v_p = value(c, w_ref), value(c, w_lo), value(c, w_hi)
            h = half_width(c, v_ref, mode)
            rec = dict(key=k, kind="cand", mode=mode, idx=ci, name=c["name"], category=c["cat"], study=c["study"],
                       v_ref=v_ref, v_minus=v_m, v_plus=v_p, half_width=h,
                       screen_pass=bool(abs(v_p - v_m) > h))
            ref_keeps_both = abs(v_m - v_ref) <= h and abs(v_p - v_ref) <= h   # reference-world width = base width
            rec["ref_keeps_both"] = bool(ref_keeps_both)
            rec["solve_needed"] = bool(rec["screen_pass"] and not ref_keeps_both)
            # ends in each world: first check whether the base end can be kept
            worlds = {}
            for wname, center in (("ref", v_ref), ("minus", v_m), ("plus", v_p)):
                need_lo = abs(v_m - center) > h            # the lower end can move up only if w− violates this world's constraint
                need_hi = abs(v_p - center) > h            # the upper end can move down only if w+ violates it
                worlds[wname] = dict(center=center, need_lo=bool(need_lo), need_hi=bool(need_hi),
                                     lo=dict(inner=L0, outer=L0o, solved=False), hi=dict(inner=U0, outer=U0o, solved=False))
            if not screen_only and rec["solve_needed"]:
                for wname, wd in worlds.items():
                    if not (wd["need_lo"] or wd["need_hi"]):
                        continue
                    cols, los, his = rows_for(c, wd["center"], h)
                    Gx = np.hstack([G] + [col[:, None] for col in cols])
                    prob = fc.Problem(Gx, np.concatenate([lo, los]), np.concatenate([hi, his]), GAMMA, False)
                    for end, sense, t0 in (("lo", "min", L0), ("hi", "max", U0)):
                        if not wd["need_" + end]:
                            continue
                        res, _ = fc.cert_dinkelbach(prob, a, b, sense, base["Dmin"], t0=t0, tol_pp=0.005, max_iter=10,
                                                    Dmax=base["Dmax"], log=log)
                        wd[end] = dict(inner=res["inner"], outer=res.get("outer_clipped"), gap=res.get("gap"),
                                       iters=res["iters"], solved=True,
                                       sec=round(sum(hh.get("sec", 0) for hh in res["hist"]), 1))
                    del prob, Gx
            for wd in worlds.values():
                wd["unsolved"] = bool((wd["need_lo"] and not wd["lo"]["solved"]) or (wd["need_hi"] and not wd["hi"]["solved"]))
                if wd["unsolved"]:
                    wd["width_inner"] = wd["width_outer"] = None
                    continue
                wd["width_inner"] = wd["hi"]["inner"] - wd["lo"]["inner"] if (wd["hi"]["inner"] is not None and wd["lo"]["inner"] is not None) else None
                wd["width_outer"] = wd["hi"]["outer"] - wd["lo"]["outer"] if (wd["hi"]["outer"] is not None and wd["lo"]["outer"] is not None) else None
            rec["worlds"] = worlds
            if not screen_only:
                wi = [wd["width_inner"] for wd in worlds.values() if wd["width_inner"] is not None]
                wo = [wd["width_outer"] for wd in worlds.values() if wd["width_outer"] is not None]
                rec["worst_width_inner"] = max(wi)
                rec["worst_width_outer"] = max(wo)
                rec["reduction_pct"] = 100.0 * (1.0 - rec["worst_width_inner"] / W0)
                rec["reduction_pct_conservative"] = 100.0 * (1.0 - rec["worst_width_outer"] / (U0o - L0o))
                rec["ref_world_reduction_pct"] = (None if worlds["ref"]["width_inner"] is None
                                                 else 100.0 * (1.0 - worlds["ref"]["width_inner"] / W0))
                put(rec)
            print(f"[{mode} {ci:2d}] {c['name']}: v_ref {v_ref:.3f} v− {v_m:.3f} v+ {v_p:.3f} h {h:.3f} screen {'pass' if rec['screen_pass'] else 'fail'}"
                  + f" solve {'yes' if rec['solve_needed'] else 'no'}" + ("" if screen_only else f" worst width {rec['worst_width_inner']:.4f} reduction {rec['reduction_pct']:.3f}%"), file=log, flush=True)
    part.close()
    if screen_only:
        return
    rows = [r for r in done.values() if r.get("kind") == "cand"]
    out = dict(script="b_design_3worlds.py", module="f/f2_cert.py", pool="cohort_pub_n100000_s1.npz (100,000 patients)",
               gamma=GAMMA, tolerance_set="E (fixed table)", base=base, n_candidates=len(cands))
    for mode in ("realistic", "ideal"):
        rs = sorted([r for r in rows if r["mode"] == mode], key=lambda r: (r["worst_width_inner"], r["idx"]))
        for rank, r in enumerate(rs, 1):
            r["rank"] = rank
        out[mode] = dict(
            n_screen_pass=sum(1 for r in rs if r["screen_pass"]),
            n_reduction_ge_1pct=sum(1 for r in rs if r["reduction_pct"] >= 1.0),
            best=dict(name=rs[0]["name"], reduction_pct=rs[0]["reduction_pct"], worst_width=rs[0]["worst_width_inner"],
                      reduction_pct_conservative=rs[0]["reduction_pct_conservative"],
                      worlds={k_: dict(lo=v_["lo"]["inner"], hi=v_["hi"]["inner"]) for k_, v_ in rs[0]["worlds"].items()}),
            n_solve_needed=sum(1 for r in rs if r["solve_needed"]),
            max_ref_world_reduction_pct=max((r["ref_world_reduction_pct"] for r in rs if r["ref_world_reduction_pct"] is not None), default=None),
            by_category={cat: dict(n=sum(1 for r in rs if r["category"] == cat),
                                   max_reduction_pct=max(r["reduction_pct"] for r in rs if r["category"] == cat),
                                   max_ref_world_reduction_pct=max((r["ref_world_reduction_pct"] for r in rs if r["category"] == cat
                                                                    and r["ref_world_reduction_pct"] is not None), default=None))
                         for cat in sorted({r["category"] for r in rs})},
            rows=rs)
    out["total_sec"] = round(time.time() - t00, 1)
    json.dump(out, open(OUTJ, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    md = [f"# Design rule, three worlds (Γ = 2, N = {N}, tolerance set E)\n",
          f"Base bounds {L0:.2f}%–{U0:.2f}% (width {W0:.2f} percentage points; outer {L0o:.3f}–{U0o:.3f}).\n"]
    for mode in ("realistic", "ideal"):
        md.append(f"\n## {'Realistic precision' if mode == 'realistic' else 'Near-perfect precision'}\n")
        md.append("| Rank | Candidate study | Category | v(reference) | v(w−) | v(w+) | ±h | Reference world | w− world | w+ world | Worst width | Reduction % |")
        md.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in out[mode]["rows"][:15]:
            ws = r["worlds"]
            cell = lambda d: "unsolved" if d.get("unsolved") else f"{d['lo']['inner']:.2f}–{d['hi']['inner']:.2f}"  # noqa: E731
            md.append(f"| {r['rank']} | {r['name']} | {r['category']} | {r['v_ref']:.2f} | {r['v_minus']:.2f} | {r['v_plus']:.2f} | "
                      f"{r['half_width']:.2f} | {cell(ws['ref'])} | {cell(ws['minus'])} | {cell(ws['plus'])} | "
                      f"{r['worst_width_inner']:.3f} | {r['reduction_pct']:.3f} |")
    open(OUTM, "w", encoding="utf-8").write("\n".join(md) + "\n")
    print(f"done: {OUTJ}, {time.time() - t00:.0f}s", file=log, flush=True)


if __name__ == "__main__":
    main()
