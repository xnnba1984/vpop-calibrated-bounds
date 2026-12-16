# -*- coding: utf-8 -*-
"""
Additional analysis g: feasibility and headline bounds under pool-free tolerances.

Tolerances tau_j = 1.96 SE_j + delta_c(j) (additive). SE_j come from the fixed table
data/ad_qsp/reference/tolerance_E.json. The delta_c do not depend on our pool:
  mean EASI: delta = 2.1 EASI points, the root mean square error reported by the original study (Miyano et al.,
    medRxiv 2021.02.08.21251317 v2, Section 3.2);
  EASI-75 rate: delta = 7.4 percentage points, the EASI-75 root mean square error reported there;
  baseline means: delta = rho_mean × reference mean, where rho_mean is the root mean square relative error of the
    simulated versus reference means of the 13 baseline factors in Figure 3a of the preprint (readings from
    g_fig3a_digitize.py; reference values from supplement Table S2);
  baseline second moments: delta = rho_m2 × reference second moment, defined the same way
    (simulated second moment = mean² + SD²; reference second moment = u²(1 + v²)).
Definitions: primary (all 136 targets); half_delta (every delta_c halved, prespecified sensitivity); weeks8
(added after the primary result: baseline targets and efficacy targets from week 8 onward, with the primary
delta; the original calibration weighted time points before week 8 by 1 and from week 8 onward by 10,
supplement eqs S21-S22, because the trials' primary endpoints are at week 8 or later).
Grid: one-sided Γ and two-sided Λ in {1.5, 2, 3, 5}; 100,000-patient pool.
Feasibility: an interior-point method with elastic slack; when infeasible, its multipliers μ give a Farkas-type
certificate φ(μ) = min_{w∈S} (Gμ)^T w − Σ_k max(μ_k lo_k, μ_k hi_k) > 0 (no weights meet the limit and all
tolerances), and φ(μ)/‖μ‖₁ is a lower bound on the largest violation in SE units.
Bounds: certified Dinkelbach iteration (f/f2_cert.py) for the inner and outer values of both ends; bisection for
the smallest feasible Γ and Λ (1% relative precision); for the primary definition, if the whole grid is
infeasible, the bounds are also computed at the smallest feasible value in {10, 20, 64}. Ends whose gap exceeds
0.05 percentage points are refined from the existing inner value.
Inputs: pools/ad_qsp/cohort_pub_n100000_s1.npz, data/ad_qsp/reference/tolerance_E.json,
results/extensions/g/g_fig3a_readings.json.
Outputs: results/extensions/g/g_pool_free_tol.partial.jsonl (written as it runs; reruns resume) and
results/extensions/g/g_pool_free_tol.json.
Run from the archive root after g_fig3a_digitize.py:
  python3 -I code/extensions/g/g_pool_free_tol.py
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

PART = paths.ext("g", "g_pool_free_tol.partial.jsonl")
OUTJ = paths.ext("g", "g_pool_free_tol.json")
READ = paths.ext("g", "g_fig3a_readings.json")
DELTA_A, DELTA_B = 2.1, 7.4                       # root mean square errors reported by the original study
Z = 1.96
DEFS = {"primary": (1.0, "all"), "half_delta": (0.5, "all"), "weeks8": (1.0, "weeks8")}   # (multiple of δ, target set)
BEYOND = (10.0, 20.0, 64.0)
V1_BEYOND = {("one", 10.0): (0.0, 100.0)}             # original analysis, Table E-ad-headline, Γ = 10
GRID = [1.5, 2.0, 3.0, 5.0]
V1 = {("one", 1.5): (0.1, 32.7), ("one", 2.0): (0.0, 43.8), ("one", 3.0): (0.0, 65.4), ("one", 5.0): (0.0, 96.5),
      ("two", 1.5): (14.5, 32.7), ("two", 2.0): (10.9, 43.5), ("two", 3.0): (7.2, 62.7), ("two", 5.0): (4.3, 84.3)}


def baseline_rho():
    """Baseline fit error in Figure 3a of the original study: root mean square relative errors (means, second moments)."""
    rd = json.load(open(READ, encoding="utf-8"))
    rel_m, rel_m2, rows = [], [], []
    for r in rd["factors"]:
        u, sd_ref = r["table_S2_mean"], r["table_S2_sd"]
        um, sm = r["sim_mean"], r["sim_sd"]
        m2_ref = u * u + sd_ref * sd_ref
        m2_sim = um * um + sm * sm
        rel_m.append((um - u) / u); rel_m2.append((m2_sim - m2_ref) / m2_ref)
        rows.append(dict(factor=r["factor"], ref_mean=u, sim_mean=um, rel_err_mean=(um - u) / u,
                         ref_m2=m2_ref, sim_m2=m2_sim, rel_err_m2=(m2_sim - m2_ref) / m2_ref))
    return float(np.sqrt(np.mean(np.square(rel_m)))), float(np.sqrt(np.mean(np.square(rel_m2)))), rows


def deltas(T, rho_m, rho_m2):
    d = []
    for t in T:
        if t["kind"] == "mean":
            d.append(rho_m * abs(t["m"]))
        elif t["kind"] == "m2":
            d.append(rho_m2 * abs(t["m"]))
        elif t["kind"] == "a":
            d.append(DELTA_A)
        elif t["kind"] == "b":
            d.append(DELTA_B)
        else:
            raise ValueError(t["kind"])
    return np.array(d)


def farkas(prob, mu):
    s = prob.A.T @ mu
    return fc.knap_min(s, prob.gamma, prob.two) - float(np.sum(np.maximum(mu * prob.lo, mu * prob.hi)))


def feas(prob):
    t0 = time.time()
    r = prob.S.solve(np.zeros(prob.A.shape[1]), prob.gamma, **prob.kw)
    y = r["y"]
    phis = [(farkas(prob, y), y), (farkas(prob, -y), -y)]
    phi, mu = max(phis, key=lambda p: p[0])
    l1 = float(np.sum(np.abs(mu)))
    v = prob.viol(r["w"])
    if phi > 1e-9 * max(1.0, l1):
        cls = "infeasible (certified)"
    elif r["feasible"] and v["fit_se"] <= 1e-5:
        cls = "feasible"
    else:
        cls = "undetermined"
    return dict(cls=cls, ipm_feasible=bool(r["feasible"]), slack=float(r["slack"]), phi=float(phi),
                max_violation_lb_se=(float(phi / l1) if (l1 > 0 and phi > 0) else 0.0), fit_viol_se=v["fit_se"],
                status=r["status"], sec=round(time.time() - t0, 2)), r["w"]


def main():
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

    rho_m, rho_m2, rho_rows = baseline_rho()
    print(f"baseline δ: ρ_mean = {rho_m:.4f}, ρ_m2 = {rho_m2:.4f}", file=log, flush=True)
    C, T = fc.load_cohort()
    se = np.array([t["se"] for t in T])
    Gs = np.column_stack([(t["g"] - t["m"]) / t["se"] for t in T])
    a, b = fc.target_vec(C, fc.HEAD)
    ref_head = float(a.mean() / b.mean())
    dl = deltas(T, rho_m, rho_m2)
    kinds = [t["kind"] for t in T]
    resid_ref = Gs.mean(axis=0)                        # standardized residuals of the reference population (equal weights)
    info = dict(key="info", rho_mean=rho_m, rho_m2=rho_m2, baseline_rows=rho_rows, ref_headline=ref_head,
                delta_mean_EASI=DELTA_A, delta_EASI75=DELTA_B, z=Z)
    # reading check: baseline means and SDs of our pool (same published distribution), for comparison only, not used for δ
    pool_chk = []
    rd = json.load(open(READ, encoding="utf-8"))
    for j, r in enumerate(rd["factors"]):
        x = C.base[:, j]
        pool_chk.append(dict(factor=r["factor"], fig_sim_mean=r["sim_mean"], pool_mean=float(x.mean()),
                             fig_sim_sd=r["sim_sd"], pool_sd=float(x.std())))
    info["fig3a_vs_pool"] = pool_chk
    def mask_for(tset):
        if tset == "all":
            return np.ones(len(T), dtype=bool)
        if tset == "weeks8":                           # baseline targets + efficacy targets from week 8 onward
            return np.array([t["kind"] in ("mean", "m2") or float(t["week"]) >= 8.0 for t in T])
        raise ValueError(tset)

    for dname, (scale, tset) in DEFS.items():
        keep = mask_for(tset)
        half = Z + scale * dl / se
        exc = np.abs(resid_ref) - half
        viol = (exc > 1e-9) & keep
        info[f"ref_violations_{dname}"] = dict(
            n_targets=int(keep.sum()), n=int(viol.sum()),
            by_kind={k: int(sum(1 for kk, v in zip(kinds, viol) if v and kk == k)) for k in ("mean", "m2", "a", "b")},
            labels=[t["label"] for t, v in zip(T, viol) if v], max_excess_se=float(exc[keep].max()),
            dropped_targets=[t["label"] for t, kp in zip(T, keep) if not kp])
        info[f"half_quantiles_{dname}"] = {q: float(np.quantile(half[keep], q)) for q in (0.0, 0.25, 0.5, 0.75, 1.0)}
    put(info)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "dropped_targets"} for k, v in info.items()
                      if k.startswith("ref_viol")}, ensure_ascii=False)[:2000], file=log, flush=True)

    def head_bounds(prob, w):
        dmin, dmax = prob.dmin(b), prob.linear_cert(b, "max")
        t0 = float(a @ w) / float(b @ w)
        ends = {}
        for sense in ("min", "max"):
            res, wx = fc.cert_dinkelbach(prob, a, b, sense, dmin["outer"], t0=t0, tol_pp=0.005, max_iter=12,
                                         Dmax=dmax["outer"], log=log)
            ends[sense] = dict(inner=res["inner"], outer=res.get("outer_clipped"), gap=res.get("gap"),
                               iters=res["iters"], ess_frac=(float(1.0 / (len(wx) * np.sum(wx ** 2))) if wx is not None else None))
        print(f"    headline: {ends['min']['inner']:.2f} (outer {ends['min']['outer']:.2f}) to {ends['max']['inner']:.2f} (outer {ends['max']['outer']:.2f})",
              file=log, flush=True)
        return dict(Dmin=dmin["outer"], Dmax=dmax["outer"], bounds=ends)

    for dname, (scale, tset) in DEFS.items():
        keep = mask_for(tset)
        Gd = Gs[:, keep]
        half = (Z + scale * dl / se)[keep]
        lo, hi = -half, half
        resid_d = resid_ref[keep]
        for mode in ("one", "two"):
            two = mode == "two"
            # ---- feasibility and bounds on the grid
            for g in GRID:
                k = json.dumps([dname, mode, g])
                if k in done:
                    continue
                prob = fc.Problem(Gd, lo, hi, g, two)
                fz, w = feas(prob)
                rec = dict(key=k, kind="grid", definition=dname, target_set=tset, n_targets=int(keep.sum()), mode=mode,
                           gamma=g, feas=fz, v1=V1[(mode, g)])
                print(f"[{dname} {mode} {g}] {fz['cls']} (slack {fz['slack']:.2e}, φ {fz['phi']:.2e}, lower bound on largest violation {fz['max_violation_lb_se']:.3f} SE, {fz['sec']}s)",
                      file=log, flush=True)
                if fz["cls"] == "feasible":
                    rec.update(head_bounds(prob, w))
                    print(f"    original analysis {V1[(mode, g)]}", file=log, flush=True)
                put(rec)
            grid_recs = [done[json.dumps([dname, mode, g])] for g in GRID]
            feas_g = [r["gamma"] for r in grid_recs if r["feas"]["cls"] == "feasible"]
            inf_g = [r["gamma"] for r in grid_recs if r["feas"]["cls"].startswith("infeasible")]
            # ---- smallest feasible Γ / Λ (bisection, 1% relative precision)
            k = json.dumps([dname, mode, "gmin"])
            if k not in done:
                lo_g = max(inf_g) if inf_g else 1.0
                hi_g = min(feas_g) if feas_g else None
                hist = []
                if hi_g is None:                                   # whole grid infeasible: search upward
                    for g in BEYOND:
                        prob = fc.Problem(Gd, lo, hi, g, two)
                        fz, _ = feas(prob); hist.append((g, fz["cls"], fz["max_violation_lb_se"]))
                        if fz["cls"] == "feasible":
                            hi_g = g; break
                        if fz["cls"].startswith("infeasible"):
                            lo_g = g
                if hi_g is not None and not inf_g and lo_g == 1.0:
                    exc = np.abs(resid_d) - half                   # at Γ = 1 only the reference population itself
                    if (exc <= 1e-9).all():
                        hi_g = 1.0
                while hi_g is not None and hi_g / lo_g > 1.01:
                    g = float(np.sqrt(lo_g * hi_g))
                    prob = fc.Problem(Gd, lo, hi, g, two)
                    fz, _ = feas(prob); hist.append((g, fz["cls"], fz["max_violation_lb_se"]))
                    if fz["cls"] == "feasible":
                        hi_g = g
                    elif fz["cls"].startswith("infeasible"):
                        lo_g = g
                    else:
                        break
                rec = dict(key=k, kind="gmin", definition=dname, target_set=tset, mode=mode, gmin_upper=hi_g, gmin_lower=lo_g, hist=hist)
                put(rec)
                print(f"[{dname} {mode}] smallest feasible limit between {lo_g:.3f} and {hi_g}.", file=log, flush=True)
            # ---- primary definition infeasible on the whole grid: bounds at the smallest feasible value in {10, 20, 64}
            kb = json.dumps([dname, mode, "beyond"])
            if dname == "primary" and not feas_g and kb not in done:
                for g in BEYOND:
                    prob = fc.Problem(Gd, lo, hi, g, two)
                    fz, w = feas(prob)
                    print(f"[{dname} {mode} {g}] {fz['cls']} (beyond grid)", file=log, flush=True)
                    if fz["cls"] == "feasible":
                        rec = dict(key=kb, kind="beyond", definition=dname, target_set=tset, mode=mode, gamma=g, feas=fz,
                                   v1=(V1_BEYOND.get((mode, g))))
                        rec.update(head_bounds(prob, w))
                        put(rec)
                        break
    # ---- refinement: ends with a gap above 0.05 percentage points are continued from the existing inner value
    #      with the Dinkelbach iteration of f2_cert.py; the better inner and tighter outer value of the two runs are kept (both valid).
    for r in list(done.values()):
        if "bounds" not in r:
            continue
        dname, mode, g = r["definition"], r["mode"], r["gamma"]
        for sense in ("min", "max"):
            e = r["bounds"][sense]
            if e.get("gap") is None or e["gap"] <= 0.05:
                continue
            kr = json.dumps([dname, mode, g, "refine", sense])
            if kr in done:
                continue
            scale, tset = DEFS[dname]
            keep = mask_for(tset)
            half = (Z + scale * dl / se)[keep]
            prob = fc.Problem(Gs[:, keep], -half, half, g, mode == "two")
            print(f"[{dname} {mode} {g} {sense}] refine: previous inner {e['inner']:.4f}, previous outer {e['outer']:.4f}", file=log, flush=True)
            res, wx = fc.cert_dinkelbach(prob, a, b, sense, r["Dmin"], t0=e["inner"], tol_pp=0.005, max_iter=20,
                                         Dmax=r["Dmax"], log=log)
            put(dict(key=kr, kind="refine", definition=dname, mode=mode, gamma=g, sense=sense, before=e,
                     inner=res["inner"], outer=res.get("outer_clipped"), gap=res.get("gap"), iters=res["iters"]))
            print(f"    after refinement: inner {res['inner']}, outer {res.get('outer_clipped')}", file=log, flush=True)
    part.close()
    rows = list(done.values())
    json.dump(dict(script="g_pool_free_tol.py", pool="cohort_pub_n100000_s1.npz (100,000 patients)", rows=rows,
                   total_sec=round(time.time() - t00, 1)),
              open(OUTJ, "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=float)
    print(f"done: {OUTJ}", file=log, flush=True)


if __name__ == "__main__":
    main()
