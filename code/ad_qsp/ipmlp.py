# -*- coding: utf-8 -*-
"""
Dedicated interior-point method (Mehrotra predictor-corrector) for the bound LPs
and a variant with a quadratic penalty (library module).

Problem (minimization form; omega = N * w are scaled weights with mean 1):
    min  (1/N) sum_i q_i omega_i + (rho / 2N) sum_i (omega_i - 1)^2 + M * 1^T (s+ + s-)
    s.t. (1/N) A omega - v + s+ - s- = 0        (A is K x N)
         (1/N) 1^T omega = 1
         0 <= omega_i <= Gamma, lo <= v <= hi, s+, s- >= 0
- rho = 0 gives the LP, i.e. the sharp bounds under the density-ratio constraint.
- rho > 0 adds a penalty on the squared distance from equal weights; with q = 0 it gives
  the virtual population in the compatible set closest to the reference distribution
  (largest effective sample size); a line search over rho gives bounds under an
  effective-sample-size constraint.
- s+ and s- are elastic slacks with a large penalty M; nonzero slack at convergence
  means the original constraints are infeasible.

Why a custom solver: N is about 10^5 and K just over 100, with a dense constraint
matrix. General solvers are slow on this shape, while each interior-point iteration
only forms and factors a positive definite matrix of order K+1; the main cost is one
K x N by N x K matrix product.

Accuracy and return values:
  val        objective at the primal feasible point (inner value)
  val_dual   dual objective. When dual feasible, it is a strict outer bound on the
             optimum (a lower bound for minimization).
  gap        relative difference of the two. Reporting val_dual is conservative.
  status     'optimal': residuals and duality gap within tolerance; 'inaccurate': the
             iterations stopped at the floor of numerical precision, but residual < 1e-5
             and gap < 1e-4, so the result is usable; any other status is a failure.
Correctness is checked by selftest() against HiGHS. Running the file directly
(python3 -I code/ad_qsp/ipmlp.py) runs the self-test.
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve


class IPMBound:
    def __init__(self, A, lo, hi):
        self.A = np.ascontiguousarray(A, dtype=np.float64)     # (K, N)
        self.K, self.N = self.A.shape
        self.lo = np.asarray(lo, dtype=np.float64).copy()
        self.hi = np.asarray(hi, dtype=np.float64).copy()
        self._buf = np.empty_like(self.A)

    def solve(self, q, gamma, rho=0.0, omin=0.0, M=1e3, tol=1e-8, max_iter=400, verbose=False):
        """Minimize. Returns a dict; see the module docstring."""
        np.seterr(divide="ignore", invalid="ignore", over="ignore")
        A, K, N = self.A, self.K, self.N
        q = np.asarray(q, dtype=np.float64)
        qs = max(1.0, float(np.max(np.abs(q))))
        # lower limit of the weights: omega >= omin (omin = 1/Lambda for two-sided constraints). Substitute omega = omin + omega', omega' >= 0
        omin = float(omin)
        ub_w = np.inf if (gamma is None or np.isinf(gamma)) else float(gamma) - omin
        rng = self.hi - self.lo
        n = N + 3 * K
        c = np.concatenate([q / qs / N, np.zeros(K), np.full(2 * K, M)])
        Qd = np.zeros(n); Qd[:N] = rho / qs / N               # diagonal of the quadratic term
        x0 = np.zeros(n); x0[:N] = 1.0 - omin
        b = np.concatenate([self.lo - omin * (A.sum(axis=1) / N), [1.0 - omin]])
        const = omin * float(q.mean())                         # objective constant from the substitution
        ub = np.concatenate([np.full(N, ub_w), rng, np.full(2 * K, np.inf)])
        bounded = np.isfinite(ub)
        nb = int(bounded.sum())
        ubb = ub[bounded]
        sl_w = slice(0, N); sl_v = slice(N, N + K); sl_p = slice(N + K, N + 2 * K); sl_m = slice(N + 2 * K, n)

        def Bx(x):
            r = np.empty(K + 1)
            r[:K] = A @ x[sl_w] / N - x[sl_v] + x[sl_p] - x[sl_m]
            r[K] = x[sl_w].sum() / N
            return r

        def BTy(y):
            out = np.empty(n)
            out[sl_w] = (A.T @ y[:K] + y[K]) / N
            out[sl_v] = -y[:K]; out[sl_p] = y[:K]; out[sl_m] = -y[:K]
            return out

        # ---- starting point
        x = np.empty(n)
        x[sl_w] = (1.0 - omin) if ub_w > (1.0 - omin) else 0.5 * ub_w
        x[sl_v] = 0.5 * rng
        x[sl_p] = 1.0; x[sl_m] = 1.0
        t = np.where(bounded, ub - x, 1.0)
        y = np.zeros(K + 1)
        scale0 = max(1.0, float(np.abs(c).max()))
        z = np.full(n, scale0)
        f = np.where(bounded, scale0, 0.0)

        bnorm = 1.0 + np.linalg.norm(b); cnorm = 1.0 + np.linalg.norm(c)
        ubnorm = 1.0 + (np.linalg.norm(ubb) if nb else 0.0)
        status = "max_iter"
        best = None            # best usable iterate so far
        prev_step = 1.0
        it = 0
        gap = pres = dres = np.inf
        dobj = np.nan

        def measures(x, t, y, z, f):
            r_p = b - Bx(x)
            r_u = np.where(bounded, ub - x - t, 0.0)
            r_d = c + Qd * (x - x0) - BTy(y) - z + f
            mu = (x @ z + (t[bounded] @ f[bounded])) / (n + nb)
            dx0 = x - x0
            pobj = c @ x + 0.5 * (Qd * dx0) @ dx0
            dobj = b @ y - (ubb @ f[bounded]) - 0.5 * (Qd * x) @ x + 0.5 * (Qd * x0) @ x0
            gap = abs(pobj - dobj) / (1.0 + abs(pobj))
            pres = np.linalg.norm(r_p) / bnorm + (np.linalg.norm(r_u) / ubnorm if nb else 0.0)
            dres = np.linalg.norm(r_d) / cnorm
            return r_p, r_u, r_d, mu, pobj, dobj, gap, pres, dres

        for it in range(1, max_iter + 1):
            r_p, r_u, r_d, mu, pobj, dobj, gap, pres, dres = measures(x, t, y, z, f)
            if not (np.isfinite(pobj) and np.isfinite(dobj) and np.isfinite(mu) and np.isfinite(pres)):
                status = "nan"
                break
            if verbose:
                print(f"    iter {it:3d}: primal {pobj * qs:+.8f} dual {dobj * qs:+.8f} primal res {pres:.1e} dual res {dres:.1e} mu {mu:.1e}")
            usable = pres < 1e-5 and dres < 1e-5 and gap < 1e-4
            if usable and (best is None or gap + pres < best[0]):
                best = (gap + pres, x.copy(), y.copy(), z.copy(), f.copy(), pobj, dobj, gap, pres, dres)
            if pres < tol and dres < tol and gap < tol:
                status = "optimal"
                break
            if mu < 1e-12:                    # complementarity at the numerical floor; more iterations would only destabilize
                status = "stalled"
                break
            # ---- normal equations
            d = 1.0 / (z / x + np.where(bounded, f / t, 0.0) + Qd)
            dw = d[sl_w]
            np.multiply(A, dw[None, :], out=self._buf)
            Mm = np.empty((K + 1, K + 1))
            Mm[:K, :K] = (self._buf @ A.T) / (N * N)
            Mm[:K, :K][np.diag_indices(K)] += d[sl_v] + d[sl_p] + d[sl_m]
            Adw = self._buf.sum(axis=1) / (N * N)
            Mm[:K, K] = Adw; Mm[K, :K] = Adw
            Mm[K, K] = dw.sum() / (N * N)
            Mm[np.diag_indices(K + 1)] += 1e-14 * np.trace(Mm) / (K + 1)
            try:
                cf = cho_factor(Mm, lower=True, check_finite=False)
            except np.linalg.LinAlgError:
                Mm[np.diag_indices(K + 1)] += 1e-9 * np.trace(Mm) / (K + 1)
                try:
                    cf = cho_factor(Mm, lower=True, check_finite=False)
                except np.linalg.LinAlgError:
                    status = "chol_fail"
                    break

            def newton(r_xz, r_tf):
                rhs = r_d - r_xz / x + np.where(bounded, (r_tf - f * r_u) / t, 0.0)
                dy = cho_solve(cf, r_p + Bx(d * rhs), check_finite=False)
                dx = d * (BTy(dy) - rhs)
                # one step of iterative refinement: removes the primal residual from ill-conditioned normal equations
                res_p = r_p - Bx(dx)
                ddy = cho_solve(cf, res_p, check_finite=False)
                dy += ddy
                dx += d * BTy(ddy)
                dz = (r_xz - z * dx) / x
                dt = np.where(bounded, r_u - dx, 0.0)
                df = np.where(bounded, (r_tf - f * dt) / t, 0.0)
                return dx, dy, dz, dt, df

            def max_step(v, dv, mask=None):
                if mask is not None:
                    v = v[mask]; dv = dv[mask]
                neg = dv < 0
                if not neg.any():
                    return 1.0
                return min(1.0, float(np.min(-v[neg] / dv[neg])))

            dx, dy, dz, dt, df = newton(-x * z, np.where(bounded, -t * f, 0.0))
            ap = min(max_step(x, dx), max_step(t, dt, bounded) if nb else 1.0)
            ad = min(max_step(z, dz), max_step(f, df, bounded) if nb else 1.0)
            mu_aff = ((x + ap * dx) @ (z + ad * dz) + ((t + ap * dt)[bounded] @ (f + ad * df)[bounded])) / (n + nb)
            sigma = min(1.0, (mu_aff / mu) ** 3)
            if prev_step < 0.3:
                sigma = max(sigma, 0.5)
            elif prev_step < 0.6:
                sigma = max(sigma, 0.1)
            dx, dy, dz, dt, df = newton(sigma * mu - x * z - dx * dz, np.where(bounded, sigma * mu - t * f - dt * df, 0.0))
            eta = 0.995
            ap = min(1.0, eta * min(max_step(x, dx), max_step(t, dt, bounded) if nb else 1.0))
            ad = min(1.0, eta * min(max_step(z, dz), max_step(f, df, bounded) if nb else 1.0))
            if rho > 0:                        # in the QP, primal and dual step lengths are equal
                ap = ad = min(ap, ad)
            x += ap * dx; t += ap * dt
            y += ad * dy; z += ad * dz; f += ad * df
            t = np.where(bounded, np.maximum(t, 1e-300), 1.0)
            prev_step = min(ap, ad)

        if status != "optimal":
            if best is not None:
                _, x, y, z, f, pobj, dobj, gap, pres, dres = best
                status = "inaccurate"
            else:
                status = "failed:" + status
        ok = status in ("optimal", "inaccurate")
        w = (omin + np.maximum(x[sl_w], 0.0)) / N
        slack = float(x[sl_p].sum() + x[sl_m].sum())
        feasible = ok and slack < 1e-6
        lin = float(q @ w)
        om = N * w
        quad = float(0.5 * rho * np.mean((om - 1.0) ** 2))
        return dict(val=(lin + quad) if feasible else np.nan, lin=lin, quad=quad,
                    val_dual=float(dobj * qs + const) if feasible else np.nan,
                    w=w, y=y[:K] * qs, y0=y[K] * qs, slack=slack, feasible=feasible, iters=it, status=status,
                    gap=float(gap), pres=float(pres), ess_frac=float(1.0 / np.mean(om ** 2)))

    def extreme(self, c, gamma, sense="max", **kw):
        """Minimum or maximum of the linear objective c^T w. val is the inner value, val_dual the conservative outer value."""
        sign = -1.0 if sense == "max" else 1.0
        r = self.solve(sign * np.asarray(c, dtype=np.float64), gamma, **kw)
        for k in ("val", "val_dual", "lin"):
            r[k] = sign * r[k]
        r["y"] = sign * r["y"]; r["y0"] = sign * r["y0"]
        return r

    def bounds(self, c, gamma, **kw):
        a = self.extreme(c, gamma, "min", **kw); b = self.extreme(c, gamma, "max", **kw)
        return a["val"], b["val"], a, b

    def ratio_extreme(self, c_num, c_den, gamma, sense="max", tol=1e-6, max_iter=30, w0=None, **kw):
        """Extreme of the ratio (c_num^T w)/(c_den^T w) by Dinkelbach iteration. c_den^T w must be positive."""
        c_num = np.asarray(c_num, dtype=np.float64); c_den = np.asarray(c_den, dtype=np.float64)
        if w0 is None:
            r0 = self.solve(np.zeros(self.N), gamma, **kw)
            if not r0["feasible"]:
                return dict(val=np.nan, feasible=False, iters=0, status=r0["status"])
            w0 = r0["w"]
        rho_ = float(c_num @ w0) / float(c_den @ w0)
        best = None
        stall = 0
        for k in range(1, max_iter + 1):
            r = self.extreme(c_num - rho_ * c_den, gamma, sense, **kw)
            if not r["feasible"]:
                return dict(val=np.nan, feasible=False, iters=k, status=r["status"])
            w = r["w"]
            new_rho = float(c_num @ w) / float(c_den @ w)
            scale = max(1.0, abs(new_rho))
            if best is None:
                improved = True
            else:
                gain = (new_rho - best[0]) if sense == "max" else (best[0] - new_rho)
                improved = gain > 1e-5 * scale
            if best is None or (new_rho > best[0] if sense == "max" else new_rho < best[0]):
                best = (new_rho, w, r)
            stall = 0 if improved else stall + 1
            done = abs(new_rho - rho_) < tol * scale or stall >= 2    # stop after two rounds without real improvement (interior-point precision floor)
            rho_ = best[0]
            if done:
                break
        val, w, r = best
        return dict(val=val, w=w, feasible=True, iters=k, den=float(c_den @ w), y=r["y"], status=r["status"], gap=r["gap"])

    def closest_to_reference(self, gamma=np.inf, rho=1.0, **kw):
        """Virtual population in the compatible set closest to equal weights (largest effective sample size)."""
        return self.solve(np.zeros(self.N), gamma, rho=rho, **kw)

    def ess_extreme(self, c, ess_frac, sense="max", gamma=np.inf, rho_lo=1e-4, rho_hi=1e4, iters=40, tol=2e-3, **kw):
        """Extreme under an effective-sample-size constraint ESS/N >= ess_frac.

        Bisection on the Lagrange multiplier rho: larger rho gives a solution closer to equal
        weights and a larger ESS. Returns the solution whose ESS is closest to, and not below, the limit.
        """
        sign = -1.0 if sense == "max" else 1.0
        cc = sign * np.asarray(c, dtype=np.float64)
        best = None
        lo_, hi_ = np.log(rho_lo), np.log(rho_hi)
        for _ in range(iters):
            mid = 0.5 * (lo_ + hi_)
            r = self.solve(cc, gamma, rho=float(np.exp(mid)), **kw)
            if not r["feasible"]:
                return dict(val=np.nan, feasible=False, status=r["status"])
            if r["ess_frac"] >= ess_frac:
                best = r; best["rho"] = float(np.exp(mid))
                hi_ = mid                       # the penalty can be relaxed further
                if r["ess_frac"] - ess_frac < tol * ess_frac:
                    break
            else:
                lo_ = mid
        if best is None:
            return dict(val=np.nan, feasible=False, status="ess_unreachable")
        best = dict(best)
        best["val"] = sign * best["lin"]
        return best


def selftest(seed=0):
    """Compare with HiGHS (LP part) and check basic properties of the QP."""
    import scipy.sparse as sp
    from scipy.optimize import linprog
    rng = np.random.default_rng(seed)
    worst = 0.0
    for (N, K) in ((2000, 20), (4000, 60)):
        A = rng.standard_normal((K, N)) * 5
        half = np.full(K, 0.3)
        S = IPMBound(A, -half, half)
        for gamma in (1.3, 3.0, 20.0, np.inf):
            c = (rng.uniform(size=N) < 0.4).astype(float) + 0.3 * rng.standard_normal(N)
            r = S.extreme(c, gamma, "max")
            u = None if np.isinf(gamma) else gamma / N
            I = sp.identity(K, format="csc")
            A_eq = sp.vstack([sp.hstack([sp.csc_matrix(A), -I]), sp.hstack([sp.csc_matrix(np.ones((1, N))), sp.csc_matrix((1, K))])], format="csc")
            res = linprog(np.concatenate([-c, np.zeros(K)]), A_eq=A_eq, b_eq=np.concatenate([np.zeros(K), [1.0]]),
                          bounds=[(0, u)] * N + list(zip(-half, half)), method="highs")
            full = -res.fun if res.status == 0 else np.nan
            d = abs(full - r["val"]); dd = abs(full - r["val_dual"])
            worst = max(worst, d, dd)
            print(f"N={N} K={K} Gamma={gamma}: IPM {r['val']:.9f} / dual {r['val_dual']:.9f} ({r['iters']} iters, {r['status']})  HiGHS {full:.9f}  diff {d:.1e}")
        for lam in (1.5, 4.0):                      # two-sided constraint: 1/lam <= N w_i <= lam
            r = S.extreme(c, lam, "max", omin=1.0 / lam)
            res = linprog(np.concatenate([-c, np.zeros(K)]), A_eq=A_eq, b_eq=np.concatenate([np.zeros(K), [1.0]]),
                          bounds=[(1.0 / lam / N, lam / N)] * N + list(zip(-half, half)), method="highs")
            full = -res.fun if res.status == 0 else np.nan
            d = abs(full - r["val"]); dd = abs(full - r["val_dual"])
            worst = max(worst, d, dd)
            print(f"  two-sided Lambda={lam}: IPM {r['val']:.9f} / dual {r['val_dual']:.9f} ({r['status']})  HiGHS {full:.9f}  diff {d:.1e}, weight range {N * r['w'].min():.4f}–{N * r['w'].max():.4f}")
        prev = 0.0
        for rho in (0.01, 1.0, 100.0):
            r = S.solve(-c, 5.0, rho=rho)
            resid = np.abs(A @ r["w"]).max()
            print(f"  QP rho={rho}: status {r['status']}, ESS/N={r['ess_frac']:.4f}, max |constraint| {resid:.4f} (limit 0.3), linear part {-r['lin']:.5f}")
            assert r["ess_frac"] >= prev - 1e-6 and resid < 0.3 + 1e-6
            prev = r["ess_frac"]
    return worst


if __name__ == "__main__":
    print("maximum difference between the LP solution and HiGHS:", selftest())
