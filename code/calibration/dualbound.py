# -*- coding: utf-8 -*-
"""
Dual solver for sharp bounds over reweighted virtual populations (imported by the calibration scripts).

Notation
  N virtual patients; the reference population has equal weights. Weights are w_i, scaled omega_i = N w_i (mean 1).
  G (N x K): standardized residuals, g_ij = (outcome of patient i under the regimen of calibration arm j
             - observed arm mean) / arm standard error. e(w) = sum_i w_i g_i is the standardized residual
             vector of population w over the K calibration arms.
  Plausibility constraint: a <= omega_i <= b. One-sided Gamma: a = 0, b = Gamma; two-sided Lambda: a = 1/Lambda, b = Lambda.
  Compatibility constraint (joint confidence region): e(w)' C^{-1} e(w) <= r^2, where C is the residual covariance
  (standardized units; identity when arms are independent).
  Target: maximum or minimum of the linear functional h'w.

One-level dual (maximum)
  U = min_lam { r * sqrt(lam' C lam) + phi(lam) },  phi(lam) = max_{w plausible} sum_i w_i (h_i - lam'g_i).
  phi is the mean over the top part of the patients and is computed by sorting. Any lam gives a valid upper
  bound on U (weak duality), so incomplete convergence only makes the reported value conservative.
  Inference: for fixed lam, theta <= phi(lam) + lam'mu, and lam'mu_hat + z sqrt(lam' C lam) is a one-sided normal
  upper confidence bound for lam'mu. With r = z the expression is a valid upper confidence bound for theta for any
  pre-fixed lam; minimizing over lam gives the problem above.

Minimum attainable residual sum of squares
  GOF_min = min_{w plausible} e(w)' C^{-1} e(w) = -2 * min_u { 0.5 u'Cu + max_{w plausible} sum_i w_i (-u'g_i) }.
  Likelihood-ratio compatibility set: e' C^{-1} e <= GOF_min + z^2. This set is never empty.

Two-level model (HierBound)
  Base population omega: a0 <= omega_i <= b0; trial-t population omega^t: aB * omega_i <= omega^t_i <= bB * omega_i, mean 1.
  Each trial has its own calibration arms G_t. The target is the mean of h in one trial population (possibly a
  new trial without data).
  Dual: min_{lam, eta} pen(lam) + sum_t eta_t + max_{omega} mean_i omega_i u_i,
        u_i = sum_t [ aB * x_ti + (bB - aB) * (x_ti)_+ ], x_ti = v_ti - eta_t, v_ti = h_i 1[t = s] - (G_t lam_t)_i.

Numerics
  Two rounds of quasi-Newton on a softplus-smoothed objective, then a final pass on the exact objective. The
  reported value is the exact dual function value. A primal feasible value (val_inner) is also returned; the
  difference (gap) is a direct certificate of optimality.
"""
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import expit
from scipy.stats import norm


def caps(gamma=None, lam=None):
    """Plausibility limits. One-sided Γ returns (0, Γ); two-sided Λ returns (1/Λ, Λ)."""
    if lam is not None:
        return 1.0 / float(lam), float(lam)
    return 0.0, float(gamma)


def max_mean_shift_sd(gamma=None, lam=None):
    """Scale: the largest mean shift, in SDs, of any (normal) univariate feature allowed by the density-ratio constraint."""
    a, b = caps(gamma, lam)
    if b <= 1.0:
        return 0.0
    p = (1.0 - a) / (b - a)                       # share of the population at the upper weight limit
    zq = norm.ppf(1.0 - p)
    return float((b - a) * norm.pdf(zq))


def topk_weights(v, a, b):
    """Weights maximizing sum w_i v_i subject to a/N <= w_i <= b/N, sum w = 1 (greedy solution)."""
    N = v.size
    w = np.full(N, a / N)
    k = N * (1.0 - a) / (b - a)
    kf = int(np.floor(k + 1e-9)); frac = k - kf
    if kf >= N:
        w[:] = 1.0 / N
        return w
    part = np.argpartition(-v, kf)
    w[part[:kf]] = b / N
    if frac > 1e-12:
        w[part[kf]] = (a + frac * (b - a)) / N
    return w


def _bfgs(fun, x0, maxiter=400, gtol=1e-8):
    res = minimize(fun, x0, jac=True, method="BFGS", options=dict(maxiter=maxiter, gtol=gtol))
    return res.x, float(res.fun)


class DualBound:
    def __init__(self, G, C=None):
        self.G = np.ascontiguousarray(np.atleast_2d(G), dtype=np.float64)
        self.N, self.K = self.G.shape
        self.set_cov(C)
        self._gof = {}

    def set_cov(self, C=None):
        """C: K-vector of variances or K x K covariance matrix (standardized units). Default identity."""
        K = self.K
        if C is None:
            C = np.eye(K)
        C = np.asarray(C, dtype=np.float64)
        if C.ndim == 1:
            C = np.diag(C)
        self.C = C
        self.Cinv = np.linalg.inv(C) if K else np.zeros((0, 0))
        self._gof = {}

    # ---------- basic quantities
    def resid(self, w):
        return self.G.T @ w

    def gof(self, w):
        e = self.resid(w)
        return float(e @ self.Cinv @ e)

    # ---------- minimum attainable residual sum of squares
    def gof_min(self, a, b):
        """Return dict(gof=residual sum of squares at a primal feasible point (not below the true minimum), gof_dual=dual lower bound, w=weights of that point)."""
        key = (round(a, 12), round(b, 12))
        if key in self._gof:
            return self._gof[key]
        G, N, K, C = self.G, self.N, self.K, self.C
        if K == 0 or b <= 1.0 + 1e-12:
            w = np.full(N, 1.0 / N)
            out = dict(gof=self.gof(w) if K else 0.0, gof_dual=self.gof(w) if K else 0.0, w=w, u=np.zeros(K))
            self._gof[key] = out
            return out
        p = (1.0 - a) / (b - a)
        ebar = G.mean(axis=0)
        u0 = self.Cinv @ ebar
        if not np.any(np.abs(u0) > 0):
            u0 = np.full(K, 1e-6)

        def exact(u):
            v = -(G @ u)
            w = topk_weights(v, a, b)
            Cu = C @ u
            return 0.5 * float(u @ Cu) + float(w @ v), Cu - G.T @ w, w

        def smooth(x, tau):
            u, xi = x[:K], x[K]
            v = -(G @ u)
            zz = (v - xi) / tau
            sg = expit(zz)
            Cu = C @ u
            val = 0.5 * float(u @ Cu) + a * v.mean() + (b - a) * (p * xi + tau * np.logaddexp(0.0, zz).mean())
            om = a + (b - a) * sg
            return val, np.concatenate([Cu - (G.T @ om) / N, [(b - a) * (p - sg.mean())]])

        best = (exact(u0)[0], u0)
        u = u0
        sd = float(np.std(G @ u0)) + 1e-12
        for tau in (0.03 * sd, 0.004 * sd):
            v = -(G @ u)
            x0 = np.concatenate([u, [np.quantile(v, 1.0 - p)]])
            x, _ = _bfgs(lambda x: smooth(x, tau), x0)
            u = x[:K]
            val = exact(u)[0]
            if val < best[0]:
                best = (val, u.copy())
        try:
            x, _ = _bfgs(lambda u_: exact(u_)[:2], best[1], maxiter=200)
            val = exact(x)[0]
            if val < best[0]:
                best = (val, x.copy())
        except Exception:
            pass
        val, u = best
        _, _, w = exact(u)
        # The primal value at w is an upper bound on the true minimum; -2*val is a lower bound. Use the primal value when they agree.
        # When the minimum is 0 (exact fit) the dual solution u tends to 0 and the recovered w is unreliable; then use the dual value and set w to None.
        gp = self.gof(w); gd = max(0.0, -2.0 * val)
        wu = np.full(N, 1.0 / N)                  # the reference population always satisfies the plausibility constraint; also a candidate
        gu = self.gof(wu)
        if gu < gp:
            w, gp = wu, gu
        ok = abs(gp - gd) <= 1e-3 * (1.0 + gd)
        out = dict(gof=gp if ok else gd, gof_primal=gp, gof_dual=gd, w=w if ok else None, u=u)
        self._gof[key] = out
        return out

    def _center(self, a, b, r):
        """Weights strictly inside the compatibility constraint (residual norm < r), used to build a primal feasible point. None if not found."""
        wu = np.full(self.N, 1.0 / self.N)
        if self.gof(wu) < 0.81 * r * r:          # the reference population is strictly feasible; use it
            return wu
        gm = self.gof_min(a, b)
        if gm["w"] is not None and gm["gof"] < 0.81 * r * r:
            return gm["w"]
        key = ("center", round(a, 12), round(b, 12), round(r, 9))
        if key not in self._gof:
            wc = None
            for j in range(self.K):                      # maximize one residual component under radius r/2; the resulting point has norm about r/2
                res = self._bound_dual(self.G[:, j].copy(), a, b, 0.5 * r)
                e = self.G.T @ res[2]
                if float(np.sqrt(e @ self.Cinv @ e)) < 0.9 * r:
                    wc = res[2]; break
            self._gof[key] = wc
        return self._gof[key]

    # ---------- bounds
    def _bound_dual(self, hh, a, b, r):
        """Dual problem for maximizing hh'w. Returns (exact dual value, lam, greedy weights given lam)."""
        G, N, K, C, Cinv = self.G, self.N, self.K, self.C, self.Cinv
        w0 = topk_weights(hh, a, b)
        e0 = G.T @ w0
        n0 = float(np.sqrt(e0 @ Cinv @ e0))
        if n0 <= r:                                # constraint not active
            return float(w0 @ hh), np.zeros(K), w0
        p = (1.0 - a) / (b - a)
        hs = float(np.std(hh)) + 1e-12
        eps = 1e-10 * hs

        def exact(lam):
            v = hh - G @ lam
            w = topk_weights(v, a, b)
            Cl = C @ lam
            nq = np.sqrt(float(lam @ Cl))
            gpen = r * Cl / nq if nq > 0 else np.zeros(K)
            return r * nq + float(w @ v), gpen - G.T @ w, w

        def smooth(x, tau):
            lam, xi = x[:K], x[K]
            v = hh - G @ lam
            zz = (v - xi) / tau
            sg = expit(zz)
            Cl = C @ lam
            nq = np.sqrt(float(lam @ Cl) + eps * eps)
            val = r * nq + a * v.mean() + (b - a) * (p * xi + tau * np.logaddexp(0.0, zz).mean())
            om = a + (b - a) * sg
            return val, np.concatenate([r * Cl / nq - (G.T @ om) / N, [(b - a) * (p - sg.mean())]])

        d0 = Cinv @ e0
        best = (float(w0 @ hh), np.zeros(K))                 # dual value at lam = 0 (trivial upper bound)
        for t in np.geomspace(1e-3, 1e1, 13) * hs / (float(np.std(G @ d0)) + 1e-12):   # make G lam comparable in scale to h
            val = exact(t * d0)[0]
            if val < best[0]:
                best = (val, t * d0)
        lam = best[1]
        for frac_tau in (0.03, 0.004):
            v = hh - G @ lam
            tau = frac_tau * (float(np.std(v)) + 1e-12)
            x0 = np.concatenate([lam, [np.quantile(v, 1.0 - p)]])
            x, _ = _bfgs(lambda x: smooth(x, tau), x0)
            lam = x[:K]
            val = exact(lam)[0]
            if val < best[0]:
                best = (val, lam.copy())
        try:
            x, _ = _bfgs(lambda l_: exact(l_)[:2], best[1], maxiter=200)
            val = exact(x)[0]
            if val < best[0]:
                best = (val, x.copy())
        except Exception:
            pass
        val, lam = best
        return val, lam, exact(lam)[2]

    def extreme(self, h, a, b, sense="max", r=None, z=None, want_w=False):
        """Extreme value of h'w.
        r: fixed radius of the joint confidence region (absolute form); z: likelihood-ratio form, squared radius = GOF_min + z^2. Give one.
        Returns dict: val (dual value, conservative outer bound), val_inner (value at a primal feasible point), gap, lam, r, feasible, w (optional)."""
        sign = 1.0 if sense == "max" else -1.0
        hh = sign * np.asarray(h, dtype=np.float64)
        G, N, K, Cinv = self.G, self.N, self.K, self.Cinv
        if b <= 1.0 + 1e-12 or K == 0:             # only the reference population, or no calibration data
            w = np.full(N, 1.0 / N) if b <= 1.0 + 1e-12 else topk_weights(hh, a, b)
            val = float(w @ hh)
            return dict(val=sign * val, val_inner=sign * val, gap=0.0, lam=np.zeros(K), r=r, feasible=True, w=w if want_w else None)
        gm = self.gof_min(a, b)
        if z is not None:
            r = float(np.sqrt(gm["gof"] + z * z))
        elif gm["gof_dual"] > r * r * (1.0 + 1e-9) + 1e-12:
            return dict(val=np.nan, val_inner=np.nan, gap=np.nan, lam=None, r=r, feasible=False, w=None, gof_min=gm["gof_dual"])
        val, lam, w = self._bound_dual(hh, a, b, r)
        # primal feasible point: shrink w toward a strictly feasible center until the constraint holds
        e = G.T @ w
        ne = float(np.sqrt(e @ Cinv @ e))
        theta = 0.0; wf = w
        if ne > r:
            center = self._center(a, b, r)
            if center is None:
                return dict(val=sign * val, val_inner=np.nan, gap=np.nan, lam=sign * lam, r=r, feasible=True, w=None, kkt=float(abs(ne - r)))
            ec = G.T @ center
            dvec = ec - e
            A = float(dvec @ Cinv @ dvec); B = 2.0 * float(e @ Cinv @ dvec); Cc = ne * ne - r * r
            disc = B * B - 4.0 * A * Cc
            theta = 1.0 if (A <= 0 or disc < 0) else float(np.clip((-B - np.sqrt(disc)) / (2.0 * A), 0.0, 1.0))
            wf = (1.0 - theta) * w + theta * center
        inner = float(wf @ hh)
        return dict(val=sign * val, val_inner=sign * inner, gap=float(val - inner), lam=sign * lam, r=r, feasible=True,
                    w=wf if want_w else None, theta=theta, kkt=float(abs(ne - r)))

    def bounds(self, h, a, b, r=None, z=None):
        lo = self.extreme(h, a, b, "min", r=r, z=z); hi = self.extreme(h, a, b, "max", r=r, z=z)
        return lo["val"], hi["val"], lo, hi

    # ---------- smallest Γ making the compatibility set (absolute form, radius r) non-empty
    def gamma_min(self, r, two_sided=False, g_max=200.0, iters=18, tol=1e-3):
        """Smallest Γ (or Λ) with GOF_min <= r^2. For r = 0 a small tolerance tol defines an exact fit. Returns inf if infeasible."""
        thr = r * r + tol * tol
        def ok(g):
            a, b = caps(lam=g) if two_sided else caps(gamma=g)
            return self.gof_min(a, b)["gof"] <= thr
        if ok(1.0 + 1e-9):
            return 1.0
        if not ok(g_max):
            return np.inf
        lo, hi = 1.0, g_max
        for _ in range(iters):
            mid = np.sqrt(lo * hi)
            if ok(mid): hi = mid
            else: lo = mid
        return float(hi)


class HierBound:
    """Two-level model: density ratio of the base population to the reference in [a0, b0]; density ratio of each
    trial population to the base population in [aB, bB].

    G_list: one (N x K_t) standardized residual matrix per trial; K_t may be 0 (a new trial without data, usable
    only as a prediction target). The reported bound is the exact dual function at the (lam, eta) found. By weak
    duality it is a valid outer bound for any (lam, eta), so incomplete convergence only widens the bound."""

    def __init__(self, G_list, C=None):
        self.G = [np.ascontiguousarray(np.atleast_2d(g), dtype=np.float64) for g in G_list]
        self.T = len(self.G)
        self.N = self.G[0].shape[0]
        self.Ks = [g.shape[1] for g in self.G]
        self.off = np.concatenate([[0], np.cumsum(self.Ks)]).astype(int)
        self.K = int(self.off[-1])
        if C is None:
            C = np.eye(self.K)
        C = np.asarray(C, dtype=np.float64)
        if C.ndim == 1:
            C = np.diag(C)
        self.C = C
        self.Cinv = np.linalg.inv(C) if self.K else np.zeros((0, 0))
        self._gof = {}

    def _split(self, lam):
        return [lam[self.off[t]:self.off[t + 1]] for t in range(self.T)]

    def _solve(self, hh, s, a0, b0, aB, bB, mode, r=None):
        """mode = 'bound': pen = r ||lam||_C; mode = 'gof': pen = 0.5 lam'C lam (then hh is 0 and s is None).
        Returns (exact dual value, lam, eta). Trials with no data that are not the target are skipped (their eta is 0)."""
        G, N, K, C = self.G, self.N, self.K, self.C
        act = [t for t in range(self.T) if self.Ks[t] > 0 or t == s]      # trials included in the computation
        Ta = len(act)
        p0 = (1.0 - a0) / (b0 - a0) if b0 > a0 else 1.0
        pB = (1.0 - aB) / (bB - aB) if bB > aB else 1.0
        hs = float(np.std(hh)) + 1e-12 if mode == "bound" else 1.0
        eps = 1e-10 * hs

        def vmat(lam):
            V = np.zeros((Ta, N))
            for k, t in enumerate(act):
                if self.Ks[t]:
                    V[k] = -(G[t] @ lam[self.off[t]:self.off[t + 1]])
                if t == s:
                    V[k] += hh
            return V

        def pen(lam, smooth_eps=0.0):
            Cl = C @ lam
            q = float(lam @ Cl)
            if mode == "gof":
                return 0.5 * q, Cl
            nq = np.sqrt(q + smooth_eps * smooth_eps)
            return r * nq, (r * Cl / nq if nq > 0 else np.zeros(K))

        def glam(pg, q):
            g = pg.copy()
            for k, t in enumerate(act):
                if self.Ks[t]:
                    g[self.off[t]:self.off[t + 1]] -= G[t].T @ q[k]
            return g

        def exact_V(V, lam, eta):
            X = V - eta[:, None]
            pos = X > 0
            u = (aB * X + (bB - aB) * np.where(pos, X, 0.0)).sum(axis=0)
            om = topk_weights(u, a0, b0)
            return float(eta.sum()) + float(om @ u), om, pos

        def exact(x):
            lam, eta = x[:K], x[K:]
            V = vmat(lam)
            v0, om, pos = exact_V(V, lam, eta)
            pv, pg = pen(lam)
            q = om[None, :] * (aB + (bB - aB) * pos)
            return pv + v0, np.concatenate([glam(pg, q), 1.0 - q.sum(axis=1)])

        def smooth(x, tau):
            lam, eta, xi = x[:K], x[K:K + Ta], x[K + Ta]
            X = vmat(lam) - eta[:, None]
            Z = X / tau
            sgB = expit(Z)
            u = (aB * X + (bB - aB) * tau * np.logaddexp(0.0, Z)).sum(axis=0)
            z0 = (u - xi) / tau
            sg0 = expit(z0)
            pv, pg = pen(lam, eps)
            val = pv + float(eta.sum()) + a0 * u.mean() + (b0 - a0) * (p0 * xi + tau * np.logaddexp(0.0, z0).mean())
            om = (a0 + (b0 - a0) * sg0) / N
            q = om[None, :] * (aB + (bB - aB) * sgB)
            return val, np.concatenate([glam(pg, q), 1.0 - q.sum(axis=1), [(b0 - a0) * (p0 - sg0.mean())]])

        def eta_polish(x, sweeps=2):
            """Exact one-dimensional minimization over each eta_t in turn (the objective is convex piecewise linear in eta_t)."""
            lam, eta = x[:K].copy(), x[K:].copy()
            V = vmat(lam)
            pv = pen(lam)[0]
            cur = pv + exact_V(V, lam, eta)[0]
            for _ in range(sweeps):
                for k in range(Ta):
                    span = float(np.ptp(V[k])) + 1e-9
                    lo_, hi_ = eta[k] - 0.6 * span - 1e-6, eta[k] + 0.6 * span + 1e-6
                    def f1(e_):
                        ee = eta.copy(); ee[k] = e_
                        return exact_V(V, lam, ee)[0]
                    res = minimize_scalar(f1, bounds=(lo_, hi_), method="bounded", options=dict(xatol=1e-7 * (1.0 + span)))
                    cand = [(pv + res.fun, res.x), (pv + f1(0.0), 0.0)] if span < 1e-6 else [(pv + res.fun, res.x)]
                    for v_, e_ in cand:
                        if v_ < cur:
                            cur = v_; eta[k] = e_
            return np.concatenate([lam, eta]), cur

        # starting point
        if mode == "gof":
            ebar = np.concatenate([g.mean(axis=0) for g in G if g.shape[1]]) if K else np.zeros(0)
            lam = self.Cinv @ ebar if K else np.zeros(0)
        else:
            lam = np.zeros(K)
        V = vmat(lam)
        eta = np.array([np.quantile(V[k], 1.0 - pB) if np.ptp(V[k]) > 0 else 0.0 for k in range(Ta)])
        x = np.concatenate([lam, eta])
        best = (exact(x)[0], x.copy())
        for frac_tau in (0.03, 0.004):
            V = vmat(x[:K])
            tau = frac_tau * (float(np.std(V)) + 1e-12)
            X = V - x[K:][:, None]
            u = (aB * X + (bB - aB) * np.maximum(X, 0.0)).sum(axis=0)
            x0 = np.concatenate([x, [np.quantile(u, 1.0 - p0)]])
            xs, _ = _bfgs(lambda y: smooth(y, tau), x0, maxiter=800)
            xc, val = eta_polish(xs[:K + Ta])
            if val < best[0]:
                best = (val, xc.copy()); x = xc
            else:
                x = best[1].copy()
        try:
            xs, _ = _bfgs(exact, best[1], maxiter=300)
            xc, val = eta_polish(xs, sweeps=1)
            if val < best[0]:
                best = (val, xc.copy())
        except Exception:
            pass
        val, x = best
        eta_full = np.zeros(self.T)
        eta_full[act] = x[K:]
        return val, x[:K], eta_full

    def gof_min(self, a0, b0, aB, bB):
        """Minimum attainable residual sum of squares under the two-level model. Returns the dual value (a lower bound; equal to the minimum at convergence)."""
        key = tuple(round(v, 12) for v in (a0, b0, aB, bB))
        if key not in self._gof:
            if self.K == 0:
                self._gof[key] = dict(gof=0.0, lam=np.zeros(0))
            else:
                val, lam, eta = self._solve(np.zeros(self.N), None, a0, b0, aB, bB, "gof")
                self._gof[key] = dict(gof=max(0.0, -2.0 * val), lam=lam, eta=eta)
        return self._gof[key]

    def extreme(self, h, s, a0, b0, aB, bB, sense="max", r=None, z=None, margin=1e-3):
        """Extreme value of the mean of h in the population of trial s. r: fixed radius; z: likelihood-ratio form, squared
        radius = GOF_min*(1+margin) + margin + z^2 (margin allows for numerical error in GOF_min and only widens the bound slightly)."""
        sign = 1.0 if sense == "max" else -1.0
        hh = sign * np.asarray(h, dtype=np.float64)
        info = {}
        if self.K:
            gm = self.gof_min(a0, b0, aB, bB)
            info["gof_min"] = gm["gof"]
            if z is not None:
                r = float(np.sqrt(gm["gof"] * (1.0 + margin) + margin + z * z))
            elif gm["gof"] > r * r * (1.0 + 1e-6) + 1e-9:
                return dict(val=np.nan, feasible=False, r=r, **info)
        else:
            r = 0.0
        val, lam, eta = self._solve(hh, s, a0, b0, aB, bB, "bound", r=r)
        ln = float(np.sqrt(lam @ self.C @ lam)) if self.K else 0.0
        e_star = (r * (self.C @ lam) / ln) if ln > 0 else np.zeros(self.K)     # residual location given by the optimality conditions
        return dict(val=sign * val, feasible=True, r=r, lam=sign * lam, eta=eta, e_star=e_star, **info)

    def bounds(self, h, s, a0, b0, aB, bB, r=None, z=None):
        lo = self.extreme(h, s, a0, b0, aB, bB, "min", r=r, z=z); hi = self.extreme(h, s, a0, b0, aB, bB, "max", r=r, z=z)
        return lo["val"], hi["val"], lo, hi
