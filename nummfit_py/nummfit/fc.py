"""Feldman-Cousins (unified) intervals on s = mu^2 for the binned profile likelihood of
stats.profile_mu90 (systematics_and_errors.md section 4.3).

Model (identical to stats.profile_mu90):
    lambda_i(s, theta, gamma) = s (S_i + dS_i(theta)) + B_i + dB_i(theta) + gamma_i
with each template interpolated per side (stats.interp), unit-Gaussian constraints on theta centred
at the global observables theta0 (0 for the nominal data set), and Gaussian MC-statistics terms
gamma_i ~ N(gamma0_i, mc_var_i). s is the signal strength in (1e-9 mu_B)^2; the limit on mu is sqrt(s).

Test statistic (likelihood-ratio ordering, physical boundary s >= 0):
    t(s) = 2 [NLL(s, p^_s) - NLL(s^, p^)],   s^ >= 0.
Critical value t_c(s): the CL quantile (inverted CDF, i.e. the smallest t with P(t <= t_c) >= CL, the
FC ordering also for discrete counts) of t(s) over toys generated at s. Accepted: t_obs(s) <= t_c(s).

Toys, two nuisance treatments (choose before use, systematics_and_errors.md section 4.3):
  'profile'  profile construction: generate at p^_s fitted to a reference data set (Asimov n = B for the
             expected limit; the data after unblinding), with the global observables thrown around it
             (theta0 ~ N(theta^_s, 1), gamma0 ~ N(gamma^_s, mc_var)): a full frequentist toy;
  'hybrid'   theta and gamma thrown from their constraints for each toy, constraints centred at 0.

The NLL has an analytic gradient (about 40x faster than numerical for ~100 nuisances).
"""
import numpy as np
from scipy import optimize, stats as sps

from . import stats

CL = 0.90
LAM_MIN = 1e-9


class Model:
    def __init__(self, S, B, U, D, mc_var=None, US=None, DS=None):
        self.S = np.asarray(S, float)
        self.B = np.asarray(B, float)
        nb = len(self.B)
        self.U = np.asarray(U, float).reshape(-1, nb)
        self.D = np.asarray(D, float).reshape(-1, nb)
        self.nk = self.U.shape[0]
        self.US = np.zeros_like(self.U) if US is None else np.asarray(US, float).reshape(-1, nb)
        self.DS = np.zeros_like(self.D) if DS is None else np.asarray(DS, float).reshape(-1, nb)
        self.aB, self.bB = 0.5 * (self.U - self.D), 0.5 * (self.U + self.D)
        self.aS, self.bS = 0.5 * (self.US - self.DS), 0.5 * (self.US + self.DS)
        self.has_S = bool(np.any(self.US) or np.any(self.DS))
        mcv = np.zeros(nb) if mc_var is None else np.asarray(mc_var, float)
        self.ig = np.flatnonzero(mcv > 0)
        self.var_g = mcv[self.ig]
        self.ng = len(self.ig)
        self.npar = self.nk + self.ng

    @classmethod
    def from_templates(cls, S, B, nuis_B, nuis_S=None, mc_var=None):
        """Templates as in stats.profile_mu90 (arrays, (up, dn) or (up, None) pairs)."""
        nb = len(B)
        tB = [stats.as_updown(t) for t in (nuis_B or [])]
        U = np.array([u for u, _ in tB]).reshape(-1, nb)
        D = np.array([d for _, d in tB]).reshape(-1, nb)
        US = DS = None
        if nuis_S:
            tS = [stats.as_updown(t) for t in nuis_S]
            US = np.array([u for u, _ in tS]).reshape(-1, nb)
            DS = np.array([d for _, d in tS]).reshape(-1, nb)
        return cls(S, B, U, D, mc_var, US, DS)

    # ------------------------------------------------------------------ likelihood
    @staticmethod
    def _shift(th, a, b, up, dn):
        t = th[:, None]
        val = np.where(t > 1, up + (a + 2 * b) * (t - 1), np.where(t < -1, dn + (a - 2 * b) * (t + 1), a * t + b * t * t))
        slope = np.where(t > 1, a + 2 * b, np.where(t < -1, a - 2 * b, a + 2 * b * t))
        return val.sum(axis=0), slope

    def lam(self, s, p):
        th, g = p[:self.nk], p[self.nk:]
        lam = self.B + s * self.S
        if self.nk:
            lam = lam + self._shift(th, self.aB, self.bB, self.U, self.D)[0]
            if self.has_S:
                lam = lam + s * self._shift(th, self.aS, self.bS, self.US, self.DS)[0]
        if self.ng:
            lam = lam.copy()
            lam[self.ig] += g
        return lam

    def nll(self, s, p, n, obs):
        """NLL (without the constant ln n!), its gradient in p, and its derivative in s."""
        th, g = p[:self.nk], p[self.nk:]
        th0, g0 = obs
        lam = self.B + s * self.S
        sig = self.S
        slope = None
        if self.nk:
            dB, slope = self._shift(th, self.aB, self.bB, self.U, self.D)
            lam = lam + dB
            if self.has_S:
                dS, slS = self._shift(th, self.aS, self.bS, self.US, self.DS)
                lam = lam + s * dS
                sig = self.S + dS
                slope = slope + s * slS
        if self.ng:
            lam = lam.copy()
            lam[self.ig] += g
        lc = np.maximum(lam, LAM_MIN)
        val = float(np.sum(lc - n * np.log(lc)))
        r = 1.0 - n / lc
        grad = np.empty(self.npar)
        if self.nk:
            dth = th - th0
            val += 0.5 * float(dth @ dth)
            grad[:self.nk] = slope @ r + dth
        if self.ng:
            dg = g - g0
            val += 0.5 * float(np.sum(dg * dg / self.var_g))
            grad[self.nk:] = r[self.ig] + dg / self.var_g
        return val, grad, float(sig @ r)

    def nominal_obs(self):
        return np.zeros(self.nk), np.zeros(self.ng)

    # ------------------------------------------------------------------ fits
    def fit_cond(self, s, n, obs, x0=None):
        """min over p of NLL at fixed s. Returns (nll, p)."""
        if self.npar == 0:
            return self.nll(s, np.zeros(0), n, obs)[0], np.zeros(0)
        x0 = np.concatenate(obs) if x0 is None else x0
        r = optimize.minimize(lambda p: self.nll(s, p, n, obs)[:2], x0, jac=True, method="L-BFGS-B")
        return float(r.fun), r.x

    def fit_global(self, n, obs, s_starts=None):
        """min over s >= 0 and p. Starts at s = 0 and at a rough estimate. Returns (nll, s^, p^)."""
        s_est = max(0.0, float((n - self.B).sum() / self.S.sum())) if self.S.sum() > 0 else 0.0
        starts = [0.0] + ([s_est] if s_est > 0 else []) + [x for x in (s_starts or []) if x > 0]
        p0 = np.concatenate(obs)

        def f(x):
            v, gp, gs = self.nll(x[0], x[1:], n, obs)
            return v, np.concatenate([[gs], gp])

        best = None
        for s0 in sorted(set(starts)):
            r = optimize.minimize(f, np.concatenate([[s0], p0]), jac=True, method="L-BFGS-B",
                                  bounds=[(0.0, None)] + [(None, None)] * self.npar)
            if best is None or r.fun < best[0]:
                best = (float(r.fun), float(r.x[0]), r.x[1:])
        return best

    def t(self, s, n, obs, glob=None):
        """t(s), the conditional fit's nuisances and s^; glob = fit_global() if already known.
        The global fit starts at s = 0, at the rough estimate and at s itself (robustness; on the
        current inputs a single start at 0 gives the same minimum to < 1e-3)."""
        c, p = self.fit_cond(s, n, obs)
        g = self.fit_global(n, obs, s_starts=[s]) if glob is None else glob
        s_hat = g[1] if g[0] <= c else s
        return 2.0 * max(0.0, c - min(g[0], c)), p, s_hat

    def scan(self, s_grid, n, obs):
        """t_obs on the grid (one global fit, conditional fits warm-started along the grid); s^."""
        g = self.fit_global(n, obs)
        cond, x0 = [], None
        for s in s_grid:
            c, x0 = self.fit_cond(s, n, obs, x0)
            cond.append(c)
        cond = np.array(cond)
        gmin = min(g[0], cond.min())
        return 2.0 * (cond - gmin), g[1]

    # ------------------------------------------------------------------ toys
    def toys(self, s, p_gen, ntoys, rng, mode="profile"):
        """List of (n, obs) at true s. p_gen: the generating nuisances (mode 'profile')."""
        out = []
        sd_g = np.sqrt(self.var_g)
        for _ in range(ntoys):
            if mode == "profile":
                lam = self.lam(s, p_gen)
                th0 = p_gen[:self.nk] + rng.standard_normal(self.nk)
                g0 = p_gen[self.nk:] + sd_g * rng.standard_normal(self.ng)
                obs = (th0, g0)
            elif mode == "hybrid":
                p = np.concatenate([rng.standard_normal(self.nk), sd_g * rng.standard_normal(self.ng)])
                lam = self.lam(s, p)
                obs = self.nominal_obs()
            else:
                raise ValueError(mode)
            out.append((rng.poisson(np.maximum(lam, 0.0)).astype(float), obs))
        return out


def asimov(model):
    """Asimov background-only data set: n = B, nominal global observables."""
    return model.B.copy(), model.nominal_obs()


def quantile_with_error(t, cl=CL):
    """Inverted-CDF quantile and its +-1 sigma range from order statistics."""
    t = np.sort(np.asarray(t, float))
    N = len(t)
    k = int(np.ceil(cl * N)) - 1
    dk = int(np.ceil(np.sqrt(N * cl * (1 - cl))))
    return float(t[k]), float(t[max(k - dk, 0)]), float(t[min(k + dk, N - 1)])


def critical_value(model, s, ntoys, seed, ref=None, mode="profile", cl=CL):
    """t_c(s) from ntoys toys at s. ref: (n, obs) for the profile construction (default Asimov).
    Returns dict(s, tc, tc_lo, tc_hi, ntoys, frac_zero (fraction of toys with s^ = 0), p_gen)."""
    rng = np.random.default_rng(seed)
    n_ref, obs_ref = asimov(model) if ref is None else ref
    _, p_gen = model.fit_cond(s, n_ref, obs_ref)
    r = [model.t(s, n, obs) for n, obs in model.toys(s, p_gen, ntoys, rng, mode)]
    ts = np.array([x[0] for x in r])
    tc, lo, hi = quantile_with_error(ts, cl)
    return {"s": float(s), "tc": tc, "tc_lo": lo, "tc_hi": hi, "ntoys": int(ntoys),
            "frac_zero": float(np.mean([x[2] <= 1e-6 for x in r])), "p_gen": p_gen.tolist(), "mode": mode, "seed": int(seed)}


def interval(s_grid, t_obs, t_c):
    """FC interval from t_obs and t_c on the grid (linear interpolation of t_obs - t_c at the
    crossings). Returns dict(lo, hi, open_hi, gaps): hi = inf if accepted at the grid's end, gaps = True
    if the accepted set is not contiguous (the hull is returned)."""
    s = np.asarray(s_grid, float)
    d = np.asarray(t_obs, float) - np.asarray(t_c, float)
    acc = d <= 0
    if not acc.any():
        return {"lo": float("nan"), "hi": float("nan"), "open_hi": False, "gaps": False}
    i0, i1 = np.flatnonzero(acc)[[0, -1]]
    gaps = bool(not acc[i0:i1 + 1].all())

    def cross(i, j):     # d[i] <= 0 < d[j] or the reverse
        return float(s[i] + (s[j] - s[i]) * (0 - d[i]) / (d[j] - d[i]))

    lo = 0.0 if i0 == 0 else cross(i0 - 1, i0)
    if i1 == len(s) - 1:
        return {"lo": lo, "hi": float("inf"), "open_hi": True, "gaps": gaps}
    return {"lo": lo, "hi": cross(i1, i1 + 1), "open_hi": False, "gaps": gaps}


def limits_from_toys(model, s_grid, t_c, toys):
    """Interval per toy data set; returns arrays lo, hi, and the number with gaps / open ends."""
    lo, hi, ng, no = [], [], 0, 0
    for n, obs in toys:
        t_obs, _ = model.scan(s_grid, n, obs)
        iv = interval(s_grid, t_obs, t_c)
        lo.append(iv["lo"])
        hi.append(iv["hi"])
        ng += iv["gaps"]
        no += iv["open_hi"]
    return np.array(lo), np.array(hi), ng, no


def expected(model, s_grid, t_c, ntoys, seed, mode="profile"):
    """Expected upper limits on mu = sqrt(s): Asimov, and the median with 68 / 95 % bands of
    background-only toys."""
    n_a, obs_a = asimov(model)
    t_a, _ = model.scan(s_grid, n_a, obs_a)
    iv_a = interval(s_grid, t_a, t_c)
    rng = np.random.default_rng(seed)
    _, p_gen = model.fit_cond(0.0, n_a, obs_a)
    lo, hi, ng, no = limits_from_toys(model, s_grid, t_c, model.toys(0.0, p_gen, ntoys, rng, mode))
    mu = np.sqrt(hi)
    q = np.percentile(mu, [2.5, 16, 50, 84, 97.5]) if np.isfinite(mu).all() else np.nanpercentile(np.where(np.isfinite(mu), mu, np.nan), [2.5, 16, 50, 84, 97.5])
    return {"asimov_mu90": float(np.sqrt(iv_a["hi"])), "asimov_s_lo": iv_a["lo"],
            "median": float(q[2]), "band68": [float(q[1]), float(q[3])], "band95": [float(q[0]), float(q[4])],
            "ntoys": int(ntoys), "frac_lower_limit": float(np.mean(lo > 0)), "n_gaps": int(ng), "n_open": int(no),
            "mu_hi": mu.tolist()}


def coverage(model, s_grid, t_c, s_true, ntoys, seed, mode="profile", p_true=None, ref=None):
    """Fraction of independent toys at s_true whose t(s_true) <= t_c(s_true) (t_c interpolated on the
    grid), i.e. whose interval contains s_true. p_true overrides the generating nuisances (to test
    coverage away from the assumed nuisance values). Returns dict(cov, err, ntoys)."""
    rng = np.random.default_rng(seed)
    if p_true is None:
        n_ref, obs_ref = asimov(model) if ref is None else ref
        _, p_true = model.fit_cond(s_true, n_ref, obs_ref)
    tc = float(np.interp(s_true, s_grid, t_c))
    inside = [model.t(s_true, n, obs)[0] <= tc for n, obs in model.toys(s_true, np.asarray(p_true, float), ntoys, rng, mode)]
    c = float(np.mean(inside))
    return {"s_true": float(s_true), "cov": c, "err": float(np.sqrt(c * (1 - c) / ntoys)), "ntoys": int(ntoys), "tc": tc}


# asymptotic references (for validation)
TC_WILKS = float(sps.chi2.ppf(CL, 1))                    # 2.706, far from the boundary
TC_BOUNDARY = float(sps.chi2.ppf(2 * CL - 1, 1))         # 1.642 at s = 0 (half the toys at t = 0)
