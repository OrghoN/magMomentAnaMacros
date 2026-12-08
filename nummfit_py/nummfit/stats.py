"""Asimov sensitivity for S(mu) = (mu / 1e-9 muB)^2 S on top of B.

Conventions follow the tech note (eq. 33) and transformer_ee/calib_eval.py:
90 % CL one-sided  <=>  Z = 1.2816;  mu in units of 1e-9 muB.
"""
import math

import numpy as np
from scipy import optimize

Z90 = 1.2816


def counting_mu90(S, B, sigmas, stat=True):
    """Tech note eq. 33: Z = S mu^2 / sqrt(B + sum sigma^2) = Z90."""
    var = (B if stat else 0.0) + sum(s ** 2 for s in sigmas)
    return math.sqrt(Z90 * math.sqrt(var) / S)


def mu90(S, V):
    """Binned Asimov with a covariance (Gaussian): dchi2 = mu^4 S^T V^-1 S = Z90^2.
    Identical to calib_eval.mu90 (checked in tests)."""
    S = np.asarray(S, dtype=float)
    V = np.asarray(V, dtype=float)
    keep = (np.diag(V) > 0) | (S > 0)
    S, V = S[keep], V[np.ix_(keep, keep)]
    q = float(S @ np.linalg.solve(V, S))
    return (Z90 ** 2 / q) ** 0.25 if q > 0 else np.inf


def cov_from_shifts(deltas):
    """sum over sources of delta delta^T; each delta is a per-bin 1-sigma shift."""
    deltas = [np.asarray(d, float) for d in deltas]
    n = len(deltas[0]) if deltas else 0
    V = np.zeros((n, n))
    for d in deltas:
        V += np.outer(d, d)
    return V


def cov_updown(up, dn):
    """Symmetrised covariance of an up/down pair: (up up^T + dn dn^T) / 2."""
    up, dn = np.asarray(up, float), np.asarray(dn, float)
    return 0.5 * (np.outer(up, up) + np.outer(dn, dn))


def profile_mu90(S, B, nuis_B, nuis_S=None, mc_var=None):
    """Asimov expected limit from a binned Poisson profile likelihood.

    lambda_i(mu, theta) = mu^2 (S_i + sum_k theta_k dS_ki) + B_i + sum_k theta_k dB_ki + gamma_i
    with unit-Gaussian constraints on theta and Gaussian MC-statistics terms gamma_i ~ N(0, mc_var_i).
    Asimov data n = B (mu = 0). Returns mu with q(mu) = Z90^2, q = -2 ln [L(mu, theta^)/L(0, 0)]."""
    S = np.asarray(S, float)
    B = np.asarray(B, float)
    dB = np.atleast_2d(np.asarray(nuis_B, float)) if nuis_B is not None and len(nuis_B) else np.zeros((0, len(B)))
    dS = (np.atleast_2d(np.asarray(nuis_S, float)) if nuis_S is not None and len(nuis_S)
          else np.zeros_like(dB))
    nk = dB.shape[0]
    mcv = np.asarray(mc_var, float) if mc_var is not None else np.zeros_like(B)
    use_g = mcv > 0
    n = B.copy()

    def nll(p, m2):
        th = p[:nk]
        g = np.zeros_like(B)
        g[use_g] = p[nk:]
        lam = m2 * (S + th @ dS) + B + th @ dB + g
        lam = np.clip(lam, 1e-9, None)
        val = np.sum(lam - n * np.log(lam)) + 0.5 * np.sum(th ** 2)
        if use_g.any():
            val += 0.5 * np.sum(g[use_g] ** 2 / mcv[use_g])
        return val

    nll0 = nll(np.zeros(nk + use_g.sum()), 0.0)

    def q(mu):
        m2 = mu ** 2
        x0 = np.zeros(nk + use_g.sum())
        r = optimize.minimize(nll, x0, args=(m2,), method="L-BFGS-B")
        return 2.0 * (r.fun - nll0)

    target = Z90 ** 2
    lo, hi = 0.0, 1.0
    while q(hi) < target:
        hi *= 2.0
        if hi > 1e3:
            return np.inf
    return optimize.brentq(lambda m: q(m) - target, lo, hi, xtol=1e-4)
