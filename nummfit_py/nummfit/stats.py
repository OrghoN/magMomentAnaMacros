"""Asimov sensitivity for S(mu) = (mu / 1e-9 muB)^2 S on top of B, and goodness-of-fit tests.

mu in units of 1e-9 muB. The 90 % CL convention is an argument `z` everywhere:
  Z90      = 1.2816  one-sided CLs+b (v1's eq. 33, transformer_ee/calib_eval.py): the default, so
                     that every v1 comparison stays in v1's convention;
  Z90_CLS  = 1.6449  CLs, median expected for background-only data (CLb = 0.5, so CLs+b = 0.05),
                     asymptotic (Cowan et al. 2011). mu90 scales as z^(1/2) because dchi2 ~ mu^4.
Two-sided templates (up, dn) are interpolated per side in the profile likelihood (see interp()).
"""
import math

import numpy as np
from scipy import optimize, stats as sps

Z90 = 1.2816
Z90_CLS = float(sps.norm.isf(0.05))          # 1.6449
CONVENTIONS = {"CLs+b": Z90, "CLs": Z90_CLS}


def counting_mu90(S, B, sigmas, stat=True, z=Z90):
    """Tech note eq. 33: Z = S mu^2 / sqrt(B + sum sigma^2) = z."""
    var = (B if stat else 0.0) + sum(s ** 2 for s in sigmas)
    return math.sqrt(z * math.sqrt(var) / S)


def mu90(S, V, z=Z90):
    """Binned Asimov with a covariance (Gaussian): dchi2 = mu^4 S^T V^-1 S = z^2.
    Identical to calib_eval.mu90 (checked in tests)."""
    S = np.asarray(S, dtype=float)
    V = np.asarray(V, dtype=float)
    keep = (np.diag(V) > 0) | (S > 0)
    S, V = S[keep], V[np.ix_(keep, keep)]
    q = float(S @ np.linalg.solve(V, S))
    return (z ** 2 / q) ** 0.25 if q > 0 else np.inf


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


def as_updown(t):
    """A template as an (up, dn) pair of per-bin shifts.
    array d          -> (d, -d)       symmetric
    (up, dn)         -> as given
    (up, None)       -> (up, -up)     one-sided or missing side: mirrored (the covariance counterpart
                                       is cov_updown(up, -up) = up up^T)"""
    if isinstance(t, tuple):
        up, dn = t
        up = np.asarray(up, float)
        return up, (-up if dn is None else np.asarray(dn, float))
    d = np.asarray(t, float)
    return d, -d


def interp(theta, up, dn):
    """Shift for nuisance values theta (k,) given templates up, dn (k, nbins).
    |theta| <= 1: a theta + b theta^2 with a = (up - dn)/2, b = (up + dn)/2, so theta = +1 gives up and
    -1 gives dn exactly (the even part is kept); outside, linear with matching slope (C1-continuous).
    Symmetric templates (dn = -up) reduce to theta * up everywhere."""
    t = np.asarray(theta, float)[:, None]
    a, b = 0.5 * (up - dn), 0.5 * (up + dn)
    inner = a * t + b * t ** 2
    hi = up + (a + 2 * b) * (t - 1)
    lo = dn + (a - 2 * b) * (t + 1)
    return np.where(t > 1, hi, np.where(t < -1, lo, inner))


def profile_mu90(S, B, nuis_B, nuis_S=None, mc_var=None, z=Z90):
    """Asimov expected limit from a binned Poisson profile likelihood.

    lambda_i(mu, theta) = mu^2 (S_i + sum_k dS_ki(theta_k)) + B_i + sum_k dB_ki(theta_k) + gamma_i
    with unit-Gaussian constraints on theta, Gaussian MC-statistics terms gamma_i ~ N(0, mc_var_i),
    and each d(theta) interpolated per side (interp()). Templates: see as_updown(); nuis_S, if
    given, has one entry per nuisance of nuis_B (the same theta moves both).
    Asimov data n = B (mu = 0). Returns mu with q(mu) = z^2, q = -2 ln [L(mu, theta^)/L(0, 0)]."""
    S = np.asarray(S, float)
    B = np.asarray(B, float)
    nb = len(B)
    tB = [as_updown(t) for t in (nuis_B if nuis_B is not None else [])]
    nk = len(tB)
    UB = np.array([u for u, _ in tB]).reshape(nk, nb)
    DB = np.array([d for _, d in tB]).reshape(nk, nb)
    if nuis_S is not None and len(nuis_S):
        if len(nuis_S) != nk:
            raise ValueError("nuis_S needs one entry per nuisance of nuis_B")
        tS = [as_updown(t) for t in nuis_S]
        US = np.array([u for u, _ in tS]).reshape(nk, nb)
        DS = np.array([d for _, d in tS]).reshape(nk, nb)
    else:
        US = DS = np.zeros((nk, nb))
    mcv = np.asarray(mc_var, float) if mc_var is not None else np.zeros_like(B)
    use_g = mcv > 0
    n = B.copy()

    def nll(p, m2):
        th = p[:nk]
        g = np.zeros_like(B)
        g[use_g] = p[nk:]
        dB = interp(th, UB, DB).sum(axis=0) if nk else 0.0
        dS = interp(th, US, DS).sum(axis=0) if nk else 0.0
        lam = m2 * (S + dS) + B + dB + g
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

    target = z ** 2
    lo, hi = 0.0, 1.0
    while q(hi) < target:
        hi *= 2.0
        if hi > 1e3:
            return np.inf
    return optimize.brentq(lambda m: q(m) - target, lo, hi, xtol=1e-4)


# ---------------------------------------------------------------------------------------------
# Goodness of fit for the sideband data/MC comparison (G4, v2_design.md section 9). Data enter
# only after the group's approval; on MC these functions give the tests' power.

def merge_bins(edges, pred, min_count=10.0):
    """Merge adjacent bins (left to right; a short last group joins its neighbour) until each has an
    expected count >= min_count, so the Gaussian chi2 is adequate. Returns the merged edges and the
    groups of original bin indices."""
    edges = np.asarray(edges, float)
    pred = np.asarray(pred, float)
    groups, cur, acc = [], [], 0.0
    for i, p in enumerate(pred):
        cur.append(i)
        acc += p
        if acc >= min_count:
            groups.append(cur)
            cur, acc = [], 0.0
    if cur:
        if groups:
            groups[-1] += cur
        else:
            groups.append(cur)
    new_edges = [edges[g[0]] for g in groups] + [edges[groups[-1][-1] + 1]]
    return np.array(new_edges), groups


def gof(n, pred, V_syst, free_norm=False):
    """Covariance chi2 of observed counts n against the prediction:
    chi2 = (n - a pred)^T (V_syst a^2 + diag(a pred))^-1 (n - a pred), the statistical variance taken
    from the prediction (Pearson). V_syst includes MC statistics.
    free_norm=False: a = 1 (rate + shape); True: a is fitted (shape only, one degree of freedom
    fewer; the G4 'area-normalised' test without a singular covariance).
    Returns dict(chi2, ndf, p, norm)."""
    n = np.asarray(n, float)
    pred = np.asarray(pred, float)
    V_syst = np.asarray(V_syst, float)

    def chi2(a):
        r = n - a * pred
        return float(r @ np.linalg.solve(a * a * V_syst + np.diag(a * pred), r))

    if free_norm:
        res = optimize.minimize_scalar(chi2, bounds=(0.2, 5.0), method="bounded")
        a, c, ndf = float(res.x), float(res.fun), len(n) - 1
    else:
        a, c, ndf = 1.0, chi2(1.0), len(n)
    return {"chi2": c, "ndf": ndf, "p": float(sps.chi2.sf(c, ndf)) if ndf > 0 else float("nan"), "norm": a}


def rate_test(n_tot, pred_tot, var_syst_tot):
    """Rate: (n - pred) / sqrt(pred + var_syst), with the two-sided p-value."""
    zz = (n_tot - pred_tot) / math.sqrt(pred_tot + var_syst_tot)
    return {"z": zz, "p": float(2 * sps.norm.sf(abs(zz)))}


def detectable_scale(pred, V_syst, comp=None, p_crit=0.05):
    """Power of the rate+shape test on MC: the smallest fractional change k of `comp` (default: the
    whole prediction) for which Asimov data pred + k comp gives p < p_crit, i.e.
    k^2 comp^T V^-1 comp = chi2_crit(ndf), with V = V_syst + diag(pred) (first order in k)."""
    pred = np.asarray(pred, float)
    comp = pred if comp is None else np.asarray(comp, float)
    V = np.asarray(V_syst, float) + np.diag(pred)
    q = float(comp @ np.linalg.solve(V, comp))
    crit = float(sps.chi2.isf(p_crit, len(pred)))
    return math.sqrt(crit / q) if q > 0 else float("inf")
