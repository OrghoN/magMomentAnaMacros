"""Tests of nummfit.fc (Feldman-Cousins on s = mu^2) against known answers."""
import os
import sys

import numpy as np
import pytest
from scipy import optimize

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from nummfit import fc, stats  # noqa: E402

B8 = np.array([60., 75, 140, 220, 260, 250, 200, 180])
S8 = np.array([45., 33, 40, 30, 20, 8, 3, 1])


def model_with_nuisances(nk=6, seed=3, signal_templates=False):
    rng = np.random.default_rng(seed)
    U = rng.normal(0, 0.04, (nk, 8)) * B8
    D = -U * rng.uniform(0.6, 1.4, (nk, 8))            # asymmetric
    nS = [(rng.normal(0, 0.03, 8) * S8, None) for _ in range(nk)] if signal_templates else None
    return fc.Model.from_templates(S8, B8, list(zip(U, D)), nS, mc_var=0.02 * B8)


@pytest.mark.parametrize("sig", [False, True])
def test_gradient_matches_finite_differences(sig):
    m = model_with_nuisances(signal_templates=sig)
    rng = np.random.default_rng(0)
    n = rng.poisson(B8).astype(float)
    obs = (rng.normal(0, 1, m.nk), rng.normal(0, 1, m.ng) * np.sqrt(m.var_g))
    for th_scale in (0.5, 2.0):                        # inside and outside +-1 sigma (both interpolation regimes)
        p = np.concatenate([rng.normal(0, th_scale, m.nk), rng.normal(0, 1, m.ng)])
        s = 0.7
        f = lambda x: m.nll(x[0], x[1:], n, obs)[0]
        g = lambda x: np.concatenate([[m.nll(x[0], x[1:], n, obs)[2]], m.nll(x[0], x[1:], n, obs)[1]])
        x = np.concatenate([[s], p])
        num = optimize.approx_fprime(x, f, 1e-6)
        assert np.allclose(g(x), num, rtol=1e-4, atol=1e-3)


def test_lam_matches_stats_interp():
    m = model_with_nuisances()
    th = np.linspace(-2.5, 2.5, m.nk)
    p = np.concatenate([th, np.zeros(m.ng)])
    ref = B8 + 0.4 * S8 + stats.interp(th, m.U, m.D).sum(axis=0)
    assert np.allclose(m.lam(0.4, p), ref)


@pytest.mark.parametrize("z", [stats.Z90, stats.Z90_CLS])
def test_asimov_reproduces_profile_mu90(z):
    """With t_c fixed at z^2 the Asimov FC machinery is the asymptotic profile limit."""
    rng = np.random.default_rng(5)
    U = rng.normal(0, 0.04, (6, 8)) * B8
    D = -U * rng.uniform(0.6, 1.4, (6, 8))
    tmpl = list(zip(U, D))
    ref = stats.profile_mu90(S8, B8, tmpl, None, 0.02 * B8, z=z)
    m = fc.Model.from_templates(S8, B8, tmpl, None, 0.02 * B8)
    grid = np.linspace(0, 3 * ref ** 2, 301)
    t_a, s_hat = m.scan(grid, *fc.asimov(m))
    assert s_hat == pytest.approx(0, abs=1e-6)
    iv = fc.interval(grid, t_a, np.full_like(grid, z * z))
    assert np.sqrt(iv["hi"]) == pytest.approx(ref, rel=2e-3)


def test_critical_values_chernoff_and_wilks():
    """No nuisances, large counts: t_c(0) -> chi2_1 quantile at 0.8 (1.642; half the toys at t = 0),
    t_c far from the boundary -> 2.706."""
    m = fc.Model(S8 * 3, B8 * 5, np.zeros((0, 8)), np.zeros((0, 8)))
    r0 = fc.critical_value(m, 0.0, 3000, seed=1)
    assert r0["frac_zero"] == pytest.approx(0.5, abs=0.04)
    assert r0["tc"] == pytest.approx(fc.TC_BOUNDARY, abs=0.2)
    rf = fc.critical_value(m, 4.0, 3000, seed=2)
    assert rf["frac_zero"] < 0.01
    assert rf["tc"] == pytest.approx(fc.TC_WILKS, abs=0.25)


def _exact_tc(s, b, cl=fc.CL):
    """FC acceptance by exact enumeration (the paper's rule: add n in decreasing likelihood ratio
    until the summed probability reaches CL); returns t_c."""
    from scipy.stats import poisson
    ns = np.arange(0, 100)
    lnl = lambda mu, n: mu - n * np.log(mu)
    t = 2 * (lnl(s + b, ns) - lnl(np.maximum(ns - b, 0) + b, ns))
    o = np.argsort(t, kind="stable")
    cum = np.cumsum(poisson.pmf(ns, s + b)[o])
    return t[o][np.searchsorted(cum, cl)]


def test_discrete_poisson_matches_exact_enumeration_and_fc_table():
    """One bin, b = 1. Toy critical values equal the exact enumeration, and the n = 0 upper limit is
    FC (1998) Table IV's 1.61 (exact enumeration: 1.607; it also gives 2.44 for b = 0)."""
    m = fc.Model([1.0], [1.0], np.zeros((0, 1)), np.zeros((0, 1)))
    grid = np.round(np.arange(1.52, 1.70, 0.02), 2)
    tc = np.array([fc.critical_value(m, s, 3000, seed=10 + i)["tc"] for i, s in enumerate(grid)])
    assert np.allclose(tc, [_exact_tc(s, 1.0) for s in grid], atol=1e-6)
    t_obs, _ = m.scan(grid, np.array([0.0]), m.nominal_obs())
    assert fc.interval(grid, t_obs, tc)["hi"] == pytest.approx(1.61, abs=0.02)


def test_coverage_with_nuisances():
    m = model_with_nuisances(nk=4)
    grid = np.array([0.0, 0.5, 1.0])
    tc = np.array([fc.critical_value(m, s, 600, seed=20 + i)["tc"] for i, s in enumerate(grid)])
    c = fc.coverage(m, grid, tc, 0.5, 600, seed=99)
    assert abs(c["cov"] - fc.CL) < 3.5 * np.sqrt(fc.CL * (1 - fc.CL) / 600) + 0.01


def test_interval_inversion():
    s = np.array([0.0, 1, 2, 3, 4])
    tc = np.full(5, 2.0)
    assert fc.interval(s, [0, 1, 3, 5, 7], tc) == {"lo": 0.0, "hi": 1.5, "open_hi": False, "gaps": False}
    iv = fc.interval(s, [4, 1, 0, 1, 4], tc)                      # an excess: two-sided
    assert iv["lo"] == pytest.approx(2 / 3) and iv["hi"] == pytest.approx(3 + 1 / 3)
    assert fc.interval(s, [0, 0, 0, 0, 0], tc)["open_hi"]
    assert fc.interval(s, [0, 3, 0, 3, 3], tc)["gaps"]


def test_boundary_with_nuisances():
    """With nuisances, at s = 0 about half the toys have s^ = 0 and t_c is near the Chernoff value
    1.642 (3 sigma of the quantile's toy error, ~0.18 for 800 toys). The boundary fraction is counted
    from s^ (counting t <= 1e-9 gave ~25 %: convergence noise leaves t ~ 1e-6 to 1e-4)."""
    m = model_with_nuisances(nk=8)
    r = fc.critical_value(m, 0.0, 800, seed=4)
    assert r["frac_zero"] == pytest.approx(0.5, abs=0.06)
    assert r["tc"] == pytest.approx(fc.TC_BOUNDARY, abs=0.55)
