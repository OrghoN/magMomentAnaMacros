"""Tests of nummfit.stats: CL conventions, per-side template interpolation, goodness of fit."""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from nummfit import stats  # noqa: E402

S = np.array([20.0, 15, 10, 5, 2])
B = np.array([100.0, 150, 200, 250, 300])
D = 0.08 * B


def test_cls_scales_as_sqrt_z():
    V = np.diag(B) + np.outer(D, D)
    r = stats.mu90(S, V, z=stats.Z90_CLS) / stats.mu90(S, V)
    assert math.isclose(r, math.sqrt(stats.Z90_CLS / stats.Z90), rel_tol=1e-12)
    assert abs(stats.Z90_CLS - 1.6449) < 1e-4


def test_cls_profile_close_to_covariance_ratio():
    r = stats.profile_mu90(S, B, [D], z=stats.Z90_CLS) / stats.profile_mu90(S, B, [D])
    assert abs(r / math.sqrt(stats.Z90_CLS / stats.Z90) - 1) < 0.01


def test_interp_hits_both_sides_and_is_continuous():
    up, dn = np.array([[1.0, 2.0]]), np.array([[-0.5, 1.0]])   # asymmetric, and same-sign in bin 2
    assert np.allclose(stats.interp([1.0], up, dn), up)
    assert np.allclose(stats.interp([-1.0], up, dn), dn)
    assert np.allclose(stats.interp([0.0], up, dn), 0)
    for t in (1.0, -1.0):        # value and slope continuous at the joins
        e = 1e-6
        l, c, r = (stats.interp([t + x], up, dn) for x in (-e, 0, e))
        assert np.allclose(l, c, atol=1e-5) and np.allclose(r, c, atol=1e-5)
        assert np.allclose((c - l) / e, (r - c) / e, rtol=1e-3, atol=1e-3)


def test_symmetric_templates_unchanged():
    th = np.linspace(-3, 3, 13)
    up = np.tile(D, (len(th), 1))
    assert np.allclose(stats.interp(th, up, -up), th[:, None] * up)
    a = stats.profile_mu90(S, B, [D])
    assert stats.profile_mu90(S, B, [(D, -D)]) == a
    assert stats.profile_mu90(S, B, [(D, None)]) == a          # missing side mirrored


def test_profile_matches_covariance_for_symmetric():
    cov = stats.mu90(S, np.diag(B) + np.outer(D, D))
    assert abs(stats.profile_mu90(S, B, [(D, -D)]) / cov - 1) < 0.03


def test_signal_templates_share_nuisance():
    # a signal shift on the same nuisance as the background changes the limit; a zero one does not
    base = stats.profile_mu90(S, B, [D])
    assert stats.profile_mu90(S, B, [D], [np.zeros_like(S)]) == base
    assert stats.profile_mu90(S, B, [D], [0.2 * S]) != base


def test_gof():
    V = np.outer(D, D)
    assert stats.gof(B, B, V)["chi2"] == 0
    g = stats.gof(1.1 * B, B, V)                # a 10 % normalisation shift, mostly covered by D (8 %)
    assert g["ndf"] == 5 and 0.5 < g["p"] < 1
    gs = stats.gof(1.1 * B, B, V, free_norm=True)
    assert gs["ndf"] == 4 and gs["chi2"] < 1e-6 and abs(gs["norm"] - 1.1) < 1e-4
    shape = B * np.linspace(0.8, 1.2, 5)        # a 40 % tilt is not a normalisation
    assert stats.gof(shape, B, V, free_norm=True)["p"] < 0.01


def test_rate_and_detectable_scale():
    r = stats.rate_test(1100.0, 1000.0, 0.0)
    assert math.isclose(r["z"], 100 / math.sqrt(1000)) and r["p"] < 0.01
    k = stats.detectable_scale(B, np.outer(D, D))
    from scipy import stats as sps
    V = np.outer(D, D) + np.diag(B)
    assert math.isclose(k ** 2 * B @ np.linalg.solve(V, B), sps.chi2.isf(0.05, 5), rel_tol=1e-9)


def test_merge_bins():
    e, g = stats.merge_bins([0, 1, 2, 3, 4, 5], [3, 4, 5, 20, 2])
    assert g == [[0, 1, 2], [3, 4]] and list(e) == [0, 3, 5]
    e, g = stats.merge_bins([0, 1, 2], [1, 1])
    assert g == [[0, 1]] and list(e) == [0, 2]
