"""Regression tests for plan Step 1 (gate G0): v1 reproduced from its simulation outputs.
Reference values: docs/numm_workflow_reconstruction.md section 3 and tech note Table 21 / eq. 33."""
import json
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from nummfit import stats  # noqa: E402

RES = os.path.join(ROOT, "results", "step1", "reference.json")


@pytest.fixture(scope="module")
def ref():
    if not os.path.exists(RES):
        pytest.skip("run scripts/step1_v1_reference_and_sensitivity.py first")
    with open(RES) as fh:
        return json.load(fh)


@pytest.mark.parametrize("comp,full,sr,sb", [("sig", 115.0, 99.7, 15.2), ("ibkg", 1244.6, 715.1, 529.4),
                                             ("mbkg", 24.5, 2.1, 22.4), ("obkg", 149.8, 82.6, 67.2)])
def test_nominal(ref, comp, full, sr, sb):
    n = ref["nominal"][comp]
    assert abs(n["full"] - full) <= 0.1 and abs(n["sr"] - sr) <= 0.1 and abs(n["sb"] - sb) <= 0.1


@pytest.mark.parametrize("comp,shift,full", [("ibkg", "calibup", -95.0), ("ibkg", "calibdown", 93.1),
                                             ("ibkg", "ckvup", -12.0), ("ibkg", "ckvdown", 6.8),
                                             ("ibkg", "llup", -2.8), ("ibkg", "lldown", -2.5),
                                             ("mbkg", "calibup", -5.1), ("mbkg", "calibdown", 7.2),
                                             ("mbkg", "llup", 6.5)])
def test_detsyst(ref, comp, shift, full):
    assert abs(ref["detsyst_delta"][comp][shift]["full"] - full) <= 0.15


def test_mec_known_defects(ref):
    d = ref["detsyst_delta"]["mbkg"]
    assert d["ckvup"]["full"] == 0.0 and d["ckvdown"]["full"] == 0.0 and d["lldown"] is None


def test_flux(ref):
    assert abs(ref["flux"]["full"]["total"] - 116) <= 1.0
    assert abs(ref["flux"]["sr"]["total"] - 68) <= 1.0
    assert abs(abs(ref["flux"]["full"]["per_pc"][0]) - 103) <= 1.0


def test_eq33_closure(ref):
    assert abs(ref["closure_eq33"]["full"] - 1.376) <= 0.002
    assert abs(ref["closure_eq33"]["sr"] - 1.249) <= 0.002


def test_mu90_one_bin_equals_counting():
    S, B, s1, s2 = 100.0, 808.0, 97.0, 68.0
    assert math.isclose(stats.mu90([S], [[B + s1 ** 2 + s2 ** 2]]), stats.counting_mu90(S, B, [s1, s2]), rel_tol=1e-12)


def test_mu90_matches_calib_eval():
    sys.path.insert(0, os.path.join(os.path.dirname(ROOT), "transformer_ee"))
    try:
        import calib_eval
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"calib_eval not importable: {exc}")
    rng = np.random.default_rng(1)
    S = rng.uniform(1, 20, 6)
    A = rng.normal(size=(6, 6))
    V = A @ A.T + np.diag(rng.uniform(50, 200, 6))
    assert math.isclose(stats.mu90(S, V), calib_eval.mu90(S, V), rel_tol=1e-12)


def test_profile_matches_covariance_simple():
    S = np.array([20.0, 15, 10, 5, 2])
    B = np.array([100.0, 150, 200, 250, 300])
    d = [0.08 * B]
    cov = stats.mu90(S, np.diag(B) + stats.cov_from_shifts(d))
    prof = stats.profile_mu90(S, B, d)
    assert abs(prof / cov - 1) < 0.03
