"""Analysis regions on MakeNtuple rows: the blind region and the candidate sidebands of
NuMMFit/BlindGuard.h, re-implemented independently (same definitions, float32 thresholds), plus
v1's signal-region selection.

Validated against the C++ guard by G1c (data mode on an MC file: scripts/g1c_check.py, which
imports this module). MC only: nothing here reads data.

Every row of a MakeNtuple file passes numm::kSkim (v1 preselection and v1::kContained), so the
guard's `presel` and `contained` are true for every row and are not re-applied.
"""
import numpy as np

f32 = np.float32
SIDEBANDS = ["SB_E", "SB_THETA", "SB_PI", "SB_NUONE", "SB_F", "SB_THETA_V1", "SB_H"]
GUARD_COLUMNS = ["shwCalE", "shwEFrac", "vtxE", "gap", "nuoneID", "epi0ID", "eth2Abs", "eth2Signed"]
BLIND_EMAX = f32(1.44)
SR_EMAX_V1 = 1.43            # v1's signal region upper edge (counting analysis)
FIT_RANGE = (0.3, 5.0)       # v2 binned fit range


def guard_vars(d):
    """float32 guard variables; the ntuple's sentinels become NaN (and so blind)."""
    v = {k: np.asarray(d[k]).astype(np.float32) for k in ["shwCalE", "shwEFrac", "vtxE", "gap", "nuoneID", "epi0ID"]}
    a = np.asarray(d["eth2Abs"]).astype(np.float32)
    v["eth2Abs"] = np.where(a < 0, np.nan, a)             # v1 sentinel -> undefined -> blind
    s = np.asarray(d["eth2Signed"]).astype(np.float32)
    v["eth2Sgn"] = np.where(s == f32(-0.1), np.nan, s)    # the ntuple writes NaN as -0.1
    return v


def regions(v):
    """(blind mask, {sideband: mask}). Sideband masks exclude NaN rows, as in the C++ guard.
    Sidebands are NOT intersected with ~blind here (the guard test proves they are disjoint);
    callers that need certainty apply `& ~blind` (sideband_masks does)."""
    nan = np.zeros(len(v["shwCalE"]), bool)
    for x in v.values():
        nan |= np.isnan(x)
    E, F, A, S = v["shwCalE"], v["shwEFrac"], v["eth2Abs"], v["eth2Sgn"]
    n1, n2 = v["nuoneID"], v["epi0ID"]
    with np.errstate(invalid="ignore"):
        tmin = np.fmin(A, S)
        blind = nan | ((F > f32(0.8)) & (n1 > f32(0.73)) & (n2 > f32(0.92)) &
                       ((A < f32(0.005)) | (S < f32(0.005))) & (E <= BLIND_EMAX))
        core = (F > f32(0.8)) & (v["vtxE"] < f32(0.016)) & (v["gap"] < f32(10))
        cnn = (n1 > f32(0.73)) & (n2 > f32(0.92))
        win = (E > f32(0.3)) & (E <= f32(5))
        r = {
            "SB_E": core & cnn & (tmin < f32(0.005)) & (E > f32(1.44)) & (E <= f32(5)),
            "SB_THETA": core & cnn & (tmin > f32(0.01)) & (A < f32(0.05)) & win,
            "SB_PI": core & (tmin < f32(0.005)) & (n1 > f32(0.73)) & (n2 <= f32(0.92)) & win,
            "SB_NUONE": core & (tmin < f32(0.005)) & (n1 <= f32(0.73)) & win,
            "SB_F": (F > f32(0.5)) & (F <= f32(0.8)) & win,
            "SB_THETA_V1": core & (tmin > f32(0.02)) & (A < f32(0.05)) & win,
            "SB_H": core & cnn & (tmin < f32(0.005)) & (E > f32(5)),
        }
    return blind, {k: x & ~nan for k, x in r.items()}


def sideband_masks(d):
    blind, r = regions(guard_vars(d))
    return blind, {k: m & ~blind for k, m in r.items()}


def v1_selected(d, emax=FIT_RANGE[1]):
    """v1's full handscan selection (passV1Full) in 0.3 < shwCalE <= emax, v1's (lo, hi] convention.
    emax = 1.43 gives v1's counting signal region, 5 the fit range."""
    E = np.asarray(d["shwCalE"])
    return (np.asarray(d["passV1Full"]) > 0.5) & (E > FIT_RANGE[0]) & (E <= emax)
