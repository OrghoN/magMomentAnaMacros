#!/usr/bin/env python3
"""Closure test G1c (next_steps.md Step 4.4): MakeNtuple.C in *data* mode, run on an MC file, against
the MC-mode ntuple of the same file. MC only; no real data is read by this test.

The blind region and the candidate sidebands are re-implemented independently of
NuMMFit/BlindGuard.h, in nummfit/regions.py (same definitions, float32 thresholds) and evaluated on the MC-mode ntuple:

  1. every data-mode event is in the MC-mode ntuple (keys run, subrun, evt, subevt);
  2. no data-mode event is blind (under either Eθ² definition; NaN/sentinel counts as blind);
  3. every data-mode event is in at least one allowed region;
  4. completeness: every MC-mode event that is non-blind and in an allowed region is written.

The data-mode ntuple must hold no truth columns.

Usage: .venv/bin/python -I nummfit/scripts/g1c_check.py DATAMODE.root MCMODE.root [REGIONS]
Exit 0 = PASS, 1 = FAIL.
"""
import json
import sys

import numpy as np

import os

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit.regions import guard_vars, regions  # noqa: E402  (the region code moved there, unchanged)

KEYS = ["run", "subrun", "evt", "subevt"]
ALL = "SB_E,SB_THETA,SB_PI,SB_NUONE,SB_F,SB_THETA_V1,SB_H"


def main():
    import uproot
    dpath, mpath = sys.argv[1], sys.argv[2]
    allow = (sys.argv[3] if len(sys.argv) > 3 else ALL).split(",")
    dt = uproot.open(dpath)["events"]
    dd = dt.arrays(library="np")
    mm = uproot.open(mpath)["events"].arrays(library="np")
    truth_cols = [k for k in dd if k.startswith(("true", "w", "rPC", "rXS_")) or k in ("mode", "nuPdg", "isCC", "categoryV1")]

    key = lambda d: np.rec.fromarrays([d[k].astype(np.int64) for k in KEYS])
    mkey = key(mm)
    idx = {tuple(k): i for i, k in enumerate(mkey.tolist())}
    pos = np.array([idx.get(tuple(k), -1) for k in key(dd).tolist()], dtype=int)

    blind, reg = regions(guard_vars(mm))
    allowed = np.zeros(len(blind), bool)
    for a in allow:
        allowed |= reg[a]
    expected = allowed & ~blind
    found = pos >= 0
    written = np.zeros(len(blind), bool)
    written[pos[found]] = True

    rep = {
        "datamode": dpath, "mcmode": mpath, "regions": allow,
        "n_datamode": int(len(pos)), "n_mcmode": int(len(blind)),
        "provenance": uproot.open(dpath)["provenance"].member("fTitle") if "provenance" in uproot.open(dpath) else None,
        "truth_columns_in_datamode": truth_cols,
        "n_not_in_mcmode": int((~found).sum()),
        "n_written_blind": int(blind[pos[found]].sum()),
        "n_written_not_allowed": int((~allowed[pos[found]]).sum()),
        "n_expected": int(expected.sum()),
        "n_expected_missing": int((expected & ~written).sum()),
        "n_mcmode_blind": int(blind.sum()),
        "per_region_mcmode": {a: int((reg[a] & ~blind).sum()) for a in allow},
    }
    rep["pass"] = (not truth_cols and rep["n_not_in_mcmode"] == 0 and rep["n_written_blind"] == 0 and
                   rep["n_written_not_allowed"] == 0 and rep["n_expected_missing"] == 0)
    print(json.dumps(rep, indent=1))
    print("G1c", "PASS" if rep["pass"] else "FAIL")
    return 0 if rep["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
