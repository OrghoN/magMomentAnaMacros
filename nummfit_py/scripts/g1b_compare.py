#!/usr/bin/env python3
"""Closure test G1b (next_steps.md Step 4): one ntuple file from MakeNtuple.C (mc mode) against
v1's MC dumps, event by event. MC only.

For every event the ntuple selects with v1's handscan selection (passV1Full, 0.3 < shwCalE <= 5)
in the v1 category of the sample, the same event must be in v1's dumps with the same weight:

  overlay  cat 1: ibkg dumps (calE, signed Eθ², wPPFX*wRadCorr); and isVtxCont: sig dumps (wPPFX*wNuMM)
  mec      cat 2: mbkg dumps (calE, signed Eθ², wPPFX*wXSecGenie)
  nd       cat 3: obkg dumps (calE, signed Eθ², wPPFX*wXSecGenie), plus the event-numbered
           sim_eth2_obkg dumps (evt, calE)

One file holds a small part of each sample, so the test is "every ntuple event is in v1" (a
subset match), not equal totals. Dumps carry 6 significant digits; matching uses 6e-6 relative.

Usage: ../../.venv/bin/python scripts/g1b_compare.py NTUPLE.root {overlay|mec|nd} [--out results/g1b]
Exit 0 = PASS (>= 99.5 % of selected events matched, weights within 1e-4), 1 = FAIL.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import v1ref as r  # noqa: E402

OBKG_EVT = "/pnfs/nova/scratch/users/schoate/box_opening/simulation/sim_eth2_obkg.*_of_30.txt"


def match(calE, eth2, ref_calE, ref_eth2):
    """index into ref for each event (-1 if none); tolerance 6e-6 relative on both columns"""
    order = np.argsort(ref_calE)
    rc = ref_calE[order]
    idx = np.full(len(calE), -1)
    for i, (e, t) in enumerate(zip(calE, eth2)):
        tol = 6e-6 * max(abs(e), 1e-3)
        lo, hi = np.searchsorted(rc, e - tol), np.searchsorted(rc, e + tol, "right")
        cand = order[lo:hi]
        cand = cand[np.abs(ref_eth2[cand] - t) <= 6e-6 * max(abs(t), 1e-4) + 1e-7]
        if len(cand):
            idx[i] = cand[0]
    return idx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ntuple")
    ap.add_argument("sample", choices=["overlay", "mec", "nd"])
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "results", "g1b"))
    a = ap.parse_args()
    import uproot
    t = uproot.open(a.ntuple)["events"]
    d = t.arrays(library="np")
    os.makedirs(a.out, exist_ok=True)
    win = (d["shwCalE"] > 0.3) & (d["shwCalE"] <= 5.0) & (d["passV1Full"] > 0.5)
    checks = []
    if a.sample == "overlay":
        checks.append(("ibkg", win & (d["categoryV1"] == 1), d["wPPFX"] * d["wRadCorr"]))
        checks.append(("sig", win & (d["categoryV1"] == 1) & (d["isVtxCont"] > 0.5), d["wPPFX"] * d["wNuMM"]))
    elif a.sample == "mec":
        checks.append(("mbkg", win & (d["categoryV1"] == 2), d["wPPFX"] * d["wXSecGenie"]))
    else:
        checks.append(("obkg", win & (d["categoryV1"] == 3), d["wPPFX"] * d["wXSecGenie"]))
    rep = {"ntuple": os.path.abspath(a.ntuple), "sample": a.sample, "n_rows": int(len(d["shwCalE"])), "checks": {}}
    ok = True
    for comp, sel, w in checks:
        ref = r.load_nominal(comp)
        i = match(d["shwCalE"][sel], d["eth2Signed"][sel], ref["calE"], ref["eth2"])
        found = i >= 0
        wrel = np.abs(w[sel][found] - ref["w"][i[found]]) / np.maximum(np.abs(ref["w"][i[found]]), 1e-12)
        c = {"selected": int(sel.sum()), "matched": int(found.sum()),
             "frac_matched": float(found.mean()) if sel.sum() else None,
             "max_w_rel_diff": float(wrel.max()) if len(wrel) else None,
             "unmatched_calE": [round(float(x), 4) for x in d["shwCalE"][sel][~found][:30]]}
        c["pass"] = bool(sel.sum() > 0 and c["frac_matched"] >= 0.995 and (c["max_w_rel_diff"] or 0) < 1e-4)
        ok &= c["pass"]
        rep["checks"][comp] = c
    if a.sample == "nd" and not glob.glob(OBKG_EVT):
        # v1's event-numbered dumps live in schoate's /pnfs scratch; not readable without that grant
        rep["checks"]["obkg_evt"] = {"skipped": "no files at " + OBKG_EVT + " (path not granted?)"}
    elif a.sample == "nd":
        ev = np.concatenate([np.loadtxt(f, ndmin=2).reshape(-1, 5) for f in sorted(glob.glob(OBKG_EVT))
                             if os.path.getsize(f) > 0])
        sel = checks[0][1]
        i = match(d["shwCalE"][sel], d["evt"][sel].astype(float), ev[:, 2], ev[:, 0])
        rep["checks"]["obkg_evt"] = {"selected": int(sel.sum()), "matched_evt_calE": int((i >= 0).sum())}
    # also report the selected events with our non-Kalman vertex, |cos| vs signed, for the record
    rep["n_passV1Full_any_energy"] = int((d["passV1Full"] > 0.5).sum())
    rep["n_no_kalman_variant_extra"] = int(((d["passV1Presel"] > 0.5) & (d["passV1Fid"] > 0.5) & (d["passV1FidKal"] < 0.5)
                                            & (d["passV1Cont"] > 0.5) & (d["passV1Single"] > 0.5) & (d["passV1CNN"] > 0.5)
                                            & (d["passV1Eth2"] > 0.5)).sum())
    rep["pass"] = bool(ok)
    name = os.path.splitext(os.path.basename(a.ntuple))[0]
    with open(os.path.join(a.out, f"g1b_{name}.json"), "w") as f:
        json.dump(rep, f, indent=1)
    print(json.dumps(rep, indent=1))
    print("G1b:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
