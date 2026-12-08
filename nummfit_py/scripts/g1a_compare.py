#!/usr/bin/env python3
"""Closure test G1a (next_steps.md Step 4): N0 evaluated in C++ (MakeNtuple.C, libtorch) against the
Python predictions of the same model on the training test split, event by event. MC only.

Events are matched on (run, subrun, evt, subevt) and, to break key collisions between MC cycles,
on shwCalE within 1e-4 relative. The Python side is the model directory's test_eval_columns.parquet
(keys, shwCalE) with result.npz (prediction), row-aligned (export_closure.json checks that).

Pass: |N0_cpp - N0_py| / N0_py < 1e-3 on >= 99.5 % of matched events (the CSV stored the inputs at
6 significant digits, so a small tail is possible; it is reported, never hidden).

Usage: .venv/bin/python -I nummfit/scripts/g1a_compare.py NTUPLE.root [--out DIR]
Exit 0 = PASS, 1 = FAIL, 2 = no matched events.
"""
import argparse
import json
import os
import sys

import numpy as np

MODEL = ("/exp/nova/app/users/oneogi/transformerNuE/transformer_ee/save/model/NOvA/magMomentAna/"
         "nd_fhc_N/model_d2267274a8028e3c6e48b8a6a4f0ae82")
KEYS = ["run", "subrun", "evt", "subevt"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ntuple")
    ap.add_argument("--model", default=MODEL)
    ap.add_argument("--out", default="/exp/nova/data/users/oneogi/nummfit/g1")
    a = ap.parse_args()

    import pandas as pd
    import uproot

    t = uproot.open(a.ntuple)["events"]
    nt = t.arrays(KEYS + ["shwCalE", "N0", "N0nProngsUsed"], library="pd")
    py = pd.read_parquet(os.path.join(a.model, "test_eval_columns.parquet"), columns=KEYS + ["shwCalE"])
    py["N0py"] = np.load(os.path.join(a.model, "result.npz"))["prediction"][:, 0]
    for k in KEYS:
        nt[k] = nt[k].astype(np.int64)
        py[k] = py[k].astype(np.int64)

    # only the runs/subruns present in the ntuple, to keep the join small
    py = py.merge(nt[["run", "subrun"]].drop_duplicates(), on=["run", "subrun"])
    m = nt.merge(py, on=KEYS, suffixes=("", "_py"))
    m = m[np.abs(m["shwCalE"] - m["shwCalE_py"]) <= 1e-4 * np.maximum(np.abs(m["shwCalE_py"]), 1e-3)]
    dup = int(m.duplicated(KEYS).sum())
    m = m.drop_duplicates(KEYS)

    rep = {"ntuple": os.path.abspath(a.ntuple), "n_ntuple": int(len(nt)),
           "n_py_same_subruns": int(len(py)), "n_matched": int(len(m)), "n_ambiguous_dropped": dup}
    if len(m) == 0:
        rep["pass"] = False
        print(json.dumps(rep, indent=1))
        return 2
    rel = np.abs(m["N0"] - m["N0py"]) / np.maximum(np.abs(m["N0py"]), 1e-6)
    rep.update({
        "frac_rel_lt_1e-3": float((rel < 1e-3).mean()),
        "frac_rel_lt_1e-4": float((rel < 1e-4).mean()),
        "median_rel": float(np.median(rel)),
        "p99_rel": float(np.quantile(rel, 0.99)),
        "max_rel": float(rel.max()),
        "n_cpp_out_of_domain(-5)": int((m["N0"] == -5).sum()),
        "max_rel_by_nprong": {str(int(k)): float(v) for k, v in rel.groupby(m["N0nProngsUsed"]).max().items()},
    })
    rep["pass"] = rep["frac_rel_lt_1e-3"] >= 0.995
    worst = m.assign(rel=rel).nlargest(10, "rel")[KEYS + ["shwCalE", "N0", "N0py", "N0nProngsUsed", "rel"]]
    rep["worst10"] = worst.to_dict(orient="records")
    os.makedirs(a.out, exist_ok=True)
    out = os.path.join(a.out, "g1a_" + os.path.basename(a.ntuple).replace(".root", ".json"))
    with open(out, "w") as f:
        json.dump(rep, f, indent=1, default=float)
    print(json.dumps({k: v for k, v in rep.items() if k != "worst10"}, indent=1))
    print("G1a", "PASS" if rep["pass"] else "FAIL", "->", out)
    return 0 if rep["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
