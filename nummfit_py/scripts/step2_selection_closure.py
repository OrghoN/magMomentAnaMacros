#!/usr/bin/env python3
"""Plan Step 2: selection closure of our December CSV extraction against v1's selection (MC only).

1. Per component: events with passAnaFull and 0.3 < shwCalE <= 5 in our CSVs (raw and weighted,
   scaled to 2.42e21 POT) against v1's dumps.
2. Event level, "other" background: v1's event-numbered dumps (box_opening/simulation/sim_eth2_obkg,
   MC) matched to our nd_bg CSV rows on (evt, shwCalE). A v1 event that is missing from our CSV
   lies outside N0's training domain (or was in a failed job); one that is present but fails our
   passAnaFull shows where the two selections differ.

Our CSV selection (passAnaFull) uses the release's nuone:: cuts; v1 uses NuMMCuts.h (sum of prong
hits, longest-prong planes, Kalman-track vertex, |cos theta| Eth2). See docs/next_steps.md.

Outputs: results/step2/{closure.json, step2.md}
Usage: ../../.venv/bin/python scripts/step2_selection_closure.py
"""
import glob
import json
import os
import sys
import time

import numpy as np
import pyarrow.csv as pcsv
import pyarrow as pa

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
from nummfit import v1ref as r  # noqa: E402

TNE = os.path.dirname(ROOT)
CSV = "/exp/nova/data/users/oneogi/transformer_ee_csv/mag_moment_data"   # moved from $TNE 2026-12-08 (symlink left)
SETS = {"nuone": "enhanced_nu-on-e_data", "mec": "nu_e_cc_data", "nd": "nd_background_data"}
COLS = ["run", "subrun", "evt", "subevt", "shwCalE", "theta", "passAnaFull", "passAnaPresel", "mode",
        "isNuoneSig", "isNueCC", "fluxWgt", "xsecWgt", "nPng", "shwEFrac", "vtxE", "gap"]
OBKG_DUMPS = "/pnfs/nova/scratch/users/schoate/box_opening/simulation/sim_eth2_obkg.*_of_30.txt"
OUT = os.path.join(ROOT, "results", "step2")


def read_set(name):
    files = sorted(glob.glob(os.path.join(CSV, SETS[name], "nominal", "*.csv")))
    conv = pcsv.ConvertOptions(include_columns=COLS)
    parts = []
    t0 = time.time()
    for i, f in enumerate(files):
        t = pcsv.read_csv(f, convert_options=conv)
        parts.append(t)
        if (i + 1) % 100 == 0:
            print(f"  {name}: {i + 1}/{len(files)} files, {time.time() - t0:.0f} s", flush=True)
    t = pa.concat_tables(parts)
    return {c: t.column(c).to_numpy() for c in COLS}, len(files)


def main():
    os.makedirs(OUT, exist_ok=True)
    res = {}
    v1 = {}
    for c in ("sig", "ibkg", "mbkg", "obkg"):
        d = r.load_nominal(c)
        v1[c] = dict(n=len(d["calE"]), wsum=float(r.scaled_weights(d, r.COMPONENT_SAMPLE[c]).sum()))
    data = {}
    for name in ("nuone", "mec", "nd"):
        print(f"reading {name}", flush=True)
        data[name], nf = read_set(name)
        d = data[name]
        win = (d["shwCalE"] > 0.3) & (d["shwCalE"] <= 5.0)
        sel = (d["passAnaFull"] > 0.5) & win
        if name == "nuone":
            sel = sel & (d["isNuoneSig"] > 0.5)
        pot = {"nuone": r.POT_SAMPLE["nuone"], "mec": r.POT_SAMPLE["mec"], "nd": r.POT_SAMPLE["nd"]}[name]
        scale = r.POT_DATA_V1 / pot
        res[name] = dict(files=nf, rows=int(len(d["shwCalE"])), n_passAnaFull=int(sel.sum()),
                         wsum_flux=float((d["fluxWgt"][sel]).sum() * scale),
                         wsum_flux_xsec=float((d["fluxWgt"][sel] * d["xsecWgt"][sel]).sum() * scale))
    comp_of = {"nuone": "ibkg", "mec": "mbkg", "nd": "obkg"}
    for name, c in comp_of.items():
        res[name]["v1_component"] = c
        res[name]["v1_n"] = v1[c]["n"]
        res[name]["v1_wsum"] = v1[c]["wsum"]

    # ---------------- event-level match, "other" background
    files = sorted(glob.glob(OBKG_DUMPS))
    a = np.concatenate([np.loadtxt(f, ndmin=2).reshape(-1, 5) for f in files if os.path.getsize(f) > 0])
    ev, th, ce, et2, w = a.T
    d = data["nd"]
    order = np.lexsort((d["shwCalE"], d["evt"]))
    keys_evt, keys_e = d["evt"][order], d["shwCalE"][order]
    found = np.zeros(len(ev), bool)
    pass_ours = np.zeros(len(ev), bool)
    nmatch = np.zeros(len(ev), int)
    for i in range(len(ev)):
        lo = np.searchsorted(keys_evt, ev[i], "left")
        hi = np.searchsorted(keys_evt, ev[i], "right")
        cand = order[lo:hi]
        m = cand[np.abs(d["shwCalE"][cand] - ce[i]) <= 6e-6 * max(ce[i], 1e-3)]   # dumps carry 6 significant digits
        nmatch[i] = len(m)
        if len(m):
            found[i] = True
            pass_ours[i] = bool((d["passAnaFull"][m] > 0.5).any())
    win = (ce > 0.3) & (ce <= 5.0)
    res["obkg_event_match"] = dict(
        v1_events=int(len(ev)), v1_events_in_window=int(win.sum()), v1_dump_files=len(files),
        v1_wsum=float(w[win].sum() * r.POT_DATA_V1 / r.POT_SAMPLE["nd"]),
        found_in_csv=int(found[win].sum()), ambiguous=int((nmatch[win] > 1).sum()),
        found_and_pass_ours=int((found & pass_ours)[win].sum()),
        found_fail_ours=int((found & ~pass_ours)[win].sum()),
        missing=int((~found & win).sum()),
        missing_calE=[round(float(x), 3) for x in ce[~found & win]][:50])
    # events we select that v1 does not (obkg, window): count CSV passAnaFull rows not matched
    d_sel = np.where((d["passAnaFull"] > 0.5) & (d["shwCalE"] > 0.3) & (d["shwCalE"] <= 5.0))[0]
    v1_keys = set(zip(ev.astype(np.int64).tolist(), np.round(ce, 3).tolist()))
    ours_only = [i for i in d_sel if (int(d["evt"][i]), round(float(d["shwCalE"][i]), 3)) not in v1_keys]
    res["obkg_event_match"]["ours_pass_not_in_v1"] = len(ours_only)
    with open(os.path.join(OUT, "closure.json"), "w") as fh:
        json.dump(res, fh, indent=1)

    L = ["# Step 2 results: our CSV selection (passAnaFull) vs v1's selection\n",
         "MC only. Generated by `scripts/step2_selection_closure.py`.\n",
         "| Sample (v1 component) | our rows | our passAnaFull, 0.3–5 GeV | v1 raw | ratio | ours, flux×xsec wt | ours, flux wt | v1 weighted |",
         "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for name in ("nuone", "mec", "nd"):
        x = res[name]
        L.append(f"| {name} ({x['v1_component']}) | {x['rows']} | {x['n_passAnaFull']} | {x['v1_n']} | "
                 f"{x['n_passAnaFull'] / x['v1_n']:.3f} | {x['wsum_flux_xsec']:.1f} | {x['wsum_flux']:.1f} | {x['v1_wsum']:.1f} |")
    m = res["obkg_event_match"]
    L += ["", "## Event-level match, \"other\" background (v1 `sim_eth2_obkg`, MC)\n",
          f"- v1 events in 0.3–5 GeV: {m['v1_events_in_window']} (weighted {m['v1_wsum']:.1f}); "
          f"{m['v1_dump_files']} dump files.",
          f"- found in our nd_bg CSV (training domain): **{m['found_in_csv']}**; ambiguous matches: {m['ambiguous']}.",
          f"- found and passing our passAnaFull: {m['found_and_pass_ours']}; found but failing it: {m['found_fail_ours']}.",
          f"- missing from our CSV: **{m['missing']}** (calE: {m['missing_calE']}).",
          f"- our passAnaFull events not in v1's selection: {m['ours_pass_not_in_v1']}.", ""]
    with open(os.path.join(OUT, "step2.md"), "w") as fh:
        fh.write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
