#!/usr/bin/env python3
"""Plan Step 6, gate G3a: reproduce v1 from our ntuples (passV1Full, shwCalE). MC only.

For every component whose sample has been collected (step6_collect.py), against v1's own
simulation dumps (the same events, G1b):
  * yields in 0.3-5, 0.3-1.43 and 1.43-5 GeV: pass if within 1 % (the G3a tolerance), with the
    MC-statistics error of the difference quoted;
  * the binned spectrum on v1's edges, with a ratio panel (plot);
  * the flux PCs: the per-event ratios (rPCk) against v1's method on v1's dumps (fine-bin
    fractional shifts from v1's spectra). Pass if each component's quadrature total is within 2 %;
  * the signal's flux response (new in v2; not in v1);
  * detector shifts: per collected shifted sample of a background, the selected yields against v1's
    dump of the same shift (v1ref.detsyst_scaled). Pass if within the MC error of the difference
    (the G3a criterion, docs/v2_design.md section 9). One-sided shifts (calibshape, ageing) have no
    v1 dump and are listed only. Loads selected rows only.
When all four components are available, also the counting mu90 against the tech note
(1.38 full / 1.25 SR, within 0.01), with the detector terms from the tech note until our shifted
samples are collected.

Components missing (e.g. the pilot has only overlay_nominal) are listed as `not collected`.

Usage: ../../.venv/bin/python -I scripts/step6_g3a.py [--base MERGED] [--out results/step6]
Exit 0 = every available check passes; 1 = a failure (stop and explain, per the plan).
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt, regions as rg, stats, v1ref as r  # noqa: E402

REF_JSON = os.path.join(os.path.dirname(HERE), "results", "step1", "reference.json")
TOL_YIELD, TOL_FLUX, TOL_MU = 0.01, 0.02, 0.01
TN = {"full": dict(det=118, mu=1.38), "sr": dict(det=97, mu=1.25)}   # tech note eq. 33 inputs / results


def ours(comp, base):
    d = nt.component(comp, base=base)
    if d is None:
        return None
    sel = rg.v1_selected(d)
    return {k: v[sel] for k, v in d.items() if not k.startswith("_")} | {"_sample": d["_sample"]}


V1_SHIFT_NAME = {"lightlevelup": "llup", "lightleveldown": "lldown"}     # ours -> v1's dump name; others equal
SEL_FILTER = [("passV1Full", ">", 0.5), ("shwCalE", ">", 0.3), ("shwCalE", "<=", 5.0)]


def det_shifts(comp, base):
    """G3a detector-shift rows for one background component: [{shift, v1_shift, windows{...}, ok}]."""
    fam = nt.COMPONENTS[comp]["family"]
    names = [x for pair in nt.SHIFT_PAIRS[fam].values() for x in pair] + nt.SHIFT_ONESIDED[fam]
    v1det = None
    rows = []
    for sh in names:
        if not nt.available(f"{fam}_{sh}", base):
            continue
        d = nt.component(comp, shift=sh, columns=["shwCalE", "passV1Full"], base=base, filters=SEL_FILTER)
        if fam == "nd":                     # v1's ND convention, as the nominal comparison
            sm = nt.summary(d["_sample"], base)
            d["w"] = d["w"] * sm["spillpot_sum"] / sm["exposure_sum"]
        o = r.window_sums(d["shwCalE"], d["w"])
        v1n = V1_SHIFT_NAME.get(sh, sh)
        row = {"shift": sh, "v1_shift": v1n, "windows": {}}
        if v1n not in r.DETSYST_ORDER:
            row["ok"] = None                # one-sided: no v1 dump to compare with
            row["windows"] = {w: dict(ours=o[w], ours_err=o[w + "_err"]) for w in ("full", "sr", "sb")}
            rows.append(row)
            continue
        if v1det is None:
            v1det = r.detsyst_scaled(comp)
        if v1det.get(v1n) is None:
            row["ok"] = None
            row["note"] = "missing in v1"
            rows.append(row)
            continue
        g = r.window_sums(*v1det[v1n])
        for w in ("full", "sr", "sb"):
            rel = o[w] / g[w] - 1
            err = np.hypot(o[w + "_err"], g[w + "_err"]) / g[w]
            row["windows"][w] = dict(ours=o[w], ours_err=o[w + "_err"], v1=g[w], rel_diff=rel, rel_err_indep=err,
                                     ok=bool(abs(rel) <= err))
        row["ok"] = all(x["ok"] for x in row["windows"].values())
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=nt.MERGED)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "results", "step6"))
    a = ap.parse_args()
    nt.memory_guard()
    from nummfit import plotstyle as ps
    os.makedirs(a.out, exist_ok=True)
    ref = json.load(open(REF_JSON))
    fedges, FH = r.load_flux_spectra("final_flux_syst")
    rep = {"base": a.base, "components": {}, "pass": True}
    have = {}
    for comp in ["sig", "ibkg", "mbkg", "obkg"]:
        d = ours(comp, a.base)
        if d is None:
            rep["components"][comp] = "not collected"
            continue
        have[comp] = d
        v1 = r.load_nominal(comp)
        v1w = r.scaled_weights(v1, r.COMPONENT_SAMPLE[comp])
        c = {"sample": d["_sample"], "pot": nt.pot_of(d["_sample"], a.base), "n_events": int(len(d["w"])), "yields": {}}
        # ND: our normalisation is SpillPOT (after the spill cuts, like the events). v1 normalised ND
        # with the exposure BEFORE the spill cuts, so v1's convention = ours x SpillPOT/exposure.
        # Everything below (gate, flux, plot) is in v1's convention; the SpillPOT-normalised yields
        # are recorded alongside, and the difference is a v2 correction (docs/v2_design.md §8).
        if nt.family(d["_sample"]) == "nd":
            sm = nt.summary(d["_sample"], a.base)
            conv = sm["spillpot_sum"] / sm["exposure_sum"]
            c["nd_v1_convention_factor"] = conv
            o0 = r.window_sums(d["shwCalE"], d["w"])
            c["yields_spillpot_normalised"] = {k: o0[k] for k in ("full", "sr", "sb")}
            d["w"] = d["w"] * conv
        o = r.window_sums(d["shwCalE"], d["w"])
        for win in ("full", "sr", "sb"):
            ref_y = ref["nominal"][comp][win]
            rel = o[win] / ref_y - 1
            err = np.hypot(o[win + "_err"], ref["nominal"][comp][win + "_err"]) / ref_y
            c["yields"][win] = dict(ours=o[win], ours_err=o[win + "_err"], v1=ref_y, rel_diff=rel, rel_err_indep=err,
                                    ok=bool(abs(rel) <= TOL_YIELD))
        # flux PCs: per-event ratios vs v1's spectrum method, in the full window
        fl = {"per_pc_ours": [], "per_pc_v1method": []}
        m1 = r.in_window(v1["calE"], 0.3, 5.0)
        for pc in range(r.N_PC):
            fl["per_pc_ours"].append(float((d["w"] * (d[f"rPC{pc}up"] - 1)).sum()))
            spec = "ibkg" if comp == "sig" else comp       # v1 has no signal spectra; sig uses ibkg's (as Step 1)
            f = r.flux_fraction(fedges, FH, spec, pc, +1)
            fl["per_pc_v1method"].append(float((v1w[m1] * r.event_flux_factor(v1["calE"][m1], fedges, f)).sum()))
        fl["total_ours"] = float(np.sqrt(np.sum(np.square(fl["per_pc_ours"]))))
        fl["total_v1method"] = float(np.sqrt(np.sum(np.square(fl["per_pc_v1method"]))))
        fl["rel_diff"] = fl["total_ours"] / fl["total_v1method"] - 1
        fl["ok"] = bool(comp == "sig" or abs(fl["rel_diff"]) <= TOL_FLUX)    # signal: new in v2, reported only
        c["flux"] = fl
        c["pass"] = all(y["ok"] for y in c["yields"].values()) and fl["ok"]
        rep["pass"] &= c["pass"]
        rep["components"][comp] = c

        # plot: our spectrum vs v1's dumps, v1 edges, ratio panel
        e = r.V1_BIN_EDGES
        h, h2 = nt.binned(d["shwCalE"], d["w"], e)
        g, g2 = r.binned(v1["calE"], v1w, e)
        fig, ax, rx = ps.ratio_figure()
        ps.stairs_err(ax, ps.per_gev(g, e), ps.per_gev(g2, e) / np.diff(e), e, ps.REF_COL, "v1 dumps (reference)", ls="--")
        ps.stairs_err(ax, ps.per_gev(h, e), ps.per_gev(h2, e) / np.diff(e), e, ps.COMP_COL[comp], "v2 ntuples")
        ax.set_ylabel(f"Events / GeV  ({nt.POT_TARGET:.3g} POT)")
        ps.title(ax, f"{nt.COMPONENTS[comp]['label']}: v2 ntuples vs v1, v1 selection",
                 f"{ps.TAG}; {c['sample']}, {nt.summary(c['sample'], a.base)['files_read']} files; v1 dumps = same MC")
        ax.legend()
        ps.ratio_panel(rx, h, h2, g, g2, e, ps.COMP_COL[comp], "v2 / v1")
        rx.set_xlabel("Shower calE [GeV]")
        ps.save(fig, os.path.join(a.out, f"g3a_{comp}_vs_v1.png"))

    rep["detector"] = {}
    for comp in nt.BKG:
        if comp in have:
            rows = det_shifts(comp, a.base)
            if rows:
                rep["detector"][comp] = rows
                rep["pass"] &= all(x["ok"] is not False for x in rows)

    if all(k in have for k in ["sig", "ibkg", "mbkg", "obkg"]):
        rep["counting"] = {}
        for win, emax in (("full", 5.0), ("sr", 1.43)):
            S = sum(have["sig"]["w"][have["sig"]["shwCalE"] <= emax])
            B = sum(have[k]["w"][have[k]["shwCalE"] <= emax].sum() for k in nt.BKG)
            fl = np.sqrt(sum(sum((have[k]["w"] * (have[k][f"rPC{pc}up"] - 1))[have[k]["shwCalE"] <= emax].sum()
                                 for k in nt.BKG) ** 2 for pc in range(r.N_PC)))
            mu = stats.counting_mu90(S, B, [TN[win]["det"], fl])
            rep["counting"][win] = dict(S=S, B=B, flux=fl, det_from="tech note", mu90=mu, tn=TN[win]["mu"],
                                        ok=bool(abs(mu - TN[win]["mu"]) <= TOL_MU))
            rep["pass"] &= rep["counting"][win]["ok"]
    else:
        rep["counting"] = "needs sig, ibkg, mbkg and obkg collected"

    with open(os.path.join(a.out, "g3a.json"), "w") as f:
        json.dump(rep, f, indent=1, default=float)
    L = ["# G3a: v1 reproduced from the v2 ntuples\n",
         f"Generated by `scripts/step6_g3a.py` from `{a.base}`. MC only. Scaled to {nt.POT_TARGET:.3g} POT; "
         "v1 selection (`passV1Full`), shower calE.\n",
         "| component | window | v2 ntuples | v1 | difference | MC error (indep.) | within 1 % |",
         "|---|---|---:|---:|---:|---:|---|"]
    for comp, c in rep["components"].items():
        if isinstance(c, str):
            L.append(f"| {comp} | — | {c} | | | | |")
            continue
        for win, y in c["yields"].items():
            L.append(f"| {comp} | {win} | {y['ours']:.1f} ± {y['ours_err']:.1f} | {y['v1']:.1f} | {100 * y['rel_diff']:+.2f} % | "
                     f"{100 * y['rel_err_indep']:.2f} % | {'yes' if y['ok'] else '**no**'} |")
    for comp, c in rep["components"].items():
        if not isinstance(c, str) and "nd_v1_convention_factor" in c:
            y = c["yields_spillpot_normalised"]
            L.append(f"\n{comp}: compared in v1's ND convention (exposure before the spill cuts): ours × SpillPOT/exposure = "
                     f"× {c['nd_v1_convention_factor']:.5f}. Normalised with SpillPOT (the v2 normalisation), the yields are "
                     f"{y['full']:.1f} / {y['sr']:.1f} / {y['sb']:.1f} (full / SR / SB).")
    L += ["", "Flux PCs, 0.3–5 GeV, quadrature over the 8 PCs (+1σ):", "",
          "| component | per-event ratios (v2) | v1 method on v1 dumps | difference |", "|---|---:|---:|---:|"]
    for comp, c in rep["components"].items():
        if not isinstance(c, str):
            fl = c["flux"]
            note = " (signal: new in v2; v1 method uses the SM ν-on-e spectrum)" if comp == "sig" else ""
            L.append(f"| {comp} | {fl['total_ours']:.2f} | {fl['total_v1method']:.2f} | {100 * fl['rel_diff']:+.2f} %{note} |")
    L.append("")
    if rep["detector"]:
        L += ["Detector shifts: our shifted samples against v1's dumps of the same shift (v1 selection; "
              "pass = within the MC error of the difference):", "",
              "| component | shift (v1 name) | window | v2 ntuples | v1 | difference | MC error (indep.) | pass |",
              "|---|---|---|---:|---:|---:|---:|---|"]
        for comp, rows in rep["detector"].items():
            for x in rows:
                if x["ok"] is None:
                    why = x.get("note", "one-sided, no v1 dump")
                    L.append(f"| {comp} | {x['shift']} | — | " + (f"{x['windows']['full']['ours']:.1f} (full)" if x["windows"] else "") + f" | — | {why} | | — |")
                    continue
                for w, y in x["windows"].items():
                    L.append(f"| {comp} | {x['shift']} ({x['v1_shift']}) | {w} | {y['ours']:.1f} ± {y['ours_err']:.1f} | {y['v1']:.1f} | "
                             f"{100 * y['rel_diff']:+.2f} % | {100 * y['rel_err_indep']:.2f} % | {'yes' if y['ok'] else '**no**'} |")
        L.append("")
    else:
        L += ["Detector shifts: no shifted sample collected.", ""]
    if isinstance(rep["counting"], dict):
        for win, cnt in rep["counting"].items():
            L.append(f"Counting {win}: μ₉₀ = {cnt['mu90']:.3f} (tech note {cnt['tn']}), S = {cnt['S']:.1f}, B = {cnt['B']:.1f}, "
                     f"flux ±{cnt['flux']:.1f}, detector ±{TN[win]['det']} (tech note)")
    else:
        L.append(f"Counting μ₉₀: {rep['counting']}.")
    L += ["", f"**G3a (available components): {'PASS' if rep['pass'] else 'FAIL'}**", ""]
    L += [f"![{comp}](g3a_{comp}_vs_v1.png)" for comp, c in rep["components"].items() if not isinstance(c, str)]
    with open(os.path.join(a.out, "g3a.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))
    return 0 if rep["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
