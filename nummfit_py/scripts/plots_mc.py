#!/usr/bin/env python3
"""MC plots and tables from the collected ntuples (plan Steps 7-9, MC side). MC only.

Works with whatever components are collected: with only overlay_nominal (the pilot) it shows the
SM nu-on-e background and the signal; the MEC and "other" components appear once collected.
Everything is scaled to v1's exposure (2.42e21 POT) and selected with shower calE (both
estimators see the same events; docs/v2_design.md section 6).

Figures (results/plots/, histograms throughout):
  spectrum_sr_<est>.png        v1 selection, 0.3-5 GeV: stacked backgrounds + signal at 1e-9 muB
  estimators_sr.png            shower calE vs N0, total background and signal, ratio panel
  response.png                 (E_est - E_true)/E_true for selected nu-on-e and signal, both estimators
  response_vs_true.png         median and 68 % half-width of that, per true-energy bin
  flux_band_<est>.png          total background with the flux-PC +-1 sigma band (per-event ratios)
  xsec_band_<est>.png          the same for the 77 GENIE/2024 cross-section systs (where not all 1)
  eth2.png                     Eth2 (both definitions) after core + CNN, 0.3-5 GeV, region edges marked
  cutflow_vs_E.png             cumulative v1 cut efficiency vs shower calE, per component
  sidebands_<est>.png          one panel per candidate sideband, stacked components
The stacks (spectrum_sr, sidebands) carry the total +-1 sigma band on the background: MC statistics,
flux PCs, and, where collected, the detector shifts and cross-section knobs (region_inputs()); the
subtitle says which terms are in it.
Tables: plots.md (yields, sideband table with signal contamination vs the admission criterion,
the G4 sideband tests' bins and power on MC, composition of each background by interaction type).
sideband_tests.json: per region and estimator, the pre-registered test bins, the expected counts, the
covariance and the power (detectable_scale) - what G4 will apply to data after approval.

Usage: ../../.venv/bin/python -I scripts/plots_mc.py [--base MERGED] [--out results/plots]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt, regions as rg, stats  # noqa: E402
from nummfit import plotstyle as ps  # noqa: E402

FIT_EDGES = np.array([0.3, 0.4, 0.5, 0.7, 1.0, 1.43, 2.0, 3.0, 5.0])   # v2 fit edges (Step 1)
FINE = np.round(np.arange(0.3, 5.0001, 0.1), 4)
ESTS = ["shwCalE", "N0"]
CONTAM_MAX = {"SB_E": 0.03}           # admission: signal/background < 1 % (< 3 % for SB_E) at 1e-9 muB


def comp_order(have):
    return [c for c in ["obkg", "mbkg", "ibkg"] if c in have]          # stacking order: bottom first


def stack(ax, have, est, sel_fn, edges, per_gev=True, band=None):
    """Stacked background step-fills (2 px white gap between fills) + signal as a dashed line.
    band: (per-bin variance, label) of the total background, drawn as a hatched +-1 sigma band."""
    bottom = np.zeros(len(edges) - 1)
    tot2 = np.zeros(len(edges) - 1)
    for c in comp_order(have):
        d = have[c]
        m = sel_fn(d)
        h, h2 = nt.binned(d[est][m], d["w"][m], edges)
        hh = ps.per_gev(h, edges) if per_gev else h
        ax.stairs(bottom + hh, edges, baseline=bottom, fill=True, color=ps.COMP_COL[c],
                  label=nt.COMPONENTS[c]["label"], edgecolor="white", lw=1)
        bottom = bottom + hh
        tot2 += h2
    if band is not None:
        sd = np.sqrt(np.asarray(band[0], float))
        sd = ps.per_gev(sd, edges) if per_gev else sd
        ax.stairs(bottom + sd, edges, baseline=bottom - sd, fill=True, facecolor="none",
                  edgecolor=ps.DARKGREY, hatch="////", lw=0, label=band[1])
    if "sig" in have:
        d = have["sig"]
        m = sel_fn(d)
        h, _ = nt.binned(d[est][m], d["w"][m], edges)
        ax.stairs(ps.per_gev(h, edges) if per_gev else h, edges, color=ps.COMP_COL["sig"], lw=2, ls="--",
                  label=nt.COMPONENTS["sig"]["label"], baseline=None)
    return bottom, tot2


def region_inputs(have, specs, base):
    """Background inputs per region, for several (estimator, region set) specs in one pass.
    specs: {key: (est, regions)}, regions {name: (mask_fn(d) -> bool array, edges)}; binned in `est`,
    masks always on shower calE. Returns {key: {name: dict(nom, mcvar, flux, det, xsec, terms, B)}}:
    nom per component, MC variance (sum w^2) and the systematic templates summed over the
    backgrounds, one (up, dn) per nuisance, so each nuisance is fully correlated across components
    (as step8_fit.py). Detector shifts and cross-section knobs enter only where collected.

    Memory: each shifted sample and each cross-section chunk is read once for all specs, binned,
    and freed before the next is read (a full overlay sample is ~0.5 GB in memory). Reading them
    once per spec and holding both sides of a shift pair OOM-killed the session three times on
    2026-12-11 (implementation_log entry 49)."""
    bk = [c for c in nt.BKG if c in have]
    out = {}
    for key, (est, regions) in specs.items():
        out[key] = {}
        for r, (fn, edges) in regions.items():
            nb = len(edges) - 1
            out[key][r] = {"edges": np.asarray(edges, float), "nom": {}, "mcvar": np.zeros(nb),
                           "flux": [[np.zeros(nb), np.zeros(nb)] for _ in range(8)], "det": {}, "xsec": {},
                           "terms": ["MC stat", "flux"]}

    cells = [(est, fn, edges, out[key][r]) for key, (est, regions) in specs.items() for r, (fn, edges) in regions.items()]

    def each(d):
        """(est, edges, output dict, mask of d) for every (spec, region) cell, in `cells` order."""
        for est, fn, edges, o in cells:
            yield est, edges, o, fn(d)

    for c in bk:
        d = have[c]
        for est, edges, o, m in each(d):
            x, w = d[est][m], d["w"][m]
            hn, h2 = nt.binned(x, w, edges)
            o["nom"][c] = hn
            o["mcvar"] += h2
            for k in range(8):
                o["flux"][k][0] += nt.binned(x, w * (d[f"rPC{k}up"][m] - 1), edges)[0]
                o["flux"][k][1] += nt.binned(x, w * (d[f"rPC{k}dn"][m] - 1), edges)[0]
        # detector shifts (C5 for "other": total change, nominal shape); one side in memory at a time
        fam = nt.COMPONENTS[c]["family"]
        shifts = [(p, u, dn) for p, (u, dn) in nt.SHIFT_PAIRS[fam].items()] + [(f"os:{o}", o, None) for o in nt.SHIFT_ONESIDED[fam]]
        for skey, u, dn in shifts:
            if not nt.available(f"{fam}_{u}", base) or (dn is not None and not nt.available(f"{fam}_{dn}", base)):
                continue
            hs = []                                   # per side: [histogram per (spec, region)]
            for sh in (u, dn):
                if sh is None:
                    hs.append(None)
                    continue
                ds = nt.component(c, shift=sh, columns=nt.BASE_COLUMNS, base=base)
                hs.append([nt.binned(ds[est][m], ds["w"][m], edges)[0] for est, edges, o, m in each(ds)])
                del ds
            for i, (est, fn, edges, o) in enumerate(cells):
                hn = o["nom"][c]
                delta = [None if h is None else
                         (hn * (h[i].sum() / hn.sum() - 1.0) if c == "obkg" and hn.sum() > 0 else h[i] - hn)
                         for h in hs]
                prev = o["det"].get(skey)
                o["det"][skey] = delta if prev is None else [prev[0] + delta[0], None if delta[1] is None else prev[1] + delta[1]]
        # cross-section knobs: read in chunks (a few knobs at a time), once for all specs. A chunk
        # holds only its rXS columns: component() selects rows from categoryV1/isVtxCont alone, so
        # its rows are the nominal d's rows in the same order, and the estimator, weight and region
        # masks are taken from d (reloading BASE_COLUMNS per chunk overran the 4 GB memory guard
        # once MEC, 3.6 M rows, was collected; implementation_log entry 56).
        xs = nt.xsec_columns(d["_sample"], base)
        names = sorted({x[4:-2] for x in xs})
        dcells = list(each(d))
        for i in range(0, len(names), 12):
            chunk = names[i:i + 12]
            dx = nt.component(c, columns=[f"rXS_{n}{s}" for n in chunk for s in ("up", "dn")], base=base)
            if not np.array_equal(dx["w"], d["w"]):
                raise RuntimeError(f"{c}: cross-section chunk rows do not match the nominal rows")
            live = [n for n in chunk if not (np.all(dx[f"rXS_{n}up"] == 1) and np.all(dx[f"rXS_{n}dn"] == 1))]
            for est, edges, o, m in dcells:
                x, w = d[est][m], d["w"][m]
                for n in live:
                    t = [nt.binned(x, w * (dx[f"rXS_{n}up"][m] - 1), edges)[0],
                         nt.binned(x, w * (dx[f"rXS_{n}dn"][m] - 1), edges)[0]]
                    prev = o["xsec"].get(n)
                    o["xsec"][n] = t if prev is None else [prev[0] + t[0], prev[1] + t[1]]
            del dx
        del dcells
    for regs in out.values():
        for o in regs.values():
            if o["det"]:
                o["terms"].append("detector (" + ", ".join(k.replace("os:", "") for k in o["det"]) + ")")
            if o["xsec"]:
                o["terms"].append(f"cross section ({len(o['xsec'])} knobs)")
            o["B"] = sum(o["nom"].values()) if o["nom"] else np.zeros(len(o["edges"]) - 1)
    return out


def syst_cov(o, groups=None):
    """Systematic covariance (MC statistics included, data statistics not) of region inputs o,
    optionally merged into bin groups."""
    V = np.diag(o["mcvar"])
    for u, d in o["flux"] + list(o["xsec"].values()):
        V = V + stats.cov_updown(u, d)
    for u, d in o["det"].values():
        V = V + (stats.cov_updown(u, d) if d is not None else np.outer(u, u))
    if groups is not None:
        V = np.array([[V[np.ix_(gi, gj)].sum() for gj in groups] for gi in groups])
    return V


def band_of(o):
    return np.diag(syst_cov(o)), "±1σ: " + ", ".join(o["terms"])


def test_edges(reg):
    """Pre-registered G4 test bins per sideband: the fit edges within the region's range
    (SB_E starts at the blind edge 1.44; SB_H uses 1 GeV bins), before merging to >= 10 expected."""
    if reg == "SB_H":
        return np.arange(5.0, 10.01, 1.0)
    if reg == "SB_E":
        return np.array([1.44, 2.0, 3.0, 5.0])
    return FIT_EDGES


def sub(have, base):
    files = {have[c]["_sample"]: nt.summary(have[c]["_sample"], base)["files_read"] for c in have}
    return f"{ps.TAG}; {nt.POT_TARGET:.3g} POT; " + ", ".join(f"{k} ({v} files)" for k, v in files.items())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=nt.MERGED)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "results", "plots"))
    a = ap.parse_args()
    nt.memory_guard()
    os.makedirs(a.out, exist_ok=True)
    have = {}
    for c in ["sig", "ibkg", "mbkg", "obkg"]:
        d = nt.component(c, base=a.base)
        if d is not None:
            have[c] = d
    if not have:
        sys.exit(f"no collected samples under {a.base}")
    bkgs = [c for c in nt.BKG if c in have]
    S = sub(have, a.base)
    missing = [c for c in ["sig", "ibkg", "mbkg", "obkg"] if c not in have]
    figs, L = [], ["# MC plots from the v2 ntuples\n",
                   f"Generated by `scripts/plots_mc.py` from `{a.base}`. MC only; scaled to {nt.POT_TARGET:.3g} POT "
                   "(v1's exposure). Regions assigned by shower calE.\n",
                   f"Components: {', '.join(have)}" + (f"; not yet collected: {', '.join(missing)}." if missing else ".") + "\n"]
    sel_sr = lambda d: rg.v1_selected(d)

    # sideband masks, once per dataset (cached on it; shifted samples are freed with theirs)
    def sb_masks(d):
        if "_sbmasks" not in d:
            d["_sbmasks"] = rg.sideband_masks(d)[1]
        return d["_sbmasks"]

    def sbfn(reg):
        return lambda d: sb_masks(d)[reg]

    plot_regs = {reg: (sbfn(reg), FINE if reg != "SB_H" else np.arange(5, 10.01, 0.5)) for reg in rg.SIDEBANDS}
    test_regs = {reg: (sbfn(reg), test_edges(reg)) for reg in rg.SIDEBANDS}
    # every systematic template in one pass over the shifted samples and xsec chunks (memory: see region_inputs)
    specs = {}
    for est in ESTS:
        specs[("sr", est)] = (est, {"sr": (sel_sr, FINE)})
        specs[("plot", est)] = (est, plot_regs)
        specs[("test", est)] = (est, test_regs)
    rin = region_inputs(have, specs, a.base) if bkgs else {}
    for est in ESTS:
        fig, ax = ps.plt.subplots(figsize=(6.6, 4.4))
        sr_in = rin[("sr", est)]["sr"] if bkgs else None
        stack(ax, have, est, sel_sr, FINE, band=band_of(sr_in) if sr_in else None)
        ax.set_xlabel(ps.EST_AXIS[est])
        ax.set_ylabel("Events / GeV")
        ax.set_xlim(0.3, 5)
        ps.title(ax, f"v1 selection, {ps.EST_LAB[est]}", S)
        ax.legend(fontsize=8.5)
        figs.append(ps.save(fig, os.path.join(a.out, f"spectrum_sr_{est}.png")))

    # yields table
    L += ["## Yields, v1 selection\n", "| component | 0.3–1.43 GeV | 1.43–5 GeV | 0.3–5 GeV | raw events |", "|---|---:|---:|---:|---:|"]
    for c in have:
        d = have[c]
        m = sel_sr(d)
        E, w = d["shwCalE"][m], d["w"][m]
        lo = E <= 1.43
        L.append(f"| {c} | {w[lo].sum():.1f} ± {np.sqrt((w[lo] ** 2).sum()):.1f} | {w[~lo].sum():.1f} | {w.sum():.1f} | {int(m.sum())} |")
    L.append("")

    # estimators side by side
    fig, ax, rx = ps.ratio_figure()
    for grp, comps, ls in (("background", bkgs, "-"), ("signal", ["sig"] if "sig" in have else [], "--")):
        if not comps:
            continue
        H = {}
        for est in ESTS:
            h = np.zeros(len(FINE) - 1)
            h2 = np.zeros(len(FINE) - 1)
            for c in comps:
                m = sel_sr(have[c])
                x, y = nt.binned(have[c][est][m], have[c]["w"][m], FINE)
                h, h2 = h + x, h2 + y
            H[est] = (h, h2)
            ax.stairs(ps.per_gev(h, FINE), FINE, color=ps.EST_COL[est], lw=2, ls=ls, label=f"{ps.EST_LAB[est]}, {grp}", baseline=None)
        if grp == "background":
            ps.ratio_panel(rx, *H["N0"], *H["shwCalE"], FINE, ps.EST_COL["N0"], "N0 / calE", min_half=0.3)
    ax.set_ylabel("Events / GeV")
    ps.title(ax, "Same events, two energy estimators (v1 selection)", S)
    ax.legend(fontsize=8.5)
    rx.set_xlabel("Reconstructed electron energy [GeV]")
    rx.set_xlim(0.3, 5)
    figs.append(ps.save(fig, os.path.join(a.out, "estimators_sr.png")))

    # energy response on true nu-on-e (ibkg) and signal
    resp = {}
    fig, axs = ps.plt.subplots(1, 2, figsize=(10, 4), sharey=False)
    bins = np.linspace(-1, 1, 81)
    for ax, c in zip(axs, ["ibkg", "sig"]):
        if c not in have:
            ax.set_visible(False)
            continue
        d = have[c]
        m = sel_sr(d) & (d["trueElecE_v1"] > 0)
        t = d["trueElecE_v1"][m]
        resp[c] = {}
        for est in ESTS:
            r = d[est][m] / t - 1
            ax.hist(r, bins=bins, weights=d["w"][m], histtype="step", lw=2, color=ps.EST_COL[est], label=ps.EST_LAB[est])
            q = np.percentile(r, [16, 50, 84]) if len(r) else [np.nan] * 3
            resp[c][est] = dict(median=float(q[1]), half68=float((q[2] - q[0]) / 2))
        ax.axvline(0, color="#999999", lw=0.8)
        ax.set_xlabel(r"$(E_{\rm reco} - E_{\rm true})/E_{\rm true}$")
        ax.set_ylabel("Events / bin")
        ps.title(ax, f"{nt.COMPONENTS[c]['label']}, v1 selection", f"{ps.TAG}; true electron energy (v1 definition)")
        ax.legend(fontsize=8.5)
    figs.append(ps.save(fig, os.path.join(a.out, "response.png")))
    if resp:
        L += ["## Energy response (v1 selection, events with a true electron)\n", "| component | estimator | median bias | 68 % half-width |", "|---|---|---:|---:|"]
        L += [f"| {c} | {est} | {v['median']:+.3f} | {v['half68']:.3f} |" for c, x in resp.items() for est, v in x.items()]
        L.append("")

    # response vs true energy
    if "ibkg" in have:
        d = have["ibkg"]
        m = sel_sr(d) & (d["trueElecE_v1"] > 0)
        t = d["trueElecE_v1"][m]
        tb = FIT_EDGES
        fig, (ax, bx) = ps.plt.subplots(2, 1, figsize=(6.4, 5.2), sharex=True, gridspec_kw=dict(hspace=0.08))
        for est in ESTS:
            r = d[est][m] / t - 1
            med, wid = [], []
            for lo, hi in zip(tb[:-1], tb[1:]):
                k = (t > lo) & (t <= hi)
                q = np.percentile(r[k], [16, 50, 84]) if k.sum() >= 10 else [np.nan] * 3
                med.append(q[1])
                wid.append((q[2] - q[0]) / 2)
            ax.stairs(np.array(med), tb, color=ps.EST_COL[est], lw=2, label=ps.EST_LAB[est], baseline=None)
            bx.stairs(np.array(wid), tb, color=ps.EST_COL[est], lw=2, baseline=None)
        ax.axhline(0, color="#999999", lw=0.8)
        ax.set_ylabel("Median bias")
        bx.set_ylabel("68 % half-width")
        bx.set_xlabel("True electron energy [GeV]")
        ps.title(ax, "SM ν-on-e: energy response per true-energy bin", f"{ps.TAG}; v1 selection; bins with ≥ 10 events")
        ax.legend(fontsize=8.5)
        figs.append(ps.save(fig, os.path.join(a.out, "response_vs_true.png")))

    # flux and xsec bands on the total background
    for est in ESTS:
        if not bkgs:
            break
        nom = np.zeros(len(FIT_EDGES) - 1)
        var_flux = np.zeros_like(nom)
        for pc in range(8):
            du = np.zeros_like(nom)
            dd = np.zeros_like(nom)
            for c in bkgs:
                d = have[c]
                m = sel_sr(d)
                if pc == 0:
                    nom += nt.binned(d[est][m], d["w"][m], FIT_EDGES)[0]
                du += nt.binned(d[est][m], d["w"][m] * (d[f"rPC{pc}up"][m] - 1), FIT_EDGES)[0]
                dd += nt.binned(d[est][m], d["w"][m] * (d[f"rPC{pc}dn"][m] - 1), FIT_EDGES)[0]
            var_flux += 0.5 * (du ** 2 + dd ** 2)
        bands = {"flux": var_flux}
        # xsec: read the rXS columns for selected rows only, 12 knobs at a time (all at once
        # overran the 4 GB memory guard once MEC was collected; implementation_log entry 56)
        var_x = np.zeros_like(nom)
        nx = 0
        for c in bkgs:
            smp = have[c]["_sample"]
            xs = nt.xsec_columns(smp, a.base)
            if not xs:
                continue
            filt = [("passV1Full", ">", 0.5), ("shwCalE", ">", 0.3), ("shwCalE", "<=", 5.0)]
            names = sorted({x[4:-2] for x in xs})
            for i in range(0, len(names), 12):
                chunk = names[i:i + 12]
                dx = nt.component(c, columns=[est] + [f"rXS_{n}{s}" for n in chunk for s in ("up", "dn")],
                                  base=a.base, filters=filt)
                for n in chunk:
                    up, dn = dx[f"rXS_{n}up"], dx[f"rXS_{n}dn"]
                    if np.all(up == 1) and np.all(dn == 1):
                        continue
                    nx += 1
                    du = nt.binned(dx[est], dx["w"] * (up - 1), FIT_EDGES)[0]
                    dd = nt.binned(dx[est], dx["w"] * (dn - 1), FIT_EDGES)[0]
                    var_x += 0.5 * (du ** 2 + dd ** 2)
                del dx
        if nx:
            bands["xsec"] = var_x
        for name, var in bands.items():
            fig, ax, rx = ps.ratio_figure()
            sd = np.sqrt(var)
            ax.stairs(ps.per_gev(nom + sd, FIT_EDGES), FIT_EDGES, baseline=ps.per_gev(nom - sd, FIT_EDGES), fill=True,
                      color=ps.MC_BAND_COL, label=f"±1σ {name}")
            ax.stairs(ps.per_gev(nom, FIT_EDGES), FIT_EDGES, color=ps.TOTAL_BKG_COL, lw=2, label="total background", baseline=None)
            ax.set_ylabel("Events / GeV")
            ps.title(ax, f"Background with the {name} uncertainty, {ps.EST_LAB[est]}",
                     S + ("" if name == "flux" else f"; {nx} systs not identically 1"))
            ax.legend(fontsize=8.5)
            with np.errstate(invalid="ignore", divide="ignore"):
                f = sd / nom
            rx.stairs(1 + f, FIT_EDGES, baseline=1 - f, fill=True, color=ps.MC_BAND_COL)
            rx.axhline(1, color="#999999", lw=0.8)
            rx.set_ylabel("rel. ±1σ")
            rx.set_xlabel(ps.EST_AXIS[est])
            figs.append(ps.save(fig, os.path.join(a.out, f"{name}_band_{est}.png")))
            if est == "shwCalE":
                L += [f"## {name} uncertainty on the background (shower calE, fit bins)\n",
                      "| bin [GeV] | " + " | ".join(f"{lo:g}–{hi:g}" for lo, hi in zip(FIT_EDGES[:-1], FIT_EDGES[1:])) + " |",
                      "|---|" + "---:|" * (len(FIT_EDGES) - 1),
                      "| ±1σ / B | " + " | ".join(f"{100 * x:.1f} %" for x in f) + " |", ""]
        if est == "shwCalE" and not nx:
            L += ["Cross-section band: no background in hand has non-trivial `rXS_` columns (the overlaid ν-on-e is 1 by construction).\n"]

    # Eth2 after core + CNN
    fig, axs = ps.plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    tb = np.linspace(0, 0.06, 61)
    for ax, col, lab in zip(axs, ["eth2Abs", "eth2Signed"], [r"$E\theta^2$, |cos θ| (v1)", r"$E\theta^2$, signed"]):
        bottom = np.zeros(len(tb) - 1)
        for c in comp_order(have):
            d = have[c]
            v = rg.guard_vars(d)
            core = (v["shwEFrac"] > 0.8) & (v["vtxE"] < 0.016) & (v["gap"] < 10) & (v["nuoneID"] > 0.73) & (v["epi0ID"] > 0.92)
            m = core & (d["shwCalE"] > 0.3) & (d["shwCalE"] <= 5) & (d[col] >= 0)
            h, _ = np.histogram(d[col][m], bins=tb, weights=d["w"][m])
            ax.stairs(bottom + h, tb, baseline=bottom, fill=True, color=ps.COMP_COL[c], edgecolor="none", lw=0,
                      label=nt.COMPONENTS[c]["label"])
            bottom = bottom + h
        if "sig" in have:
            d = have["sig"]
            v = rg.guard_vars(d)
            core = (v["shwEFrac"] > 0.8) & (v["vtxE"] < 0.016) & (v["gap"] < 10) & (v["nuoneID"] > 0.73) & (v["epi0ID"] > 0.92)
            m = core & (d["shwCalE"] > 0.3) & (d["shwCalE"] <= 5) & (d[col] >= 0)
            ax.stairs(np.histogram(d[col][m], bins=tb, weights=d["w"][m])[0], tb, color=ps.COMP_COL["sig"], lw=2, ls="--",
                      label=nt.COMPONENTS["sig"]["label"], baseline=None)
        for x, t in ((0.005, "SR / SB_E"), (0.01, "SB_THETA"), (0.02, "SB_THETA_V1"), (0.05, "")):
            ax.axvline(x, color="#999999", lw=0.8, ls=":")
            if t:
                ax.text(x, 0.98, " " + t, transform=ax.get_xaxis_transform(), fontsize=7, color="#666666", va="top", rotation=90)
        ax.set_yscale("log")
        ax.set_xlabel(lab + " [GeV rad²]")
        ps.title(ax, "Core + CNN cuts, 0.3–5 GeV", S if col == "eth2Abs" else ps.TAG)
    axs[0].set_ylabel("Events / bin")
    axs[1].legend(fontsize=8)
    figs.append(ps.save(fig, os.path.join(a.out, "eth2.png")))

    # cumulative cut efficiency vs shower calE (Step 7 input)
    stages = [("skim (presel., containment, shwEFrac > 0.5)", None), ("+ Kalman fiducial", "passV1FidKal"),
              ("+ single particle", "passV1Single"), ("+ CNN", "passV1CNN"), ("+ Eθ² (= v1 full)", "passV1Eth2")]
    comps = [c for c in ["ibkg", "sig", "mbkg", "obkg"] if c in have]
    fig, axs = ps.plt.subplots(1, len(comps), figsize=(4.2 * len(comps), 3.8), sharey=True, squeeze=False)
    eff_rows = []
    for ax, c in zip(axs[0], comps):
        d = have[c]
        base_h = nt.binned(d["shwCalE"], d["w"], FIT_EDGES)[0]
        cum = np.ones(len(d["w"]), bool)
        for i, (lab, col) in enumerate(stages):
            if col:
                cum &= d[col] > 0.5
            h = nt.binned(d["shwCalE"][cum], d["w"][cum], FIT_EDGES)[0]
            with np.errstate(invalid="ignore", divide="ignore"):
                e = h / base_h
            ax.stairs(e, FIT_EDGES, color=ps.ORDINAL[i], lw=2, label=lab, baseline=None)
            if i == len(stages) - 1:
                eff_rows.append((c, e))
        ax.set_yscale("log")
        ax.set_xlabel("Shower calE [GeV]")
        ps.title(ax, nt.COMPONENTS[c]["label"], ps.TAG)
    axs[0][0].set_ylabel("Fraction of skimmed events")
    axs[0][-1].legend(fontsize=7, loc="lower right")
    figs.append(ps.save(fig, os.path.join(a.out, "cutflow_vs_E.png")))
    L += ["## v1 selection efficiency relative to the skim, per fit bin (shower calE)\n",
          "| component | " + " | ".join(f"{lo:g}–{hi:g}" for lo, hi in zip(FIT_EDGES[:-1], FIT_EDGES[1:])) + " |",
          "|---|" + "---:|" * (len(FIT_EDGES) - 1)]
    L += [f"| {c} | " + " | ".join(f"{x:.3f}" for x in e) + " |" for c, e in eff_rows]
    L.append("")

    # sidebands
    sb_rows, sb_tests = {}, {}
    for est in ESTS:
        n = len(rg.SIDEBANDS)
        pin = rin[("plot", est)] if bkgs else {}
        tin = rin[("test", est)] if bkgs else {}
        sb_tests[est] = {}
        for reg, o in tin.items():
            mE, groups = stats.merge_bins(o["edges"], o["B"], 10.0)
            Bm = np.array([o["B"][g].sum() for g in groups])
            Vs = syst_cov(o, groups)
            row = {"edges": mE.tolist(), "B": Bm.tolist(), "V_syst": Vs.tolist(), "terms": o["terms"],
                   "sigma_stat_frac": float(np.sqrt(Bm.sum()) / Bm.sum()) if Bm.sum() > 0 else float("nan"),
                   "sigma_syst_frac": float(np.sqrt(Vs.sum()) / Bm.sum()) if Bm.sum() > 0 else float("nan"),
                   "detectable_total": stats.detectable_scale(Bm, Vs) if Bm.sum() > 0 else float("inf"),
                   "detectable_comp": {}}
            for c, hc in o["nom"].items():
                cm = np.array([hc[g].sum() for g in groups])
                row["detectable_comp"][c] = stats.detectable_scale(Bm, Vs, cm) if cm.sum() > 0 else float("inf")
            sb_tests[est][reg] = row
        fig, axs = ps.plt.subplots(2, 4, figsize=(15, 6.6))
        for ax, reg in zip(axs.flat, rg.SIDEBANDS):
            sel, edges = plot_regs[reg]
            stack(ax, have, est, sel, edges, band=band_of(pin[reg]) if pin else None)
            ps.title(ax, reg, "")
            ax.set_xlabel(ps.EST_AXIS[est], fontsize=8)
            if est == "shwCalE":
                row = {}
                for c in have:
                    m = sel(have[c])
                    row[c] = (float(have[c]["w"][m].sum()), int(m.sum()))
                sb_rows[reg] = row
        axs.flat[n].axis("off")
        h, l = axs.flat[0].get_legend_handles_labels()
        axs.flat[n].legend(h, l, loc="center", fontsize=9)
        axs.flat[n].text(0.5, 0.05, S, ha="center", fontsize=7, color="#666666", transform=axs.flat[n].transAxes, wrap=True)
        fig.suptitle(f"Candidate sidebands (MC), {ps.EST_LAB[est]}; events / GeV", x=0.01, ha="left")
        fig.tight_layout()
        figs.append(ps.save(fig, os.path.join(a.out, f"sidebands_{est}.png")))
    L += ["## Candidate sidebands (MC), shower calE\n",
          "Signal contamination = signal / background at μ_ν = 10⁻⁹ μ_B, against the admission criterion "
          "(< 1 %, < 3 % for SB_E). " + ("With the backgrounds not yet collected, the contamination is an upper bound." if missing else "") + "\n",
          "| region | " + " | ".join(c for c in have) + " | background | contamination | criterion |",
          "|---|" + "---:|" * (len(have) + 3)]
    for reg, row in sb_rows.items():
        B = sum(row[c][0] for c in row if c != "sig")
        sig = row.get("sig", (np.nan, 0))[0]
        cont = sig / B if B > 0 else np.nan
        lim = CONTAM_MAX.get(reg, 0.01)
        ok = "pass" if cont < lim else "**fail**" if not missing else "open"
        L.append(f"| {reg} | " + " | ".join(f"{row[c][0]:.1f} ({row[c][1]})" for c in have) + f" | {B:.1f} | {100 * cont:.2f} % | {ok} |")
    L += ["", "Numbers: weighted events (raw MC events).", ""]

    # G4 sideband tests on MC: bins, uncertainty and power (data only after approval)
    for est, regs in sb_tests.items():
        if not regs:
            continue
        L += [f"## G4 sideband tests on MC: bins and power, {ps.EST_LAB[est]}\n",
              "Test bins: the fit edges inside each region, merged to ≥ 10 expected events. Covariance: "
              "MC statistics + the systematic terms listed (data statistics are added from the prediction "
              "in the test). *Detectable*: the smallest fractional change of the whole background (or of one "
              "component) that the rate + shape χ² would flag at p < 0.05 on Asimov data. MC only.\n",
              "| region | test bins [GeV] | B | σ stat | σ syst | detectable: total | detectable per component | terms |",
              "|---|---|---:|---:|---:|---:|---|---|"]
        for reg, r in regs.items():
            per = ", ".join(f"{c} {100 * k:.0f} %" for c, k in r["detectable_comp"].items() if np.isfinite(k))
            L.append(f"| {reg} | {', '.join(f'{e:g}' for e in r['edges'])} | {sum(r['B']):.1f} | "
                     f"{100 * r['sigma_stat_frac']:.1f} % | {100 * r['sigma_syst_frac']:.1f} % | "
                     f"{100 * r['detectable_total']:.0f} % | {per} | {'; '.join(r['terms'])} |")
        L.append("")
    with open(os.path.join(a.out, "sideband_tests.json"), "w") as f:
        json.dump(sb_tests, f, indent=1, default=float)

    # composition of each background (interaction type), v1 selection and the looser core-only selection
    L += ["## Background composition (v1 selection, 0.3–5 GeV, shower calE)\n"]
    for c in bkgs:
        d = have[c]
        m = sel_sr(d)
        if not m.any():
            continue
        L += [f"**{c}**\n", "| ν PDG | CC | `mode` code | 0.3–0.5 | 0.5–1.43 | 1.43–5 | total |", "|---|---|---|---:|---:|---:|---:|"]
        keys = np.rec.fromarrays([d["nuPdg"][m].astype(int), d["isCC"][m].astype(int), d["mode"][m].astype(int)])
        E, w = d["shwCalE"][m], d["w"][m]
        tot = w.sum()
        rows = []
        for k in np.unique(keys):
            km = keys == k
            rows.append((w[km].sum(), k, [w[km & (E > lo) & (E <= hi)].sum() for lo, hi in ((0.3, 0.5), (0.5, 1.43), (1.43, 5))]))
        for s, k, parts in sorted(rows, key=lambda x: -x[0])[:10]:
            L.append(f"| {k[0]} | {k[1]} | {int(k[2])} | " + " | ".join(f"{p:.1f}" for p in parts) + f" | {s:.1f} ({100 * s / tot:.0f} %) |")
        L.append("")

    L += ["## Figures\n"] + [f"![{os.path.basename(f)}]({os.path.basename(f)})" for f in figs]
    with open(os.path.join(a.out, "plots.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    with open(os.path.join(a.out, "sidebands.json"), "w") as f:
        json.dump(sb_rows, f, indent=1)
    print("\n".join(L))


if __name__ == "__main__":
    main()
