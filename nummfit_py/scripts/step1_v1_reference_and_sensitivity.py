#!/usr/bin/env python3
"""Plan Step 1: reproduce v1 (counting analysis) from its simulation outputs, and compute the
first current-normalisation sensitivity (counting vs SR+SB vs binned shape), shwCalE only.

Inputs: v1 simulation dumps, detector-shift dumps and flux PC spectra only (no data).
Outputs: results/step1/{reference.json, sensitivity.json, step1.md}

Usage: ../../.venv/bin/python scripts/step1_v1_reference_and_sensitivity.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import stats, v1ref as r  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "results", "step1")
EDGES = np.array([0.3, 0.4, 0.5, 0.7, 1.0, 1.43, 2.0, 3.0, 5.0])   # v2 fit edges (plan section 3)
BKG = ["ibkg", "mbkg", "obkg"]
PAIRS = {"calib": ("calibup", "calibdown"), "ckv": ("ckvup", "ckvdown"), "ll": ("llup", "lldown")}

# Tech note (2026-06-28) inputs to eq. 33, for the closure
TN = {"full": dict(B=1432, S=115, det=118, flux=116, mu=1.38),
      "sr": dict(B=808, S=100, det=97, flux=68, mu=1.25)}


def hist(e, w, edges=EDGES):
    return r.binned(e, w, edges)


def build():
    comp = {}
    for c in ["sig"] + BKG:
        d = r.load_nominal(c)
        comp[c] = dict(e=d["calE"], w=r.scaled_weights(d, r.COMPONENT_SAMPLE[c]))

    # ---------------- reference reproduction (workflow doc 3.1, 3.2, Table 21)
    ref = {"nominal": {c: r.window_sums(v["e"], v["w"]) for c, v in comp.items()},
           "binned_v1_edges": {c: r.binned(v["e"], v["w"])[0].tolist() for c, v in comp.items()},
           "v1_edges": r.V1_BIN_EDGES.tolist()}
    ref["nominal"]["B"] = {k: sum(ref["nominal"][c][k] for c in BKG) for k in ("full", "sr", "sb")}

    det = {}
    for c in BKG:
        det[c] = r.detsyst_scaled(c)
    ref["detsyst_delta"] = {}
    for c in BKG:
        nom = r.window_sums(*det[c]["nominal"])
        ref["detsyst_delta"][c] = {"nominal": nom}
        for sh in r.DETSYST_ORDER[1:]:
            if det[c][sh] is None:
                ref["detsyst_delta"][c][sh] = None
                continue
            ws = r.window_sums(*det[c][sh])
            ref["detsyst_delta"][c][sh] = {k: ws[k] - nom[k] for k in ("full", "sr", "sb")}
            ref["detsyst_delta"][c][sh]["full_err"] = ws["full_err"]

    fedges, FH = r.load_flux_spectra("final_flux_syst")
    ref["flux"] = {}
    for win, (lo, hi) in r.WINDOWS.items():
        tot2, per = 0.0, []
        for pc in range(r.N_PC):
            dsum = 0.0
            for c in BKG:
                f = r.flux_fraction(fedges, FH, c, pc, +1)
                m = r.in_window(comp[c]["e"], lo, hi)
                dsum += float((comp[c]["w"][m] * r.event_flux_factor(comp[c]["e"][m], fedges, f)).sum())
            per.append(dsum)
            tot2 += dsum ** 2
        ref["flux"][win] = {"total": tot2 ** 0.5, "per_pc": per}

    # ---------------- counting closure, eq. 33 with the tech note's own inputs
    ref["closure_eq33"] = {w: stats.counting_mu90(t["S"], t["B"], [t["det"], t["flux"]]) for w, t in TN.items()}

    # ---------------- binned inputs on the v2 edges
    S, S2 = hist(comp["sig"]["e"], comp["sig"]["w"])
    Bc = {c: hist(comp[c]["e"], comp[c]["w"]) for c in BKG}
    B = sum(Bc[c][0] for c in BKG)
    mcvar = sum(Bc[c][1] for c in BKG)

    # flux PC templates (1 sigma, per bin, all backgrounds summed linearly); signal flux not in v1
    # spectra: the ibkg fractional response is applied to the signal events (same events,
    # different weight) as an approximation, used only in the profile-likelihood variant.
    flux_dB, flux_dS = [], []
    for pc in range(r.N_PC):
        d = np.zeros(len(EDGES) - 1)
        for c in BKG:
            f = r.flux_fraction(fedges, FH, c, pc, +1)
            d += hist(comp[c]["e"], comp[c]["w"] * r.event_flux_factor(comp[c]["e"], fedges, f))[0]
        flux_dB.append(d)
        f = r.flux_fraction(fedges, FH, "ibkg", pc, +1)
        flux_dS.append(hist(comp["sig"]["e"], comp["sig"]["w"] * r.event_flux_factor(comp["sig"]["e"], fedges, f))[0])

    # detector templates per pair: delta = shifted - (that sample's own) nominal
    def delta(c, sh, obkg_mode):
        if det[c][sh] is None:
            return np.zeros(len(EDGES) - 1)
        hn = hist(*det[c]["nominal"])[0]
        hs = hist(*det[c][sh])[0]
        if c == "obkg" and obkg_mode == "norm":
            # MC-noise-dominated per bin: keep only the measured total fractional change,
            # distributed with the nominal "other" shape
            frac = hs.sum() / hn.sum() - 1.0
            return hn * frac
        if c == "obkg" and obkg_mode == "none":
            return np.zeros(len(EDGES) - 1)
        return hs - hn

    def det_templates(obkg_mode):
        out = {}
        for p, (u, dn) in PAIRS.items():
            out[p] = (sum(delta(c, u, obkg_mode) for c in BKG), sum(delta(c, dn, obkg_mode) for c in BKG))
        return out

    inputs = dict(S=S, B=B, mcvar=mcvar, Bc={c: Bc[c][0] for c in BKG}, flux_dB=flux_dB,
                  flux_dS=flux_dS, det={m: det_templates(m) for m in ("measured", "norm", "none")})
    return ref, inputs


def merge(x, groups):
    """Sum per-bin vectors / matrices into the bin groups given as lists of bin indices."""
    x = np.asarray(x)
    if x.ndim == 1:
        return np.array([x[g].sum() for g in groups])
    return np.array([[x[np.ix_(gi, gj)].sum() for gj in groups] for gi in groups])


def sensitivity(inp):
    nb = len(inp["S"])
    sr_bins = [i for i in range(nb) if EDGES[i + 1] <= 1.43 + 1e-9]
    sb_bins = [i for i in range(nb) if EDGES[i] >= 1.43 - 1e-9]
    layouts = {"count_sr": [sr_bins], "count_full": [list(range(nb))], "sr_sb": [sr_bins, sb_bins],
               "shape8": [[i] for i in range(nb)]}

    def cov(obkg_mode, parts):
        V = np.zeros((nb, nb))
        if "stat" in parts:
            V += np.diag(inp["B"])
        if "mcstat" in parts:
            V += np.diag(inp["mcvar"])
        if "fluxnorm" in parts:     # v1-style: flux as one +-8.1 % normalisation on B
            V += np.outer(0.081 * inp["B"], 0.081 * inp["B"])
        if "fluxpc" in parts:
            V += stats.cov_from_shifts(inp["flux_dB"])
        for p in ("calib", "ckv", "ll"):
            if p in parts:
                u, d = inp["det"][obkg_mode][p]
                V += stats.cov_updown(u, d)
        return V

    ladder = [("stat", ["stat"]),
              ("+MC stat", ["stat", "mcstat"]),
              ("+flux PCs", ["stat", "mcstat", "fluxpc"]),
              ("+calibration", ["stat", "mcstat", "fluxpc", "calib"]),
              ("+Cherenkov, light level", ["stat", "mcstat", "fluxpc", "calib", "ckv", "ll"])]
    res = {"layouts": {k: [[float(EDGES[g[0]]), float(EDGES[g[-1] + 1])] for g in v] for k, v in layouts.items()},
           "edges": EDGES.tolist(), "S": inp["S"].tolist(), "B": inp["B"].tolist(),
           "B_components": {c: v.tolist() for c, v in inp["Bc"].items()}, "ladder": {}}
    for mode in ("norm", "measured", "none"):
        res["ladder"][mode] = {}
        for name, parts in ladder:
            row = {}
            for lay, groups in layouts.items():
                row[lay] = stats.mu90(merge(inp["S"], groups), merge(cov(mode, parts), groups))
            res["ladder"][mode][name] = row
    # v1-like flux normalisation instead of PC templates, full detector set
    res["fluxnorm_instead_of_pcs"] = {lay: stats.mu90(merge(inp["S"], g), merge(cov("norm", ["stat", "mcstat", "fluxnorm", "calib", "ckv", "ll"]), g))
                                      for lay, g in layouts.items()}
    # profile likelihood cross-check, shape8, all systematics (obkg 'norm'); with and without signal flux
    nB = list(inp["flux_dB"])
    for p in ("calib", "ckv", "ll"):
        u, d = inp["det"]["norm"][p]
        nB.append(0.5 * (u - d))           # symmetrised 1-sigma template
    zeroS = [np.zeros(nb)] * (len(nB) - len(inp["flux_dB"]))
    res["profile_shape8"] = {
        "bkg_syst_only": stats.profile_mu90(inp["S"], inp["B"], nB, None, inp["mcvar"]),
        "with_signal_flux": stats.profile_mu90(inp["S"], inp["B"], nB, list(inp["flux_dS"]) + zeroS, inp["mcvar"]),
    }
    res["covariance_shape8_symdiff"] = stats.mu90(inp["S"], np.diag(inp["B"]) + np.diag(inp["mcvar"]) + stats.cov_from_shifts(nB))
    return res


def fmt(x):
    return f"{x:.3f}" if np.isfinite(x) else "inf"


def write_md(ref, sens, path):
    L = []
    A = L.append
    A("# Step 1 results: v1 reproduction and first current-normalisation sensitivity\n")
    A("Generated by `scripts/step1_v1_reference_and_sensitivity.py`. MC only; v1 simulation outputs.\n")
    A("## Reference reproduction (normalised to 2.42e21 POT)\n")
    A("| | 0.3–5 | 0.3–1.43 | 1.43–5 |\n|---|---:|---:|---:|")
    for c in ("sig", "ibkg", "mbkg", "obkg"):
        n = ref["nominal"][c]
        A(f"| {c} | {n['full']:.1f} ± {n['full_err']:.1f} | {n['sr']:.1f} | {n['sb']:.1f} |")
    b = ref["nominal"]["B"]
    A(f"| **B** | **{b['full']:.1f}** | **{b['sr']:.1f}** | **{b['sb']:.1f}** |\n")
    A("Flux (`final_flux_syst`, linear over components, quadrature over PCs): "
      + ", ".join(f"{w} ±{v['total']:.1f}" for w, v in ref["flux"].items()) + "\n")
    A("Eq. 33 closure with the tech note's inputs: "
      + ", ".join(f"{w} μ₉₀ = {v:.3f}" for w, v in ref["closure_eq33"].items()) + "\n")
    A("## Sensitivity ladder, `shwCalE`, v1 selection, v2 edges, μ₉₀ in 1e-9 μ_B\n")
    A("Edges: " + ", ".join(str(x) for x in sens["edges"]) + " GeV. Covariance (Gaussian Asimov) method.\n")
    for mode, title in (("norm", "'other' detector shifts as a normalisation (default)"),
                        ("measured", "'other' detector shifts per bin as measured (MC-noise dominated)"),
                        ("none", "no 'other' detector shifts")):
        A(f"### {title}\n")
        A("| rung | count 0.3–1.43 | count 0.3–5 | SR + SB | 8-bin shape |\n|---|---:|---:|---:|---:|")
        for name, row in sens["ladder"][mode].items():
            A(f"| {name} | {fmt(row['count_sr'])} | {fmt(row['count_full'])} | {fmt(row['sr_sb'])} | {fmt(row['shape8'])} |")
        A("")
    f = sens["fluxnorm_instead_of_pcs"]
    A(f"Flux as a single ±8.1 % normalisation instead of PC templates (all systematics): count SR {fmt(f['count_sr'])}, "
      f"count full {fmt(f['count_full'])}, SR+SB {fmt(f['sr_sb'])}, shape {fmt(f['shape8'])}.\n")
    p = sens["profile_shape8"]
    A(f"Profile likelihood (Poisson, shape, all systematics, symmetrised detector templates): "
      f"{fmt(p['bkg_syst_only'])}; with the signal flux response: {fmt(p['with_signal_flux'])}. "
      f"Covariance method on the same inputs: {fmt(sens['covariance_shape8_symdiff'])}.\n")
    with open(path, "w") as fh:
        fh.write("\n".join(L))


def main():
    os.makedirs(OUT, exist_ok=True)
    ref, inp = build()
    sens = sensitivity(inp)
    with open(os.path.join(OUT, "reference.json"), "w") as fh:
        json.dump(ref, fh, indent=1)
    with open(os.path.join(OUT, "sensitivity.json"), "w") as fh:
        json.dump(sens, fh, indent=1, default=float)
    write_md(ref, sens, os.path.join(OUT, "step1.md"))
    print(open(os.path.join(OUT, "step1.md")).read())


if __name__ == "__main__":
    main()
