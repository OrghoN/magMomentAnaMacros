#!/usr/bin/env python3
"""Figures of the binned fit and of the v1 reproduction, from the JSON results (no event data). MC only.

Reads results/step8/fit_<est>.json (step8_fit.py) and results/step1/reference.json (Step 1), writes
into results/fit_plots/:
  * v1_reproduced_stack.png      v1's MC prediction rebuilt from v1's simulation outputs (Step 1),
                                 per component, on the v2 fit bins;
  * fit_templates_<est>.png      the 8-bin fit inputs: background stack, signal at 1e-9 mu_B, and
                                 the signal's statistical power per bin, S/sqrt(B);
  * mu90_ladder_<est>.png        mu90 as systematics are added, for counting 0.3-1.43, counting
                                 0.3-5 and the 8-bin shape fit;
  * impacts_<est>.png            per systematic term: mu90 gained if the term were removed (drop)
                                 and its cost on its own (alone), shape fit and counting.
An estimator whose fit was not computed (inputs missing) is skipped with a note.

Usage: ../../.venv/bin/python -I scripts/plots_fit.py [--res results] [--out results/fit_plots]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt  # noqa: E402
from nummfit import plotstyle as ps  # noqa: E402

ORDER = ["obkg", "mbkg", "ibkg"]          # stacked bottom -> top
LAYOUT_LAB = {"count_sr": "Count, 0.3–1.43 GeV", "count_full": "Count, 0.3–5 GeV", "shape8": "8-bin shape fit"}
LAYOUT_COL = {"count_sr": ps.ORDINAL[0], "count_full": ps.ORDINAL[2], "shape8": ps.ORDINAL[4]}
SR_EDGE = 1.43


def stack_panel(ax, edges, comps, S, per_gev=True):
    f = (lambda h: ps.per_gev(np.asarray(h), edges)) if per_gev else (lambda h: np.asarray(h))
    bottom = np.zeros(len(edges) - 1)
    for c in [c for c in ORDER if c in comps]:
        hh = f(comps[c])
        ax.stairs(bottom + hh, edges, baseline=bottom, fill=True, color=ps.COMP_COL[c],
                  label=nt.COMPONENTS[c]["label"])
        bottom = bottom + hh
    ax.stairs(f(S), edges, color=ps.COMP_COL["sig"], lw=2.2, ls="--", baseline=None,
              label=nt.COMPONENTS["sig"]["label"])
    ax.axvline(SR_EDGE, color=ps.GREY, lw=1, ls=":")
    ax.set_xscale("log")
    ax.set_xticks([0.3, 0.5, 0.7, 1, 1.43, 2, 3, 5])
    ax.set_xticklabels(["0.3", "0.5", "0.7", "1", "1.43", "2", "3", "5"])
    ax.set_xlim(edges[0], edges[-1])


def v1_stack(res_dir, out):
    ref = json.load(open(os.path.join(res_dir, "step1", "reference.json")))
    edges = np.array(ref["v1_edges"])
    b = ref["binned_v1_edges"]
    fig, ax = ps.plt.subplots(figsize=(6.6, 4.4))
    stack_panel(ax, edges, {c: b[c] for c in ORDER}, b["sig"])
    n = ref["nominal"]
    q = ref["closure_eq33"]
    ax.set_xlabel("Shower calE [GeV]")
    ax.set_ylabel("Events / GeV")
    ax.legend(loc="upper right", fontsize=8)
    ax.text(0.98, 0.72, f"0.3–1.43 GeV: S = {n['sig']['sr']:.1f}, B = {n['B']['sr']:.1f}\n"
                        f"v1's eq. 33, tech note inputs:\n"
                        f"μ₉₀ = {q['sr']:.3f} (v1: 1.25), 0.3–1.43 GeV\n"
                        f"μ₉₀ = {q['full']:.3f} (v1: 1.38), 0.3–5 GeV",
            transform=ax.transAxes, ha="right", va="top", fontsize=8, color=ps.INK)
    ps.title(ax, "v1's MC prediction, rebuilt from v1's simulation outputs",
             f"{ps.TAG}; {nt.POT_TARGET:.3g} POT; v1 selection; signal at $10^{-9}\,\mu_B$; Step 1")
    return ps.save(fig, os.path.join(out, "v1_reproduced_stack.png"))


def fit_templates(res, est, out):
    edges = np.array(res["edges"])
    S, B = np.array(res["S"]), np.array(res["B"])
    fig, (ax, bx) = ps.plt.subplots(2, 1, figsize=(6.6, 5.6), sharex=True,
                                     gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.08))
    stack_panel(ax, edges, res["B_components"], S)
    ax.set_ylabel("Events / GeV")
    ax.legend(loc="upper right", fontsize=8)
    bx.stairs(S / np.sqrt(B), edges, color=ps.COMP_COL["sig"], lw=2, baseline=0, fill=False)
    bx.axvline(SR_EDGE, color=ps.GREY, lw=1, ls=":")
    bx.set_ylabel("S / √B per bin")
    bx.set_xlabel(ps.EST_AXIS[est])
    bx.set_ylim(0, None)
    src = "; ".join(f"{k}: {v.split(' (')[0]}" for k, v in res["sources"].items() if ":" not in k)
    ps.title(ax, f"Fit inputs, 8 bins, {ps.EST_LAB[est]}",
             f"{ps.TAG}; {nt.POT_TARGET:.3g} POT; v1 selection; dotted: 1.43 GeV; {src}")
    return ps.save(fig, os.path.join(out, f"fit_templates_{est}.png"))


def ladder(res, est, out):
    rungs = list(res["ladder"])
    x = np.arange(len(rungs) + 1) - 0.5
    fig, ax = ps.plt.subplots(figsize=(6.6, 4.2))
    for lay in ["count_sr", "count_full", "shape8"]:
        y = np.array([res["ladder"][r][lay] for r in rungs])
        ax.stairs(y, x, color=LAYOUT_COL[lay], lw=2.2, baseline=None, label=LAYOUT_LAB[lay])
        ax.text(len(rungs) - 0.5 + 0.05, y[-1], f"{y[-1]:.3f}", va="center", fontsize=8, color=ps.INK)
    ax.set_xticks(range(len(rungs)))
    ax.set_xticklabels(rungs)
    ax.set_xlim(-0.5, len(rungs) - 0.5 + 0.45)
    ax.set_ylim(0, None)
    ax.set_ylabel(r"Expected $\mu_{90}$ [$10^{-9}\,\mu_B$]")
    ax.set_xlabel("Systematics included (cumulative)")
    ax.legend(loc="upper left", fontsize=8)
    ps.title(ax, "Expected μ₉₀ as systematics are added",
             f"{ps.TAG}; {ps.EST_LAB[est]}; {nt.POT_TARGET:.3g} POT; covariance Asimov; profile likelihood (shape, all): {res['profile_shape8']:.3f}")
    return ps.save(fig, os.path.join(out, f"mu90_ladder_{est}.png"))


def impacts(res, est, out):
    imp = res["impacts"]
    names = sorted(imp["shape8"]["terms"], key=lambda n: imp["shape8"]["terms"][n]["alone"])
    y = np.arange(len(names))
    fig, axs = ps.plt.subplots(1, 2, figsize=(10, 0.32 * len(names) + 1.6), sharey=True)
    for ax, lay in zip(axs, ["shape8", "count_sr"]):
        t = imp[lay]["terms"]
        ax.barh(y + 0.19, [t[n]["alone"] for n in names], height=0.36, color=ps.C[0], label="alone: μ₉₀(stat + term) − μ₉₀(stat)")
        ax.barh(y - 0.19, [t[n]["drop"] for n in names], height=0.36, color=ps.C[1], label="drop: μ₉₀(all) − μ₉₀(all − term)")
        ax.set_xlabel(r"$\Delta\mu_{90}$ [$10^{-9}\,\mu_B$]")
        ax.set_title(f"{LAYOUT_LAB[lay]}: all {imp[lay]['all']:.3f}, stat only {imp[lay]['stat']:.3f}", loc="left", fontsize=10)
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="y", which="both", left=False, right=False)   # categorical axis: no ticks
    ax.tick_params(axis="y", which="both", left=False, right=False)   # categorical axis: no ticks
    axs[0].set_yticks(y)
    axs[0].set_yticklabels(names)
    axs[1].legend(loc="lower right", fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    fig.text(0.01, 0.975, f"Impact of each systematic term on the expected limit, {ps.EST_LAB[est]}", fontsize=11, va="top")
    fig.text(0.01, 0.925, f"{ps.TAG}; {nt.POT_TARGET:.3g} POT; terms are not additive in μ₉₀: the drops rank them, they do not sum to the total",
             fontsize=8, color="#666666", va="top")
    return ps.save(fig, os.path.join(out, f"impacts_{est}.png"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", default=os.path.join(os.path.dirname(HERE), "results"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = a.out or os.path.join(a.res, "fit_plots")
    os.makedirs(out, exist_ok=True)
    made = [v1_stack(a.res, out)]
    for est in ["shwCalE", "N0"]:
        p = os.path.join(a.res, "step8", f"fit_{est}.json")
        if not os.path.exists(p):
            continue
        res = json.load(open(p))
        if "skipped" in res:
            print(f"{est}: fit not computed ({res['skipped']}); no figures")
            continue
        made += [fit_templates(res, est, out), ladder(res, est, out), impacts(res, est, out)]
    for m in made:
        print("wrote", m)


if __name__ == "__main__":
    main()
