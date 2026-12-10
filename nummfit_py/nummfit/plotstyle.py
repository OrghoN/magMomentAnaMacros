"""Shared matplotlib style for the ntuple plots: the reference categorical palette (dataviz skill)
in fixed order, the same rcParams as docs/scripts/plot_calib_results.py, histograms with ratio
panels. Entity -> colour is fixed here so a colour means the same thing in every figure."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
GREY = "#8c8c8c"
INK = "#191919"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#ececec",
    "grid.linewidth": 0.8, "axes.axisbelow": True, "font.size": 10, "axes.titlesize": 11,
    "axes.edgecolor": "#999999", "legend.frameon": False, "savefig.dpi": 150,
    "savefig.transparent": True,   # convention: transparent backgrounds (slides of any colour)
})

# estimators (as in the calibration plots: N0 slot 1, shower calE slot 2)
EST_COL = {"N0": C[0], "shwCalE": C[1]}
EST_LAB = {"N0": "Transformer N0", "shwCalE": "Shower calE"}
EST_AXIS = {"N0": "Transformer N0 electron energy [GeV]", "shwCalE": "Shower calE [GeV]"}
# components (slots 3-7, so they never collide with the estimator colours)
COMP_COL = {"ibkg": C[2], "mbkg": C[3], "obkg": C[6], "sig": C[4]}
REF_COL = INK                     # v1 reference
# ordinal ramp (one hue, light -> dark; reference blue ramp steps 250-700) for ordered stages
ORDINAL = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]
TAG = "NOvA Simulation"


def title(ax, main, sub):
    """Bold-ish main title on the left, a grey provenance line under it."""
    ax.set_title(main, loc="left", pad=16)
    ax.text(0.0, 1.01, sub, transform=ax.transAxes, ha="left", va="bottom", fontsize=8, color="#666666")


def ratio_panel(rx, h, h2, g, g2, edges, color, ylabel, min_half=0.1):
    """h/g with both MC errors; y range symmetric about 1, at least +-min_half, wide enough for the data."""
    with np.errstate(invalid="ignore", divide="ignore"):
        rat = h / g
        err = rat * np.sqrt(h2 / h ** 2 + g2 / g ** 2)
    rx.stairs(rat, edges, color=color, lw=2, baseline=None)
    rx.errorbar(0.5 * (edges[1:] + edges[:-1]), rat, yerr=err, fmt="none", ecolor=color, elinewidth=1)
    rx.axhline(1, color="#999999", lw=0.8)
    ok = np.isfinite(rat)
    half = max(min_half, 1.15 * float(np.max(np.abs(rat[ok] - 1) + np.nan_to_num(err[ok]))) if ok.any() else min_half)
    rx.set_ylim(1 - min(half, 0.99), 1 + half)
    rx.set_ylabel(ylabel)
    return rat, err


def ratio_figure(figsize=(6.4, 5.2)):
    fig, (a, b) = plt.subplots(2, 1, figsize=figsize, sharex=True, gridspec_kw=dict(height_ratios=[3, 1], hspace=0.06))
    return fig, a, b


def stairs_err(ax, h, h2, edges, color, label, ls="-", lw=2):
    """Step histogram with sqrt(sum w^2) error bars at bin centres."""
    ax.stairs(h, edges, color=color, lw=lw, ls=ls, label=label, baseline=None)
    c = 0.5 * (edges[1:] + edges[:-1])
    ax.errorbar(c, h, yerr=np.sqrt(h2), fmt="none", ecolor=color, elinewidth=1, capsize=0)


def per_gev(h, edges):
    return h / np.diff(edges)


def save(fig, path):
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path
