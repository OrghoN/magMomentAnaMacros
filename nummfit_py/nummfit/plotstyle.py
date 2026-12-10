"""Shared matplotlib style for all νMM plots, following the NOvA convention.

* Look: the collaboration's own matplotlib style sheet, Utilities/novastyle.mplstyle of the pinned
  base release (no grid, ticks inward on all four sides with minor ticks, titles on the left,
  cividis colour maps, the NOvA line-colour cycle). On top of it, only two local conventions:
  transparent backgrounds, and smaller text sizes where a figure has several panels.
* Colours with a meaning take the CAFAna constants (CAFAna/Analysis/Style.h), converted to RGB by
  ROOT itself (TColor, release N26-12-08):
      signal               kNueSignalColor        kViolet-5   #9933cc
      SM nu-on-e           kNCBackgroundColor     kAzure      #0033ff   (nu_mu-e scattering is NC)
      nu_e CC MEC          kInteractionColors[kMEC] kOrange-1 #cc9900
      other                kTotalBkgColor         kGray+1     #999999
      total MC (line)      kTotalMCColor          kRed        #ff0000
      MC error band        kTotalMCErrorBandColor kViolet-9   #cc99ff
  Everything else (estimators, shifts, variants) takes the NOvA line cycle in order, black first
  (reserved for references such as v1), then red, blue, green, pink, sky blue, yellow.
* "NOvA Simulation" in grey at the top right of every axes that carries a title (novastyle_helpers).
Entity -> colour is fixed here, so a colour means the same thing in every figure."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

_SRT = "/cvmfs/nova-development.opensciencegrid.org/novasoft/releases"
_TAG_FILE = "/exp/nova/app/users/oneogi/transformerNuE/testrel_nummfit/.base_release_tag_pinned"


def _nova_style_file():
    tag = open(_TAG_FILE).read().strip() if os.path.exists(_TAG_FILE) else "development"
    for rel in (tag, "development"):
        f = os.path.join(_SRT, rel, "Utilities", "novastyle.mplstyle")
        if os.path.exists(f):
            return f
    raise FileNotFoundError("NOvA style sheet Utilities/novastyle.mplstyle not found on CVMFS")


NOVA_STYLE_FILE = _nova_style_file()
plt.style.use(NOVA_STYLE_FILE)
plt.rcParams.update({
    "savefig.transparent": True,   # convention: transparent backgrounds (slides of any colour)
    "savefig.dpi": 150,
    # novastyle sizes are for one-panel figures; ours often have several panels
    "axes.labelsize": "large", "axes.titlesize": "large", "xtick.labelsize": "medium",
    "ytick.labelsize": "medium", "legend.fontsize": 9,
    # novastyle asks for Helvetica or a clone; none is installed on the GPVM, so DejaVu Sans is the fallback
    "font.sans-serif": list(plt.rcParams["font.sans-serif"]) + ["DejaVu Sans"],
})

# NOvA line cycle (novastyle.mplstyle axes.prop_cycle), in order
BLACK, RED, BLUE, GREEN, PINK, SKY, YELLOW = "#000000", "#EE0000", "#0000EE", "#009E73", "#CC79A7", "#56B4E9", "#F0E442"
LINE = [BLACK, RED, BLUE, GREEN, PINK, SKY, YELLOW]
C = LINE[1:]                      # the non-black slots, for series without a CAFAna meaning
# CAFAna/Analysis/Style.h constants, RGB from ROOT's TColor
ROOT = {"kTotalMCColor": "#ff0000", "kTotalMCErrorBandColor": "#cc99ff", "kNueSignalColor": "#9933cc",
        "kTotalBackgroundColor": "#0066cc", "kNCBackgroundColor": "#0033ff", "kNCBarBackgroundColor": "#66ccff",
        "kBeamNueBackgroundColor": "#ff33cc", "kNumuBackgroundColor": "#cc3333", "kWSBackgroundColor": "#009900",
        "kTotalBkgColor": "#999999", "kMEC": "#cc9900", "kQE": "#0099ff", "kRes": "#009900", "kDIS": "#666666",
        "kNoOscBandColor": "#ff9999", "kCentralValueColor": "#666666"}
GREY = ROOT["kTotalBkgColor"]     # kGray+1: guides, edges
DARKGREY = ROOT["kCentralValueColor"]   # kGray+2: secondary text
INK = BLACK

# estimators: the NOvA cycle after black (red, blue), as in the calibration plots
EST_COL = {"N0": RED, "shwCalE": BLUE}
EST_LAB = {"N0": "Transformer N0", "shwCalE": "Shower calE"}
EST_AXIS = {"N0": "Transformer N0 electron energy [GeV]", "shwCalE": "Shower calE [GeV]"}
# components: CAFAna meanings
COMP_COL = {"sig": ROOT["kNueSignalColor"], "ibkg": ROOT["kNCBackgroundColor"], "mbkg": ROOT["kMEC"],
            "obkg": ROOT["kTotalBkgColor"]}
TOTAL_MC_COL, MC_BAND_COL = ROOT["kTotalMCColor"], ROOT["kTotalMCErrorBandColor"]
TOTAL_BKG_COL = ROOT["kTotalBackgroundColor"]   # kAzure+2: a total-background line
REF_COL = BLACK                   # v1 reference
# ordered stages: cividis (the NOvA style's colour map), light -> dark
ORDINAL = [matplotlib.colormaps["cividis"](x) for x in (0.78, 0.6, 0.42, 0.25, 0.05)]   # no pale end: legible on light slides
TAG = "NOvA Simulation"


def simulation(ax, fontsize="large"):
    """The NOvA 'Simulation' label, grey, top right (Utilities/novastyle_helpers.py)."""
    ax.text(1.0, 1.01, TAG, ha="right", va="bottom", transform=ax.transAxes, color=(0.6, 0.6, 0.6), fontsize=fontsize)


def title(ax, main, sub, label=True):
    """Title on the left (NOvA style), a grey provenance line under it, "NOvA Simulation" on the right."""
    pad = 18
    ax.set_title(main, loc="left", pad=pad)
    if label and not getattr(ax.figure, "_nova_labelled", False):   # once per figure
        ax.figure._nova_labelled = True
    else:
        label = False
    if label:   # the label carries "NOvA Simulation"; do not repeat it in the provenance line
        for pre in (f"{TAG}; ", f"{TAG}, ", TAG):
            if sub.startswith(pre):
                sub = sub[len(pre):]
                break
        ax._nova_label = ax.annotate(TAG, xy=(1.0, 1.0), xycoords="axes fraction", xytext=(0, pad), textcoords="offset points",
                                     ha="right", va="bottom", color=(0.6, 0.6, 0.6), fontsize="large")
    ax.text(0.0, 1.01, sub, transform=ax.transAxes, ha="left", va="bottom", fontsize=8, color=DARKGREY)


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


def _unclash_label(fig):
    """If a long title runs into the 'NOvA Simulation' label, lift the label one line above it."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in fig.axes:
        lab = getattr(ax, "_nova_label", None)
        if lab is None:
            continue
        tb, lb = ax._left_title.get_window_extent(r), lab.get_window_extent(r)   # set_title(loc="left")
        if tb.x1 > lb.x0 - 4 and tb.y1 > lb.y0 and lb.y1 > tb.y0:
            x, y = lab.xyann
            lab.xyann = (x, y + 1.2 * lab.get_fontsize())


def save(fig, path):
    _unclash_label(fig)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    return path
