"""Readers for the previous (v1, counting) analysis's SIMULATION outputs.

Only simulation dumps, their job logs and the flux spectra are read here. Per the blinding rule
(docs/v2_design.md §1), no v1 data dump containing signal-region events is ever opened.

Dump format (one line per selected event): calE  Etheta2  weight.
"""
import glob
import os
import re

import numpy as np

SCHOATE_DATA = "/exp/nova/data/users/schoate"
FBO = os.path.join(SCHOATE_DATA, "full_box_opening")
MMF = os.path.join(SCHOATE_DATA, "MagMomentFinal")
NOMINAL_DIR = os.path.join(FBO, "data_sim_plots", "final_sim_handscan")
DETSYST_DIR = os.path.join(MMF, "final_detsyst_handscan")
FLUX_FILE = os.path.join(MMF, "final_flux_syst", "Spectra_beamSyst_calEAxis.N_of_20.root")

# POT constants hard-coded in v1's normalise-and-plot scripts (workflow doc section 2.3)
POT_DATA_V1 = 2.42e21
POT_SAMPLE = {"nuone": 1.72094e24, "mec": 1.98803e24, "nd": 5.544973e21}
COMPONENT_SAMPLE = {"sig": "nuone", "ibkg": "nuone", "mbkg": "mec", "obkg": "nd"}

WINDOWS = {"full": (0.3, 5.0), "sr": (0.3, 1.43), "sb": (1.43, 5.0)}
V1_BIN_EDGES = np.array([0.3, 0.4, 0.5, 0.7, 1.0, 1.43, 2.0, 3.0, 5.0])


def _read(files):
    if not files:
        raise FileNotFoundError("no dump files")
    arrs = []
    for f in sorted(files):
        a = np.loadtxt(f, ndmin=2) if os.path.getsize(f) > 0 else np.empty((0, 3))
        if a.size and a.shape[1] != 3:
            raise ValueError(f"{f}: expected 3 columns, got {a.shape[1]}")
        arrs.append(a.reshape(-1, 3))
    a = np.concatenate(arrs)
    return {"calE": a[:, 0], "eth2": a[:, 1], "w": a[:, 2], "nfiles": len(files)}


def load_nominal(component):
    """component in sig, ibkg, mbkg, obkg. Weights NOT yet POT-scaled."""
    files = glob.glob(os.path.join(NOMINAL_DIR, f"newEnergy_output_{component}.*_of_20.txt"))
    d = _read(files)
    if d["nfiles"] != 20:
        raise RuntimeError(f"{component}: {d['nfiles']} files, expected 20")
    return d


def load_detsyst(sample, shift):
    """sample in nuone, mec, nd; shift in nominal, calibup, calibdown, ckvup, ckvdown, llup, lldown."""
    files = glob.glob(os.path.join(DETSYST_DIR, sample, f"{shift}_{sample}_handscan_syst.*_of_20.txt"))
    if not files:
        return None
    return _read(files)


_DEF_RE = re.compile(r"(?:matching|snapshot) '?(?:dataset_def_name_newest_snapshot )?(prod_\S+?|\S*filematch\S*?)'?(?: with stride| using|\.\.\.|$)")
_POT_RE = re.compile(r"Total POT before spill cuts:\s*([0-9.eE+-]+)")


def detsyst_pot(sample):
    """Sum, over the 20 job logs, of the POT CAFAna reports per dataset, in the order the macro
    loads them. Returns list of (definition, POT). The definition is the last one named before
    each POT line, or None if the log does not name it."""
    logs = sorted(glob.glob(os.path.join(DETSYST_DIR, sample, "*.log.txt")))
    totals = None
    for lg in logs:
        seq, last = [], None
        with open(lg, errors="replace") as fh:
            for line in fh:
                if "matching" in line or "snapshot" in line:
                    m = re.search(r"(prod_[A-Za-z0-9_.\-]+|[A-Za-z0-9_]*filematch[A-Za-z0-9_]*)", line)
                    if m:
                        last = m.group(1)
                m = _POT_RE.search(line)
                if m:
                    seq.append([last, float(m.group(1))])
                    last = None
        if totals is None:
            totals = seq
        else:
            if len(seq) != len(totals):
                raise RuntimeError(f"{lg}: {len(seq)} POT lines, expected {len(totals)}")
            for t, s in zip(totals, seq):
                t[1] += s[1]
                t[0] = t[0] or s[0]
    return [tuple(t) for t in (totals or [])], len(logs)


def in_window(e, lo, hi):
    return (e > lo) & (e <= hi)


def scaled_weights(d, sample, pot_data=POT_DATA_V1, pot_sample=None):
    return d["w"] * pot_data / (pot_sample if pot_sample is not None else POT_SAMPLE[sample])


def window_sums(e, w):
    out = {}
    for k, (lo, hi) in WINDOWS.items():
        m = in_window(e, lo, hi)
        out[k] = float(w[m].sum())
        out[k + "_err"] = float(np.sqrt((w[m] ** 2).sum()))
    return out


def binned(e, w, edges=V1_BIN_EDGES):
    """Bins (lo, hi] to match v1's 'EMIN < calE <= EMAX' convention."""
    idx = np.searchsorted(edges, e, side="left") - 1
    ok = (idx >= 0) & (idx < len(edges) - 1) & (e > edges[0])
    h = np.bincount(idx[ok], weights=w[ok], minlength=len(edges) - 1)
    h2 = np.bincount(idx[ok], weights=w[ok] ** 2, minlength=len(edges) - 1)
    return h, h2


# --------------------------------------------------------------------------------------------
# Detector-shift dumps
DETSYST_ORDER = ["nominal", "calibup", "calibdown", "ckvup", "ckvdown", "llup", "lldown"]
DETSYST_SAMPLE_OF = {"ibkg": "nuone", "mbkg": "mec", "obkg": "nd"}


def detsyst_scaled(component, pot_data=POT_DATA_V1):
    """Per shift: (calE, scaled weight) for one background component, or None if missing.

    Normalisation, as v1: ν-on-e overlay and MEC samples use the hand-set sample POT for every
    shift (CAFAna records a wrong POT for the overlay; the MEC filematch shifts share the nominal
    POT). The ND samples use the POT CAFAna reports per definition in the job logs (the shifted
    ND samples are batch2 only, about a third of nominal)."""
    sample = DETSYST_SAMPLE_OF[component]
    pots = None
    if sample == "nd":
        pots, nlogs = detsyst_pot("nd")
        if nlogs != 20 or len(pots) != len(DETSYST_ORDER):
            raise RuntimeError(f"nd: {nlogs} logs, {len(pots)} POT entries")
    out = {}
    for i, sh in enumerate(DETSYST_ORDER):
        d = load_detsyst(sample, sh)
        if d is None:
            out[sh] = None
            continue
        pot = pots[i][1] if pots else POT_SAMPLE[sample]
        out[sh] = (d["calE"], d["w"] * pot_data / pot)
    return out


# --------------------------------------------------------------------------------------------
# Flux principal-component spectra
FLUX_RUNS = {"final_flux_syst": os.path.join(MMF, "final_flux_syst"),
             "final_flux_lowEn": os.path.join(MMF, "final_flux_lowEn")}
N_PC = 8


def load_flux_spectra(run="final_flux_syst"):
    """Sum the 20 per-job CAFAna spectra. Returns (edges, {name: counts}). Names are
    '<comp>_nominal' and '<comp>_ppfx_hadp_beam_nd_pcNN=±1' for comp in ibkg, mbkg, obkg.
    There are no signal spectra in v1."""
    import uproot
    files = sorted(glob.glob(os.path.join(FLUX_RUNS[run], "Spectra_beamSyst_calEAxis.*_of_20.root")))
    if len(files) != 20:
        raise RuntimeError(f"{run}: {len(files)} files, expected 20")
    H, edges = {}, None
    for fn in files:
        with uproot.open(fn) as f:
            names = {k.split("/")[0].split(";")[0] for k in f.keys(recursive=True)}
            for n in names:
                h = f[n + "/hist"]
                H[n] = H.get(n, 0) + h.values()
                e = h.axis().edges()
                if edges is None:
                    edges = e
                elif not np.allclose(edges, e):
                    raise RuntimeError(f"{fn}: inconsistent binning for {n}")
    return edges, H


def flux_fraction(edges, H, comp, pc, sign):
    """Fractional change (var/nom - 1) per fine bin; 0 where the nominal bin is empty."""
    nom = H[f"{comp}_nominal"]
    var = H[f"{comp}_ppfx_hadp_beam_nd_pc{pc:02d}={'+' if sign > 0 else '-'}1"]
    with np.errstate(invalid="ignore", divide="ignore"):
        f = np.where(nom > 0, var / nom - 1.0, 0.0)
    return f


def event_flux_factor(calE, edges, frac):
    """Per-event fractional shift, looked up in the fine bin of the event's calE."""
    idx = np.clip(np.searchsorted(edges, calE, side="right") - 1, 0, len(frac) - 1)
    return frac[idx]
