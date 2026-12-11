"""MakeNtuple grid outputs: sample registry, collected (merged) samples, POT normalisation, and
the analysis components. MC only.

Layout (written by scripts/step6_collect.py):
  SCRATCH_MC/<sample>/ntuple_<sample>.<k>_of_<N>.root, <jobid>.<k>_of_<N>.log.txt   (grid output)
  MERGED/<sample>/events.parquet   rows with shwCalE > 0.3, all ntuple columns, plus `job`
  MERGED/<sample>/summary.json     job inventory, files read, SpillPOT, exposure, checks

Normalisation (as v1, docs/v1_analysis.md §10; docs/v2_design.md §5):
  * overlay and MEC samples: v1's hand-set POT for the whole sample, times the fraction of the
    snapshot's files that were read (CAFAna's POT is wrong for the overlay; the MEC shifts share
    the nominal POT);
  * ND samples: the summed SpillPOT (POT once per spill; never TotalPOT, which is per slice).
"""
import json
import os
import re

import numpy as np

from . import v1ref

USER = os.environ.get("USER", "oneogi")
SCRATCH_MC = f"/pnfs/nova/scratch/users/{USER}/nummfit/mc"
# the submission record lives in the data area, not on /pnfs: dCache files are write-once, so
# appends there are lost (submit_ntuples_mc.sh writes it)
SNAPSHOTS = f"/exp/nova/data/users/{USER}/nummfit/grid_logs/SNAPSHOTS.txt"
MERGED = f"/exp/nova/data/users/{USER}/nummfit/mc"
POT_TARGET = v1ref.POT_DATA_V1     # 2.42e21, v1's full exposure: every plot and table is scaled to it

# component -> (sample family, categoryV1 condition, weight). Same as G1b (scripts/g1b_compare.py).
COMPONENTS = {
    "sig":  dict(family="overlay", label=r"Signal, $\mu_\nu = 10^{-9}\,\mu_B$"),
    "ibkg": dict(family="overlay", label=r"SM $\nu$-on-$e$"),
    "mbkg": dict(family="mec", label=r"$\nu_e$CC MEC"),
    "obkg": dict(family="nd", label="Other"),
}
BKG = ["ibkg", "mbkg", "obkg"]
HANDSET_POT = {"overlay": v1ref.POT_SAMPLE["nuone"], "mec": v1ref.POT_SAMPLE["mec"]}

# detector shifts per family, as named in submit_ntuples_mc.sh. Pairs (up, down); one-sided lists.
SHIFT_PAIRS = {
    "overlay": {"calib": ("calibup", "calibdown"), "ckv": ("ckvup", "ckvdown"), "ll": ("lightlevelup", "lightleveldown")},
    "nd": {"calib": ("calibup", "calibdown"), "ckv": ("ckvup", "ckvdown"), "ll": ("lightlevelup", "lightleveldown")},
    "mec": {"calib": ("calibup", "calibdown"), "ckv": ("ckvup", "ckvdown"), "ll": ("llup", "lldown")},
}
SHIFT_ONESIDED = {"overlay": [], "nd": ["calibshape", "detectorageing"], "mec": ["calibshape", "aging"]}

# the columns analysis scripts normally need (parquet reads are column-projected)
BASE_COLUMNS = ["job", "shwCalE", "N0", "eth2Abs", "eth2Signed", "shwEFrac", "vtxE", "gap", "nuoneID", "epi0ID",
                "passV1Presel", "passV1FidKal", "passV1Fid", "passV1Cont", "passV1Single", "passV1CNN",
                "passV1Eth2", "passV1Full", "categoryV1", "isVtxCont", "trueElecE_v1", "trueNuE",
                "wPPFX", "wRadCorr", "wNuMM", "wXSecGenie", "mode", "nuPdg", "isCC"]
PC_COLUMNS = [f"rPC{i}{s}" for i in range(8) for s in ("up", "dn")]


def family(sample):
    return sample.split("_", 1)[0]


def read_snapshots(path=SNAPSHOTS):
    """{sample: dict(defn, nfiles, njobs, submitted[, cluster])}; the last line for a sample wins; # lines are comments."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        p = line.split()
        if line.startswith("#") or len(p) < 5:
            continue
        rec = dict(defn=p[1], nfiles=int(p[2].split("=")[1]), njobs=int(p[3].split("=")[1]), submitted=p[4])
        for kv in p[5:]:
            if kv.startswith("cluster="):
                rec["cluster"] = kv.split("=", 1)[1]
        out[p[0]] = rec
    return out


def files_for_job(k, nfiles, njobs):
    """cafe -ss --stride njobs --offset k-1 reads snapshot files k-1, k-1+njobs, ... (job k is 1-based)."""
    return len(range(k - 1, nfiles, njobs))


def sample_dir(sample, base=MERGED):
    return os.path.join(base, sample)


def available(sample, base=MERGED):
    d = sample_dir(sample, base)
    return os.path.exists(os.path.join(d, "events.parquet")) and os.path.exists(os.path.join(d, "summary.json"))


def summary(sample, base=MERGED):
    with open(os.path.join(sample_dir(sample, base), "summary.json")) as f:
        return json.load(f)


def pot_of(sample, base=MERGED):
    """The POT the collected events correspond to, following v1's normalisation rules."""
    s = summary(sample, base)
    fam = family(sample)
    if fam in HANDSET_POT:
        return HANDSET_POT[fam] * s["files_read"] / s["snapshot_files"]
    return s["spillpot_sum"]


def scale(sample, base=MERGED, pot_target=POT_TARGET):
    return pot_target / pot_of(sample, base)


def load(sample, columns=None, base=MERGED, filters=None):
    """Events of a collected sample as {column: np.ndarray}; `columns` None = BASE_COLUMNS + PCs."""
    import pyarrow.parquet as pq
    cols = columns or (BASE_COLUMNS + PC_COLUMNS)
    path = os.path.join(sample_dir(sample, base), "events.parquet")
    have = set(pq.ParquetFile(path).schema_arrow.names)
    t = pq.read_table(path, columns=[c for c in cols if c in have], filters=filters)
    return {c: t.column(c).to_numpy() for c in t.column_names}


def component_mask_weight(comp, d):
    """Row mask and raw (un-normalised) weight of a component, as G1b."""
    cat = d["categoryV1"]
    if comp == "ibkg":
        return cat == 1, d["wPPFX"] * d["wRadCorr"]
    if comp == "sig":
        return (cat == 1) & (d["isVtxCont"] > 0.5), d["wPPFX"] * d["wNuMM"]
    if comp == "mbkg":
        return cat == 2, d["wPPFX"] * d["wXSecGenie"]
    if comp == "obkg":
        return cat == 3, d["wPPFX"] * d["wXSecGenie"]
    raise KeyError(comp)


CATEGORY = {"sig": 1, "ibkg": 1, "mbkg": 2, "obkg": 3}


def component(comp, shift="nominal", columns=None, base=MERGED, filters=None):
    """Rows of one component in one sample (nominal or a detector shift), with `w` POT-scaled to
    POT_TARGET. Returns None if the sample has not been collected. Rows are filtered on
    categoryV1 at read time (and on `filters`, pyarrow syntax), so only the component is in memory.
    Shifted overlay/MEC samples use the nominal hand-set POT (as v1); shifted ND their SpillPOT."""
    fam = COMPONENTS[comp]["family"]
    sample = f"{fam}_{shift}"
    if not available(sample, base):
        return None
    cols = list(dict.fromkeys((columns or (BASE_COLUMNS + PC_COLUMNS)) + ["categoryV1", "isVtxCont", "wPPFX", "wRadCorr", "wNuMM", "wXSecGenie"]))
    d = load(sample, cols, base, filters=[("categoryV1", "==", CATEGORY[comp])] + list(filters or []))
    m, w = component_mask_weight(comp, d)
    out = {k: v[m] for k, v in d.items()}
    out["w"] = (w[m] * scale(sample, base)).astype(np.float64)
    out["_sample"] = sample
    return out


def xsec_columns(sample, base=MERGED):
    import pyarrow.parquet as pq
    names = pq.ParquetFile(os.path.join(sample_dir(sample, base), "events.parquet")).schema_arrow.names
    return [c for c in names if c.startswith("rXS_")]


def available_components(base=MERGED, shift="nominal"):
    return [c for c in COMPONENTS if available(f"{COMPONENTS[c]['family']}_{shift}", base)]


_LOG_RE = {
    "exit": re.compile(r"^Job \S+ exited with code (-?\d+)", re.M),
    "exposure": re.compile(r"Total POT before spill cuts:\s*([0-9.eE+-]+)"),
    "spillpot": re.compile(r"MakeNtuple: SpillPOT ([0-9.eE+-]+) from (\d+) spills \((\d+) records"),
    "real": re.compile(r"^real\s+(\d+)m([0-9.]+)s", re.M),
    "site": re.compile(r"^GLIDEIN_Site=(\S+)", re.M),
    "done": re.compile(r"MakeNtuple: done"),
    "stride": re.compile(r"cafe -bq .*?--stride (\d+) --offset (\d+)"),
}

# Known failure signatures in a job log -> class (log entry 46, 2026-12-11). Checked in this order.
#   sam_nofiles: the worker's SAM lookup of the snapshot returned nothing; transient (the same
#                command one offset further got its files), so the job is simply drained again;
#   offline:     an input file is on tape and not staged ([3010] File not online); drains cannot fix it.
FAIL_SIGNATURES = (
    ("sam_nofiles", re.compile(r"Can't find any files matching")),
    ("offline", re.compile(r"File not online")),
)
FAIL_TEXT = {"sam_nofiles": "SAM lookup on the worker returned no files (transient)",
             "offline": "an input file is on tape, not online (needs a prestage)"}


def fail_class(text):
    """The failure class of a job log (FAIL_SIGNATURES), or None."""
    for name, rx in FAIL_SIGNATURES:
        if rx.search(text):
            return name
    return None


def parse_job_log(text):
    """Facts from a cafe_grid_script.sh log (the log of one job)."""
    g = lambda k: _LOG_RE[k].search(text)
    out = {"exit": None, "exposure": None, "spillpot": None, "spills": None, "records": None,
           "wall_s": None, "site": None, "macro_done": bool(g("done")), "stride": None, "offset": None,
           "fail": fail_class(text)}
    m = g("exit")
    if m:
        out["exit"] = int(m.group(1))
    m = g("exposure")
    if m:
        out["exposure"] = float(m.group(1))
    m = g("spillpot")
    if m:
        out["spillpot"], out["spills"], out["records"] = float(m.group(1)), int(m.group(2)), int(m.group(3))
    m = g("real")
    if m:
        out["wall_s"] = 60 * int(m.group(1)) + float(m.group(2))
    m = g("site")
    if m:
        out["site"] = m.group(1)
    m = g("stride")
    if m:
        out["stride"], out["offset"] = int(m.group(1)), int(m.group(2))
    return out


def binned(x, w, edges):
    """Weighted histogram, (lo, hi] bins as v1. Returns (sum w, sum w^2)."""
    return v1ref.binned(np.asarray(x, float), np.asarray(w, float), np.asarray(edges, float))
