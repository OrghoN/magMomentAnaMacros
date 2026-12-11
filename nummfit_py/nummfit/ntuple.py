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


_OPS = {"==": np.equal, "!=": np.not_equal, "<": np.less, "<=": np.less_equal, ">": np.greater, ">=": np.greater_equal}


def load(sample, columns=None, base=MERGED, filters=None, row_mask=None, mask_columns=()):
    """Events of a collected sample as {column: np.ndarray}; `columns` None = BASE_COLUMNS + PCs.

    filters: [(column, op, value), ...], ANDed, op one of _OPS (the pyarrow tuple syntax).
    row_mask: optional fn({column: array}) -> bool array over `mask_columns`, ANDed with filters.

    Streams the file one row group at a time: pass 1 reads only the filter/mask columns and counts
    the kept rows, pass 2 fills preallocated arrays. Peak memory is the result plus one row group.
    (pq.read_table(filters=...) decodes every row of every column first: a 0.5 GB component peaked
    at 2.7 GB RSS, and plots_mc.py was OOM-killed on the shared GPVM; implementation_log entry 49.)"""
    import pyarrow.parquet as pq
    path = os.path.join(sample_dir(sample, base), "events.parquet")
    pf = pq.ParquetFile(path)
    schema = pf.schema_arrow
    cols = [c for c in dict.fromkeys(columns or (BASE_COLUMNS + PC_COLUMNS)) if c in schema.names]
    filters = list(filters or [])
    for c, op, _ in filters:
        if op not in _OPS:
            raise ValueError(f"filter op {op!r} not supported (use one of {sorted(_OPS)})")
        if c not in schema.names:
            raise KeyError(f"filter column {c!r} not in {path}")
    sel_cols = list(dict.fromkeys([f[0] for f in filters] + list(mask_columns)))
    masks = []
    for i in range(pf.num_row_groups):
        if not sel_cols:
            masks.append(None)
            continue
        g = pf.read_row_group(i, columns=sel_cols)
        g = {c: g.column(c).to_numpy() for c in sel_cols}
        m = np.ones(len(g[sel_cols[0]]), bool)
        for c, op, v in filters:
            m &= _OPS[op](g[c], v)
        if row_mask is not None:
            m &= np.asarray(row_mask(g), bool)
        masks.append(m)
    n = sum(pf.metadata.row_group(i).num_rows if m is None else int(m.sum()) for i, m in enumerate(masks))
    out = {c: np.empty(n, dtype=schema.field(c).type.to_pandas_dtype()) for c in cols}
    pos = 0
    for i, m in enumerate(masks):
        k = pf.metadata.row_group(i).num_rows if m is None else int(m.sum())
        if k == 0 or not cols:
            continue
        g = pf.read_row_group(i, columns=cols)
        for c in cols:
            a = g.column(c).to_numpy()
            out[c][pos:pos + k] = a if m is None else a[m]
        pos += k
    return out


def component_mask(comp, d):
    """Row mask of a component, as G1b (needs categoryV1, isVtxCont)."""
    cat = d["categoryV1"]
    if comp == "sig":
        return (cat == 1) & (d["isVtxCont"] > 0.5)
    return cat == CATEGORY[comp]


def component_weight(comp, d):
    """Raw (un-normalised) weight of a component's rows, as G1b."""
    if comp == "ibkg":
        return d["wPPFX"] * d["wRadCorr"]
    if comp == "sig":
        return d["wPPFX"] * d["wNuMM"]
    if comp in ("mbkg", "obkg"):
        return d["wPPFX"] * d["wXSecGenie"]
    raise KeyError(comp)


def component_mask_weight(comp, d):
    """Row mask and raw (un-normalised) weight of a component, as G1b."""
    return component_mask(comp, d), component_weight(comp, d)


CATEGORY = {"sig": 1, "ibkg": 1, "mbkg": 2, "obkg": 3}


def component(comp, shift="nominal", columns=None, base=MERGED, filters=None):
    """Rows of one component in one sample (nominal or a detector shift), with `w` POT-scaled to
    POT_TARGET. Returns None if the sample has not been collected. Rows are filtered on
    categoryV1 (and isVtxCont for the signal) and on `filters` while streaming (see load()), so only
    the component is ever in memory.
    Shifted overlay/MEC samples use the nominal hand-set POT (as v1); shifted ND their SpillPOT."""
    fam = COMPONENTS[comp]["family"]
    sample = f"{fam}_{shift}"
    if not available(sample, base):
        return None
    cols = list(dict.fromkeys((columns or (BASE_COLUMNS + PC_COLUMNS)) + ["categoryV1", "isVtxCont", "wPPFX", "wRadCorr", "wNuMM", "wXSecGenie"]))
    out = load(sample, cols, base, filters=filters, row_mask=lambda g: component_mask(comp, g),
               mask_columns=["categoryV1", "isVtxCont"])
    out["w"] = (component_weight(comp, out) * scale(sample, base)).astype(np.float64)
    out["_sample"] = sample
    return out


def memory_guard(default_gb=4.0):
    """Cap this process's address space (RLIMIT_AS) so that running out of memory raises
    MemoryError in the script instead of the kernel OOM-killing the GPVM session it runs in
    (plots_mc.py did this three times on 2026-12-11; implementation_log entry 49).
    NUMMFIT_MEM_GB overrides the cap (0 = no cap). Also switches pyarrow to the system allocator,
    whose reservations count honestly against the cap. Call first thing in main()."""
    import resource
    gb = float(os.environ.get("NUMMFIT_MEM_GB", default_gb))
    try:
        import pyarrow as pa
        pa.set_memory_pool(pa.system_memory_pool())
    except ImportError:
        pass
    if gb <= 0:
        return None
    lim = int(gb * (1 << 30))
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    if hard != resource.RLIM_INFINITY:
        lim = min(lim, hard)
    resource.setrlimit(resource.RLIMIT_AS, (lim, hard))
    return lim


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
