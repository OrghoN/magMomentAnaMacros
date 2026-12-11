"""Fast tests of the grid-ntuple tools (no grid output needed)."""
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from nummfit import ntuple as nt, regions as rg  # noqa: E402

f32 = np.float32


def test_files_for_job_partition():
    for nfiles, njobs in [(14899, 250), (221976, 1000), (7, 3), (2, 5)]:
        per = [nt.files_for_job(k, nfiles, njobs) for k in range(1, njobs + 1)]
        assert sum(per) == nfiles and max(per) - min(per) <= 1


def test_parse_job_log():
    text = ("GLIDEIN_Site=Nebraska\nTotal POT before spill cuts: 1.49e+18\n"
            "MakeNtuple: SpillPOT 1.48e+18 from 59000 spills (300000 records passing the spill cuts)\n"
            "MakeNtuple: done, x.root\nreal\t21m3.5s\nJob 1.0@jobsub01.fnal.gov exited with code 0\n")
    j = nt.parse_job_log(text)
    assert j["exit"] == 0 and j["macro_done"] and j["site"] == "Nebraska"
    assert j["spills"] == 59000 and j["records"] == 300000 and abs(j["wall_s"] - 1263.5) < 1e-6
    assert nt.parse_job_log("Job 2.0@x exited with code 134\n")["exit"] == 134


def test_sidebands_never_blind_synthetic():
    """Python mirror of CheckRegionsDisjoint: a grid straddling every threshold, plus NaN/sentinels."""
    E = [0.29, 0.3, 0.31, 1.43, 1.435, 1.44, 1.4400001, 4.99, 5.0, 5.01, np.nan]
    TH = [-0.1, 0.0, 0.0049999, 0.005, 0.0050001, 0.0099, 0.01, 0.0101, 0.02, 0.021, 0.05, np.nan]
    FR = [0.5, 0.51, 0.8, 0.8000001, np.nan]
    I1 = [0.72, 0.73, 0.7300001, np.nan]
    I2 = [0.91, 0.92, 0.9200001, np.nan]
    pts = np.array(list(itertools.product(E, TH, TH, FR, I1, I2, [0.0, 0.016], [0.0, 10.0])), dtype=np.float32)
    d = {"shwCalE": pts[:, 0], "eth2Abs": pts[:, 1], "eth2Signed": pts[:, 2], "shwEFrac": pts[:, 3],
         "nuoneID": pts[:, 4], "epi0ID": pts[:, 5], "vtxE": pts[:, 6], "gap": pts[:, 7]}
    blind, reg = rg.regions(rg.guard_vars(d))
    for name, m in reg.items():
        assert not (m & blind).any(), name
    assert blind[np.isnan(pts).any(axis=1)].all()


def test_normalisation(tmp_path):
    for sample, s in [("overlay_nominal", dict(files_read=7449, snapshot_files=14899, spillpot_sum=1.0)),
                      ("nd_nominal", dict(files_read=10, snapshot_files=20, spillpot_sum=2.5e17))]:
        os.makedirs(tmp_path / sample)
        (tmp_path / sample / "summary.json").write_text(json.dumps(s))
    assert np.isclose(nt.pot_of("overlay_nominal", str(tmp_path)), nt.HANDSET_POT["overlay"] * 7449 / 14899)
    assert nt.pot_of("nd_nominal", str(tmp_path)) == 2.5e17           # ND: SpillPOT, never the hand-set value
    assert np.isclose(nt.scale("nd_nominal", str(tmp_path)), 2.42e21 / 2.5e17)


def test_binned_convention():
    h, _ = nt.binned(np.array([0.3, 0.30001, 0.4, 5.0, 5.0001]), np.ones(5), [0.3, 0.4, 5.0])
    assert h.tolist() == [2, 1]          # (lo, hi]: 0.3 and 5.0001 out, 0.4 in the first bin, 5.0 in the last


def test_load_streams_row_groups_like_read_table(tmp_path):
    """nt.load filters row group by row group (memory fix, implementation_log entry 49); it must
    return exactly what pq.read_table(filters=...) + a row mask returned, including empty groups."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    rng = np.random.default_rng(1)
    n = 5000
    t = pa.table({"shwCalE": rng.uniform(0, 6, n).astype(f32), "passV1Full": rng.integers(0, 2, n).astype(np.int16),
                  "categoryV1": np.r_[np.full(1000, 3), rng.integers(-1, 4, n - 1000)].astype(np.int32),
                  "isVtxCont": rng.integers(0, 2, n).astype(f32), "x": np.arange(n, dtype=np.int32)})
    d = tmp_path / "overlay_nominal"
    d.mkdir()
    pq.write_table(t, d / "events.parquet", row_group_size=700)      # first group has no category 1
    filt = [("passV1Full", ">", 0.5), ("shwCalE", ">", 0.3), ("shwCalE", "<=", 5.0)]
    got = nt.load("overlay_nominal", ["x", "shwCalE", "nope"], base=str(tmp_path), filters=filt,
                  row_mask=lambda g: nt.component_mask("sig", g), mask_columns=["categoryV1", "isVtxCont"])
    ref = pq.read_table(d / "events.parquet", filters=filt).to_pydict()
    keep = (np.array(ref["categoryV1"]) == 1) & (np.array(ref["isVtxCont"]) > 0.5)
    assert set(got) == {"x", "shwCalE"}
    assert np.array_equal(got["x"], np.array(ref["x"])[keep]) and got["x"].dtype == np.int32
    assert np.array_equal(got["shwCalE"], np.array(ref["shwCalE"], f32)[keep])
    allrows = nt.load("overlay_nominal", ["x"], base=str(tmp_path))
    assert np.array_equal(allrows["x"], np.arange(n))
