#!/usr/bin/env python3
"""Plan Step 6, part 1: collect one sample's grid output into the data area. MC only.

For sample S (as named in submit_ntuples_mc.sh and recorded in SNAPSHOTS.txt):
  1. inventory: for every job k = 1..N, the ntuple `ntuple_S.k_of_N.root` and its log
     `<jobid>.k_of_N.log.txt` (the newest log wins when a job was drained and rerun);
  2. per job: exit code 0, "MakeNtuple: done", the log's SpillPOT equals the ntuple's, the
     provenance says mode=mc and the right definition, the spill count matches;
  3. files read: job k reads files k-1, k-1+N, ... of the snapshot, so a good job contributes a
     known file count. Cross-check: the printed exposure / per-file exposure ~ that count;
  4. writes MERGED/S/events.parquet (rows with shwCalE > 0.3, all columns, + `job`), streaming
     one job file at a time, and MERGED/S/summary.json + summary.md (with --no-parquet on an already
     collected sample: summary_inventory.json/.md, so the collection's summary is kept);
  5. prints the job numbers to drain (missing or failed), for the --drain resubmission.

Exit code 0 = every job good and every snapshot file read; 2 = collected with gaps (the
normalisation uses only the files actually read, so the sample is usable but incomplete);
1 = nothing usable.

Usage: ../../.venv/bin/python -I scripts/step6_collect.py SAMPLE [--src DIR] [--out DIR]
           [--nfiles N --njobs N --defn DEF]   (override SNAPSHOTS.txt, e.g. for a dev sample)
"""
import argparse
import glob
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt  # noqa: E402

KEEP_EMIN = 0.3            # rows kept: shwCalE > 0.3 (the fit range and every sideband start there)
# CAFAna's exposure per input file, per sample family: overlay and ND 2.4986e16 (G1, test jobs: 2.4975-2.4986e16);
# MEC 2.713e20 (Stage 3b, 204 good jobs over 8 MEC samples: 2.690-2.733e20 per file). The check below allows half a
# file. A single ND value flagged every good MEC job (2026-12-10).
FILE_EXPOSURE = {"overlay": 2.4986e16, "nd": 2.4986e16, "mec": 2.713e20}


def job_index(path):
    m = re.search(r"\.(\d+)_of_(\d+)\.", os.path.basename(path))
    return (int(m.group(1)), int(m.group(2))) if m else (None, None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sample")
    ap.add_argument("--src")
    ap.add_argument("--out", default=nt.MERGED)
    ap.add_argument("--nfiles", type=int)
    ap.add_argument("--njobs", type=int)
    ap.add_argument("--defn")
    ap.add_argument("--no-parquet", action="store_true", help="inventory and checks only")
    ap.add_argument("--emin", type=float, default=KEEP_EMIN,
                    help="rows kept: shwCalE > EMIN (default 0.3; the ntuple skim holds > 0.2, for threshold studies "
                         "into a separate --out)")
    a = ap.parse_args()
    import pyarrow as pa
    import pyarrow.parquet as pq
    import uproot

    src = a.src or os.path.join(nt.SCRATCH_MC, a.sample)
    snap = nt.read_snapshots().get(a.sample, {})
    nfiles = a.nfiles or snap.get("nfiles")
    njobs = a.njobs or snap.get("njobs")
    defn = a.defn or snap.get("defn")
    if not (nfiles and njobs and defn):
        sys.exit(f"{a.sample}: not in {nt.SNAPSHOTS}; give --nfiles --njobs --defn")

    roots = {job_index(p)[0]: p for p in glob.glob(os.path.join(src, f"ntuple_{a.sample}.*_of_{njobs}.root"))}
    logs = {}
    for p in sorted(glob.glob(os.path.join(src, f"*.*_of_{njobs}.log.txt")), key=os.path.getmtime):
        logs[job_index(p)[0]] = p                      # newest log per job wins (drain reruns)
    if njobs == 1 and not roots:                       # a single-job (test) directory has no suffix
        roots = {1: p for p in glob.glob(os.path.join(src, f"ntuple_{a.sample}.root"))}
        logs = {1: p for p in glob.glob(os.path.join(src, "*.log.txt"))}

    jobs, bad = {}, {}
    outdir = os.path.join(a.out, a.sample)
    os.makedirs(outdir, exist_ok=True)
    tmp = os.path.join(outdir, "events.parquet.tmp")
    writer, schema, nrows = None, None, 0
    t0 = time.time()
    for k in range(1, njobs + 1):
        j = {"files_expected": nt.files_for_job(k, nfiles, njobs), "root": roots.get(k), "log": logs.get(k)}
        why = []
        if j["log"]:
            j.update(nt.parse_job_log(open(j["log"], errors="replace").read()))
            if j["exit"] != 0:
                why.append(f"exit {j['exit']}")
            if not j["macro_done"]:
                why.append("macro did not finish")
            if j.get("fail"):
                why.append(nt.FAIL_TEXT[j["fail"]])
            # which files the job read: job k must run with --stride NJOBS --offset k-1. A drain resubmits
            # with jobsub -N = number drained; a wrong mapping would read another job's files with the
            # same file count, which no other check sees (2026-12-10, before the Stage 3b drains)
            if j.get("offset") is None:
                why.append("no cafe --stride/--offset line in the log")
            elif (j["stride"], j["offset"]) != (njobs, k - 1):
                why.append(f"read the files of another job: --stride {j['stride']} --offset {j['offset']}, expected {njobs} / {k - 1}")
        else:
            why.append("no log")
        if not j["root"]:
            why.append("no ntuple")
        else:
            try:
                f = uproot.open(j["root"])
                j["spillpot_root"] = float(f["SpillPOT"].values().sum())
                prov = f["provenance"].member("fTitle")
                j["n_rows"] = int(f["events"].num_entries)
                if "mode=mc" not in prov or f"input={defn}" not in prov:
                    why.append(f"provenance: {prov[:120]}")
                m = re.search(r"spillpot_spills=(\d+)", prov)
                if m and j.get("spills") is not None and int(m.group(1)) != j["spills"]:
                    why.append("spill count log != provenance")
                if j.get("spillpot") is not None and abs(j["spillpot_root"] - j["spillpot"]) > 1e-5 * max(j["spillpot"], 1):
                    why.append("SpillPOT log != ntuple")
            except Exception as e:  # unreadable or truncated copy-back
                why.append(f"unreadable: {type(e).__name__}: {e}")
        if j.get("exposure"):
            j["files_from_exposure"] = j["exposure"] / FILE_EXPOSURE[nt.family(a.sample)]
            if abs(j["files_from_exposure"] - j["files_expected"]) > 0.5:
                why.append(f"exposure says {j['files_from_exposure']:.2f} files, stride says {j['files_expected']}")
        # a job whose file list came back empty (CVMFS dataset cache unreadable, SAM query failed)
        # still prints "MakeNtuple: done" and exits 0, with zero POT: it read nothing (2026-12-10)
        if j.get("macro_done") and not j.get("spills") and not j.get("spillpot") and not j.get("exposure"):
            why.append("read no files (empty file list on the worker)")
        j["ok"] = not why
        if why:
            bad[k] = why
        elif not a.no_parquet:
            for chunk in uproot.open(j["root"])["events"].iterate(library="np", step_size="100 MB"):
                keep = chunk["shwCalE"] > a.emin
                cols = {c: v[keep] for c, v in chunk.items()}
                cols["job"] = np.full(int(keep.sum()), k, dtype=np.int16)
                tb = pa.table(cols)
                if writer is None:
                    schema = tb.schema
                    writer = pq.ParquetWriter(tmp, schema, compression="zstd")
                writer.write_table(tb.cast(schema))
                nrows += tb.num_rows
        jobs[k] = j
        if k % 50 == 0:
            print(f"  {k}/{njobs} jobs, {nrows} rows kept, {time.time() - t0:.0f} s", flush=True)
    if writer is not None:
        writer.close()
        os.replace(tmp, os.path.join(outdir, "events.parquet"))

    good = [k for k, j in jobs.items() if j["ok"]]
    walls = [j["wall_s"] for j in jobs.values() if j.get("wall_s")]
    sites = {}
    for j in jobs.values():
        if j.get("site"):
            sites[j["site"]] = sites.get(j["site"], 0) + 1
    s = {
        "sample": a.sample, "definition": defn, "snapshot_files": nfiles, "njobs": njobs, "src": src,
        "jobs_good": len(good), "jobs_bad": {str(k): v for k, v in sorted(bad.items())},
        "drain": sorted(bad), "files_read": int(sum(jobs[k]["files_expected"] for k in good)),
        "spillpot_sum": float(sum(jobs[k]["spillpot_root"] for k in good)),
        "spills_sum": int(sum(jobs[k].get("spills") or 0 for k in good)),
        "records_sum": int(sum(jobs[k].get("records") or 0 for k in good)),
        "exposure_sum": float(sum(jobs[k].get("exposure") or 0 for k in good)),
        "rows_total": int(sum(jobs[k].get("n_rows", 0) for k in good)), "rows_kept": int(nrows),
        "keep": f"shwCalE > {a.emin}", "sites": sites,
        "wall_s": {"min": min(walls), "median": float(np.median(walls)), "max": max(walls)} if walls else None,
        "collected_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "jobs": {str(k): {kk: v for kk, v in j.items() if kk not in ("root", "log")} | {"root": os.path.basename(j["root"] or ""), "log": os.path.basename(j["log"] or "")}
                 for k, j in jobs.items()},
    }
    s["complete"] = s["files_read"] == nfiles and not bad
    # SpillPOT / exposure per good job (recorded, not a pass/fail). The spill cuts reject part of the
    # exposure: about 2 % on the overlay (0-10 % per job, the pilot), about 76 % on MEC (entry 18).
    # The events are after the spill cuts too, so SpillPOT is the right ND normalisation; v1 used the
    # exposure BEFORE the spill cuts for ND, and step6_g3a.py compares ND both ways with this ratio.
    rat = np.array([jobs[k]["spillpot_root"] / jobs[k]["exposure"] for k in good if jobs[k].get("exposure")])
    if len(rat):
        s["pot_check"] = {"ratio_overall": s["spillpot_sum"] / s["exposure_sum"], "ratio_min": float(rat.min()),
                          "ratio_max": float(rat.max()), "ratio_rel_spread": float(rat.std() / rat.mean()),
                          "note": "SpillPOT / exposure before spill cuts; informational"}
    if s["files_read"]:
        s["spillpot_per_file"] = s["spillpot_sum"] / s["files_read"]
        s["exposure_per_file"] = s["exposure_sum"] / s["files_read"]
    # an inventory (--no-parquet) of a sample that is already collected must not overwrite the summary of
    # that collection (rows_kept etc.): it goes to summary_inventory.* instead (2026-12-10)
    stem = "summary_inventory" if a.no_parquet and os.path.exists(os.path.join(outdir, "events.parquet")) else "summary"
    with open(os.path.join(outdir, f"{stem}.json"), "w") as f:
        json.dump(s, f, indent=1)

    L = [f"# {a.sample}: collected grid output\n",
         f"Generated by `scripts/step6_collect.py` at {s['collected_at']}. Source `{src}`.\n",
         "| | |\n|---|---|",
         f"| definition | `{defn}` |",
         f"| jobs good / submitted | {len(good)} / {njobs} |",
         f"| snapshot files read | {s['files_read']} / {nfiles} |",
         f"| exposure (CAFAna, before spill cuts) | {s['exposure_sum']:.5g} POT |",
         f"| SpillPOT (once per spill, after spill cuts) | {s['spillpot_sum']:.5g} POT, {s['spills_sum']} spills |",
         f"| rows | {s['rows_total']} in the ntuples, {nrows} kept ({s['keep']}) |",
         f"| sites | {', '.join(f'{k} {v}' for k, v in sorted(sites.items()))} |",
         f"| wall time per job | {s['wall_s']['min']:.0f} / {s['wall_s']['median']:.0f} / {s['wall_s']['max']:.0f} s (min / median / max) |" if walls else "| wall time | n/a |",
         (f"| SpillPOT / exposure | {s['pot_check']['ratio_overall']:.5f} overall, {s['pot_check']['ratio_min']:.5f}–{s['pot_check']['ratio_max']:.5f} per job; "
          f"(spread {100 * s['pot_check']['ratio_rel_spread']:.1f} %) |") if "pot_check" in s else "",
         f"| POT used for normalisation | {nt.pot_of(a.sample, a.out) if good else float('nan'):.5g} |" if good and not a.no_parquet else "",
         ""]
    if bad:
        L.append(f"**{len(bad)} jobs to drain:** {','.join(str(k) for k in sorted(bad))}\n")
        for k in sorted(bad)[:40]:
            L.append(f"- job {k}: {'; '.join(bad[k])}")
    else:
        L.append("All jobs good.")
    with open(os.path.join(outdir, f"{stem}.md"), "w") as f:
        f.write("\n".join(x for x in L if x is not None) + "\n")
    print("\n".join(L))
    print(f"done in {time.time() - t0:.0f} s")
    if not good:
        return 1
    return 0 if s["complete"] else 2


if __name__ == "__main__":
    sys.exit(main())
