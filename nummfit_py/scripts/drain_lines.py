#!/usr/bin/env python3
"""Drain command lines from the collector's lists (summary.json "drain", written by step6_collect.py).
Prints one `submit_ntuples_mc.sh drain <sample> <jobs...>` line per sample, for the user to run on the
AL9 host (grid actions are the user's). Read-only.

  --first N      only the first N jobs of each sample (a canary)
  --skip-first N leave out the first N (the rest after a canary)
  --check-queue FILE  refuse samples with jobs still in the queue (FILE: "sample k status" lines)

Usage: ../../.venv/bin/python -I scripts/drain_lines.py SAMPLE [SAMPLE ...] [--first N | --skip-first N]
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt  # noqa: E402

SCRIPT = "$TNE/magMomentAnaMacros/nummfit_testrel/scripts/submit_ntuples_mc.sh"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("samples", nargs="+")
    ap.add_argument("--base", default=nt.MERGED)
    ap.add_argument("--first", type=int)
    ap.add_argument("--skip-first", type=int, default=0)
    ap.add_argument("--check-queue")
    a = ap.parse_args()
    queued = set()
    if a.check_queue:
        queued = {l.split()[0] for l in open(a.check_queue) if l.strip()}
    total = 0
    for s in a.samples:
        if s in queued:
            sys.exit(f"{s}: jobs still in the queue; wait, then rerun step6_collect.py {s} --no-parquet")
        cands = [os.path.join(a.base, s, f) for f in ("summary_inventory.json", "summary.json")]
        p = max((c for c in cands if os.path.exists(c)), key=os.path.getmtime)   # the newest inventory
        j = json.load(open(p))
        jobs = sorted(int(k) for k in j["drain"])
        jobs = jobs[a.skip_first:]
        if a.first is not None:
            jobs = jobs[:a.first]
        if not jobs:
            print(f"# {s}: nothing to drain")
            continue
        total += len(jobs)
        print(f"# {s}: {len(jobs)} jobs (collector run {j['collected_at']}; {j['jobs_good']} good of {j['njobs']})")
        print(f"bash {SCRIPT} drain {s} {' '.join(map(str, jobs))}")
    print(f"# total: {total} jobs")


if __name__ == "__main__":
    main()
