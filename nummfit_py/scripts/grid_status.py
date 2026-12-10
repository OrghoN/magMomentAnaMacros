#!/usr/bin/env python3
"""Status of a grid round from the job logs alone (read-only, no ntuple reads): what happened to
each returned job, per sample. Complements step6_collect.py, which checks the ntuples.

Per job (latest log for job k of N), one class:
  ok        "MakeNtuple: done" with SpillPOT > 0
  empty     "MakeNtuple: done" with SpillPOT 0 from 0 spills: the job read no files (its file list
            was empty) yet looks successful
  pool      did not finish; dCache "Pool unavailable" while opening an input file
  crash     did not finish, other reason (first error line recorded)
  pending   no log yet (queued or running)

Usage: ../../.venv/bin/python -I scripts/grid_status.py [SAMPLE ...] [--md OUT.md]
"""
import argparse
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt  # noqa: E402

LOG_RE = re.compile(r"\.(\d+)_of_(\d+)\.log\.txt$")
SPILL_RE = re.compile(r"MakeNtuple: SpillPOT (\S+) from (\d+) spills")
WALL_RE = re.compile(r"^real\s+(\d+)m([\d.]+)s", re.M)


def classify(text):
    if "MakeNtuple: done" in text:
        m = SPILL_RE.search(text)
        if m and float(m.group(1)) == 0 and int(m.group(2)) == 0:
            return "empty", ""
        return "ok", ""
    if "Pool unavailable" in text:
        return "pool", ""
    for line in text.splitlines():
        if re.search(r"Error in <|\*\*\* Error|FATAL|Traceback|Killed|bad_alloc", line):
            return "crash", line.strip()[:160]
    return "crash", "no error line (killed or evicted?)"


def sample_status(sample, njobs):
    d = os.path.join(nt.SCRATCH_MC, sample)
    latest = {}
    for f in os.listdir(d) if os.path.isdir(d) else []:
        m = LOG_RE.search(f)
        if m and int(m.group(2)) == njobs:
            k = int(m.group(1))
            p = os.path.join(d, f)
            if k not in latest or os.path.getmtime(p) > os.path.getmtime(latest[k]):
                latest[k] = p
    cls, jobs, walls, example = Counter(), {}, [], {}
    for k, p in latest.items():
        with open(p, errors="replace") as fh:
            t = fh.read()
        c, why = classify(t)
        cls[c] += 1
        jobs.setdefault(c, []).append(k)
        if c in ("crash", "pool") and c not in example:
            example[c] = f"job {k}: {why or 'Pool unavailable'}"
        w = WALL_RE.search(t)
        if w and c == "ok":
            walls.append(60 * int(w.group(1)) + float(w.group(2)))
    cls["pending"] = njobs - len(latest)
    return cls, jobs, walls, example


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("samples", nargs="*")
    ap.add_argument("--md", default=None)
    a = ap.parse_args()
    snaps = nt.read_snapshots()
    names = a.samples or list(snaps)
    rows = ["| sample | jobs | ok | empty | pool | crash | pending | median wall of ok jobs |",
            "|---|---:|---:|---:|---:|---:|---:|---:|"]
    tot = Counter()
    notes = []
    for s in names:
        nj = snaps[s]["njobs"]
        c, jobs, walls, ex = sample_status(s, nj)
        tot.update(c)
        tot["jobs"] += nj
        med = f"{sorted(walls)[len(walls) // 2] / 60:.0f} min" if walls else ""
        rows.append(f"| {s} | {nj} | {c['ok']} | {c['empty']} | {c['pool']} | {c['crash']} | {c['pending']} | {med} |")
        for v in ex.values():
            notes.append(f"- {s}, {v}")
    rows.append(f"| **total** | {tot['jobs']} | {tot['ok']} | {tot['empty']} | {tot['pool']} | {tot['crash']} | {tot['pending']} | |")
    out = "\n".join(rows) + ("\n\nFirst failure per sample and class:\n" + "\n".join(notes) if notes else "") + "\n"
    print(out)
    if a.md:
        with open(a.md, "w") as f:
            f.write(out)


if __name__ == "__main__":
    main()
