#!/usr/bin/env python3
"""Feldman-Cousins expected limit on mu (10^-9 mu_B) for the 8-bin shape fit (nummfit/fc.py;
systematics_and_errors.md section 4.3). MC only: the reference data set is Asimov (n = B).

Inputs: results/step8/fc_inputs_<est>.json, written by step8_fit.py (the profile likelihood's exact
inputs), so this runs anywhere the package and numpy/scipy are (GPVM, EAF, grid) without ntuples.

Parts (each writes into OUT/fc_<est>/):
  tc     critical values t_c(s) on the s grid, one JSON per grid point; --chunk K/N does every N-th
         point starting at K (for parallel jobs); --workers runs points in parallel processes
  bands  needs all t_c: the Asimov FC limit, the median and 68/95 % bands from background-only toys,
         and the coverage at three true s (nuisances as assumed, and thrown off-nominal); writes
         fc_<est>.json and fc_<est>.md
  all    tc then bands

Presets: --preset quick (GPVM validation, about 2 CPU-minutes; t_c to +-0.3, so its limits are
for checking the machinery, not for quoting) or full (30 points x 5000 toys, t_c to +-0.07; 1000 band
toys, 500 coverage toys: about 35-40 CPU-minutes per estimator measured, so EAF or grid, not the
shared GPVM; --chunk K/N splits it into N jobs).
Any count can be overridden. Seeds are fixed per grid point, so chunks reproduce a single run.

Usage: ../../.venv/bin/python -I scripts/fc_limit.py --est shwCalE --preset quick [--part all]
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import fc  # noqa: E402

PRESETS = {"quick": dict(npoints=15, ntoys_tc=300, ntoys_bands=200, ntoys_cov=300),
           "full": dict(npoints=30, ntoys_tc=5000, ntoys_bands=1000, ntoys_cov=500)}


def load(path):
    with open(path) as f:
        z = json.load(f)
    m = fc.Model(z["S"], z["B"], z["U"], z["D"], z["mc_var"])
    return m, {"profile_clsb": float(z["profile_clsb"]), "profile_cls": float(z["profile_cls"]),
               "names": z["names"], "sources": z.get("sources", {})}


def grid_of(meta, npoints, s_max):
    s_max = s_max or 3.5 * meta["profile_cls"] ** 2      # covers the +2 sigma band of the toys' limits (2.5x left 2 % open)
    return np.linspace(0.0, s_max, npoints)


def one_point(args):
    path, i, s, ntoys, seed, mode = args
    m, _ = load(path)
    t0 = time.process_time()
    r = fc.critical_value(m, s, ntoys, seed=seed + 1000 * i, mode=mode)
    r["index"] = i
    r["cpu_s"] = time.process_time() - t0
    return r


def part_tc(a, path, grid, outdir):
    k, n = (int(x) for x in a.chunk.split("/"))
    todo = [(path, i, float(s), a.ntoys_tc, a.seed, a.mode) for i, s in enumerate(grid) if i % n == k]
    if a.workers > 1:
        from multiprocessing import Pool
        with Pool(a.workers) as pool:
            res = pool.map(one_point, todo)
    else:
        res = [one_point(t) for t in todo]
    for r in res:
        with open(os.path.join(outdir, f"tc_{r['index']:03d}.json"), "w") as f:
            json.dump(r, f)
        print(f"  s={r['s']:.4f} t_c={r['tc']:.3f} [{r['tc_lo']:.3f}, {r['tc_hi']:.3f}] "
              f"ŝ=0 fraction {r['frac_zero']:.2f}  {r['cpu_s']:.0f} s CPU")


def part_bands(a, m, meta, grid, outdir):
    files = sorted(glob.glob(os.path.join(outdir, "tc_*.json")))
    tcs = [json.load(open(f)) for f in files]
    tcs = [t for t in tcs if t["ntoys"] == a.ntoys_tc and t["mode"] == a.mode]
    if len(tcs) != len(grid):
        sys.exit(f"bands: {len(tcs)} of {len(grid)} critical values with these settings in {outdir}; run --part tc first")
    tcs.sort(key=lambda t: t["s"])
    if not np.allclose([t["s"] for t in tcs], grid):
        sys.exit("bands: the critical values were computed on another grid")
    t_c = np.array([t["tc"] for t in tcs])
    t0 = time.process_time()
    exp = fc.expected(m, grid, t_c, a.ntoys_bands, seed=a.seed + 7, mode=a.mode)
    # coverage: three true s on the grid (0, near the CLs+b limit, near 2x), with independent seeds;
    # 'nominal' = nuisances as assumed; 'off' = generated at nuisances thrown once from N(0, 1)
    s_cov = [grid[0], grid[np.argmin(abs(grid - meta["profile_clsb"] ** 2))], grid[np.argmin(abs(grid - 2 * meta["profile_clsb"] ** 2))]]
    rng = np.random.default_rng(a.seed + 11)
    p_off = np.concatenate([rng.standard_normal(m.nk), np.sqrt(m.var_g) * rng.standard_normal(m.ng)])
    cov = {"nominal": [fc.coverage(m, grid, t_c, s, a.ntoys_cov, seed=a.seed + 100 + j, mode=a.mode) for j, s in enumerate(s_cov)],
           "off": [fc.coverage(m, grid, t_c, s, a.ntoys_cov, seed=a.seed + 200 + j, mode=a.mode, p_true=p_off) for j, s in enumerate(s_cov)]}
    cpu = time.process_time() - t0
    cpu_tc = sum(t["cpu_s"] for t in tcs)
    res = {"est": a.est, "mode": a.mode, "grid": grid.tolist(), "t_c": t_c.tolist(),
           "t_c_lo": [t["tc_lo"] for t in tcs], "t_c_hi": [t["tc_hi"] for t in tcs], "frac_zero": [t["frac_zero"] for t in tcs],
           "ntoys_tc": a.ntoys_tc, "expected": exp, "coverage": cov,
           "asymptotic": {"CLs+b": meta["profile_clsb"], "CLs": meta["profile_cls"]},
           "n_nuisances": m.nk, "n_mcstat": m.ng, "cpu_s": {"tc": cpu_tc, "bands_and_coverage": cpu}}
    with open(os.path.join(a.out, f"fc_{a.est}.json"), "w") as f:
        json.dump(res, f, indent=1)
    write_md(a, res)
    return res


def write_md(a, r):
    e = r["expected"]
    L = [f"# Feldman–Cousins expected limit, {r['est']} (8-bin shape fit, MC only)\n",
         f"Generated by `scripts/fc_limit.py --preset {a.preset}`; method in `nummfit/fc.py` and "
         f"`systematics_and_errors.md` §4.3. Nuisances in the toys: **{r['mode']}**. {r['n_nuisances']} systematic "
         f"nuisances + {r['n_mcstat']} MC-statistics terms; {len(r['grid'])} grid points in s = μ² up to "
         f"{r['grid'][-1]:.3f}, {r['ntoys_tc']} toys each. μ in 10⁻⁹ μ_B.\n",
         "| expected 90 % upper limit on μ | value |", "|---|---:|",
         f"| asymptotic CLs+b (profile) | {r['asymptotic']['CLs+b']:.3f} |",
         f"| **FC, Asimov** | **{e['asimov_mu90']:.3f}** |",
         f"| FC, median of {e['ntoys']} background-only toys | {e['median']:.3f} |",
         f"| FC, 68 % band | {e['band68'][0]:.3f} – {e['band68'][1]:.3f} |",
         f"| FC, 95 % band | {e['band95'][0]:.3f} – {e['band95'][1]:.3f} |",
         f"| asymptotic CLs (profile) | {r['asymptotic']['CLs']:.3f} |", "",
         f"Background-only toys with a two-sided interval (s > 0 excluded at the low end): "
         f"{100 * e['frac_lower_limit']:.1f} %; with a non-contiguous accepted set: {e['n_gaps']}; "
         f"open at the top of the grid: {e['n_open']}.\n",
         "Critical values (asymptotic: 1.642 at s = 0, 2.706 far from the boundary):\n",
         "| s | t_c | ±1σ (order statistics) | toys with ŝ = 0 |", "|---:|---:|---|---:|"]
    for s, t, lo, hi, z in zip(r["grid"], r["t_c"], r["t_c_lo"], r["t_c_hi"], r["frac_zero"]):
        L.append(f"| {s:.4f} | {t:.3f} | {lo:.3f} – {hi:.3f} | {100 * z:.0f} % |")
    L += ["", "Coverage (independent toys; target 90 %):\n", "| true s | nuisances as assumed | nuisances thrown off-nominal |", "|---:|---:|---:|"]
    for c0, c1 in zip(r["coverage"]["nominal"], r["coverage"]["off"]):
        L.append(f"| {c0['s_true']:.4f} | {100 * c0['cov']:.1f} ± {100 * c0['err']:.1f} % | {100 * c1['cov']:.1f} ± {100 * c1['err']:.1f} % |")
    L += ["", f"CPU: critical values {r['cpu_s']['tc']:.0f} s, bands and coverage {r['cpu_s']['bands_and_coverage']:.0f} s.", ""]
    with open(os.path.join(a.out, f"fc_{r['est']}.md"), "w") as f:
        f.write("\n".join(L))
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--est", default="shwCalE")
    ap.add_argument("--inputs", default=os.path.join(os.path.dirname(HERE), "results", "step8"))
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "results", "fc"))
    ap.add_argument("--part", default="all", choices=["tc", "bands", "all"])
    ap.add_argument("--preset", default="quick", choices=list(PRESETS))
    ap.add_argument("--mode", default="profile", choices=["profile", "hybrid"])
    ap.add_argument("--npoints", type=int)
    ap.add_argument("--s-max", type=float)
    ap.add_argument("--ntoys-tc", type=int)
    ap.add_argument("--ntoys-bands", type=int)
    ap.add_argument("--ntoys-cov", type=int)
    ap.add_argument("--chunk", default="0/1")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--seed", type=int, default=20261210)
    a = ap.parse_args()
    for k, v in PRESETS[a.preset].items():
        if getattr(a, k) is None:
            setattr(a, k, v)
    path = os.path.join(a.inputs, f"fc_inputs_{a.est}.json")
    if not os.path.exists(path):
        sys.exit(f"{path} missing: run step8_fit.py first")
    m, meta = load(path)
    grid = grid_of(meta, a.npoints, a.s_max)
    outdir = os.path.join(a.out, f"fc_{a.est}", f"{a.preset}_{a.mode}")
    os.makedirs(outdir, exist_ok=True)
    print(f"fc_limit: {a.est}, {m.nk} nuisances + {m.ng} MC-stat terms, {a.npoints} points to s = {grid[-1]:.3f}, "
          f"mode {a.mode}, preset {a.preset}")
    if a.part in ("tc", "all"):
        part_tc(a, path, grid, outdir)
    if a.part in ("bands", "all"):
        part_bands(a, m, meta, grid, outdir)


if __name__ == "__main__":
    main()
