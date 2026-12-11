# nummfit_py

Python tools for the v2 νMM analysis (binned recoil-energy fit, `shwCalE` and N0). MC only until
the sideband approval. The design (definitions, method, gates) is in `transformerNuE/docs/v2_design.md`,
what to do now in `docs/next_steps.md`, the plan step by step in `docs/roadmap.md`, the record of what was done in `docs/implementation_log.md`,
and what the plots show in `docs/mc_plots_guide.md`. Moved here on 2026-12-10, with its history, from the
local-only `transformerNuE/nummfit` repository.

Run with the project venv, from this directory: `../../.venv/bin/python -I scripts/<script>.py`.

## Library (`nummfit/`)

- `v1ref.py`: readers for v1's **simulation** outputs (dumps, detector-shift dumps, flux PC
  spectra). No v1 data file containing signal-region events is ever read.
- `stats.py`: Asimov sensitivity: counting (tech note eq. 33), Gaussian covariance, and a binned
  Poisson profile likelihood.
- `fc.py`: Feldman–Cousins on s = μ² for the same likelihood (analytic gradient): toys, critical
  values, belt inversion, expected bands, coverage.
- `regions.py`: the blind region and the candidate sidebands of `NuMMFit/BlindGuard.h`,
  re-implemented independently (validated by G1c), and v1's selection.
- `ntuple.py`: the grid output: sample registry (`SNAPSHOTS.txt`), job-log parsing, the collected
  samples (`/exp/nova/data/users/$USER/nummfit/mc/<sample>/`), POT normalisation (hand-set POT ×
  fraction of files read for overlay and MEC, summed `SpillPOT` for ND), the four components.
- `plotstyle.py`: one style and one colour per entity for every figure.

## Scripts (`scripts/`)

| Script | Plan step | What it does |
|---|---|---|
| `step1_v1_reference_and_sensitivity.py` | 1 | v1 reproduced from its dumps; first sensitivity |
| `step2_selection_closure.py` | 2 | CSV extraction vs v1 |
| `g1a_compare.py`, `g1b_compare.py`, `g1c_check.py` | 4 | closure tests of `MakeNtuple.C` |
| `cmp_ntuples.py`, `inspect_testjob.py` | 4–5 | grid test jobs vs local runs |
| `step6_collect.py` | 6 | one sample's grid output: per-job checks (exit, `MakeNtuple: done`, `SpillPOT`, exposure per file by family, `--stride/--offset` = own job), files read, POT, drain list, `events.parquet`. `--no-parquet`: inventory only (into `summary_inventory.*` if the sample is already collected); `--emin`: energy floor of the kept rows |
| `grid_status.py` | 5 | per-job classification of a grid round from the logs alone (ok, dCache read, crash, empty, no log) → `results/step6/grid_status.md` |
| `drain_lines.py` | 5 | drain command lines from the collector's inventories (`--first N` / `--skip-first N` for a canary); read-only |
| `drain_driver.py` | 5 | **unattended staged drains**, started by the user with `nohup` on the AL9 host. Every 15 min it removes held, released and hung jobs, inventories finished samples, drains failures (≤ 3 rounds; SAM-lookup failures are transient and get up to 6), staggers the samples that ask SAM live (no CVMFS cache list; two per cycle, fewest rounds first), and advances a stage at ≥ 95 % good among the non-deferred samples. It stops and mails on anything abnormal, with the failure classes. State in `/exp/nova/data/users/$USER/nummfit/drain_driver/`. Subcommands: `status` (read-only); `defer` / `undefer` / `resume` (state edits; stop a running driver first). Refuses `run` inside the agent sandbox |
| `step6_g3a.py` | 6 | gate G3a: yields, spectra and flux PCs against v1, per collected component; each collected detector shift against v1's dump of the same shift |
| `plots_mc.py` | 7, 9 | MC spectra, estimators, response, flux/xsec bands, Eθ², cut flow, sidebands, composition |
| `threshold_study.py` | 7 | would a shower-energy threshold below 0.3 GeV help? (needs a `--emin 0.2` collection) → `results/step7/threshold*.md` |
| `step8_fit.py` | 8 | systematic ladder and μ₉₀ for both estimators; v1 dumps fill in for components not yet collected |
| `plots_fit.py` | 8, 9 | figures of the fit and of the v1 reproduction from the JSON results → `results/fit_plots/` |
| `fc_limit.py` | 8 | Feldman–Cousins expected limit from `results/step8/fc_inputs_<est>.json`; `--preset quick` (GPVM, ~2 CPU-min) or `full` (EAF/grid, ~35–40 CPU-min) |
| `run_mc_pipeline.sh` | 6–9 | all of the above in order, under `nice`, with a log |

After the grid jobs of a sample finish: `bash scripts/run_mc_pipeline.sh overlay_nominal`.
Outputs: `results/step6/`, `results/step7/`, `results/step8/`, `results/plots/`, `results/fit_plots/`,
`results/fc/`, and the collected samples in the data area.

Tests: `../../.venv/bin/python -m pytest -q tests`.

**Memory (shared GPVM, 11 GB for about 8 users).** `nt.load`/`nt.component` stream the parquet one
row group at a time and apply `filters` and the component mask as they go, so the peak is the size
of the result. Pass `filters=` whenever only selected rows are needed. The analysis scripts call
`nt.memory_guard()` first: a 4 GB address-space cap (`NUMMFIT_MEM_GB=<GB>`, `0` = off). Running
out of memory then raises `MemoryError` instead of the kernel killing the process, and with it
the agent session. Peaks on the overlay: `plots_mc.py` 2.5 GB, `step8_fit.py` 1.0 GB. Background:
`docs/implementation_log.md` entry 49.
