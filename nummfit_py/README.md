# nummfit_py

Python tools for the v2 νMM analysis (binned recoil-energy fit, `shwCalE` and N0). MC only until
the sideband approval. The design (definitions, method, gates) is in `transformerNuE/docs/v2_design.md`,
the current state in `docs/next_steps.md`, the record of what was done in `docs/implementation_log.md`,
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
| `step6_collect.py` | 6 | one sample's grid output: per-job checks, files read, POT, drain list, `events.parquet` |
| `step6_g3a.py` | 6 | gate G3a: yields, spectra and flux PCs against v1, per collected component |
| `plots_mc.py` | 7, 9 | MC spectra, estimators, response, flux/xsec bands, Eθ², cut flow, sidebands, composition |
| `step8_fit.py` | 8 | systematic ladder and μ₉₀ for both estimators; v1 dumps fill in for components not yet collected |
| `fc_limit.py` | 8 | Feldman–Cousins expected limit from `results/step8/fc_inputs_<est>.json`; `--preset quick` (GPVM, ~2 CPU-min) or `full` (EAF/grid, ~35–40 CPU-min) |
| `run_mc_pipeline.sh` | 6–9 | all of the above in order, under `nice`, with a log |

After the grid jobs of a sample finish: `bash scripts/run_mc_pipeline.sh overlay_nominal`.
Outputs: `results/step6/`, `results/plots/`, `results/step8/`, and the collected samples in the
data area.

Tests: `../../.venv/bin/python -m pytest -q tests`.
