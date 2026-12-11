# magMomentAnaMacros

Code of the NOvA ND neutrino magnetic moment (νMM) analysis, v2: a binned recoil-energy fit over
0.3–5 GeV, with the reconstructed shower energy `shwCalE` and a transformer electron-energy estimator
(N0) side by side, and v1's counting analysis as the reference. **MC only** until the group approves
the sideband data/MC validation: no macro here writes signal-region data.

The analysis documentation lives outside this repository, in `transformerNuE/docs/`:

| Document | Contents |
|---|---|
| `next_steps.md` | what to do now |
| `roadmap.md` | Steps 0–9: done, left, gates |
| `v2_design.md` | the design: blinding, decisions, ntuple, samples, grid route, sidebands, method, gates |
| `implementation_log.md` | what was done, round by round |
| `systematics_and_errors.md` | systematics, error bars, CL methods |

## Layout

| Directory | What | Runs where |
|---|---|---|
| [`nummfit_testrel/`](nummfit_testrel/README.md) | CAFAna packages for the v2 ntuples: `NuMMFit` (blind guard, N0 as a CAFAna `Var`, ntuple columns, the grid macro `MakeNtuple.C`) and `NuMMv1Sel` (v1's selection, imported and renamed). `scripts/`: build, closure tests, tarball, grid submission and drains | build and tests in the SL7 container (`sl7-nova`); submission on the AL9 host, by the user |
| [`nummfit_py/`](nummfit_py/README.md) | Python analysis: reading the grid output, POT normalisation, gates G3a/G1, plots, the fit and μ₉₀ (covariance, profile likelihood, Feldman–Cousins), grid status and the drain driver | GPVM, with the project venv (`transformerNuE/.venv`); FC full runs on EAF |
| `nova_data_extractor/` | CAFAna macros that extract the CSV training inputs of the transformer: `mag_moment/` (ν-on-e, MEC and ND-background extractors with their grid scripts), `mprod6.1_OPAL/` (exporters for the earlier `lstm_ee`/`transformer_ee` training), `merge_csv.sh` | SL7 container; grid |

## Workflow in brief

1. **Ntuples:**
   - `nummfit_testrel/scripts/`: `sync_and_build.sh` → `run_g1_tests.sh` → `make_tarball.sh` →
     `check_tarball_worker.sh` → `mark_release.sh`;
   - then **the user** runs `submit_ntuples_mc.sh real <sample>` on the AL9 host;
   - failed jobs: `nummfit_py/scripts/drain_driver.py run`, which the user starts with `nohup`. It
     drains them in stages, unattended.
2. **Analysis:** `bash nummfit_py/scripts/run_mc_pipeline.sh <sample>`. It runs collection, G3a,
   plots and the fit. Outputs go to `nummfit_py/results/`, and the collected samples to
   `/exp/nova/data/users/$USER/nummfit/mc/`.
3. **Tests:** `cd nummfit_py && ../../.venv/bin/python -m pytest -q tests`;
   `nummfit_testrel/scripts/test_blind_guard.sh`.

Grid actions (submit, drain, remove) are always run by the user, never by an automated agent
session. The drain driver refuses to act from inside the agent sandbox.
