# nummfit_testrel: CAFAna packages for the v2 νMM ntuples

Source of truth for the test release `$TNE/testrel_nummfit` (a build area; never edit there).
Plan: `docs/next_steps.md`; record: `docs/implementation_log.md`.

| Path | What |
|---|---|
| `NuMMv1Sel/` | v1's selection and weights (`full_box_opening/NuMagMomentAna`: `NuMMCuts`, `NuoneCuts`, `NuoneVars`, `NuoneWeights`), **generated** by `scripts/import_v1_selection.sh`: namespace `nuone` → `nuonev1`, include prefix → `NuMMv1Sel/`, nothing else. `--check` verifies the copy. The rename avoids 27 symbol clashes with the release's `nuone::` |
| `NuMMFit/BlindGuard.h` | blind region, candidate sidebands, allow-list filter, synthetic disjointness check (plain C++) |
| `NuMMFit/TransformerVar.*` | N0 as a CAFAna Var (libtorch hidden in the `.cxx`); inputs rebuilt exactly as the training extraction (`vtx.elastic`, first 10 prongs, no air-bubble correction) |
| `NuMMFit/NtupleVars.*` | ntuple columns: keys incl. cycle/batch, every v1 cut variable and pass bit (Kalman and non-Kalman vertex, \|cos θ\| and signed Eθ²), N0 and its inputs, truth, CV weights, PPFX PC0–7 ±1σ ratios |
| `NuMMFit/macros/MakeNtuple.C` | the one grid macro; `mc` mode refuses real data; `data` mode = allow-list + approval file |
| `NuMMFit/test/test_blind_guard.cxx` | unit test (`scripts/test_blind_guard.sh`, passes) |
| `scripts/` | `create_testrel.sh`, `sync_and_build.sh`, `run_g1_tests.sh`, `make_tarball.sh`, `check_tarball_worker.sh`, `mark_release.sh` then `submit_ntuples_mc.sh` (user runs, on the AL9 host) |

Not yet compiled against the release: the test release could not be created from the agent
session (`newrel` clones novasoft over ssh: "Host key verification failed"). See next_steps.md.
