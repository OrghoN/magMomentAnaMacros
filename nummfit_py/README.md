# nummfit

Python tools for the v2 νMM analysis (binned recoil-energy fit, `shwCalE` and N0). The plan is
in `../docs/next_steps.md`, and the record of what was done is in `../docs/implementation_log.md`.

- `nummfit/v1ref.py`: readers for v1's **simulation** outputs (dumps, detector-shift dumps, flux
  PC spectra). No v1 data file containing signal-region events is ever read.
- `nummfit/stats.py`: Asimov sensitivity: counting (tech note eq. 33), Gaussian covariance, and a
  binned Poisson profile likelihood.

Run with the project venv: `../../.venv/bin/python scripts/<script>.py`.
