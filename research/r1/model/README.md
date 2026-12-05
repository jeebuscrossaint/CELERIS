# R1 Bloch-mode model (pre-registered scripts)

Zero-free-parameter model of the single-etch delay span: each meta-atom is a length H of the infinite
pillar array carrying only its fundamental Γ-point Bloch mode, so τ = H·n_g,B/c. See issue #57 for the
pre-registered predictions and `DEVIATIONS.md` (repo root) for every change made after them.

**These files are committed byte-for-byte as they were when #57 was posted (2026-12-04/05).** Do not edit
them. New analysis goes in new scripts; changes are logged in `DEVIATIONS.md`. The commit that adds them
is tagged `r1-prereg-v1`.

| file | role | sha256 in #57 |
|---|---|---|
| `modes.py` | fundamental Bloch mode n_eff(λ) of a square pillar/hole/cross array (RCWA layer eigenproblem, Laurent, M=6) | yes |
| `predict.py` | pre-registered (P, w) predictions → `predict.txt` | yes |
| `analyze.py` | model vs the 36 measured R1 libraries → `analyze_M6.txt`, `model_vs_meas_M6.json` | yes |
| `shapes_plane.py` | shape (holes/cross/pillars) predictions → `shapes_plane.txt` | yes |
| `run_modes.py`, `run_grid.py` | build `neff_cache_M6.json` / `grid_cache_M6.json` | no (helpers) |
| `mconv.py`, `plateau.py`, `rmscut.py` | Fourier-order convergence, model plateau, fit-RMS cut | no (helpers) |
| `g1_baselines.py` | gate G1: Ren / Khalilian / Bloch span estimates (added 12-05, not pre-registered) | no |
| `test57.py` | scores the #57 predictions pass/fail against the test libraries (added 12-05, before any were built) | no |
| `materials_band.json` | material indices on the 7 band points | no (input) |

Input hashes (not in #57; recorded here at commit time): `materials_band.json` a7804864…db8c,
`grid_cache_M6.json` 181b33ed…6346, `neff_cache_M6.json` fba5ac4a…37a2.

Running: the scripts read their inputs from their own folder. `analyze.py` reads the measured libraries from
the absolute path `/home/amarnath/Projects/CELERIS/research/r1/out` (regenerate with `research/r1/sweep.py`);
on another machine, point that path at your `research/r1/out`. Needs the `celeris` Python module
(`modes.py` uses `celeris.materials` only).
