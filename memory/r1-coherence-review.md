# R1 coherence review + Bloch-mode model (2026-12-04)

An Opus agent reviewed the R1 study (long-form Sec. 8) as a skeptical Applied Optics referee, and tested
the "delay-line / effective-index" hypothesis on the EXISTING 36 `full` libraries. No new RCWA libraries
were built. Scripts and outputs (local, gitignored): `research/r1/out/coherence-2026-12-04/`
(`modes.py`, `analyze.py` → `analyze_M6.txt`, `predict.txt`, `plateau.txt`, `rmscut.txt`,
`shapes_plane.txt`, `table_md.txt`). I spot-checked the headline numbers below against `analyze_M6.txt`
and `predict.txt`; they match.

## Model (the paper's spine)
Each atom is treated as a length H of the infinite pillar array carrying only its fundamental Γ-point Bloch
mode, with τ = H·n_g,B/c fitted over the same 7 band points. There are **0 free parameters**; the substrate
enters only through the period.

| model | n | RMS (fs) | R² span | R² span/H | MAPE |
|---|---|---|---|---|---|
| phase delay line H(n−1)/c | 36 | 1.32 | 0.70 | 0.20 | 26% |
| group delay line H(n_g−1)/c | 36 | 0.80 | 0.89 | 0.58 | 23% |
| 2D Maxwell-Garnett EMT (prop) | 18 | 3.75 | −1.64 | −5.52 | 65% |
| **Bloch mode (kept atoms)** | 36 | **0.50** | **0.96** | **0.82** | **8%** |
| Bloch, fully predictive | 36 | 0.45 | 0.96 | 0.84 | 10% |

- The control run (substrate swap): the model predicts all 4 signs from the period alone.
- Failures: thin prop libraries H ≤ 0.6 µm: measured exceeds model by up to 1.0 fs (TiO₂ H0.4 0.99, GaN H0.6 0.94, TiO₂ H0.6 0.52, Si₃N₄ H0.4 0.45); thin PB mostly within 0.1 fs (TiO₂ PB H0.4: 0.40) (corrected 12-05 from g1_baselines.txt) (likely
  interface/FP effects, unverified); and TiO₂ PB at H ≥ 0.8 (the H0.8 point is also the worst
  band-convergence case).
- **Our own Sec. 8 has an error:** obs. 2 attributes TiO₂'s η_DL≈1.5 to guided-mode dispersion, but bulk
  material dispersion alone gives 1.30 (the model gives 1.43), and every prop library has η_DL > 1. Fix
  this in the AO paper.

**One-sentence claim:** in single-etch non-resonant libraries the delay span is H·(n_g,peak − n_g,min)/c,
set by the group-index contrast of the array's fundamental Bloch mode. A zero-parameter mode calculation
predicts it within ~8% over 40 RCWA libraries. The lattice period sets the ceiling; shape, minimum feature
and substrate act only through it.

## Pre-registered predictions (from predict.txt; record BEFORE running the tests)
TiO₂ prop, H=1.0: η_PM at (P250, w50) 0.449; (P200, w60) 0.332; (P300, w40) 0.510; (P300, w100) 0.439.
Shapes at P=300 (TiO₂): holes 1.22 fs/µm (η_PM 0.09), cross 4.88, pillars 6.79. The union of shapes does
NOT raise the span (still 6.79), but holes/crosses widen n_g at fixed n_eff, which may raise prop D_S.

## Revised must-do list (the agent's; replaces the blind A+B+C sweep)
1. Make the model the spine. Add η against the group-index delay line, and a span row at a 0.45 rad
   fit-RMS cut. No new RCWA.
2. B+C as one (P, w) test of the 4 predictions above: 4 prop libraries ≤ 2 h, plus optionally 1 PB.
3. A, reframed as a D_S test: 1–2 mixed-shape prop libraries plus coverage, ≤ 1–2 h.
4. Efficiency in power units (|t|², |a×|²) plus a finer D_S grid: coverage reruns, ~1–2 h.
5. A check of the local periodic approximation by 1D supercell RCWA. It needs a multi-segment 1D layer in
   C++ (~1–2 days of development).
6. One library matched to Buisine or Yang, ≤ 30 min.

Total: ~7–9 libraries plus coverage, ~5–8 h, one overnight run. **Drop:** the multi-height control (an
analytic one-liner), rings (not fabricable at 60 nm), the 80 nm point, GaN repeats, and more heights. The
NIR band is optional.

## Top reviewer risks
1. η_PM ≡ 0.351·η_DL. Without the model it reads as a rescale of a bound that is loose by construction.
2. The study uses only the local periodic approximation, with a coarse D_S grid (item 5 above).
3. Novelty vs Buisine/Yang: incremental without the model, adequate for AO with it. Run a literature
   check that a quantitative Bloch-mode closure has not been published.

Other weak spots to fix: amplitude vs power efficiency; the filter admits fit RMS up to 0.8/1.0 rad
(above the Maréchal ~0.45); prop (square+circle) vs PB (rectangles) confounds shape set; the AR-25 /
60 nm fab assumptions; and the "Scope of the result" text, which is JOSS framing to cut.

**Verdict (agent): "adequate for Applied Optics with the model and the A/B/C tests; borderline without
them."**

## G1 result (2026-12-05) — `research/r1/model/g1_baselines.py` → `g1_baselines.txt` (exploratory, in DEVIATIONS)
| span estimate (36 full libraries) | RMS fs | R² | R²(span/H) | median ratio | MAPE | period signs (4 controls) |
|---|---|---|---|---|---|---|
| phase delay line H(n−1)/c | 1.32 | 0.70 | 0.20 | 0.87 | 26 % | 0/4 (no P dependence) |
| **Khalilian 2026** bulk-n_g ceiling H(n_g−1)/c | 0.80 | 0.89 | 0.58 | 1.02 | 23 % | 0/4 |
| **Ren 2022** Bloch PHASE index H·Δn_eff/c | 2.82 | −0.39 | −1.86 | 0.47 | 53 % | 4/4 (magnitudes ~½) |
| **Bloch GROUP index (ours)** | **0.50** | **0.96** | **0.82** | 0.95 | **8 %** | **4/4** |
- Ren's phase-index form underpredicts by ~2× everywhere: the GROUP index is what sets the span.
- Khalilian's ceiling is close on prop libraries (MAPE 10 % vs our 9 %; RMS 0.72 vs 0.49) but fails on PB
  (MAPE 36 % vs 7 %, overpredicts 23 %): it gives the SAME span for prop and PB at a given material/H, while
  measured spans differ (e.g. GaN H1.0: prop 5.99, PB 4.63). It cannot see the period (0/4).
- The "ceiling" is exceeded by 14/36 libraries, including ALL 6 TiO₂ prop (Khalilian's own material):
  the Bloch-mode group index peaks above the bulk group index (waveguide dispersion). Our model captures
  this (TiO₂ prop H1.0: model 6.79, ceiling 6.17, measured 7.05).
- Same weak spot as before: thin H (TiO₂ prop H0.4: 3.70 measured vs 2.71 model).
**G1 PASSED** (Claude recommended; author "yes", 2026-12-05).

## R1.9 external check vs Khalilian (2026-12-05) — `research/r1/model/r19_external.txt` (exploratory)
Model at THEIR geometry (TiO₂ h 600 nm, p 400 nm; our TiO₂ dispersion, bulk n_g 2.849 vs their ALD 2.79):
peak Bloch n_g 3.35 (circle, fill 0.53) → longest delay 6.71 fs. Their published longest certified delays:
6.083 / 6.12 / 6.29 fs (n_g 3.04–3.14; certified range up to 3.17). **Both exceed their bulk-n_g bound
(2.0 fs × 2.79 = 5.58 fs)** — the effect our model predicts (Bloch n_g peaks above bulk). Upper end: model
7 % above their value (material 2 % of that; their certification gates may drop the highest-n_g cells;
p = 400 nm is not subwavelength on silica at 470 nm). Short ends are NOT comparable (their low end, n_g
1.43–1.52, is set by PB-conversion/efficiency gates; the bare model goes to 1.02). Period trend agrees: model
peak n_g 3.09 at p 300 vs 3.35 at p 400. Use in the paper as independent corroboration of the mechanism,
with the 7 % stated. **Chen 2018 (arXiv 1711.09343, read):** same geometry as Khalilian (TiO₂ nanofins h 600 nm, p 400 nm, PB),
but group delay fitted over 530 ± 60 nm (not our band); main text gives only "most highly PC efficient
nano-fins have group delays between 2 to 5 fs" (library plot is in the supplement, not in the arXiv PDF).
Their 26.4 µm NA 0.2 lens needs ≈4.45 fs of span; the model at p 400 / h 600 gives 2.05–6.71 fs — consistent,
not a sharp test. Chen's intro attributes metasurface chromaticity partly to "dispersion arising from
periodic lattice" (Fig. S1) — the diffractive lattice of the lens, not a Bloch group-index model; cite, no
threat. **Wang 2018 (GaN, Nat. Nanotechnol.):** closed access; nature.com returns 406 even in the author's
browser → skipped. R1.9 = Khalilian (sharp) + Chen (consistency); DONE unless a reviewer asks for more.

## R1.6 LPA check — first look (2026-12-05, NOT converged; `research/r1/lpa_check.py`)
1D proxy (TiO₂ ridges in air on silica, P 300 nm, H 1.0 µm, fills 0.2–0.8). Extraction validated: identical-
atom supercell == periodic to 3e-13. 1D TE ridges: delays 8.3–9.9 fs at all fills (span only ~1.5 fs; TE
1D modes are strongly guided at any fill); TM: 4.2–11 fs with non-linear phase (fit RMS up to 0.7 rad).
Pre-run (6 atoms, M 8): per-atom |τ_sc − τ_LPA| 0.3–0.9 fs RMS; span error −0.5 fs (TE), up to +2 fs (TM).
**This is NOT small** vs the model's 0.5 fs RMS. Caveats: unconverged; 1D ridges (continuous walls, TM gap
fields) likely couple more strongly than 2D pillars. Converged run in night1. If it holds, the paper must
state the LPA uncertainty as comparable to the model error and frame spans as LPA library quantities
(which is what every cited prior work also uses). A 2D supercell check would need multi-pillar 2D cells
(not supported in CELERIS 2D; out of scope unless a reviewer insists).
Also found + fixed (PR #61): 1D STACK solver propagating-mode branch bug (NaN for index-matched slab,
ΣDE ~1e30 for wide-period many-order gratings). Never affected R1 (2D solver, separate code).

## NIGHT 1 RESULTS (2026-12-06, run 01:26–05:43 at e08dc44, all 12 steps exit 0)
**G2 — #57 scorecard: 8/9 PASS.** B+C (TiO₂ prop, H 1.0, M 10), pred/meas in [0.85, 1.05]:
P300 w40 6.90/6.86 = 1.006 PASS · P250 w50 6.07/7.01 = 0.866 PASS (near edge) · P300 w100 5.93/6.35 = 0.934
PASS · P200 w60 4.48/4.41 = 1.016 PASS. Qual 1 (P200 smallest by >20 %): margin 30.5 % PASS. Qual 2 (period
≫ min feature, ratio ≥ 2): 5.2 (model 2.4) PASS. Test A: holes 1.22/1.55 = 0.785 **FAIL** (model low by
21 %); cross 4.88/5.62 = 0.868 PASS (near edge); union pillars 7.05 → all 7.18 (+0.12 ≤ 0.3) PASS.
Pattern: the model UNDERpredicts the non-pillar shapes (holes −21 %, crosses −13 %) and P250 (−13 %); the
pillar libraries at P300/P200 are within 1–7 %.
**Reproducibility:** rerun of all 36 `full` + 6 `full-M10` libraries (MKL build, power fields added)
reproduces every published span to ≤ 1e-10 fs.
**LPA (1D TiO₂ ridges, 12 atoms, converged M12 = M16 to 0.003 fs):** TE (LPA span 1.71 fs): per-atom RMS
0.30–0.47 fs, span −0.30…−0.57 fs. TM (span 6.98 fs): per-atom RMS 0.65–0.91 fs (one random order 2.09 fs
from 2 non-linear-phase outliers), span −2.35…+1.13 fs; lens-like sorted order TM +0.40, TE −0.57 fs.
Rerun with the 0.45 rad cut queued in night 2. Paper: state LPA as an uncertainty of ~0.3–0.9 fs per atom
(1D proxy, likely pessimistic for 2D pillars).

## Why holes failed (2026-12-06, exploratory; `research/r1/model/per_atom.txt`)
Per-atom model error on all 127 night-1 test atoms (never used to build the model): **RMS 0.32 fs**, median
|err| 0.10–0.26 fs per library, 90th pct 0.52 fs, max 1.26 fs. Holes alone: per-atom RMS 0.31 fs. Every span
miss is ONE extreme atom: holes low end (rect hole f 0.582: RCWA 8.41 vs model 9.53, +1.12), P250 high end
(ellipse f 0.745, −1.06), cross high end (f 0.655, −0.80). Hole spans are tiny (1.2–1.6 fs), so one 1-fs atom
= 21 % span error. Mode-count check: outliers and normal atoms alike carry 2–4 modes with ≥2 % zero-order
content (second-mode content up to 0.45–0.84 even in well-predicted atoms) → the outliers are NOT flagged by a
simple multimode diagnostic; cause unidentified (likely multi-mode beating/FP at specific H). Paper framing:
"the model predicts each atom's delay to ~0.3 fs RMS; a span, set by its two extreme atoms, inherits the
occasional ~1 fs single-atom miss — which is why the small hole span fails the 0.85 bound".
G2 decision (Claude, delegated by author 12-06): PASS overall (8/9), claim stays "predictive", hole failure
reported. Scorecard posted on #57 (issuecomment-7463574840). Night 2 auto-starts 01:00 2026-12-07.
