# Mock referee review #1 of the practice paper (2026-12-06)

Three Opus agents reviewed `paper/ao-practice/practice-paper.tex` (local) as AO referees. All verified the
headline numbers against the files (all matched) and the pre-registration integrity (#57 never edited; tag
before tests). **All three: MAJOR REVISION.** Acceptance after revision: novelty referee 30–35 %, rigour
referee ~60 %, editor/generalist ~40 % (would send out for review once [NIGHT 2] gaps are filled).

## Problems found (ranked) and what we do
1. **Band sampling not converged.** 7→13 points moves 12/36 spans > 0.2 fs; the failed hole span moves
   −1.01 fs; against 13-point spans the model RMS is 0.35 fs (bias −0.25). One TiO₂ PB H0.8 atom
   (fx 0.58, fy 0.75; |a_cross| down to 0.07, fit RMS 0.94 rad) is aliased: 2.76 fs (7 pt) → 8.65 (13) →
   8.69 (25) → 15.98 (49 pt) — no meaningful delay; it passed the loose PB 1.0 rad filter. The unwrap
   refinement only triggers on wrapped steps > π/2 (documented limitation in band_unwrap.hpp).
   → New protocol: 13 band points (25-pt check built in), 0.45 rad cut reported; night 2 rebuilds ALL.
2. **Span ≠ aperture for propagation-phase libraries:** our own coverage data — prop D_S (achromat) stuck
   at 12–16 µm while D_lib = 24–41 µm; PB D_S 20–32 µm tracks D_lib better (coarse grid). Phase and delay
   are both functions of fill for prop atoms → coverage, not span, binds. → night 3 D_S on converged libs;
   reframe: span is necessary; it binds for PB; prop libraries are coverage-limited.
3. **Headline estimator partly oracle** (BLOCH uses RCWA-kept atoms; single-survivor shape picked by closest
   measured delay). → headline = fully predictive BLOCHfree (0.45 fs RMS, MAPE 10 %); disclose the other.
4. **Statistics:** R² dominated by H (R²(span/H) 0.82); a 6-parameter a(mat,kind)·H fit gets 0.39 fs on
   the 36 (in-sample) → the model's value is out-of-sample: period controls + pre-registered tests. Report
   bootstrap CIs (referee: RMS CI 0.35–0.65; bulk−Bloch 0.13–0.48 fs); test-set RMS 0.54 / bias −0.40.
5. **Period vs substrate confound** (P250 silica barely below P300; sapphire drop may be substrate).
   → round 2 R2-1/R2-2: silica vs sapphire at the same P 250 w 60.
6. **Tests too narrow + asymmetric window.** → round 2 (#62, tag r1-prereg-v2): 7 libraries, other
   materials/heights/PB, symmetric [0.90, 1.10], 13-point protocol. Predictions: R2-1/2 5.89, R2-3 3.70,
   R2-4 3.23, R2-5 4.14, R2-6 3.84, R2-7 3.97 fs.
7. **Model physics:** single-mode claim vs 2–6 coupled modes; no mode tracking; thin-H "interface
   reflection" untested; PB average valid only for |tx|≈|ty|. → TODO: single-mode Fabry–Pérot variant,
   mode tracking by overlap, threshold sensitivity (1/5/10 %), per-atom accuracy on all 36.
8. **Framing/novelty:** cite Lalanne 1998 (JOSA A blazed-binary) + Lalanne & Chavel LPR 2017, Shrestha LSA
   2018, Engelberg & Levy Optica 2021, Chung & Miller OE 2020, Wang Nat Commun 2017; "bulk not a ceiling"
   = correction of Khalilian's scale (waveguide dispersion is textbook), credit their own data; Khalilian's
   estimate was a scale, compare fairly; Ren's form is phase-index by construction (contrast, not RMS
   duel). Claim = validated cheap predictor + design consequences, not a new mechanism.
9. **Text errors:** "same factorization" false (modes.py = Laurent for all; RCWA = Li inverse rule for
   rectangles); M definition (|m| ≤ 6 → 13 orders per direction, 169 total); "most thin PB within 0.1 fs"
   false (3/6; GaN H0.6 0.60, TiO₂ H0.4 0.40); "measured" → "RCWA"; Table 1 should list all 9
   predictions; clarify 36 / 40 / 42; define MAPE; fig4 title cleanup; worked span→aperture example;
   timings for the "minutes" claim (or drop it); pass window asymmetry stated.

## Schedule (revised 12-06)
Night 2a DONE 12-07 (round 2: 6/7 + substrate pass; R2-6 fail = resonant atoms; see celeris-resume.md).
Night 2b (36 libraries at 13 pt) and night 3 (D_S) run only when the author says go (no clock scheduling).
Then: rescore, model-physics checks, rewrite practice paper, mock review #2.

## Follow-ups done 12-06 (no compute)
- `model/stats_r1.txt`: fully predictive estimator = headline: RMS 0.45 fs (95 % CI 0.32–0.58), R² 0.96,
  R²(span/H) 0.84, MAPE 10 %; bulk − Bloch RMS 95 % CI [0.20, 0.51] fs (significant). Trivial
  a(mat,kind)·H: 0.39 fs in-sample but misses the 4 period controls by 0.70–1.27 fs (model 0.17–0.66).
- `model/fp_model.txt`: single-mode Fabry–Pérot does NOT fix thin H (0.63 → 0.62 fs) → drop the
  "interface reflections" explanation; cause of thin-H miss unidentified.

## Calibration (12-06): same editor/generalist rubric on published AO papers
- Yang, AO 65(32) 11585 (2026, solo, simulation, single-etch achromat): major revision, ~45 %,
  "above median, narrowly" (novelty: renamed group-delay criterion; no P–M bound cited; no RCWA/FEM
  cross-check; near-unfabricable 18 nm walls).
- AO 65(12) 4172 (2026, multifocal RGB PB metalens): DESK-REJECT, reject ~30 %, "bottom quartile" —
  yet published.
- AO 65(18) 6224 (2026, LWIR reflective achromat, MLP+GA): DESK-REJECT, reject ~15 %, "bottom quartile"
  (5-wavelength only, sub-diffraction spot claims, inconsistent numbers) — yet published.
- Our practice paper (same rubric, referee 3): major revision ~40 %; all three referees 30–60 %.
→ 3/3 published AO papers scored 15–45 % (two desk-rejected, two bottom-quartile). These mock referees
  are much harsher than AO's real process; ~40–45 % from them ≈ the level of papers AO
  publishes. Our paper is at or above that bar already; the fixes in this file raise it.
