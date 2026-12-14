# G3 — R1 results freeze (2026-12-14)

**Decision (Claude, per the 12-06 rule "Claude drives research calls"):** results FROZEN as listed below.
Anything run after this commit goes in `DEVIATIONS.md` and is labelled as run after the freeze.
Data: all R1 compute done (nights 1, 2a, 2b, 3; night 3 = 2026-12-14 00:09–03:43, all exit 0, engine
sha256 266ad930…, HEAD bd2918d, tree clean). Every number the paper quotes uses the 13-band-point builds
(rule fixed 2026-12-07, before night 2b). The 7-point values appear only as a band-sampling sensitivity.

## Fixed at the freeze (data path)
- `research/r1/figures.py` read the 7-point data for figs 1, 3 and 5, and fig 1 drew the RCWA-kept estimator,
  not the fully predictive headline one. Fixed: B13 switch, fig 1 = fully predictive (RMS 0.34 fs, the same
  as `stats_b13.txt`), round-2 tests added as held-out stars, fig 5 = `coverage-*-B13` (TiO₂ prop at M = 10).
- `research/r1/model/run_b13.py`: runs an unchanged analysis script on the 13-point view (checked: it
  reproduces `stats_b13.txt` byte for byte). New 13-point outputs: `g1_baselines_b13.txt`, `ceiling_b13.txt`,
  `per_atom_b13.txt`, `rmscut_b13.txt`, `fp_model_b13.txt`; new `ds_b13.py` → `ds_b13.txt`.

## IN — results (source file → what the paper may quote)
1. **Headline accuracy** (`model/stats_b13.txt`, fig 1): 36 libraries; fully predictive Bloch group-index
   estimate RMS **0.34 fs** (95 % CI 0.25–0.42), MAPE 8 %, R² 0.98, R²(span/H) 0.91, bias −0.15 fs. Bulk n_g
   (Khalilian) 0.76 fs, MAPE 22 %; Ren phase index 2.71 fs; bulk − Bloch RMS 95 % CI [0.28, 0.55] fs.
   By subset (`g1_baselines_b13.txt`): PB 0.28 fs (n 18); H ≥ 0.8 µm 0.34 fs, MAPE 4 %.
2. **Pre-registered tests** — every verdict reported:
   - #57 (tag r1-prereg-v1): **8/9 pass** as registered (7-point). Rescored at 13 points with the unchanged
     scorer: still 8/9 (`conv_b13.txt`). FAIL = holes (0.785 registered; 0.809 at 13 pt).
   - #62 round 2 (tag r1-prereg-v2, symmetric [0.90, 1.10], 13 points): **6/7 pass** + substrate test pass
     (silica 6.20 vs sapphire 6.33 fs, 2.1 %) (`test_round2.txt`). FAIL = R2-6 TiO₂ PB H 0.7 (0.792).
   - Both fails: the span is set by resonant atoms (phase-fit RMS 0.4–0.74 rad); not band aliasing
     (25-point spans agree for R2-6; holes has no stable span: 1.51 fs at 13 pt, 0.34 fs at 25 pt).
3. **Period lever** (figs 2, 3; `stats_b13.txt` period controls; `g1_baselines_b13.txt`): substrate-swap
   controls change P at fixed material/kind/H. Sign of the span change right 4/4 for Bloch (and Ren), 0/4 for
   bulk n_g and the delay-line estimate (they cannot see P). Magnitude: in-sample a(mat,kind)·H fit misses
   the 4 controls by 0.52–0.95 fs; the Bloch estimate by 0.01–0.40 fs.
4. **Span vs aperture** (NEW, `model/ds_b13.txt`, fig 5; f = 64.67 µm, Strehl ≥ 0.8 band minimum, 2 µm grid,
   no library at the 48 µm cap):
   - **PB libraries:** D_S tracks the span. Monotonic in H for GaN (24 → 42 µm) and Si₃N₄ (22 → 36 µm);
     median D_S/D_lib 1.33. TiO₂ PB breaks at H ≥ 1.2 µm (D_S 28, 20 µm while the span still grows).
   - **Propagation-phase libraries:** D_S stuck at 12–20 µm (n 29) whatever the span (corr(span, D_S)
     −0.27); median D_S/D_lib 0.60, down to 0.29 (TiO₂ H 1.5). Phase and delay are both set by the same fill,
     so coverage of the phase–delay plane binds, not the span.
   - The achromatic picker beats the standard one by ×1.6 (PB) and ×1.8 (prop) in median D_S.
   - D_S > D_lib is possible because Strehl 0.8 tolerates residual delay error; D_lib assumes none.
   → Paper claim: **the span is necessary; it is the binding limit for PB libraries; prop libraries are
   coverage-limited** at this f. The model predicts the span, so it predicts the PB aperture trend.
5. **External check** (`r19_external.txt`): at Khalilian's geometry (TiO₂, h 600 nm, P 400 nm) the model's
   longest delay 6.71 fs vs their published 6.08–6.29 fs; their "bulk ceiling" 3.6 fs span is exceeded by
   their own data and by the model (4.67 fs).
6. **Achievable single-etch fraction** (`ceiling_b13.txt`, exploratory design guideline, NOT a bound): model
   η_PM at the largest substrate-allowed period; best measured prop library exceeds it by 2–13 % for 4/5
   material/substrate pairs, and is 1.7 % below it for GaN/silica.

## Added after the freeze (12-14, exploratory, in DEVIATIONS; from mock review #2)
7. **Span → aperture closed for PB** (`model/ds_model.txt`): D_S predicted from span + the tolerance each
   library shows with no delay engineering (standard picker), zero parameters fitted to the achromatic
   results. Non-resonant PB (n 19; post-hoc cut: no atom with phase-fit RMS > 0.7 rad, which removes the
   two misses and R2-6): RMS 1.7 µm, range −0.8 to +2.7 µm (2 µm grid), corr 0.98. All 22 PB: RMS 6.0 µm.
   Prop: fails, as coverage-limited libraries should. So for PB: model → span → aperture, end to end.
8. **Out-of-sample baselines** (`model/oos_baselines.txt`): 12 pre-registered test libraries: Bloch (the
   registered numbers) 0.39 fs RMS, a·H 1.25 fs, bulk n_g 0.86 fs; the 4 (P, w) libraries 0.28 / 1.61 /
   0.98 fs. Answers "a 6-parameter a·H fit does as well in-sample (0.33 fs)".

## IN — as stated limitations
- **L1 LPA (night 3, `out/lpa-M12-cut.json`, fig 4):** 1D TiO₂ ridge supercells, 12 atoms, 13 points, M 12.
  TE: per-atom delay error RMS 0.30–0.47 fs; the in-supercell span is 0.30–0.57 fs SHORTER than the
  periodic span (all 7 arrangements). TM: per-atom RMS 0.65–2.09 fs; span error −2.35 to +1.13 fs; with the
  0.45 rad cut −0.20 to +1.09 fs. **The LPA error is the same size as the model error or larger**, so the
  paper's claims are about the periodic-library span (the quantity every library-based design uses), and the
  in-lens span is a stated open problem. 1D ridges couple more than 2D pillars (likely pessimistic): say so,
  but don't claim it as shown.
- **L2 Resonant atoms:** both pre-registered fails; the model has no resonance term.
- **L3 Thin-H propagation-phase under-prediction:** prop H ≤ 0.6 µm bias −0.30 fs, MAPE 10 % (`fp_model_b13.txt`).
  Cause unknown. The single-mode Fabry–Pérot variant does NOT fix it (0.39 → 0.39 fs) and is worse at H ≥ 0.8
  (1.57 vs 0.34 fs) **also at 13 points**, so the 12-06 "aliasing" caveat for that number is gone: the FP
  variant is simply worse. Never attribute thin-H to interface reflections.
- **L4 Scope:** one band (470–670 nm), one f (64.67 µm), lens in air, square-lattice pillars, single etch;
  D_S depends on the picker (CELERIS's, documented).

## CUT
- 7-point numbers (except the band-sampling sensitivity row from `conv_b13.txt`: 7-pt spans biased high,
  median 5.2 %, max 8.5 %; 13 vs 25 pt median 1.5 %, max 3.6 %).
- Fabry–Pérot variant: one sentence, as a negative result (L3).
- Buisine/Yang-matched library (dropped 12-05; Buisine's free-form pixels are below our 60 nm rule).
- "Not a new mechanism": claim = validated, cheap, pre-registered predictor + design consequences
  (period lever; span binds PB, coverage binds prop).

## Open before the author writes (no compute)
- ~~Mode-selection threshold sensitivity~~ DONE 12-14 after the freeze (`model/thr_sensitivity.txt`, from the
  cached top-6 modes, no new solves): thresholds 0.5–10 % change none of 6300 selections (RMS 0.34 fs);
  20 % flips 4 and RMS goes to 0.99 fs. Quote as "insensitive over 0.5–10 %".
- Mock review #2 on this freeze (results level, since the author writes the text).
