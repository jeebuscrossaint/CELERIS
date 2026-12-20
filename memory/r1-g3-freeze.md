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
   **The 36 are the development set** (#57 calls them the fit set) and form 6 height series. Quote the
   series-cluster CIs (`stats_cluster.txt`): RMS [0.21, 0.45], bulk − Bloch 0.42 fs [0.15, 0.65]. The
   **primary out-of-sample result** is the held-out row: the 13 pre-registered span predictions, RMS
   0.39 fs, bias −0.23, MAPE 6.7 %, 9/13 under-predicted (#57 0.29 fs, #62 0.45 fs). Lead with R²(span/H)
   0.91, not R² 0.98 (dominated by H).
2. **Pre-registered tests** — every verdict reported:
   - #57 (tag r1-prereg-v1): **8/9 pass** as registered (7-point). Rescored at 13 points with the unchanged
     scorer: still 8/9 (`conv_b13.txt`, regenerated 12-14 with the 13-point pillar reference: qualitative 2
     ratio 2.6, was 3.0; union +0.08 fs). FAIL = holes (0.785 registered; 0.809 at 13 pt). Disclose that the
     registered passes of P250/w50 (0.866) and cross (0.868) need the asymmetric [0.85, 1.05] window.
   - #62 round 2 (tag r1-prereg-v2, symmetric [0.90, 1.10], 13 points): **6/7 pass** + substrate test pass
     (silica 6.20 vs sapphire 6.33 fs, 2.1 %) (`test_round2.txt`). FAIL = R2-6 TiO₂ PB H 0.7 (0.792).
   - Both fails: the span is set by resonant atoms (phase-fit RMS 0.4–0.74 rad); not band aliasing
     (25-point spans agree for R2-6; holes has no stable span: 1.51 fs at 13 pt, 0.34 fs at 25 pt).
3. **Period lever** (figs 2, 3; `stats_b13.txt` period controls; `g1_baselines_b13.txt`): substrate-swap
   controls change P at fixed material/kind/H. Sign of the span change right 4/4 for Bloch (and Ren), 0/4 for
   bulk n_g and the delay-line estimate (they cannot see P). Magnitude: in-sample a(mat,kind)·H fit misses
   the 4 controls by 0.52–0.95 fs; the Bloch estimate by 0.01–0.40 fs. BUT the sign test only beats
   estimators that cannot see P (Ren also 4/4), and the model roughly doubles the prop period effect
   (+0.83 vs +0.44 fs; −0.87 vs −0.35 fs). Lead with #57 B+C (the (P, w) tests) for the period lever and
   report the magnitudes.
4. **Span vs aperture** (NEW, `model/ds_b13.txt`, fig 5; f = 64.67 µm, Strehl ≥ 0.8 band minimum, 2 µm grid,
   no library at the 48 µm cap):
   - **PB libraries:** D_S tracks the span. Monotonic in H for GaN (24 → 42 µm) and Si₃N₄ (22 → 36 µm);
     median D_S/D_lib 1.33. TiO₂ PB breaks at H ≥ 1.2 µm (D_S 28, 20 µm while the span still grows).
   - **Propagation-phase libraries:** D_S 12–20 µm (n 29), never above the 20 µm the standard picker gives
     every PB library (a single-atom geometric-phase, i.e. diffractive, lens). Pooled corr(span, D_S) −0.27
     comes from TiO₂/SiO₂ at P 300; within GaN and Si₃N₄ D_S does rise with span (14 → 20 µm, Spearman
     0.93 / 0.85 over the 6 heights, 0.55 / 0.77 with control + round 2; `model/prop_ds_rank.txt`, average
     ranks — the old "0.45 / 0.75" used tie-broken ranks, corrected 12-17 after the audit). Median D_S/D_lib 0.60, down to 0.29. "Coverage of the phase–delay plane binds" is an
     INFERENCE (phase and delay share one fill), not measured; a picker/cost-weight limit is not excluded.
     The PB/prop split was first seen on 12-06 7-point data → exploratory, not a test.
   - The achromatic picker beats the standard one by ×1.6 (PB) and ×1.8 (prop) in median D_S; for PB that
     baseline is the diffractive lens.
   - D_S > D_lib is possible because Strehl 0.8 tolerates residual delay error; D_lib assumes none.
   → Paper claim: **the span is necessary; it is the binding limit for PB libraries; prop libraries are
   coverage-limited** at this f. The model predicts the span, so it predicts the PB aperture trend.
5. **External check** (`r19_external.txt`): at Khalilian's geometry (TiO₂, h 600 nm, P 400 nm) the model's
   longest delay 6.71 fs is 7–10 % ABOVE their published 6.08–6.29 fs (opposite sign to our in-sample
   bias; say so; "consistent with", not "agrees"). Their certified n_g 1.43–3.17 gives a 3.48 fs span, BELOW
   their 3.6 fs bulk estimate; what exceeds bulk is their per-atom n_g (3.17 > bulk 2.79). The model's span
   there is 4.67 fs. Khalilian's estimate was offered as a scale: never say it was wrong.
6. **Achievable single-etch fraction** (`ceiling_b13.txt`, exploratory design guideline, NOT a bound): model
   η_PM at the largest substrate-allowed period; best measured prop library exceeds the w60 column by
   5.5–12.7 % for 4/5 material/substrate pairs, and is 1.7 % below it for GaN/silica. Never call it a
   ceiling or bound.

## Added after the freeze (12-14, exploratory, in DEVIATIONS; from mock review #2)
7. **Span → aperture closed for PB** (`model/ds_model.txt`): D_S predicted from span + the tolerance each
   library shows with no delay engineering (standard picker), zero parameters fitted to the achromatic
   results. Non-resonant PB (n 19; post-hoc cut: no atom with phase-fit RMS > 0.7 rad, which removes the
   two misses and R2-6): RMS 1.7 µm, range −0.8 to +2.7 µm (2 µm grid), corr 0.98. All 22 PB: RMS 6.0 µm.
   Prop: fails, as coverage-limited libraries should. So for PB: model → span → aperture, end to end.
8. **Out-of-sample baselines** (`model/oos_baselines.txt`): 12 pre-registered test libraries: Bloch (the
   registered numbers) 0.39 fs RMS, a·H 1.25 fs, bulk n_g 0.86 fs; the 4 (P, w) libraries 0.28 / 1.61 /
   0.98 fs. Answers "a 6-parameter a·H fit does as well in-sample (0.33 fs)".

## Added 12-16/17 (night 4 + review-2 items 1–4; exploratory, in DEVIATIONS)
9. **Who binds the aperture, measured** (`model/night4_readout.txt` (i), rule fixed 12-14): LIBRARY binds in all 5
   H 1.0 libraries at f and 2f (oracle − picker D_S: prop 0 / 0 / 0, GaN 2f −1.6 µm; PB −8 / −2 µm). Prop
   coverage at D_S 0.40–0.82 → "coverage binds prop" is measured. PB coverage 0.93–1.00 → PB stops on span.
   The PB oracle is WORSE than the picker (least phase error ≠ max Strehl): never call it a ceiling.
   D_S(2f)/D_S(f) 1.33–1.56 ≈ √2 (fixed delay span) — observation, no rule. Efficiency at D_S prop 0.52–0.67, PB 0.24–0.33.
10. **Lens-level LPA check** (`night4_readout.txt` (ii)): whole 1D TiO₂ ridge lens in RCWA vs LPA, f 64.67 µm:
   full − LPA band-min Strehl TE −0.027 / −0.042 / −0.024 (D 12/18/24 µm), TM −0.012 / −0.082 / −0.010; rule
   (|Δ| ≤ 0.10 where LPA ≥ 0.8) PASSES; full-wave never higher at the band minimum (per wavelength, TM full-wave exceeds LPA at 11/13 points for D 12 by ≤ 0.012 and 2/13 for D 18 by up to +0.082 — fig4, 2026-12-18; quote the band-minimum form only); M6 = M8 to 0.001. Reconciles L1: per-atom
   in-supercell span errors (17–33 %) cost little focal Strehl at these apertures.
11. **Per-atom accuracy, all 36** (`model/per_atom_all.txt`): 1701 atoms, RMS 0.40 fs, median |err| 0.12; prop 0.20,
   PB 0.45 (median 0.13); TiO₂ PB H1.2/H1.5 0.86/1.31, every other library 0.02–0.40. Prop high-fill span end
   under-predicted (median −0.17 fs).
12. **PB delay definition** (`model/pb_delay_def.txt`): engine already uses arg(a_cross) (pb_achromatic.cpp:118-140);
   model-side (τx+τy)/2 vs a_cross: median 0.010 fs RMS, ≤ 0.03 in 20/22; TiO₂ PB H1.2/1.5 0.71/0.96 fs.
13. **A-priori resonance flag** (`model/resonance_flag.txt`, rule fixed first): per-atom AUC 0.848 PASS (17 bad atoms
   only; PPV 0.09); library separation NO (see L2).

## LEDGER — confirmatory vs exploratory (12-17, stats referee item 4). Quote each result with its label.
CONFIRMATORY (registered before data, scored by a hashed scorer, verdict reported whatever it was):
- #57 (r1-prereg-v1): 8/9 pass (holes FAIL). #62 (r1-prereg-v2): 6/7 + substrate test pass (R2-6 FAIL).
- #63 (r1-prereg-v3, 12-17, scored, comment 7806595909): T1 5/7 (PB at new P fails low: 0.818, 0.805; prop 3/3 incl.
  P-material decoupling); T2 a-priori PB D_S 4/4 PASS; T3 resonance rule 4/7 (FAILS); T4 f/2 19/20 SUCCESS but naive √f
  baseline 22/22 (so T4 = √f transfer only). `model/night5_readout.txt`.
- Resonance flag per-atom AUC ≥ 0.80 (rule fixed in DEVIATIONS before computing, 12-17): PASS 0.848; library test NO.
- Night-4 reading rules (fixed in DEVIATIONS 12-14 before running): library binds (5/5); LPA adequate (pass).
EXPLORATORY (everything else; development set = the 36 libraries the model was built on):
- Dev-set RMS 0.34 fs and all fit-set statistics; period lever on dev data; PB/prop aperture split; span+tolerance → D_S
  (1.7 µm, post-hoc 0.7 rad cut); η_PM plateau; FP variant; thr sensitivity; amp threshold; robust span; endcorr;
  modes_li; per_atom_all; pb_delay_def; designer map; heldout_stats CIs (computed post hoc ON registered numbers).
- **Per series** (`model/per_series.txt`, dev set): Bloch RMS GaN PB 0.19, GaN prop 0.32, Si₃N₄ PB 0.17, Si₃N₄ prop 0.20,
  TiO₂ PB 0.41, TiO₂ prop 0.55 fs. **Bulk n_g ties or beats Bloch on GaN prop (0.22) and Si₃N₄ prop (0.19)**; Bloch's
  dev-set advantage comes from PB (bulk 0.95–1.03) and TiO₂ prop (bulk 1.08). Never claim "Bloch beats bulk everywhere".

## Claim narrowing after mock review #4 (2026-12-18) — READ BEFORE WRITING (source: r1-referee-review-4.md)
- **Headline held-out number = all 20 registered spans** (`model/heldout_split.txt`): RMS 0.49 fs [0.28, 0.66], 16/20
  pass, bias −0.30 fs (14/20 under, p 0.12) — split by mechanism: **prop pillars 0.28 fs, 12/12**; **PB 0.78 fs
  [0.44, 1.06], 3/6, bias −0.62**. The old "0.39 fs (n 13)" is a subset (#57 + #62); quote it only as such.
  → Claim: zero-parameter span prediction validated for propagation-phase atoms; PB spans are under-predicted out of
  sample when one non-linear-phase atom sets the span top (dev PB 0.28 fs did not carry over).
- **Period lever — round 4 verdict (#65, scored 2026-12-18, `model/test_round4.txt`): PB off the dev periods P1 5/6
  PASS** (fail R4-5 GaN/Al₂O₃ P 200 at ratio 1.1004, by 0.0004 — a fail; never round it away), RMS 0.22 fs, bias
  +0.13; P3 direction (registered expectation: under-prediction) NOT supported — the model ran HIGH 5/6. So the PB
  period lever is no longer "0/2": quote #63 PB-at-new-P 0/2 AND #65 5/6 together.
- **Round-4 update to the held-out headline** (`model/heldout_r4.txt`, exploratory): held-out n 26 RMS 0.44 fs
  [0.27, 0.59], 21/26 pass; non-PB 0.29 fs (13/14); PB n 12 0.57 fs, 8/12. Post-hoc split of held-out PB by the
  largest atom phase-fit RMS (0.45 rad cut, fixed 12-17 in robust_span): linear-phase libraries n 8 0.21 fs, 7/8;
  libraries with a resonant atom n 4 0.95 fs, 1/4, all under. → Claim shape: the model predicts the linear-phase
  (non-resonant) span for PB as well as prop; one resonant atom extends the RCWA span past it, and nothing a priori
  tells you when (T3 failed). The split needs the RCWA phase: diagnostic, not a flag. This supersedes the n 20
  headline below when round 4 is quoted.
- **PB aperture tests do not discriminate** (`model/t2t4_baselines.txt`): T2 4/4 is matched by a constant D = 32 µm;
  T4 uses the RCWA span (never tests the model) = √f transfer only. Say: D ∝ √(span + τ_tol) is the known
  delay–aperture relation (Presutti–Monticone, Shrestha; Buisine Eq. 15); only the additive measured tolerance is ours.
  Do NOT write "the model predicts the PB aperture" as a validated result.
- **No a-priori resonance handle**: T3 failed; s missed both T1-fail atoms; 4/5 registered fails uncaught. Drop the
  AUC 0.848 "predictive flag" framing (PPV 0.09). State as a limitation at abstract level.
- **Angle sensitivity follows the material** (night 8, `model/night8_readout.txt`): TiO₂ PB 0.43–0.46 fs RMS, span up to +1.0 fs; Si₃N₄ PB/prop ≤ 0.18 fs. Older line: (`model/night7_readout.txt`): PB GaN ~0.08 fs RMS to sin 0.30 (robust); TiO₂ prop 0.27–0.61 fs
  RMS, span +0.3–1.0 fs (top atoms) — PB apertures 36–42 µm at f 64.67 mean edge NA ~0.27–0.31.
- **Disclose**: PR #64 fixed only the oblique normalization; no normal-incidence number changed (selftest identical).
- "Bloch beats bulk" is a prop-at-new-P claim (bulk ties on GaN/Si₃N₄ prop dev series).
- **Held-out PB: bulk n_g BEATS Bloch** (`research/r1/out/tables/table2_estimators.md`): RMS bulk 0.52 vs Bloch 0.78
  fs (n 6; pass 3/6 both; a·H 0.68, 4/6). Bloch's held-out edge is entirely prop pillars (0.28 vs bulk 0.98 fs,
  12/12 vs 6/12). Never write "Bloch beats bulk" without "for propagation-phase pillars".
  **[12-18 after round 4]** With #65 the held-out PB set is n 12 and this REVERSES: Bloch 0.57 fs (8/12) vs bulk 1.52
  (3/12) vs a·H 1.30 (5/12) (table2_estimators, regenerated). Bulk/a·H have no period dependence, so they miss the
  P 200/250 PB spans of round 4. Quote both: n 6 (#62+#63) bulk 0.52 < Bloch 0.78; n 12 (+#65) Bloch 0.57 < bulk 1.52.
  Never quote only the n 12 line: the n 6 reversal is the resonant-atom story and must stay visible.

## Mock review #5 additions (2026-12-18; `memory/r1-referee-review-5.md`, `model/period_bias.txt`)
- **Period bias is a stated limitation**: model/RCWA falls ~0.12 per +100 nm over the held-out set (p 0.004);
  high at P200 (5/5), low at P300 (8/11). The period lever has the right SIGN (substrate test 4/4, #65 5/6) but too
  steep a MAGNITUDE. Partly confounded with resonant atoms (most at P300). Never claim the period lever without this.
- **Resonant-atom split = diagnostic only** (needs the RCWA phase; does not carry to prop). Do not write "the model
  fails because of resonant atoms" as a finding; write "the failures coincide with atoms whose phase is not linear
  in frequency" and cite the split as exploratory.
- **Estimator comparison: stratify by period, never pool.** At P300 bulk ties Bloch on PB (0.56 vs 0.65 fs); on
  resonant PB bulk is closer 4/4. Bloch's PB advantage is that it tracks P.
- Round 5 planned for the next night (design in review-5 memo); not registered yet.

## Round 5 (#66, scored 2026-12-19; `model/test_round5.txt`, `model/period_bias_r5.txt`) — READ BEFORE WRITING
- **Verdicts:** Q1 span 7/8 (FAIL R5-4 GaN/SiO₂ H1.2 P300, 0.897 low); **Q2 mechanism 5/5 SUCCESS** (resonant
  libraries: model vs span of linear-phase atoms; caveat: in R5-2/R5-6 the cut doesn't change the span, so the
  informative cases are R5-1, R5-3, R5-4 — R5-4's Q1 fail is rescued at 0.929); **Q3 period direction 0/2 FAIL**;
  **Q4 a-priori resonance rule 6/6 SUCCESS** (material/substrate/P rule fixed before data). RMS 0.33 fs, bias −0.04.
- **Period framing [rewritten after mock review #6, `model/review6_checks.txt`]:** pooled held-out slope −0.10 per
  100 nm (p 0.004, n 34); with resonance + material + kind as covariates the P coefficient is −0.038 (p 0.27). But the
  all-linear Si₃N₄ PB H1.3 ladder still falls (−0.088 per 100 nm), and resonance onset itself depends on P. Say: the
  error grows with P mainly as non-linear-phase atoms appear; a residual linear-phase slope (−0.06 to −0.09) is not
  excluded; Q3 is a failed, underpowered registered prediction. NEVER write "composition effect" alone.
- **Q2 is weak evidence** (effective n 1; one-sided: cut span ≤ span). Quote the pooled post-hoc 5/9 raw vs 8/9 cut
  over all 9 held-out resonant PB, labelled exploratory. **Q4 is cut-sensitive** (6/6 at 0.35–0.45, 5/6 at 0.50) and
  its P 300 scope misses resonant R3-4 (P250) and R5-6 (P280). Print all 9 failed registered verdicts in one table.
- **Resonance now has a registered a-priori handle (Q4) and a registered mechanism test (Q2)**, replacing the T3
  failure as the last word: T3 (atom-level mode-beating score) failed; Q4 (library-level material/P rule) passed 6/6.
  Say both. The "no a-priori resonance handle" limitation narrows to "no atom-level handle".
- **Held-out headline (n 34, all five rounds):** Bloch RMS 0.42 fs, 28/34 in window; prop pillars 0.28 fs 12/12; PB n 20
  0.49 fs 15/20 (bulk 1.45). PB linear-phase n 11 0.19 fs (Bloch closer than bulk 11/11); PB resonant n 9 0.70 fs
  (bulk closer 7/9). Registered span predictions in window: 28/34 (#57 5/6, #62 6/7, #63 5/7, #65 5/6, #66 7/8; Table 1) [corrected 2026-12-19: "31/37" had counted the 3 #57 rule tests as spans].

## IN — as stated limitations
- **L1 LPA (night 3, `out/lpa-M12-cut.json`, fig 4):** 1D TiO₂ ridge supercells, 12 atoms, 13 points, M 12.
  TE: per-atom delay error RMS 0.30–0.47 fs; the in-supercell span is 0.30–0.57 fs SHORTER than the
  periodic span (all 7 arrangements). TM: per-atom RMS 0.65–2.09 fs; span error −2.35 to +1.13 fs; with the
  0.45 rad cut −0.20 to +1.09 fs. **The LPA error is the same size as the model error or larger**, so the
  paper's claims are about the periodic-library span (the quantity every library-based design uses), and the
  in-lens span is a stated open problem. Quote it relatively: TE in-supercell spans 17–33 % shorter (17.5–33.1 %), always
  the same sign, vs the model's 8 % MAPE. The TM cut row uses only 3–6 of 12 atoms. D_S is itself an LPA
  calculation, so L1 hurts the aperture/design claims, not "predicts the periodic span". The per-atom delay
  in a supercell (cell-averaged local zero order) is a definition: state it. 1D ridges couple more than 2D pillars (likely pessimistic): say so,
  but don't claim it as shown.
- **L2 Resonant atoms:** both pre-registered fails; the model has no resonance term. (12-17: an a-priori mode-beating
  flag, `model/resonance_flag.txt`, finds resonant atoms with AUC 0.85 and flags TiO₂ PB H1.2/H1.5, but NOT holes or
  R2-6: holes have no atom > 0.7 rad, so 'resonant' is wrong for holes — say 'span unstable under band sampling'.)
- **L3 Thin-H propagation-phase under-prediction:** prop H ≤ 0.6 µm bias −0.30 fs, MAPE 10 % (`fp_model_b13.txt`).
  Cause unknown. The single-mode Fabry–Pérot variant does NOT fix it (0.39 → 0.39 fs). **CORRECTED 12-17:** the
  old "FP is worse at H ≥ 0.8 (1.57 vs 0.34 fs)" was a 2π unwrap slip in `fp_model.py` (fixed); FP is NEUTRAL
  everywhere (all 0.34 → 0.33, H ≥ 0.8 0.34 → 0.33 fs). Never attribute thin-H to interface reflections; never
  say FP makes the model worse. WHY neutral (physics referee, check numbers yourself): FP fringe spacing in ω is
  Δω ≈ πc/(n_g H) ≈ 0.31 rad/fs for n_g 3, H 1 µm; the band 470–670 nm spans ω 2.81–4.01 rad/fs (1.2 rad/fs), i.e. ~4
  fringes, which average out of a least-squares slope. Thin H has fewer fringes, but FP still did not fix thin H.
- **Fig 2 physics (for the author):** n_g,Bloch > bulk n_g of the material at intermediate fill (e.g. 3.05 vs 2.85) is
  waveguide dispersion (the mode's field moves into the pillar as ω rises, adding to material dispersion); the
  turnover at high fill is the mode becoming bulk-like. Explain both where Fig 2 is described.
- **L4 Scope:** one band (470–670 nm), one f (64.67 µm; 2f checked on 5 libraries, item 9), lens in air, square-lattice pillars, single etch;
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

## PB Fourier-order convergence (2026-12-20, mcheck2 complete)
M10 vs M6 at 7 band points on three PB libraries (TiO₂ H1.2, GaN/Al₂O₃ H1.5, TiO₂ H1.5): span change 0.00 fs
except TiO₂ H1.2 at the 0.30 threshold (+0.38 fs = one marginal resonant atom pair, amp 0.313, fit RMS 0.61 rad,
removed by the RMS cut; ≤ 0.01 fs at 0.40–0.60). Claim: PB spans converged at M = 6 apart from resonant atoms at
the amplitude cut. Source: `sweep.py compare full mcheck2-M10`, DEVIATIONS 2026-12-19/20.
