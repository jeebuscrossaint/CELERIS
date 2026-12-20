# R1 → Applied Optics: the author's writing order (set 2026-12-14, after G3 + mock review #2)

The AUTHOR writes every sentence (Optica bans AI-generated text). Claude checks numbers, critiques drafts
and keeps the data honest. Numbers come ONLY from the files named here (13-point data, frozen at G3; the
post-freeze rows are exploratory and labelled so). Facts and caveats per result: `memory/r1-g3-freeze.md`.
Template: `paper/ao/r1-ao.tex` (Optica universal, ≤ 10 pages). Target submission ~2026-12-22.

**Before writing:** read JOSA B doi 10.1364/JOSAB.619255 (Ye et al., 2026-12-08) in the browser
(possible overlap; `memory/r1-literature-check.md` §2026-12-14).

## Write in this order (easiest-to-defend first; intro and abstract last)
1. **Methods** (§3): CELERIS RCWA (validation numbers from the selftest: 2D = 1D ~5e-12, energy 1,
   RCWA = TMM), the libraries (36 + 4 controls + 13 test; materials, H 0.4–1.5 µm, periods, 60 nm rule),
   13 band points 470–670 nm (`conv_b13.txt`: 7-pt biased high 5.2 %, 13 vs 25 pt 1.5 %), M (TiO₂ prop
   M = 10), the pre-registration protocol (#57, #62, tags, DEVIATIONS.md). Define MAPE; M = |m| ≤ 6 → 13
   orders per direction.
2. **Model** (§2) + **Fig 2**: span = H(n_g,max − n_g,min)/c of the fundamental Bloch mode; mode selection
   (2 % zero-order content; insensitive over 0.5–10 %, `thr_sensitivity.txt`); credit Lalanne 1999 for
   the Bloch effective index; PB uses (τx + τy)/2 (state it). Fig 2: n_g,B vs fill and P, above bulk.
3. **Accuracy** (§4) + **Fig 1** + **Table 1** (`research/r1/out/tables/table1_registered.md`: every registered
   prediction, 5 rounds, pass/fail) + **Table 2** (`table2_estimators.md`). [Updated 2026-12-19 after round 5; the old
   n 13 / "16 predictions" numbers are superseded.] Held-out first: 0.42 fs RMS, 28/34 in window (n 34; prop pillars
   0.28 fs 12/12; PB 0.49 fs 15/20; Bloch vs bulk vs a·H, n 33 without holes: 0.42 / 1.29 / 1.31 fs). Then the
   36-library development fit 0.34 fs, series-cluster CI [0.21, 0.45], R²(span/H) 0.91; bulk n_g 0.76 fs. Round-
   cluster bootstrap: all [0.28, 0.55], PB [0.29, 0.78] (`model/review6_checks.txt`). Print ALL 9 failed registered
   verdicts in Table 1 (spans: #57 holes, R2-6, R3-3, R3-4, R4-5, R5-4; rules: #63 T3, #65 P3, #66 Q3). Mechanism:
   linear-phase PB 0.19 fs (Bloch closer than bulk 11/11); resonant PB 0.70 fs (bulk closer 7/9) — the model
   under-predicts when non-linear-phase atoms set the span top (`period_bias_r5.txt`; freeze memo "Round 5").
4. **Period lever** (§5) + **Fig 3**: the #57 (P, w) tests first (Bloch 0.28 fs vs a·H 1.61, bulk 0.98),
   then the substrate-swap controls with magnitudes (model doubles the prop effect: say so). Fig 3 is an
   "estimate, not a bound"; the w50 point sits above the curves.
5. **Span → aperture** (§6) + **Fig 3/5** (PB unit-cell efficiency for the caption: library means 0.11–0.38,
   median 0.32, n 26, `model/pb_efficiency.txt`, periodic cell, not lens efficiency): PB span-limited (span + tolerance → D_S, 1.7 µm RMS, n 19, post-hoc
   cut labelled; all 22: 6.0 µm; `model/ds_model.txt` lines 57–58, fig3 caption; figS3's n 21 at f adds the T2 libraries); prop never above 20 µm (inferred coverage limit; Shrestha 2018 prior art).
6. **Limitations** (§7) + **Fig 4** (half column or supplement): LPA (TE spans 17–33 % shorter in a
   supercell), resonant atoms, period: error grows with P mainly as resonant atoms appear, a residual linear-phase
   slope (−0.06 to −0.09 per 100 nm) not excluded, #66 Q3 a failed underpowered test (never "composition" alone);
   PB Fourier order M6 (M10 check: shift only at the 0.30 cut, DEVIATIONS 2026-12-19), thin-H prop bias (FP does not explain it), scope (one band, one f).
7. **Conclusion + design guidelines** (§8): choose P near the substrate limit; PB to use the span;
   achievable-fraction table (`ceiling_b13.txt`, an estimate, never a "ceiling").
8. **Introduction** (§1) + **abstract**: delay-bandwidth limit (Presutti & Monticone; Miller & Monticone
   tutorial), prior estimates (Lalanne, Ren, Khalilian, Buisine, Yang, Poulton). Abstract numbers [2026-12-19]: 0.42 fs
   held-out (n 34, 28/34) / 0.34 fs development, zero parameters, vs 0.76 fs bulk; registered span predictions 28/34 in window (#57 5/6, #62 6/7, #63 T1 5/7, #65 P1 5/6, #66 Q1 7/8; Table 1) + T2 aperture 4/4 + rule tests 7/10 [corrected 2026-12-19: the earlier "31/37" counted the 3 #57 rule tests as spans] [12-19 after round 5; #66 Q2 5/5, Q3 0/2 FAIL, Q4 6/6] + substrate test pass + PB aperture T2 4/4; T3 resonance rule FAILS; T4 passes but only shows √f (naive baseline 22/22) [recounted 2026-12-18, was "14/16" before #63]; PB span-limited vs prop not.
9. **Back matter + cover letter**: Funding, Disclosures, Data availability (repo + Zenodo), AI disclosure
   (Claude Code; Opus 5 then Opus 5.5; code/analysis, text edited only), cover letter naming the Zenodo
   report as our preprint.

## Never claim
A bound/ceiling; a new mechanism; lens-level performance; validity for resonant/hole/free-form atoms;
beating a fitted model in-sample; "agreement" with Khalilian (we are 7–10 % above their delays: "consistent
with"); that Khalilian's estimate was wrong (it was a scale).
