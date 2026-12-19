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
3. **Accuracy** (§4) + **Fig 1** + a table of all 16 pre-registered predictions with pass/fail:
   held-out 0.39 fs (13 spans, `stats_cluster.txt`) first; then the 36-library development fit 0.34 fs,
   series-cluster CI [0.21, 0.45], R²(span/H) 0.91; bulk n_g 0.76 fs; out-of-sample a·H 1.25 vs bulk 0.86
   vs Bloch 0.39 (`oos_baselines.txt`). Fails: holes, R2-6 (resonant span-setting atoms). Ren as a contrast.
4. **Period lever** (§5) + **Fig 3**: the #57 (P, w) tests first (Bloch 0.28 fs vs a·H 1.61, bulk 0.98),
   then the substrate-swap controls with magnitudes (model doubles the prop effect: say so). Fig 3 is an
   "estimate, not a bound"; the w50 point sits above the curves.
5. **Span → aperture** (§6) + **Fig 5**: PB span-limited (span + tolerance → D_S, 1.7 µm RMS, n 19, post-hoc
   cut labelled; all 22: 6.0 µm); prop never above 20 µm (inferred coverage limit; Shrestha 2018 prior art).
6. **Limitations** (§7) + **Fig 4** (half column or supplement): LPA (TE spans 17–33 % shorter in a
   supercell), resonant atoms, thin-H prop bias (FP does not explain it), scope (one band, one f).
7. **Conclusion + design guidelines** (§8): choose P near the substrate limit; PB to use the span;
   achievable-fraction table (`ceiling_b13.txt`, an estimate, never a "ceiling").
8. **Introduction** (§1) + **abstract**: delay-bandwidth limit (Presutti & Monticone; Miller & Monticone
   tutorial), prior estimates (Lalanne, Ren, Khalilian, Buisine, Yang, Poulton). Abstract numbers: 0.39 fs
   held-out / 0.34 fs zero-parameter vs 0.76 fs bulk; registered span predictions 31/37 in window (#57 8/9, #62 6/7, #63 T1 5/7, #65 P1 5/6, #66 Q1 7/8) [12-19 after round 5; #66 Q2 5/5, Q3 0/2 FAIL, Q4 6/6] + substrate test pass + PB aperture T2 4/4; T3 resonance rule FAILS; T4 passes but only shows √f (naive baseline 22/22) [recounted 2026-12-18, was "14/16" before #63]; PB span-limited vs prop not.
9. **Back matter + cover letter**: Funding, Disclosures, Data availability (repo + Zenodo), AI disclosure
   (Claude Code; Opus 5 then Opus 5.5; code/analysis, text edited only), cover letter naming the Zenodo
   report as our preprint.

## Never claim
A bound/ceiling; a new mechanism; lens-level performance; validity for resonant/hole/free-form atoms;
beating a fitted model in-sample; "agreement" with Khalilian (we are 7–10 % above their delays: "consistent
with"); that Khalilian's estimate was wrong (it was a scale).
