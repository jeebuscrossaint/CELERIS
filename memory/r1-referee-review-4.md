# Mock review #4 (2026-12-18, after round 3 + figure revision + oblique rerun; 2 agents: AE/figures, physics+stats referee)

## AE desk check + figures
- Desk-reject ~25 % (unchanged): figure fixes + round 3 lower it, Heiden & Jang 2022 raises it. Triggers: intro reading as
  "better estimate of a known quantity" with overlap (Heiden & Jang, Buisine Eq. 15, Khalilian, Poulton) left for the editor
  to find; a main text that reads like a lab diary (confirm/explore labels, deviations, post-hoc cuts) → ledger to the
  supplement, ONE table of registered verdicts in the main text.
- STALE: `r1-writing-order.md` item 8 "14/16 pre-registered pass" is wrong after #63 → recount before the abstract.
- Minimal claim set: (1) lattice-aware (Bloch) n_g predicts the library SPAN, zero parameters, 3 materials, H 0.4–1.5,
  prop + PB; held-out 0.39 fs (n 13) vs bulk 0.86, a·H 1.25 out of sample. Avoid "first mode-based GD model", "theory of
  the limit", "bound/ceiling", "outperforms bulk everywhere" (bulk ties on GaN/Si₃N₄ prop). (2) Period (+ min feature) is a
  span lever invisible to isolated-waveguide and bulk estimates ((P,w) tests 0.28 fs; #63 T1 prop 3/3); say the
  substrate-swap magnitude is ~2× too large; avoid "law", "the period sets the limit". (3) PB: span + measured tolerance
  predicts the Strehl-0.8 aperture a priori (T2 4/4) — an extension of Buisine Eq. 15; prop stays below it, the library
  (not the picker) binds. Avoid "we discover coverage limits", "aperture law", "f/2 confirms the model". Pre-registration =
  credibility, not novelty; Poulton gets credit for the lattice-mode group-delay idea.
- Tables: T1 = every registered prediction (#57, #62, #63 T1/T2: predicted, RCWA, ratio, window, pass/fail); T2 =
  estimators (Bloch, bulk, a·H, Ren: dev RMS, held-out RMS, period sign 4/4, per-series RMS) — replaces fig1's bulk panel.
  η_PM table → supplement or cut. Fig5b(b) → a sentence/row.
- Main text: Fig 1 (Bloch, single panel), Fig 2 (a) n_g vs fill + (b) span/H vs P, Fig 3 (PB | prop aperture, same axes),
  Fig 4 (LPA lens, stacked TE/TM, 1 column) + Tables 1–2. Supplement: S1 LPA per atom, oracle panel, f/2.
- Figure fixes: fig1 shrink stars / fade dev points, label the grey band "±10 % (registered window)", (a)/(b) labels; the
  n 20 / 0.49 fs line is not in the freeze ledger → add to heldout_stats or remove. fig2 state TiO₂ squares on SiO₂ H 1 µm,
  define fill; arrows in a separate strip (not at x > 0.9); arrow values (squares only 4.3/5.8/6.6) ≠ fig3 w60 line
  (squares+circles 4.48/5.9/6.55) → make equal or say so. fig3 state material, define w, one "w40, w60" label at P 300,
  vertical line at the SiO₂ cutoff λ_min/n_sub ≈ 322 nm. fig4 caption: LPA design, the test is the full-wave − LPA Δ;
  legend "band min: full 0.47 / LPA 0.55"; M 8 vs S1 M 12 explained. fig5a stars on the 4 registered T2 libraries, grey
  or supplement the f/2 points (√f only), x = D_pred with τ_tol defined (constant 2.56 fs), fix f/2 legend key. fig5b
  panel (a) beside 5a on the same axes; oracle panel → supplement; descriptive titles; f vs 2f by marker fill; text calls
  coverage an inference consistent with Buisine/Shrestha. S1: panel labels; TE span 1.71 vs TM 6.98 fs.

## Physics + stats referee: MAJOR, ~55 % → 65–70 % after M1–M4
- M1 held-out accuracy is mechanism-dependent: n 20 (all rounds) RMS 0.49 fs, bias −0.30, 14/20 under-predicted (sign
  p 0.12). Non-PB n 13: 0.29 fs, all pass; PB n 6 (R2-6, R2-7, R3-3..6): 0.78 fs [~0.43, 1.05], bias −0.62, 3/6 pass
  (dev PB was the best subset, 0.28). → headline n 20, split prop vs PB; claim validated for prop; PB under-predicted
  out of sample when one resonant atom sets the span top. (Referee's own classification: confirm in a script.)
- M2 period lever prop-only (PB at new P 0/2). Text; optional pre-registered round 4 on PB at off-dev periods (~3 h).
- M3 T2/T4 non-discriminating: D_pred = √(8fc(span + τ_tol)), τ_tol 2.564 fs = τ_req of the 20 µm standard lens; ±4 µm
  at ~35 µm accepts span errors ~±1.8 fs; a constant D (~33 µm) also passes T2 4/4; T4 = √f transfer only (prop also
  scales √2 at 2f). → score constant-D, bulk-chain, a·H-chain baselines under the registered windows; give each T2
  verdict's span tolerance; cite D ∝ √Δτ as known (Presutti–Monticone, Shrestha) — only the additive tolerance is new.
- M4 no a-priori resonance handle: T3 failed; s missed both T1-fail span-top atoms; 4/5 registered fails uncaught; drop
  AUC 0.848 "predictive flag" framing (PPV 0.09). Text.
- M5 angle/rotation sensitivity ~ model error (TiO₂ prop 0.27–0.61 fs at sin 0.30; TiO₂ PB rotation ~0.3 fs); PB D_S
  36–42 µm at f 64.67 → edge NA ~0.27–0.31. → oblique on pb-tio2 H1.0, pb-si3n4 H1.0, prop-si3n4 H1.0 (~2 h).
- M6 mcheck2 (M10) must finish — PB is the weak point.
- Minor: fig1 lead with n 20 split, bulk held-out stars; fig5a stars on T2 libs, +1–3 µm offset note, PB efficiency
  0.24–0.33 in caption; fig4 is 1D TiO₂ prop ridges (say so), LPA rule only 3 cases, report D_S not Strehl at fixed D;
  freeze items 1/3/4/7 cite round 3; "Bloch beats bulk" is a prop-at-new-P claim; disclose PR #64 scope (no
  normal-incidence number changed); report the systematic under-prediction (dev −0.15 → held-out −0.30 fs).

## Claude's decisions (2026-12-18 00:10)
- Do M1 + M3 analysis now (agent, new exploratory scripts, DEVIATIONS rows).
- Round 4 = PB at off-dev periods, PRE-REGISTERED before any data (issue + tag r1-prereg-v4) — turns the n 2 PB-at-new-P
  failure into a real test; either outcome is reportable. Compute after mcheck2, then M5 oblique (3 libraries).
- Text items (claim narrowing, M4, disclosures) → listed for the author in the freeze memo; author writes the prose.
