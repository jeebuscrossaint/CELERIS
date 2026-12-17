# Mock review #3 (2026-12-17, results level; 4 agents: stats, physics, editor/novelty, reproducibility audit)

Verdicts: stats MAJOR (55–60 % → ~70 % with round 3); physics MAJOR (~55 % → 65–70 %); editor desk-reject 25–30 %,
acceptance ~55 % → ~65 %; audit: prereg integrity PASS, 24/27 outputs reproduce byte-for-byte, figures identical.

## Key findings
- Stats: held-out RMS 0.39 [0.22, 0.56]; Bloch's out-of-sample edge comes only from P/w changes (ties a strict lookup at
  the dev period) — the dev set ties P to material/substrate. Registered-window pass rates Bloch 11/13, bulk 5/12, a·H 2/12.
  PB aperture chain post hoc (τ_tol constant 2.56 fs; D_lib alone ~1.9 µm vs 1.7). 6 clusters too few. (`model/heldout_stats.txt`)
- Physics: TiO₂ spans set largely by non-linear atoms (phase-fit RMS > 0.25 rad: 60–85 % of TiO₂ prop span;
  GaN/Si₃N₄ 0 %) → "usable span" overreaches for TiO₂ (`robust_span.txt`); model tracks the cut span (ratio 0.99).
  Interface term ≈ 0 (`endcorr.txt`); per-length bias partly Laurent factorization (`modes_li.txt`). M-convergence of worst
  PB libs untested (→ mcheck2). PB rotation + oblique incidence untested (→ night 5). PB efficiency 0.24–0.33 must accompany
  any PB aperture claim. Holes: under-sampled reference, keep the registered FAIL.
- Editor: Buisine overlaps aperture/coverage (see r1-literature-check.md 12-17). Most publishable: zero-parameter span
  predictor + period lever. Filler: Ren panel, η_PM table, FP, threshold sensitivity, Khalilian p400 remark. Figures: fig1
  emphasize held-out stars, drop Ren; fig2 overlay per-atom RCWA n_g + span arrows per P; fig3 y-axis span (fs) or D_max;
  fig4 → supplement, replace with lens-level full-wave vs LPA Strehl; fig5 split PB (with 2f, f/2) vs prop (coverage).
- Audit: fixed 12-17 (Spearman avg ranks, 17–33 %, DEVIATIONS rows, manifest patterns, packer README, relative paths).
  Still open: r19_external.py / mconv.py rerun-and-diff on an idle machine (~0.5 h).

## Actions taken 12-17 (all exploratory unless registered)
- Round 3 pre-registered: issue #63, tag r1-prereg-v3 (T1 spans decoupling P/material, T2 a-priori PB D_S, T3 resonance rule,
  T4 PB D_S at f/2 on 22 dev libraries). Runs in `overnight.sh night5` (also PB rotation + oblique checks).
- mcheck2: M10 on pb-tio2 H1.2/H1.5, pb-gan H1.5 (7 points, vs out/full M6).
## Open after night 5
- Score round 3 (`model/test_round3.py`), comment on #63, freeze/DEVIATIONS.
- Read mcheck2 (compare spans vs out/full), pb-rotation, oblique.
- Figures per the editor's list (after round 3 data). Ledger confirmatory vs exploratory. Presutti–Monticone mapping.
- Editor-suggested, not done: prop_limit oracle coverage on all prop libs (n 3 → 29, ~1 h); designer map (model span/D_max vs H, P).
