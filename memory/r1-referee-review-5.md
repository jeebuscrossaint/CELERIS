# Mock review #5 (2026-12-18, after round 4 / #65 was scored)

One agent, referee + AE hats, read-only. Verdict **MAJOR revision**. Desk-reject ~25 % → ~20 %; referee
accept-after-revision ~55 % → ~60 % now, 70–75 % after items 1–4 + a round 5.

## Findings (verified by Claude, `research/r1/model/period_bias.txt`, exploratory)
1. **Period-dependent bias (top MAJOR).** model/RCWA falls with P: all held-out n 26 slope −0.123 per +100 nm
   (perm p 0.004); non-PB −0.085 (p 0.04); prop pillars −0.051 (p 0.13); PB −0.174 (p 0.04); fit_max ≤ 0.45 rad
   −0.074 (p 0.064). P200 5/5 above 1 (mean 1.052); P300 3/11 above 1 (mean 0.924). The round-4 P3 miss (model high
   5/6) and the R4-5 fail are this trend. Partly confounded with resonance (resonant PB 3/4 at P300) — within
   linear-phase libraries the slope halves and is marginal.
2. **Resonant-atom split is diagnostic, not mechanism.** Needs the RCWA phase (partly circular); confounded with P;
   does not carry to prop (six prop libraries with fit_max 0.52–0.70 pass, 0.92–1.02). Stable for cuts 0.40–0.60.
   No confirmatory test yet (#65 P2/P4 vacuous: no round-4 library had a resonant atom; #63 T3 failed).
3. **Estimator flip must be stratified.** Bloch's held-out PB win is the period lever: PB P200 Bloch 0.23 vs bulk
   3.04 fs; P250 0.59 vs 1.23; **P300 0.65 vs 0.56 (bulk ties/wins)**; resonant PB Bloch 0.95 vs bulk 0.45 (bulk
   closer 4/4); linear-phase PB Bloch 0.21 vs bulk 1.83 (Bloch closer 8/8). Honest sentence: at a fixed period bulk
   n_g is competitive for PB; only the Bloch estimate tracks P.
4. **Convergence/angle incomplete for PB**: mcheck2 (M10) and oblique-extra (TiO₂/Si₃N₄ PB, Si₃N₄ prop) still running
   at review time.
5. T2/T4 non-discriminating (carried from #4, text only).
Minors fixed 12-18: table 1 prints 1.1004 for R4-5; #65 P2 verdict "5/6 (no aggregate rule registered)"; figS2
caption "#57 cross (holes have no estimate) (n 1)".

## Claude's decisions
- Items 1–3 → freeze memo (claim shape) + `period_bias.py/.txt` + DEVIATIONS row. No compute needed.
- Round 5: DO IT, but next night (not started 12-18 ~05:00: mcheck2 + oblique-extra still on the CPU and an
  ~5 h run would reach into the author's day). Design (register before any data; tag r1-prereg-v5):
  - Libraries (M6, 13 points, w60): resonance-prone TiO₂ PB P300 H1.3, H1.4; GaN/SiO₂ PB P300 H1.0, H1.2;
    period ladder TiO₂ PB H1.0 P220, P280; Si₃N₄ PB H1.3 P220, P280. [As registered 12-19: prop dropped from
    the ladder, P 220/280 instead of 225/275 — see DEVIATIONS 2026-12-19.] Check each P against the substrate cutoff
    first (SiO₂ ~322 nm at λ_min) and the min-feature rule.
  - Q1 span window [0.90, 1.10] (same as #62–#65).
  - Q2 mechanism (fixed cut 0.45 rad): for every library with an atom above the cut, pred / cut-span in
    [0.90, 1.10]; success if ≥ 75 %; "inconclusive" if < 3 such libraries.
  - Q3 period direction: uncorrected ratio at P220 > at P280, for TiO₂ PB and Si₃N₄ PB (2 paired comparisons, both
    must hold). **Rejected the reviewer's "register the n 26 regression as a correction"**: fitting a slope on
    held-out data makes the model one-parameter and spends the zero-parameter claim; register the direction
    only, and report the slope as exploratory.
  - Q4 a-priori flag: optional; only if a Bloch-cache-only rule is fixed on the dev set first (DEVIATIONS row
    before registration). Skip if not ready — T3 already failed once.
