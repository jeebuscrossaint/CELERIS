# Mock review #6 (2026-12-19, after round 5 / #66 was scored)

One agent, referee + AE hats, read-only. Verdict **MAJOR revision**, better than #5. Desk-reject ~20 % → ~18 %;
referee accept-after-revision ~60 % → ~63 %, 73–78 % after items 1–4; ~50 % if a large M10 shift is hidden.

## Findings (verified by Claude in `research/r1/model/review6_checks.txt`, exploratory)
- **Q2 (5/5) is weak**: effective n 1 (only R5-4 changes verdict); one-sided by construction (cut span ≤ span).
  Pooled over all 9 held-out resonant PB: raw 5/9, cut 8/9 (R3-3 fails both); the cut changes the span in 7/9.
- **Q4 (6/6): timing clean** (commit e3b7df8 03:04:46, tag 03:05:08, issue #66 03:05, first round-5 JSON 03:18).
  Content mostly interpolation; GaN/SiO₂ is the informative part. Cut sensitivity: 6/6 at 0.35–0.45, 5/6 at 0.50.
  R3-4 (P250) and R5-6 (P280) are resonant OUTSIDE the rule's P 300 scope → scope too narrow; say so.
  Slip: `predict5.py:19` cites "DEVIATIONS 2026-12-18"; the row is dated 2026-12-19 (registered file, left as is).
- **Period**: regression ratio ~ P + resonant + material + kind: P coefficient −0.038 per 100 nm (perm p 0.27);
  resonant −0.074. BUT the all-linear Si₃N₄ PB H1.3 ladder still falls (P220 1.016, P250 1.089, P280 1.038, P300 0.944;
  slope −0.088). Q3 was underpowered (2 pairs, 60 nm, noise ~0.05). Resonance onset itself depends on P (TiO₂ H1.0
  fit_max 0.21/0.26 at P200/220 vs 0.89/0.87 at P250/280). → Honest framing: error grows with P mainly as non-linear-
  phase atoms appear; a residual −0.06 to −0.09 per 100 nm in linear-phase libraries is not excluded; Q3 = failed,
  underpowered registered prediction. "Composition effect" alone is a post-hoc rescue — do not write it alone.
- **Multiplicity**: 9 failed registered verdicts (6 spans: #57 holes, R2-6, R3-3, R3-4, R4-5, R5-4; rules: #63 T3,
  #65 P3, #66 Q3) — print all in one table. Round-cluster bootstrap: all 0.42 [0.28, 0.55] (= library CI); PB 0.49
  [0.29, 0.78] (library [0.28, 0.67]); non-PB 0.29 [0.27, 0.29].
- **Top MAJOR = PB convergence at M6** (mcheck2 lib 1 pb-TiO₂ H1.2: M10 +4.9 %). Finish mcheck2; if > 3 %, rebuild the
  resonant held-out PB (R5-4, R3-3, R3-4, R5-1) at M10, 13 points (~10 h) as a sensitivity row, not a rescore.

## Claude's decisions
- **STOP registering rounds; write.** Each extra round added a failed rule; a 6th reads as round-shopping.
- Items 2–4 done (review6_checks.py/.txt, DEVIATIONS, freeze memo). Item 1: depends on mcheck2 (running 12-19 04:48).
  If libs 2–3 also shift > 3 %, queue the M10 resonant-PB sensitivity rebuild for the next night (author OK first).
- Defensible headline (claim, not prose): zero-parameter fundamental-Bloch group-index estimate predicts single-etch
  periodic-library delay span to 0.42 fs RMS held out (28/34 within ±10 %; 28/34 registered spans over five rounds [corrected 12-19 from 31/37, which counted #57 rule tests];
  3 materials; P 200–300 nm); 12/12 prop pillars; linear-phase PB 0.19 fs, closer than bulk 11/11 (tracks P);
  under-predicts when non-linear-phase atoms set the span top, where bulk is as good or better (7/9).
- **12-20: item 1 closed.** mcheck2 3/3 done: M10 vs M6 shift 0.00 fs in libs 2–3; lib 1 +0.38 fs only at the 0.30
  cut from one marginal resonant atom pair (amp 0.313, RMS 0.61 rad, removed by the RMS cut). M6 converged; the M10
  resonant-PB rebuild is NOT run (DEVIATIONS 2026-12-20).
