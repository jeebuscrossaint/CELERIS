# Mock referee review #2 of the G3 results freeze (2026-12-14)

Two Opus agents reviewed the frozen results (`memory/r1-g3-freeze.md` + data files + figures), not text
(the author writes the text). A third refreshed the literature. Both reviewers: **major revision; ~50 %
eventual AO acceptance as frozen, 60–65 % after the fixes.** The rigour referee checked every frozen
number against the files: all matched except three of Claude's own, now corrected (conv_b13 7-point
reference; ceiling "2–13 %" → 5.5–12.7 %; Khalilian "3.6 fs exceeded by their own data" → their span is
3.48 fs). Integrity checks (#57/#62 vs scorers, nothing edited, every verdict reported): clean.

## Done the same day (no compute; DEVIATIONS rows 2026-12-14)
- Span → aperture closed for PB (`model/ds_model.txt`): span + no-engineering tolerance predicts PB D_S,
  RMS 1.7 µm, corr 0.98 (n 19, post-hoc 0.7 rad cut); all 22: 6.0 µm. Fig 5 redrawn on this axis.
- Out-of-sample baselines (`model/oos_baselines.txt`): registered Bloch 0.39 fs vs a·H 1.25 vs bulk 0.86 (n 12).
- Cluster bootstrap over the 6 height series + held-out row (`model/stats_cluster.txt`).
- `conv_b13.txt` regenerated on 13-point reference (still 8/9; ratio 2.6; union +0.08).
- Mode-threshold sensitivity (`model/thr_sensitivity.txt`): 0.5–10 % changes nothing.
- Freeze record corrected: dev set vs held-out, prop D_S wording (rises within GaN/Si₃N₄; never above the
  20 µm diffractive baseline; "coverage binds" is inferred), period magnitudes, LPA relative numbers.

## Open — Claude, no compute (next session, in this order)
1. **DONE 12-17 (`model/resonance_flag.txt`): per-atom AUC 0.848 PASS; library test NO — explains TiO₂ PB H≥1.2 D_S misses, not holes/R2-6.** **A-priori resonance flag** to replace the post-hoc 0.7 rad cut: e.g. zero-order content of the 2nd
   Bloch mode, or mode-count, from `neff_cache_M6.json`; test whether it flags holes, R2-6 and TiO₂ PB
   H1.2/H1.5 and NOT the passing libraries. If it works, the two fails and the two D_S misses get one
   predictive explanation. (rigour #4)
2. **DONE 12-17 (`model/pb_delay_def.txt`): engine already uses arg(a_cross); model-side gap ≤ 0.03 fs RMS in 20/22, TiO₂ PB H1.2/H1.5 0.7/1.0 fs.** PB delay definition check: τ = (τx + τy)/2 vs the group delay of arg(a_cross) when |tx| ≠ |ty|
   (existing library data). (review #1 item 7, still open)
3. **DONE 12-17 (e9aa17d).** Figure polish: fig 1 stars hide the substrate-swap rings (draw stars smaller / rings on top);
   fig 3 w40/w60 labels overlap, and the w50 RCWA point (0.483) sits above every model curve (state it);
   fig 4 title says lowercase "tio2".
4. **DONE 12-17 (`model/per_atom_all.txt`): pooled 0.40 fs RMS (prop 0.20, PB 0.45; TiO₂ PB H1.2/1.5 0.86/1.31).** Per-atom accuracy on all 36 libraries (only the test libraries have it, `per_atom_b13.txt`).

## Open — needs the author's go (long runs / compute)
5. **DONE 12-16 (night 4, `model/night4_readout.txt`): library binds in all 5; prop coverage 0.40–0.82 at D_S, PB 0.93–1.00.** Prop "coverage binds" measured, not inferred: an oracle picker (per site, minimise band phase error) +
   a phase–delay coverage metric + a second focal length, on existing library data. numpy, ~1 h.
   Also gives the focusing efficiency (mean |u|²) of the picked atoms (rigour #10). **Recommended.**
6. **DONE 12-16 (night 4): LPA adequate for D_S; full-wave Strehl 0.01–0.08 lower, never higher.** Full-wave lens check (editor #3): 1D cylindrical-lens supercell in RCWA for one PB and one prop library
   at two apertures; turns L1 into a measured correction. Uses the existing 1D multi-segment layer (PR #61).
   ~1–3 h. **Recommended if time allows before 12-22; otherwise the limitation stays as written.**
7. 2D pillar 1×N supercell LPA check: the engine has no multi-pillar 2D layer yet → C++ work + PR + CI.
   Not before submission; stays a limitation.

## Framing decisions (Claude, per the 12-06 rule; the author may overrule)
- Two main results: (i) zero-parameter span predictor, held-out 0.39 fs; (ii) whether the span limits the
  lens depends on the mechanism: PB span-limited (span + tolerance predicts D_S), prop not.
- Ren's estimator: contrast in the text (phase index by construction), not a third RMS panel. Fig 1 may
  keep two panels (Bloch, bulk). The author decides.
- Credit Lalanne 1999 for the fundamental-Bloch-mode effective index and period choice; claim only the
  group-index span law, its validation, the pre-registered tests and the aperture consequence.
- Not a bound, not a mechanism, not lens-level performance, not resonant/hole/free-form atoms.

## Literature refresh (12-14) → see `memory/r1-literature-check.md` §2026-12-14
No HIGH-overlap scoop. **The author must read JOSA B doi 10.1364/JOSAB.619255 (Ye et al., published
2026-12-08, "Physics-Constrained Device-Level Screening of Single-Layer Visible-Light Broadband Achromatic
Metalenses") in the browser** — no abstract was reachable; title suggests possible MEDIUM overlap.
