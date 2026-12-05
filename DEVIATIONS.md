# DEVIATIONS — changes made after the R1 pre-registration (#57)

Every change to the model, thresholds, filters, configs or analysis made AFTER the predictions in issue #57
was posted is logged here: date, change, why, and which results it affects. Results that depend on a logged
change are labelled **exploratory** in the paper. The pre-registered scripts are in `research/r1/model/`
(tag `r1-prereg-v1`) and are never edited.

| date | change | why | affects |
|---|---|---|---|
| 2026-12-05 | Added comparison baselines (Ren 2022 mode-phase-index span; Khalilian 2026 bulk-n_g ceiling) in a new script, gate G1 | Prior work found after #57 (Khalilian, arXiv 2611.40198, posted 2026-11-30) | Model-comparison table only; no prediction in #57 changes |
| 2026-12-05 | `sweep.py` gains per-library (P, w) overrides and the `pw` config (test B+C exactly as specified in #57) | Needed to build the pre-registered libraries | None (implements #57) |
| 2026-12-05 | #57 qualitative 2 ("the period moves the span far more than the minimum feature") is scored as: span change P300→P200 at fixed w = 60 nm (P300 w60 = the existing `full-M10` TiO₂ prop H1.0 library) divided by the change w40→w100 at P300, PASS if ≥ 2. Chosen before any test library was built; the model's own value is 2.4 | #57 did not quantify "far more" | Qualitative 2 only; the raw numbers are always reported |
| 2026-12-05 | `sweep.py` gains library kinds `holes` (air holes in a film, via the existing pillar/background arguments; no C++ change) and `cross`, and the `shapes` config (test A as in #57, M = 10 like the TiO₂ prop reference). The union is scored as the merged atom set of the pillar (`full-M10`), hole and cross libraries rather than a separate build | Implements #57 test A; atoms are filtered independently, so the merged set equals a union library | None (implements #57) |
| 2026-12-05 | R1.5: sweep outputs also store per-atom power efficiency (mean \|t\|² or \|a_x\|², per band sample) and a span curve thresholded in power; reports add a span column for atoms with phase-fit RMS ≤ 0.45 rad. Coverage uses a 2 µm diameter grid (was 4, 8, 12, 16, 20, 26.4, 32, 40) and adds `d_s_contig_um` (largest D with every smaller grid D passing); `d_s_um` keeps its original meaning | Reviewer risks (amplitude vs power efficiency; fit-RMS filter above Maréchal; coarse D_S grid) | Efficiency and D_S numbers; the published 36-library spans are rerun into `out/rerun-2026-12/` and must reproduce, not replace, `out/full` |
| 2026-12-05 | R1.9 external check `research/r1/model/r19_external.py`: Bloch model evaluated at Khalilian et al.'s published geometry (TiO₂, h 600 nm, p 400 nm) and compared with their published delays | Driggers 2016 AO editorial asks for validation against independent results | Exploratory; new script, no pre-registered number changes |
