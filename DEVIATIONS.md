# DEVIATIONS — changes made after the R1 pre-registration (#57)

Every change to the model, thresholds, filters, configs or analysis made AFTER the predictions in issue #57
was posted is logged here: date, change, why, and which results it affects. Results that depend on a logged
change are labelled **exploratory** in the paper. The pre-registered scripts are in `research/r1/model/`
(tag `r1-prereg-v1`) and are never edited.

| date | change | why | affects |
|---|---|---|---|
| 2026-12-05 | Added comparison baselines (Ren 2022 mode-phase-index span; Khalilian 2026 bulk-n_g ceiling) in a new script, gate G1 | Prior work found after #57 (Khalilian, arXiv 2611.40198, posted 2026-11-30) | Model-comparison table only; no prediction in #57 changes |
