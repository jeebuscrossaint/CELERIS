# CELERIS — session resume (handoff)

**Last updated:** 2026-12-20 02:00. **HEAD:** run `git log --oneline -25`.

## ▶ CURRENT STATE (2026-12-05 evening) — read this first
- **12-20 02:00 — night 10 DONE; no compute queued.** mcheck2 complete: PB converged at M6 (M10 change 0.00 fs in
  GaN H1.5 and TiO₂ H1.5; TiO₂ H1.2 +0.38 fs only at the 0.30 cut = one marginal resonant atom pair, amp 0.313, RMS
  0.61 rad) → M10 rebuild DROPPED (a6f3e83). Readiness audit fixes (a26e6ed): registered spans are **28/34** (the
  old "31/37" counted #57 rule tests), manifest + pack README + captions. Data tarball built and TESTED:
  `research/r1/out/celeris-r1-data-2026-12-20.tar.gz` (4.0 MB, 505 files, commit a6f3e83; tables regenerate
  byte-identical and figures run from the extracted archive alone). **Author:** (1) upload the tarball to Zenodo →
  DOI into r1.bib:190-196 + Data availability; (2) switch r1-ao.tex figure names (fig1_bloch_vs_rcwa,
  fig2_ng_and_span, fig3_aperture, fig4_lens_fullwave_vs_lpa, figS1-S4), then Claude deletes the stale PDFs in
  paper/ao; (3) write from memory/r1-writing-order.md (current numbers). **Claude next:** literature refresh
  12-21/22 just before submission; repack the tarball if any data file changes (pack refuses on a sha mismatch).
- **12-19 23:30 — night 10.** mcheck2 lib 3 (pb-tio2-on-sio2 H1.5, M10) restarted 23:02 (bg, ~3.5 h; STATUS-mcheck2).
  Done: PB efficiency for fig3 (`model/pb_efficiency.txt`: library means 0.11–0.38, median 0.32; caption computed),
  writing-order memo updated to n 34 (e568e9a). Pre-submission readiness audit agent running. **Next:** read lib 3 →
  update the mcheck2 DEVIATIONS row; act on the audit list.
- **12-19 09:50 — mcheck2 partial, compute KILLED for the author's day.** Mock review #6 done (a543657): STOP
  registering rounds, WRITE. mcheck2 M10 vs M6 (7 pts): lib 1 pb-tio2 H1.2 +0.38 fs only at thr 0.30 (≤ 0.01 fs at
  0.40+ → one marginal atom), lib 2 pb-gan-on-al2o3 H1.5 0.00 fs; DEVIATIONS row written. Lib 3 pb-tio2-on-sio2 H1.5
  killed mid-run (author asked; finish later). **Next (overnight only):** `bash research/r1/mcheck2.sh` (skips libs
  1–2, ~3.5 h) → `sweep.py compare full mcheck2-M10` → update DEVIATIONS row. If lib 3 shifts > 3 % at thr 0.40+,
  queue the M10 resonant-PB rebuild (R5-4, R3-3, R3-4, R5-1; ~10 h) with author OK; else drop it. Otherwise: the
  author writes; Claude non-compute support only.
- **12-19 04:50 — ROUND 5 SCORED (#66 comment posted, commit 9a40ed7).** Q1 span 7/8 (FAIL R5-4 0.897); Q2 mechanism
  5/5 SUCCESS; **Q3 period direction 0/2 FAIL** (flat P220→P280 at fixed material); Q4 resonance rule 6/6 SUCCESS.
  RMS 0.33 fs. Tables/figures read #66 (held-out n 34: 0.42 fs, 28/34; PB n 20 0.49 fs, 15/20; registered spans
  31/37). `period_bias_r5.txt`: pooled slope −0.10 (p 0.004) = composition (resonant libs at P300), not a fixed-
  material period error. Freeze memo has a "Round 5" section — READ BEFORE WRITING. mcheck2 restarted 04:48 (libs 2–3,
  M10; memwatch 3 GB). Mock review #6 next. **Next:** read mcheck2 → DEVIATIONS (lib 1: pb-tio2 H1.2 M10 8.21 vs M6
  7.83 fs at 7 points, +4.9 %).
- **12-19 03:06 — ROUND 5 REGISTERED + RUNNING.** Waited for the stardust session (peer Claude) to finish (it asked to
  keep ~3 GB RAM free; memwatch9 pauses the sweep below 3000 MB). Mode cache done (312 keys). Registration: commit
  e3b7df8, tag `r1-prereg-v5`, **issue #66** (8 PB libraries: R5-1..4 resonance-prone TiO₂ P300 H1.3/1.4, GaN/SiO₂
  P300 H1.0/1.2; ladder TiO₂ H1.0 + Si₃N₄ H1.3 at P220/P280; Q1 span, Q2 mechanism ≥ 75 %, Q3 direction both pairs,
  Q4 resonance rule 6/6). `night9` started 03:05 (round5 → score-round5 → tables → figures → manifest, ~4–5 h).
  **Next:** score → comment #66 (never edit numbers) → DEVIATIONS → freeze memo; then mcheck2 (`bash
  research/r1/mcheck2.sh`, lib 1 already done: pb-tio2 H1.2 M10 8.21 vs M6 7.83 fs at 7 pts) — only if the author
  isn't using the machine.
- **12-18 09:55 — compute KILLED for the author's day (author asked; rerun tonight).** Round-5 mode cache saved at
  201/312 keys (`model/neff_cache_round5_M6.json`); mcheck2 lib 1 pb-tio2 H1.2 done (M10 8.21 vs M6 7.83 fs at 7
  points, +4.9 %, not yet recorded), lib 2 pb-gan-on-al2o3 H1.5 lost mid-run. **Tonight, in order:**
  (1) `cd research/r1/model; NPROC=4 nice python round5_modes.py` (skips cached keys, ~111 jobs);
  (2) predict5.py → predict5.txt → DEVIATIONS row (Q4 rule fixed from existing data before registration) → commit
  predict5/test_round5/round5_modes/sweep.py round5 config (uncommitted now) → issue + tag r1-prereg-v5;
  (3) add `night9` to overnight.sh (round5 sweep --n-band 13 → test_round5 → tables/figures → manifest) → run;
  (4) after it, `bash research/r1/mcheck2.sh` (sweep skips the existing lib-1 JSON). Never overlap (3) and (4).
  Design: `memory/r1-referee-review-5.md`.
- **12-18 04:30 — ROUND 4 SCORED (#65 comment posted, commit 91c61fd).** P1 5/6 PASS (FAIL R4-5 GaN/Al₂O₃ P200 at
  ratio 1.1004 — over the edge by 0.0004, counted a fail); P2 = P1 (no atom over 0.45 rad); P3 direction NOT supported
  (model HIGH 5/6); P4 vacuous. RMS 0.22 fs. Exploratory `model/heldout_r4.txt`: held-out n 26 RMS 0.44 fs, 21/26; PB
  n 12 0.57 fs 8/12; **PB split by resonant atoms: linear-phase n 8 0.21 fs 7/8, resonant n 4 0.95 fs 1/4** (post-hoc;
  cut fixed 12-17). Table 2 regenerated: held-out PB n 12 Bloch 0.57 vs bulk 1.52 (n 6 was bulk 0.52 < Bloch 0.78 —
  quote both). Freeze memo + writing order updated (registered spans 24/29). Tables/figures regenerated, `make figs`
  done. **Author note: `paper/ao/r1-ao.tex` still includes the OLD figure names** (fig1_estimates_vs_rcwa,
  fig2_ng_vs_fill, fig3_design_chart); new names: fig1_bloch_vs_rcwa, fig2_ng_and_span, fig3_aperture,
  fig4_lens_fullwave_vs_lpa, figS1–S4 (captions in research/r1/out/figs/captions.md). Old PDFs left in place so
  the build doesn't break. Still running: oblique-extra (night8), mcheck2. Mock review #5 started.
- **12-17/18 NIGHT 7 (author: "keep going, it's the next night"; started 23:02).** (1) Oblique bug found: NOT a
  library mapping bug. Prop TiO₂ θ0 mismatch = ONE atom (Rect 0.745, fit RMS 0.40 rad) with a 2π unwrap slip;
  the other 14 match. Real bug = ENGINE: off normal incidence `solve_rcwa_2d` took (Ex0,Ey0) as mode amplitudes
  and divided t by incident Ex → (0,1) at φ90 gave |t|~1e17 (**night-5 PB φ90 rows were garbage**, "0.7 fs RMS"
  in DEVIATIONS 12-17 row is wrong), s-input T = 1/cos²θ in free space. **PR #64 merged**: exact tangential
  input, Jones-column outputs, per-power R/T; selftest [23] oblique slab == TMM 9e-16; normal incidence
  identical. `oblique_check.py`: φ90 = φ0 with fin rotated 90° (checked 4e-13), y-scale calibrated from free
  space (works on old + new engine), ambiguous-unwrap atoms listed. **The pip venv module is still the OLD
  engine** (rebuild/reinstall only when no compute runs). (2) W1 lit repeat done: **cite Heiden & Jang 2022**
  (isolated-waveguide per-atom delay; supplement read — no lattice → Bloch distinction stands). (3) Figures per
  editor list committed (fig1–5, fig5a/b, figS1; fig4 = lens full-wave vs LPA). Compute: `night7` chain
  (scratchpad script) = oblique rerun → mcheck2 (M10, ~3 h). **Next:** read oblique → DEVIATIONS row correcting
  12-17; read mcheck2; mock review #4.
- **12-18 00:30 — night 7 cont.** Oblique rerun DONE (`model/night7_readout.txt`, DEVIATIONS 12-18): PB GaN ~0.08 fs
  RMS both planes; prop TiO₂ 0.27–0.61 fs, top atoms angle-sensitive. **Mock review #4** (`memory/r1-referee-review-4.md`):
  MAJOR ~55 % → 65–70 %; PB held-out weak (0.78 fs, 3/6; prop 0.28 fs, 12/12 — `model/heldout_split.txt`); T2 matched
  by constant D 32 µm, T4 never tests the model (`model/t2t4_baselines.txt`); claim narrowing in r1-g3-freeze.md.
  **Round 4 PRE-REGISTERED: issue #65, tag r1-prereg-v4** (6 PB libraries off the dev periods; P1 span, P2 cut span,
  P3 direction, P4 mechanism). Running: `night8` (round4 ~1 h → score → oblique-extra ~2 h) in parallel with mcheck2
  (M10, 3 PB libs). **Next:** score round 4 → comment on #65 (never edit numbers) → DEVIATIONS; read mcheck2 +
  oblique-extra; figures for review-4 (fig1 n 20 split, fig5a stars, merge fig2+3, tables 1–2).
- **12-17 07:55 — NIGHTS 5+6 DONE, ROUND 3 SCORED (#63 comment posted).** T1 5/7, T2 4/4, T3 4/7, T4 19/20 (naive 22/22).
  Readout `research/r1/model/night5_readout.txt`. Prop oracle: library binds 32/32. PB rotation: GaN at raster floor, TiO₂
  ~0.3 fs RMS. Oblique: PB GaN valid; **prop TiO₂ oblique rows INVALID (θ0 mismatch 5.56 fs) — fix oblique_check.py**.
  mcheck2 (M10) resumed 07:44, still running. **Next:** fix oblique prop bug + rerun (~30 min); read mcheck2; figures
  per review-3 list; author decides framing of the PB-at-new-period T1 fails.
- **12-17 (overnight, author: "work with agents, run any compute they recommend, until I wake"):** review-2 items 1–4 done;
  FP unwrap bug fixed (FP neutral); **mock review #3** (4 agents) → `memory/r1-referee-review-3.md` (all MAJOR, ~55 % → ~70 %
  with round 3). **Round 3 PRE-REGISTERED: issue #63, tag r1-prereg-v3** (predict3.txt; scorer `model/test_round3.py`).
  Running/queued (check `research/r1/out/STATUS-*`): `mcheck2` (M10 on pb-tio2 H1.2/1.5, pb-gan H1.5, 7 pts, compare vs
  out/full), `night5` (round 3 + f/2 + PB rotation + oblique), `night6` chained after night5 (prop oracle coverage on 32
  prop libs + audit reruns). **Next:** score round 3 → comment on #63 (pass/fail, never edit numbers) → DEVIATIONS +
  freeze; read mcheck2/rotation/oblique/prop-limit-all; figures per editor list (review-3 file); confirm/explore ledger.
  Buisine read in full: their Eq. 15 = our span→aperture formula (cite); see r1-literature-check.md.
- **12-16: NIGHT 4 DONE (22:53–23:51, all exit 0, engine 266ad930). ALL planned R1 compute is now done.**
  Read with the pre-fixed rules: `research/r1/model/night4_readout.txt`, DEVIATIONS row 2026-12-16.
  (i) LIBRARY BINDS in all 5 libraries at f and 2f; prop coverage at D_S 0.40–0.82 (measured now), PB 0.93–1.00;
  PB oracle 2–8 µm worse than the picker (not an upper bound). D_S(2f)/D_S(f) 1.33–1.56 ≈ √2.
  (ii) LPA ADEQUATE for D_S: full-wave − LPA ≤ 0.042 where the rule applies; full-wave always lower (−0.01…−0.08).
  Only item 7 (2D 1×N supercell, C++) is left as a limitation. **Next (no compute):** review-2 items 1–4
  (a-priori resonance flag first); add night-4 numbers to `r1-g3-freeze.md` as post-freeze exploratory.
- **SPRINT MODE** (author, 12-05): JOSS parked, cadence rule dropped (CLAUDE.md "Process rules"). Research
  scripts/docs go straight to `main`; PRs only for C++ engine/bindings/CI. Paper honesty rules stay.
- **COMPUTE ONLY WHEN THE AUTHOR SAYS GO** (or overnight). Do all code/analysis/writing without asking.
- **The author writes all AO paper text** (Optica bans AI-generated text, confirmed on Optica's site). Claude
  writes private practice drafts in `paper/ao-practice/` (excluded from git) + critiques the author's text.
- Dated plan + gates: `memory/r1-ao-plan.md` (submit ~2026-12-22, compressed 12-07). Venue facts: `memory/ao-venue-research.md`
  (W0 DONE: AI policy, text recycling, fees ≤10 pages, checklist, 2016 Driggers editorial). Novelty:
  `memory/r1-literature-check.md` (Khalilian 2611.40198; Poulton 2023 read: group delay only as a future
  direction — cite as the proposer).
- **Done 12-05:** R1.1 (model scripts committed unchanged, hashes match #57, tag `r1-prereg-v1`, `DEVIATIONS.md`);
  **G1** (`research/r1/model/g1_baselines.txt`: Bloch RMS 0.50 / MAPE 8 % vs Khalilian bulk-n_g 0.80 / 23 %,
  Ren phase-n_eff 2.82 / 53 %; period signs 4/4 vs 0/4; Khalilian's "ceiling" broken by 14/36 — Claude
  recommends PASS, author not yet explicit); R1.3 + R1.4 CODE (`sweep.py` configs `pw`, `shapes`, kinds
  `holes`/`cross`; scorer `research/r1/model/test57.py`); R1.5 CODE (power efficiency, 0.45 rad cut, 2 µm D_S
  grid). All smoke-tested at M=3 (seconds) — no real test library built yet.
- **Compute queue (author starts):** `research/r1/overnight.sh night1` (~5–6 h: #57 tests pw + shapes → scorer →
  their coverage → rerun of full/full-M10 into `out/rerun-2026-12/` for power numbers), then
  `research/r1/overnight.sh night2` (~5 h: 2 µm-grid coverage). After night1: `test57.py` output = gate G2;
  `sweep.py compare full rerun-2026-12/full` must show ~0 change.
- **Done later 12-05:** R1.8 (PR #60, MKL RPATH; no LD_LIBRARY_PATH needed now); R1.9 (Khalilian/Chen external
  check, `research/r1/model/r19_external.txt`); R1.6 code (PR #61: Segment1D supercells, complex amplitudes,
  AND a fixed 1D stack-solver branch bug; `research/r1/lpa_check.py`, first look in r1-coherence-review.md:
  LPA span error NOT small in 1D, converged run in night1); R1.7 manifest (`research/r1/manifest.py`) +
  Buisine-matched library dropped (reason in r1-ao-plan.md); figures (`research/r1/figures.py`: fig1–3 done
  from existing data, fig4 LPA after night1, fig5 D_S after night2); `pack_data.py` (Zenodo archive);
  PB picker tie fixed. Practice draft `paper/ao-practice/01-methods-model.tex` (local only).
- **12-06: night 1 done (all exit 0). G2 PASSED 8/9** (holes fail 0.785; scorecard on #57); rerun reproduces
  42 libraries to 1e-10 fs; LPA converged (1D: 0.3–0.9 fs per atom). Per-atom model RMS 0.32 fs on 127 test
  atoms; span misses = single extreme atoms (`model/per_atom.txt`). Design rule (`model/ceiling.txt`):
  substrate → max period → η (TiO₂ silica ≈0.50 vs sapphire 0.44). fig1 shows the held-out tests.
  **Author delegated all research calls to Claude (12-06)**; author writes text + must defend numbers (G4).
- **MOCK REVIEW #1 (3 Opus referees, 12-06): all MAJOR REVISION (~30–60 %).** Findings + actions:
  `memory/r1-referee-review-1.md`. Round-2 pre-registration posted (#62, tag r1-prereg-v2). Practice paper:
  `paper/ao-practice/practice-paper.tex` (local) — rewrite after nights 2–3.
- **NEVER clock-schedule compute** (12-07: an auto-started night 2 hit the author mid-use; killed). Night batches
  run only when the author says go: `research/r1/overnight.sh night2b|night3` (see the script's header).
- **12-07: night 2a done (all exit 0, 02:11–05:05).** ROUND 2 (#62): **6/7 pass + substrate test pass**
  (silica 6.20 vs sapphire 6.33 fs, 2.1 %). R2-6 TiO₂ PB H0.7 FAIL 0.79: span set by resonant atoms (fit RMS
  0.49/0.74 rad); 25-pt span identical → not aliasing. `model/test_round2.txt`, `model/conv_b13.txt`.
  7-pt spans biased high (median 5.2 %, max 8.5 %); 13 vs 25 pt median 1.5 % (max 3.6 %, holes excluded).
  #57 rescored at 13 pt: still 8/9, B+C ratios closer to 1 (1.02/0.92/1.01/1.03). Holes has NO stable span
  (1.51 fs at 13 pt, 0.34 at 25): resonant atoms. Both pre-registered fails = resonant span-setting atoms.
- **Next compute (author says go):** night 2b (~6 h: the 36 full + full-M10 TiO₂ prop libraries at 13 pt),
  then night 3 (D_S coverage on all 13-pt libraries + lpa-M12-cut). Then G3 freeze (Claude decides).
- **12-14 (day): G3 FROZEN + mock review #2 done** (HEAD after this: see git log). Read, in order:
  `memory/r1-g3-freeze.md` (what is in/out, every number + source file), `memory/r1-referee-review-2.md`
  (~50 % → 60–65 % acceptance; open items 1–7), `memory/r1-writing-order.md` (the author's section order).
  New results (exploratory, DEVIATIONS): PB aperture = span + tolerance (1.7 µm RMS, n 19); out-of-sample
  Bloch 0.39 vs a·H 1.25 vs bulk 0.86 fs; held-out 13 registered spans 0.39 fs; cluster CI [0.21, 0.45];
  threshold insensitive 0.5–10 %. figures.py now reads 13-point data (it read 7-point before: fixed).
  **Next (Claude, no compute):** review-2 open items 1–4 (a-priori resonance flag first).
  **Night 4 READY, not run** (items 5 + 6; author said "prob tonight", wait for their go):
  `research/r1/overnight.sh night4` (~1.5–2 h; reading rules fixed in DEVIATIONS before running). **Author:** read JOSA B 10.1364/JOSAB.619255; start writing
  Methods per `r1-writing-order.md`.
- **12-14: night 3 done (all exit 0, 00:09–03:43, engine 266ad930, HEAD bd2918d).** D_S (2 um grid) on all
  13-pt libraries: pw, shapes, round2m10/m6, control, full-M10, full; figs 2-5 regenerated; manifest 352 files.
  LPA M12 with the 0.45 rad cut: per-supercell span error still up to +0.995 fs (random2), so the cut does NOT
  remove the LPA span error. Logs: research/r1/out/logs-night3/. **All planned R1 compute is done.**
  **Next (no compute):** G3 freeze (Claude decides, record why), mock review #2, writing order for the author.
- `paper/ao/`: skeleton + r1.bib + Optica universal template (author installed texlive-fontsextra/latexextra;
  still needs `texlive-plaingeneric` for binhex.tex). Practice drafts 00/01/03/04/09/10 in paper/ao-practice/.
- **Next (no compute):** rewrite practice paper with round 2 + resonance-limit framing; missing citations;
  text errors from review #1; then after nights 2b/3 → G3, mock review #2, hand the author the writing order.
- PB picker "mismatch" on the `smoke` config was an exact tie (a PB rectangle and its transpose, same delay to
  3e-15); the check now accepts equal-cost picks (fixed 12-05).
- **MKL:** `export LD_LIBRARY_PATH=$HOME/.venvs/celeris/lib` before `~/.venvs/celeris/bin/python`.
- Author's Helium browser has Claude in Chrome: read bot-walled publisher pages through it.

## 2026-12-04 (later) — VENUE RETHINK: R1 paper to Applied Optics first (author agreed to A+B+C)
- JOSS desk-reject data (joss-reviews issues, 2026-01..08): 62% rejected; CELERIS's profile (solo, no outside
  engagement, AI-heavy, impact = own Zenodo report, Sep-2026 commit gap) matches rejected cases (#11620, #11479).
  Recommended: publish R1 in Applied Optics first (free route; voluntary page charges), then JOSS with a
  peer-reviewed use. (Author agreed 12-04: AO first; JOSS 12-17 is off.)
- New prior art: Yang, Appl. Opt. 65, 11585 (2026-11-06), solo, single-etch GaN achromat via ΔOPL;
  must be cited.
- R1 extensions agreed (A+B+C): A = more shape families (holes, ring, cross); B = period/fill-range lever;
  C = minimum-feature axis 40/80/100 nm. Est. 30–45 CPU-h (R1 so far = ~11 CPU-h). The MKL build (~3×) is
  the cheap speedup; GPU only does far-field (GPU eigensolve = recorded negative).
- Framing: one question ("what limits the single-etch fraction of the bound?") with a predictive model
  (an effective-index / delay-line model), so that A/B/C test the model and are not a blind sweep.
  Fit the model to the existing 36 libraries FIRST (zero compute).
- **MKL is on in ~/.venvs/celeris** (pip mkl-devel/mkl-include 2026.2.2, module rebuilt with
  -DCELERIS_USE_MKL=ON). Measured: PB GaN H0.6 336 → 127 s, prop GaN H1.0 25 → 12 s (2.1–2.6×), atoms
  identical to ≤3e-9. **Runtime needs `export LD_LIBRARY_PATH=$HOME/.venvs/celeris/lib`** (no RPATH to
  pip's libmkl_rt.so.3, so the import fails without it). Put the export in overnight scripts. Candidate issue:
  set the install RPATH to the MKL dir on Linux.
- **Pre-registration: issue #57** (predictions for the (P,w) and shape tests, with model-script sha256 hashes;
  scripts in research/r1/out/coherence-2026-12-04/, gitignored, so commit them UNCHANGED to
  research/r1/model/ in the test PR). Literature check: memory/r1-literature-check.md (closest prior = Ren
  2022 Nat Commun Eq. 1, κ ∝ H·Δn_eff; the group-index closure and the period lever were not found). Next: add
  Ren's phase-n_eff baseline, then the B+C test PR (4 TiO2 prop libraries at M=10).
- Author: "yeah basically yeah", i.e. AO-first plan accepted. Opus coherence-review agent spawned 12-04
  (report → session scratchpad coherence/REPORT.md, volatile; copy key findings here).

## SESSIONS 2026-11-29 → 12-01 — #46, #2, #48 closed (PRs #47, #49, #50)
- paper.md now cites the Zenodo report + names Opus 5 → 5.5. ROADMAP §J research impact ticked
  (on the part-2 branch).
- Branch `docs/python-docstrings-2` (pushed, commit 129368f, **NO PR yet**): last 53 fields +
  MetaAtomSpec ctor; `tests/python/check_docstrings.py` (fails on any undocumented binding;
  verified: 53 failures on the old module, 0 on the new) added to CI; ROADMAP API docs ticked.
  Local: pip install ., example 01, check_materials, selftest all exit 0.
- JOSS review dry run (issue #48): clean clone + venv `pip install .` OK, all 7 examples exit 0
  (~23 min total). Fixes on branch `docs/joss-dryrun-fixes` (pushed, f4a0308, NO PR): README
  Linux build + 7 examples, selftest count 59, pyproject author/classifier, bib arXiv DOIs,
  untrack imgui.ini. Asked author about SURROGATE.md + metalens_software_build_plan.html (root clutter).
- **11-30: #2 CLOSED via PR #49** (CI 3/3; CI log shows "all bindings documented").
  Branch `docs/joss-dryrun-fixes` also removes metalens_software_build_plan.html (author OK).
- **12-01: #48 CLOSED via PR #50** (CI 3/3; JOSS draft built on push). imgui.ini now untracked +
  ignored; planning HTML removed.
- **12-02: #51 CLOSED via PR #52** (version 1.1.0 everywhere, CHANGELOG [1.1.0] dated 12-02).
  **v1.1.0 RELEASED 12-02** (author OK; tag on a2aae55). Zenodo v1.1.0 DOI
  **10.5281/zenodo.24758485** (concept 10.5281/zenodo.21891345). #3 closed.
- **12-03: #53 CLOSED via PR #54** (CI 4/4): paper.bib key `celeris_v1_1` = v1.1.0 version DOI
  10.5281/zenodo.24758485; paper.md "Version 1.1.0 is archived on Zenodo". README/CITATION.cff keep
  the concept DOI. Required pre-submission work is now DONE.
- **12-04: #55 CLOSED via PR #56** (CI 5/5): `python` CI job is a matrix 3.9 (ubuntu-24.04 —
  setup-python has no 3.9 for ubuntu-latest = 26.04), 3.12, 3.15 (newest stable; NOT 3.14).
  pyproject classifiers 3.9–3.15. Local 3.9.25 venv: install/ex01/materials/docstrings/R1 smoke OK.
  Untracked generated files (celeris_arxiv.tar.gz, celeris_validation.txt, research/r1/compare-M10.txt)
  kept on disk, hidden via .git/info/exclude (local only, 12-04). Tree is clean.
- *(SUPERSEDED 12-05 by the Applied Optics plan above)* NEXT (12-05): nightly CI job running all 7 examples (~23 min; schedule only). Then: audit item (5) cmd_reproduce.cpp:109 (12-09),
  final JOSS PDF read (12-11), submission prep (12-14). Submit ≥ 12-17 (author).
  R1 journal paper: maybe spring/summer 2027 (do not raise before submission).

## 2026-11-28 (later) — LONG-FORM REPORT PUBLISHED ON ZENODO
- Report v1: DOI **10.5281/zenodo.24635653**; concept (all versions) **10.5281/zenodo.24635652**
  — cite the concept DOI in paper.md. Related works: Documents software concept DOI
  10.5281/zenodo.21891345; Is supplemented by the GitHub repo. CC BY 4.0. PDF md5 283e5c6d….
  Logged in memory/research-use.md.
- AI model versions (author, 11-28): **Claude Opus 5, then Claude Opus 5.5**, via Claude Code
  (author unsure of the exact switch date — do not state one).
- **PR #47 OPEN (Closes #46)**, CI 4/4 green: paper.md cites the report (`celeris_report`),
  AI = Opus 5 → 5.5. 1,615 words incl. captions (no trim needed). **Merge on 11-29.**
  Then #2 part 2; v1.1.0 (#3); submit ≥ 12-17.

## SESSION 2026-11-28 — Python docstrings part 1 (#2, PR #45 merged)
- Audit (walk `celeris._celeris`: funcs, classes, methods, properties; flag empty/signature-only
  `__doc__`) found 122 gaps, all fields/ctors/4 methods; module functions were all documented.
  PR #45 fixed 63 (RCWA types, UnitCellLibrary, height search, MetalensDesign, PhaseProfile,
  FocalAnalysis, PsfMap). Audit script was in the session scratchpad (gone); rewrite it.
- **NEXT (part 2, closes #2):** the remaining 53 fields: JonesMatrix, HwpAtom, PbVerifyPoint,
  PbMetalensDesign, DispersiveAtom, MetaAtomSpec (+ctor), DispersiveLibrary, AchromaticDesign,
  AchromaticFocalPoint, DispersivePbAtom, DispersivePbLibrary, PbAchromaticDesign. Add the audit
  as `tests/python/check_docstrings.py` in CI (skip pybind enum `__init__`/`value`).
  Then: Zenodo DOI (author) → paper.md → v1.1.0 (#3) → submit ≥ 12-17.

## SESSION 2026-11-27 — C++ API reference complete (#1 closed, PR #44)
- io/ + cuda/ Doxygen'd (@file/@brief/@param/@return), celeris::cuda namespace page, Doxyfile
  INPUT covers all of src/celeris/ (smatrix.hpp still excluded). Overview table gained materials/
  io/ cuda rows. doxygen 1.18 exit 0. CI 3/3 (no paper job: paper paths untouched).
- Closed as not planned 11-26: #4 (arXiv, no endorser) and #13 (fill×height achromat).
- Zenodo DOI for the long-form report: NOT yet received from the author.
- **NEXT:** Python docstrings #2 (~78 bindings, ~6 documented; split in 2 PRs) → once DOI
  arrives: `paper.md` impact link + AI model versions + trim ~100 words → v1.1.0 (#3) →
  submit ≥ 12-17.

## SESSION 2026-11-26 — long-form ready for Zenodo (#42, PR #43 merged)
- Abstract range fixed (13–68 %, ~30–55 % plateau for H ≥ 0.8 µm). Data availability names the
  R1 commit range baa9af0–474fd82 (solver unchanged; only 70bbd74 binding added).
- `paper/longform/ZENODO.md` = upload fields (Report, CC BY 4.0, ORCID, related ids).
- elsarticle.cls + elsarticle-num.bst now in ~/texmf → `latexmk -pdf paper.tex` works in place.
- Author read Sec. 8 on 11-25 ("good enough").
- **NEXT:** author uploads `paper/longform/paper.pdf` to Zenodo per ZENODO.md → record DOI →
  `paper.md` research-impact link + AI model versions + trim ~100 words (1,671 now, JOSS max
  1,750) → API docs io/ + cuda/ (#1) → Python docstrings (#2) → v1.1.0 (#3) → submit ≥ 12-17.

## SESSION 2026-11-25 — R1 section in the long-form report (#40, PR #41)
- Issue #40 + branch `docs/r1-longform`: new Sec. 8 "Application: the single-etch achromatic
  limit" in `paper/longform/paper.tex` (metric, Table 3 = 36-library span/η_PM at thr 0.30 with
  TiO₂ prop at M10, 4 observations incl. substrate control + PB efficiency collapse at thr 0.70,
  Table 4 = D_lib vs D_S at H1.0 and range H0.6–1.5, caveats). Abstract/conclusions/limitations/
  AI declaration updated. Bib: `presutti2020`, `buisine2026`, `siefke2016` (Crossref/arXiv-checked;
  P&M page given as 624 only — Crossref had no end page). `paper.md` untouched.
- **#40 CLOSED 11-25** via PR #41 (CI 4/4 green). Author still to read Sec. 8 before Zenodo.
- Local LaTeX build: system TeX lacks `elsarticle.cls`/`elsarticle-num.bst`. Worked by copying
  `paper/` to a scratch dir with `elsarticle.cls` (from `celeris_arxiv.tar.gz`) + the CTAN bst;
  `latexmk -pdf` → 0 warnings. NOTE `celeris_arxiv.tar.gz` (untracked) is now stale vs the new section.
- **NEXT:** merge #41 → Zenodo upload of the long-form PDF (author uploads; Claude prepares
  metadata) → `paper.md` impact links + AI model versions → API docs materials/io/cuda (#1/#2)
  → v1.1.0 (#3) → submit ≥ 12-17. One PR per day.

## SESSION 2026-11-23 (overnight 11-22→23) — ALL R1 COMPUTE DONE; #33 #34 #36 closed
- Overnight script `research/r1/out/overnight.sh` (gitignored; setsid+nohup+systemd-inhibit,
  per-step exit codes in `research/r1/out/STATUS`) — 5/5 steps exit 0, 21:46→03:23. **This
  pattern works; reuse it for any future long run.** (Night of 11-21 was lost: a
  `while pgrep -f "<pattern>"` waiter matched its own command line. Never pgrep-wait; wait
  on a PID with `kill -0`.) M check details: #34 comments 7074898460 / 7082811855.
- **#34 closed** (comment 7095434100): prop TiO₂ M10 at all H: |Δ| ≤ 0.34 fs, MIXED sign (H1.0
  +0.30, H1.5 −0.26, others ≤ 0.15) → not a systematic bias. Write-up: prop TiO₂ uses M10
  values (out/full-M10/) ±0.15 fs; everything else M6 (PB ±0.11, prop Si₃N₄/GaN ±0.08).
- **#36 closed** (comment 7095434949): GaN-vs-TiO₂ PB gap is SUBSTRATE-side (substrate + P +
  fill range, not separated), not material: TiO₂ on Al₂O₃ 0.461→0.370, GaN on SiO₂
  0.345→0.440 (η_PM, H1.0, thr 0.30). Same-substrate material Δ ≤ 0.025. Prop same direction,
  smaller. Hypothesis (untested): shorter P narrows usable fill → less birefringence.
- **#33 closed via PR #38** (comment 7095447669 has the full D_S table): PB achromat D_S
  26.4–32 µm (H ≥ 0.6) ≥ D_lib; prop achromat only 12–20 µm vs D_lib 24–41 (~2× overestimate);
  plain PB lens 20 µm everywhere (beats most prop achromats; identical curve across libs =
  built-in check). TiO₂ PB H1.5 unreliable (resonant, atom GD moves 3.3 fs) — do NOT quote.
  D_S grid coarse (lower bound to next grid point).
- Stale remote branch `research/r1-coverage` deleted (author OK, 11-23).
- **#30 CLOSED 11-24** via PR #39 (merged d33f338; CI 4/4 incl. Paper draft).
- **NEXT (no compute left; next session = 11-25 or later):** R1 section in `paper/longform/` (tables from
  #31/#33/#34/#36 comments; disclose AI assistance) → Zenodo DOI → `paper.md` impact links + AI
  model versions → API docs materials/io/cuda (#1/#2) → v1.1.0 (#3) → submit ≥ 12-17.
  One PR per day.

## SESSION 2026-11-20 (late) / 11-21 — M-convergence tooling (#34), PR #35 open
- Issue #34 (M convergence; the full sweep ran at M = 6 only). Branch `research/r1-mcheck`:
  `mcheck` config (H 1.0 per material × kind + TiO₂ PB H0.8), `run --M` (writes
  `out/<config>-M<M>/`), `run --only <regex>`, `compare <a> <b>`. `compare full full` → +0.00.
- **PR #35 OPEN (Part of #34, NOT Closes)** — merge after CI green. #34 closes only once the
  results are posted.
- **NEXT (compute, laptop on a desk, unattended):**
  `nice -n 10 ~/.venvs/celeris/bin/python research/r1/sweep.py run --config mcheck --M 8 --no-converge > research/r1/mcheck8.log 2>&1`
  then `... run --config mcheck --M 10 --no-converge --only "^prop-|pb-tio2-on-sio2-H1.00"`,
  then `sweep.py compare full mcheck-M8` / `compare full mcheck-M10` → post on #34. Any library
  moving > ~0.5 fs (or more than its band-convergence change) → rerun the sweep at higher M.
- After #34: #33 (bind `DispersivePbAtom::cross`, PB D_S) → control runs → #30 caveat → R1
  section in longform → Zenodo; API docs materials/io/cuda; v1.1.0; submit ≥ 12-17.

## ⚑ SCOPE DECISION 2026-11-20 (author) — JOSS MINIMUM ONLY
The author wants **only the JOSS paper (P1)**. No second physics paper: **P2 (adjoint), R2,
R3 and the surrogate (SURROGATE.md) are dropped.** R1 survives only as research-impact
evidence for JOSS, not as its own paper: finish the stopped full sweep (one overnight run),
then fold its results into the long-form report (`paper/longform/`) and post that report on
Zenodo (DOI, no endorser needed) and/or arXiv. Remaining work is just the §J gates in
ROADMAP.md: API docs for `materials/`, `io/`, `cuda/`; the long-form report with the R1
section on Zenodo; research-impact links + AI model versions in `paper.md`; a release that
matches the paper; small real commits weekly; **submit on/after 2026-12-17**. After that,
only reviewer responses. Do not start anything else.

## SESSION 2026-11-19 (late) / 11-20 — prop coverage metric (#33); full sweep done; PR #32 merged
- **PR #32 merged 11-20 (d07d439), closes #31.** Full sweep 36/36 done overnight (results in
  research/r1/out/full/, gitignored; full table in the #31 comment 7035129484). No η_PM>1. Worst
  |Δspan(13pt)| 0.88 fs (TiO₂ PB H0.8), then 0.50/0.47 (TiO₂ PB H1.0/1.5), all others ≤0.46.
  η_PM plateaus for H ≥ 0.8 by material: PB TiO₂ ~0.45–0.55, GaN ~0.31–0.38, Si₃N₄ ~0.29–0.31;
  prop TiO₂ ~0.50–0.55, GaN ~0.40–0.45, Si₃N₄ ~0.36–0.42. Thin PB (H0.4) 0.13–0.43.
  **GaN (n 2.41) ≈ TiO₂ (2.43) index but lower PB plateau → not index alone**; GaN also differs in
  substrate (sapphire), P (250 vs 300) and fill range (0.24–0.76 vs 0.20–0.80). NEXT CONTROL:
  TiO₂ on Al₂O₃ P=250 and GaN on SiO₂ P=300.
- **Issue #33 + branch `research/r1-coverage` (pushed, rebased on main, NO PR):**
  `research/r1/coverage.py` (prop only). D_S = largest D with band-min on-axis Strehl
  S(λ)=|Σ t_s(λ)e^{ik sag}|²/(Σ|t_s|)² ≥ 0.8, picker = numpy copy of C++ (verified identical
  atom_index), φ/GD offsets scanned. **CORRECTED the 11-17 "prop can't use span" claim** (artifact
  of GD RMS vs fixed gd_ref) — comment on #31. TiO₂ prop achromat D_S = 12–16 µm at EVERY H
  0.4–1.5 (span 3.7→10.8, D_lib 24→41); standard design 4–8 µm. Not sampling (36 fills, 62 atoms:
  same) nor picker weights (±0.03). Linear atom model off by ±0.15 in S → must use true band data.
- Laptop overheats on long sweeps (author touched hot metal); run sweeps on a desk / unattended.
- **Next:** bind `DispersivePbAtom::cross` to Python (small PR, #33) → PB D_S in coverage.py →
  coverage PR → material/substrate control runs → #30 paper caveat → R1 write-up (disclose AI
  assistance). Audit (5) cmd_reproduce.cpp:109 still open.

## SESSION 2026-11-19 — #21 merged (PR #29); sweep-driver PR #32 opened
- PR #29 merged (d19a9b0), closes #21. `research/r1-sweep-driver` rebased on main (baa9af0);
  selftest exit 0, smoke config exit 0 (prop 4.18 / PB 2.58 fs at H 0.6). `*.log` was already
  ignored (.gitignore:57), no change needed. **PR #32 OPEN (closes #31) — merge next session
  after CI green** (one merge per day).
- **Full sweep: 11/36 libs done, STOPPED 11-17** (author needed the machine). Done: all TiO₂/SiO₂
  except PB H1.5. Resume with (repo root, branch checkout, overnight, ~3.5 h):
  `nice -n 10 ~/.venvs/celeris/bin/python research/r1/sweep.py run --config full > research/r1/full.log 2>&1`
  TiO₂/SiO₂ @thr 0.30 (span fs / η_PM): prop H0.4 3.68/.67, 0.6 4.69/.57, 0.8 6.01/.55,
  1.0 6.75/.50, 1.2 8.96/.55, 1.5 10.78/.53; PB 0.4 2.33/.43, 0.6 3.21/.39, 0.8 5.97/.55,
  1.0 6.28/.46, 1.2 7.83/.48. η_PM flat ~0.4–0.55 vs H (candidate headline). η_DL 1.1–1.9 (the
  waveguide estimate is not a ceiling). No η_PM>1. Worst Δspan(2N−1) −0.88 fs (PB H0.8 thr 0.30)
  → recheck. PB spans collapse above thr ~0.6–0.7. Pilot vs full differ slightly (PB H0.6
  3.46 vs 3.21) — cause not checked.
- **Next:** merge #32 → #30 paper caveat (paper.md + longform) → prop coverage metric in
  sweep.py → finish full sweep → R1 write-up (disclose AI assistance in acknowledgments).

## SESSION 2026-11-17 — #27 propagation-phase library filter (PR #28 merged) = R1 risk #6 DONE
- **Measured first:** n=2.4 / air / BK7, P=0.30, M=6, 72 atoms (square/cross/ring × 12 fills ×
  H 0.6, 1.2), 7 vs 21 band pts over 470–670 nm: 7 atoms (all H=1.2) off by 3.4–6.9 fs. Fit RMS
  splits them cleanly (bad ≥1.07 rad, good ≤0.63). Band-min |t| does NOT separate them (bad reach
  0.69): resonant swings, not zeros. Default cut therefore **0.8 rad** (PB stays at 1.0; its gap
  is 0.59–1.36, so 0.8 would also work there — unchanged to keep the paper numbers fixed).
- `DispersiveAtom` +`min_band_amplitude`, +`phase_fit_rms_rad`; the three builders take trailing
  `min_band_amplitude=0.05`, `max_phase_fit_rms_rad=0.8` (never empty). Python exposed + rebuilt
  in `~/.venvs/celeris`. New selftest **[15d]** (heavy): kept 4/6, worst kept |GD7−GD21| 0.38 fs.
  Full selftest exit 0 (2m19, Eigen). Doxygen clean. CI 3/3 green.
- Knock-on (3-pt selftest libs): [15] keeps 50/60 (9 of 10 dropped were 8.7–9.8 fs off), [15b]
  27/35 (all dropped were 8.5–18.6 fs off; span 9.57→8.24). Gates pass. BUT kept 3-pt atoms
  are still up to **27 fs** off vs 21-pt → #21 is real and severe for 3-pt bands. R1 must use
  ≥7 pts. Paper numbers untouched (PB path).
- **#21 measured + designed (comment on #21, no code yet; PR budget for 11-17 already used):**
  [15] lib at N=3,5,9,17,33,65 (nested): GD converges only by N≈33 (resonant atoms reach 22.5 fs
  ≈ 2·nH/c). Kept-but->1fs-wrong: N=3 12, N=5 2, N=9 2, N=17 1, N=33 0. Max wrapped step is NOT a
  filter (good atoms reach 3.1 rad) but IS a refinement trigger: midpoint refinement where
  |step|>π/2, refined pts used only to unwrap + min|t| → N=3 false keeps 12→3 (+2.3 solves/atom).
  Leftovers = band zeros / sharp resonances BETWEEN samples (only denser sampling finds them).
  Sim scripts were in the session scratchpad (gone); numbers are in the #21 comment.
- **Later on 11-17 (author asked to keep working; PRs held for later days per the burst rule):**
  - **PR #29 OPEN, CI 3/3 green — MERGE NEXT SESSION (closes #21).** Branch
    `fix/band-unwrap-refinement`: `detail::unwrap_band_refined` (design/band_unwrap.hpp)
    bisects in ω wherever wrapped step > π/2 (depth 4); refined pts only unwrap + min|t|; used by
    prop AND PB builders; atoms get `n_refined_samples`. New quick selftest [15e] (aliased
    −7.9/−7.2 → 9.65/10.27 fs vs 17-pt ref within 0.45). [15d] re-gated (6/6 recovered). [15c]
    span 15.38→6.26 fs, [15] 16.48→10.50, [15b] 8.24→6.05. Paper numbers UNCHANGED (fig_achromatic
    36/2.58/22.75→7.28; chen2018 3.11/22.75→6.37). Full selftest exit 0.
  - **Issue #30 (docs, open):** Chen-2018 cell P=400 nm on BK7 is NOT subwavelength below
    ~608 nm. 13–25 % of incident power at 470–570 nm goes to substrate orders (fig_achromatic
    library). Design model still valid (zero order); paper.md + longform need a one-sentence
    caveat. R1 period rule: P < λ_min/n_sub (BK7 ≤300, sapphire ≤250 nm); span barely depends
    on P below cutoff.
  - **Issue #31 + branch `research/r1-sweep-driver` (pushed, NO PR yet; open after #29 merges,
    rebase on main; CI smoke step needs n_refined_samples).** `research/r1/sweep.py` + README:
    period rule, 60 nm feature/gap fill limits, span-vs-efficiency curve, 2N−1 convergence,
    JSON per lib in research/r1/out/ (gitignored). Pilot TiO₂/SiO₂ P=300: prop H0.6 4.45 fs
    η_PM .544, H1.0 6.73/.493; PB H0.6 3.46/.423, H1.0 5.88/.431; Δspan(13 pts) ≤0.45 fs.
    PB ~700 s/lib (Eigen), prop ~50 s.
  - **KEY R1 FRAMING FINDING (#31 comment):** prop libs (squares+circles × fill) can't use
    their span: achromatic design GD RMS stays 1.2–1.9 fs and phase RMS 22–46° even at D=10 µm
    (needs 0.64 fs). 1-param family = curve in (phase, GD) plane. → span-η valid for PB only;
    headline study = PB; prop needs a coverage metric (largest D meeting phase/GD RMS tol).
  - **Full sweep launched** 11-17 evening (nice 10, ~5 h, Eigen) from the branch checkout:
    results in research/r1/out/full/, log research/r1/full.log (NOT gitignored — don't commit;
    add `research/r1/*.log` to .gitignore in the sweep PR). Resumable: re-run skips done libs.
- **Next session:** merge #29 → rebase research/r1-sweep-driver on main, add *.log ignore,
  open PR (closes #31) → another day: #30 paper caveat; coverage metric for prop in sweep.py;
  read full-sweep report. Audit (5): "~5 fs (paper)" literal cmd_reproduce.cpp:109 — verify
  against Chen 2018 text before changing.
- **Old next (superseded):** (b) IMPLEMENT #21 per the comment: midpoint
  refinement (thr π/2, depth-limited) in achromatic.cpp + pb_achromatic.cpp, record refined
  count per atom; R1 must run an N-convergence check (N vs 2N−1) per library; (c) period per risk #3 (P < λ_min/n_sub); (d) sweep driver in
  research/r1/ using metric.py.

## SESSION 2026-11-16 — #20 PB library filter (PR #22 merged); R1 slice 1
- **PR #19 MERGED 2026-11-16 (author read it; closes #18).** Pushed 83bef0f to it first: longform
  fig_validation caption now matches the S4 re-run (TM: CELERIS within 3e-5 of M=40 by M=6;
  S4 defaults 6e-4 off at M=40). Same wording as the JOSS caption.
- **Issue #20 / PR #22 (merged, CI 3/3 green):** `DispersivePbAtom` gains `min_band_amplitude`
  and `phase_fit_rms_rad` (RMS of unwrapped phase about the linear fit). `build_dispersive_pb_library`
  has new defaulted params `min_band_amplitude=0.05`, `max_phase_fit_rms_rad=1.0`. selftest
  [18](c) locks it (57/57 full, exit 0, 2m40 Eigen build).
  Evidence (pilot n=2.4, H=1.2, 7 pts vs 21-pt reference): all 10 bad atoms (GD err 3–9.6 fs)
  have fit RMS ≥1.36 rad, all good ones ≤0.59. Band-min alone MISSES the worst (zero falls
  between samples). Pilot span 10.08 → 5.97 fs (the memory's "≈6 fs robust" holds). Some
  bad atoms had NO band zero (min 0.28): resonant phase swings, not zeros.
  **Paper numbers unchanged:** fig_achromatic 36 atoms / 2.58 fs / 22.75→7.28 µm;
  `reproduce --device chen2018` 3.11 fs / 22.75→6.37 µm. selftest [18] span 6.27→2.21 fs.
- **Issue #21 (open):** 3-pt bands alias uniformly (fit residual can't see it); [15c] still
  spans 15.4 fs vs (n−1)H/c≈5.1. Fix = flag max unwrapped step near π / ≥5 band samples.
  Matters for R1: use ≥7 pts (pilot) and check vs a 21-pt reference on a subset.
- Same issue likely in the propagation-phase library (`achromatic.cpp`, DispersiveAtom) — not checked.
- **R1 risk register (preliminary pass 2026-11-16, checked not guessed):**
  1. *Bound mapping is undefined* (biggest). Buisine Eq. 7 uses Δn = max variation of n_eff over
     band+achromatic subset and Δn0 = the reference atom's variation (no formula); Eq. 7 vs Eq. 15
     are not reconciled in the paper. Our metric is a GD span (fs). Must derive GD span ↔ h·Δn
     before any "fraction of bound" number. Read their supplement + Presutti–Monticone first.
  2. *Result depends on the efficiency cut.* Buisine keep T ≥ 0.9 and EXCLUDE resonant atoms; ours is
     mean |a_cross| ≥ 0.30. GD at H=1 µm is bimodal (~4 vs ~9 fs clusters) → span set by a few
     (likely resonant) atoms. Report span-vs-efficiency curves, not one number.
  3. *Substrate diffraction:* P=400 nm on BK7 at 470 nm → λ/n_sub = 309 nm < P, so substrate orders
     propagate (pilot + Chen cell not subwavelength in glass). Sweep needs P < λ_min/n_sub (~300 nm)
     or an explicit caveat; changing P changes atoms.
  4. *a-Si:* Pierce data k ≈ 1 at 470–670 nm (unusable visible); lossless only ≳ 950 nm and the
     table is sparse there (0.95 → 1.38 → 2.07 µm). Needs a NIR band (per-material bands → compare at
     equal fractional bandwidth) and probably a better a-Si:H dataset.
  5. *Python gaps:* bindings expose only air/bk7/fused_silica/silicon_nitride; GaN, sapphire,
     TiO₂ Siefke, a-Si need binding or Material.tabulated/sellmeier by hand. Small PR.
  6. *Propagation-phase library* (achromatic.cpp) has NO amplitude/fit filter at all — same bug, worse.
  7. *Aliasing (#21)* and higher-order GDD over wide bands (Buisine flag it too).
  8. *Compute is NOT a risk:* GD converged at M=6 (≤0.05 fs vs M=10). Eigen build, 16 atoms×7 λ:
     M=6 23 s, M=8 119 s, M=10 445 s → ~1.5 s/atom at M=6; 16×16 grid ≈ 6 min/library. MKL ≈3× faster.
  9. *Scoop check:* Buisine (2610.08047) verified: ONE library (GaN, h=1 µm, sapphire, FDTD, pixelated
     C4), no PB, no height/material sweep, no %-of-bound. Gap still open as of 2026-11-16.
  10. Full-lens check is locally-periodic (no full-wave) — state as limitation.
- **PR #24 merged (closes #23): R1 metric fixed** — `research/r1/metric.md` + `metric.py`
  (stdlib, self-checks). Buisine Eq. 7 ≡ Eq. 15 (h(Δn−Δn0)=cΔτ); bound = Presutti–Monticone
  Tucker κ → Δτ_PM = (hΔn/c)/(Δω/ω_c); ω_c = frequency centre (470–670: λ_c 552.5 nm, Δω/ω_c
  0.3509). Existing libs η_PM 0.28–0.38, η_DL 0.8–1.1; Chen-2018 published lens needs η_PM≈0.54.
  Risk #1 RESOLVED (except Buisine's exact Δn def, supplement unread — not needed).
- **PR #26 merged (closes #25; part of #1):** Python `materials.sapphire/gallium_nitride/by_name/
  catalog/find_data_file`; materials/ Doxygen'd + in Doxyfile; CI runs
  `tests/python/check_materials.py`. Risk #5 RESOLVED. #1 still needs io/ cuda/.
- **Next (R1 study, realistic 12–15 sessions; NEXT SESSION = another day):** ~~(a) risk #6~~
  DONE 2026-11-17 (#27/#28); (b) #21 aliasing; (c) choose
  period per risk #3 (P < λ_min/n_sub); (d) sweep driver in research/r1/ using metric.py.
  Today shipped 3 PRs (#22, #24, #26) + merged #19 → keep the next sessions to one PR each.
- **Old next list:** sweep driver with real dispersion (SiN/TiO₂/GaN/a-Si)
  × heights × PB vs propagation-phase, using the new filters; then convergence, full-lens
  check, figures, full-read Presutti–Monticone + Buisine, Zenodo report. Interleave #21,
  audit (4)/(5), API docs #1/#2. Realistic JOSS submit: late Dec / early Jan.

## SESSION 2026-11-03 — #15 analysis/ docs, #17 MKL fix (merged); #19 paper rework (OPEN)
- **PR #15 (merged):** Doxygen for all 9 `analysis/*.hpp`. NOTE: PR CI runs only
  `selftest --quick`; the full suite runs nightly (cron). Don't call PR CI "full selftest".
- **Issue #16 / PR #17 (merged) = audit item 2 DONE.** CMakeLists globs `libmkl_rt.so.*`
  when `find_library(mkl_rt)` misses (Linux pip mkl-devel). Configure needs the venv's
  python: `-DPython3_EXECUTABLE=~/.venvs/celeris-mkl/bin/python`. Build dir
  `build-linux-mkl`: RUNPATH → venv lib, full selftest 56/56 exit 0, 62 s wall.
- **Audit item 5 partly resolved (verified today):** `reproduce --device all` uses REAL ALD
  n,k (n=2.663/2.450/2.379), transmitted-norm conversion 99.8/99.6/95.9 %, FWHM < 0.514λ/NA
  on D=20 µm demo lenses (4.5 min run). Agent claim "constant n=2.45" was WRONG. Still open:
  "~5 fs" hardcoded literal in cmd_reproduce.cpp; conversion-vs-focusing-efficiency framing.
- **Issue #18 / PR #19 (OPEN, CI green, author to read prose + merge):** paper.md reworked
  to JOSS guidance (plain Summary, Software design = trade-offs, no CLI/API list, refreshed
  numbers, AI disclosure says how correctness was verified). 1,349 words.
- **PR #19 follow-up (fa82f0d, on the PR branch):** ROR 036nfer12 added; Zenodo v1.0.0 cited as
  bib `celeris_v1` (version DOI ...21891346; concept ...21891345); make_figures.py now writes PNGs
  for fig_validation/fig_achromatic. Full selftest 56/56 exit 0; JOSS draft PDF green.
  **fig_validation regenerated vs S4 (19e07fd):** TE |Δ| 7.2e-8 @ M=40 (claim holds); TM CELERIS
  0.963197 converged by M=6, S4 default 0.9626 @ M=40 (slow). Caption updated. S4 built from
  phoebe-p/S4 9569f5e (needs `boost` headers, CFLAGS -std=gnu17, ext via plain gcc with
  -Wno-error=incompatible-pointer-types, MKL as liblapack/libblas). Build lived in the session
  scratchpad → GONE; rebuild for any new S4 run. `make` of external code is classifier-blocked
  for the agent; the author ran it. fig_library/fig_psf (longform) are still pre-TM-fix.
- **Paper blocker:** `fig_validation.png` still has the pre-#8 CELERIS TM curve; S4 not
  installed on this box (needs an S4 build, then `paper/figures/make_figures.py`). S4 TE 7e-8
  claim carried over, not re-measured. Audit: S4 script uses NumBasis=M.
- **Next:** build S4 + regenerate fig_validation (+ fix longform:516 TM wording); then the
  study (R1); audit (4) grcwa TM literal 0.96050 (selftest [8] |Δ|=2.7e-3), (5) "~5 fs"
  literal, #13; API docs materials/ io/ cuda/ (closes #1).

## JOSS process benchmark (measured 2026-11-01, 98 most recent JOSS papers)
- Longest commit gap in the 12 mo before submission: median **59.5 d**; 49/98 had ≥60 d, 29 had
  ≥90 d. CELERIS's worst (Aug–Oct) = **58 d** → normal, not a risk. Don't re-litigate.
- Commit-days in the 6 mo before submission: median **24.5**. CELERIS at Dec 17 = 16 →
  need ~10 more REAL sessions (2–3/week, one PR each). Never padding/daily activity commits.
- Most trivial recent paper: rcldf (joss.10811, ~1.5k lines R, aspirational impact statement,
  but 7 yrs history + ~95% coverage). Code-size bar is low; history/tests/docs are the bar.
- Review time ≈ 5 months (DataSplits.jl, GeoRacoon) → early-Jan submit ≈ June 2027 publish.
- Author decision: keep the full plan (study included), cut nothing.

## SESSION 2026-11-01 (cont.) — #9 CLOSED (PR #14): Chen-2018 achromat re-run
- fig_achromatic (PB, n=2.40/BK7): drift 22.75 → **7.28 µm** (was 6.4), span **2.6 fs** (was
  "~3"), conversion 0.52 → 0.31; M=6 = M=8. paper.md / longform / ROADMAP / figure updated.
  Drift claim STAYS in the JOSS paper (PB base phase exact → no trade-off).
- CLI `reproduce --device chen2018` (ALD n,k): 22.75 → 6.37 µm (3.6×), span 3.11 fs at M=6.
  M=8 identical (span 3.11 fs, drift 6.37 µm) → converged. CLI still hardcodes
  "~5 fs (paper)" — audit item 5.
- Fill×height trade-off split out → **issue #13** (selftest [15] gates GD error only).
- Python venv with celeris + numpy + matplotlib: `~/.venvs/celeris` (pip install . from repo).
- **Next:** audit item (2) MKL Linux detection, then the study (R1); (4), (5), fig_validation
  TM curve, #13 interleaved.

## SESSION 2026-11-01 — audit item 1 FIXED (GPU psfbench baseline)
- **Issue #11 / PR #12** (branch `fix/psfbench-cpu-baseline`). New public
  `propagate_pillars_cpu` (focal.hpp, `///` documented) = the one CPU far-field path behind
  `propagate_pillars`/`compute_psf`; `psfbench` now times it vs the kernel (`--reps`, best-of).
- Measured on this box (Core Ultra 9 185H 22 thr, RTX 4070 laptop, platform profile `quiet`):
  **~120–190×**, flat with grid (92k/161² 3.7 s→31 ms; 1024² 156 s→981 ms; 577k/161²
  25 s→189 ms). Float vs double ≤4.2e-5 normalized PSF. CPU timings swing ±25–80% with
  thermal state — never run selftest concurrently with a timing run (did once, re-ran).
  README / longform tab:perf / ROADMAP / SURROGATE corrected. The 2026-07 "600–700× → 1–6×"
  correction was itself the bug.
- Selftest 56/56 exit 0 in BOTH build-linux and build-linux-cuda; Doxygen clean.
- **PR #12 merged** (CI green, 4/4). **Next:** audit item (2) MKL Linux detection
  (`find_library(mkl_rt)` misses `libmkl_rt.so.3`; venv `~/.venvs/celeris-mkl`) — small,
  one PR. Then #9 (stale fig_achromatic claim is in paper.md — paper-blocking), then the study; (4) grcwa literal, (5) K2016, fig_validation TM curve interleaved. Early-Jan JOSS submit is tight; late Jan/Feb realistic.

## SESSION 2026-10-25 — audit item 3 FIXED (TM factorization), big knock-on
- **Issue #8 / PR #10** (branch `fix/tm-li-rule-1d`): verified + fixed. 1D TM had ⟦ε⟧/⟦1/ε⟧
  swapped (rcwa1d.cpp AND rcwa_stack1d.cpp); **also the 2D plain-rect path** used ⟦1/ε⟧ for the
  E_z term instead of ⟦ε⟧⁻¹ (general-shape path was already right). After fix: y-invariant
  2D == 1D to ~1e-14 for TE and TM; 1D TM converges at the Li rate (n=1.5 grating 0.963197).
  The production rect-pillar solve was NOT converging before ([8](b) phase −43°→−32° over
  M=6..12; now −17.6°→−17.0°) → **every rect-pillar/TM number in README/paper is stale.**
- New selftest [6](c) (quick): 2D==1D TE+TM <1e-10 on n=3.5 grating. [12] re-gated (unwrapped
  sweep, skip resonant |t|<0.6 atoms — old 0.6/0.4 point sits on a resonance). [15] re-gated on
  GD error halved + phase <25°; focal drift now informational.
- **Issue #9 (open, important for the paper):** with correct physics the GD objective still
  cuts GD error 3–5× but focal drift barely improves (D=30/f=40: 8.44→7.04 µm; D=6: worse),
  because base-phase RMS rises to ~23°. `fig_achromatic` 22.7→6.4 µm claim must be re-run.
- Full selftest 56/56, exit 0, **88 s** wall on this box (so audit item 6's "~90 s looks wrong"
  is FALSE — 90 s is right). Strehl now 0.609 (was 0.592).
- **Next:** merge PR #10 if CI green (if not merged by me, author merges). Then remaining
  audit items as separate issues/PRs, one per session: (1) GPU psfbench bug, (2) MKL
  detection, (4) grcwa TM literal 0.96050 is unconverged — replace with converged ref,
  (5) K2016 reproduce, plus regenerate fig_validation TM curve + fix "TM converges more slowly
  in both solvers" wording (paper.md:128, longform:516), then #9. API docs (analysis/) resumes
  after the numbers are trustworthy.

## !!! NUMBERS AUDIT 2026-10-22 (INCOMPLETE) — fix before JOSS; supersedes claims below !!!
Audit of every claimed number was started at HEAD db59f2e and cut short. Harness + CPU-build
outputs (selftest/validate/reproduce) saved in `~/celeris-audit-2026-10-22/`. MKL venv:
`~/.venvs/celeris-mkl` (mkl-devel 2026.2.0). Agent findings marked (A) are NOT yet re-verified.
1. **GPU speedup claim is WRONG (verified).** In a CUDA build `compute_psf` itself dispatches to
   the GPU (focal.cpp:172), so `psfbench`'s "CPU" timing is a 2nd GPU run and "max|d|=0" is
   GPU-vs-GPU. Real CPU path (GPU hidden, 22 thr): ~3.7 s vs GPU ~29-37 ms ⇒ ~100-130×, not
   4.8-5.8×. README:60-66/109/15, longform Table tab:perf + §Performance, ROADMAP:253/423 all
   wrong; CPU-double vs GPU-float accuracy never measured. Fix: force-CPU option in compute_psf
   for psfbench; re-measure the whole table with `psfaudit.cpp`.
2. **MKL Linux auto-detect broken (verified):** pip mkl-devel ships only `libmkl_rt.so.3`, so
   `find_library(mkl_rt)` misses it → silent Eigen fallback. Works with
   `-DMKL_RT=$V/lib/libmkl_rt.so.3 -DMKL_INC=$V/include`.
3. (A, two auditors agree) **1D TM Li inverse rule mis-factorized**, rcwa1d.cpp:78 — TM
   converges Laurent-like (0.962949 at M=40 vs correct 0.963197 by M=10); 2D-vs-1D TM differs
   1e-3..4e-3 (TE ~1e-14). "2D=1D 5e-12" check was removed in 8662c50 (and was TE-only,
   unasserted) — CLAUDE.md's verify invariant is untested. Paper's "slow TM in both solvers" is
   misleading; S4 script uses NumBasis=M (~half the harmonics).
4. (A) selftest [8] grcwa TM literal 0.96050 = unconverged M=4 value; grcwa 0.1.2 gives
   0.9612-0.9622. 5e-3 tolerance hides it. No S4 literal is locked in selftest (longform 483-506,
   README:261 overclaim).
5. (A) K2016 reproduction: constant n=2.45 not ALD n,k; "96-99%" vs 99.8%; "brackets 73%" test
   vacuous; conversion vs focusing efficiency not apples-to-apples. "~5 fs ceiling" is a hardcoded
   literal (cmd_reproduce.cpp gd_nanofin_ceiling_fs) contradicting caption "~3 fs"; 22.7→6.4 µm
   only from the Python fig script (n=2.40/BK7), not the CLI reproduce.
6. Minor: S-matrix vs single layer is 8.1e-15 not 1e-15. Selftest takes minutes (cases 13-17
   26-66 s each), so "~90 s on 16 cores" looks wrong — not yet timed.
**Not yet done:** JOSS paper.md audit (agent killed before writing), timing claims (AVX2 2.7× —
SSE2 build was made; MKL 2.3×/11×/"~3x"; 2.5 s single-core design; ~90 s selftest), longform
tool-comparison table, README examples/CI/versions. **Next:** re-verify (A) items, open issues
(GPU bench = bug, TM Li rule = bug, docs numbers = documentation), fix via PRs.

## !!! VENUE CHANGED 2026-10-19: the code paper targets JOSS, not CPC !!!
Author's decision (do not re-litigate): CPC's novelty bar is too high for a solo
undergrad first paper; **JOSS** judges the software itself. Everything below dated
before 2026-10-19 that says "CPC" is HISTORY. CPC/Optics Express stays an option only
for the later *method* paper (adjoint), which is different content.

**What changed in the repo (2026-10-19):**
- `paper/paper.md` rewritten as a JOSS paper (YAML front matter; Summary / Statement
  of need / State of the field / Software design / Research impact statement / AI usage
  disclosure / Acknowledgements; ~1,000 words, limit 750–1750; figures
  `fig_validation.png` + `fig_achromatic.png`). Citations checked to resolve with
  `pandoc --citeproc`. **Two `<!-- AUTHOR: -->` TODOs in it:** concrete research-impact
  evidence, and exact AI model versions.
- Old CPC LaTeX moved to `paper/longform/paper.tex` = **arXiv companion report**
  (journal line → arXiv, CPC-only fields removed, paths → `../figures`, `../paper.bib`).
  **Not compiled after the move: no TeX on this box.** cover_letter/highlights deleted.
- `paper.bib`: full journal names (JOSS rule).
- `.github/workflows/draft-pdf.yml` (official openjournals draft action) — check its
  first run's artifact renders.
- Issue templates (bug/feature/question), PR template, CONTRIBUTING "Getting help",
  README Testing / Getting help / Citing sections, ROADMAP §J gate checklist.

**Session 2026-10-19 (later) — process + API docs started:**
- CLAUDE.md now has "JOSS process rules" (steady dev, issue→branch→PR→CI→merge,
  API docs part of done, research-use log). `memory/research-use.md` created; the
  author says they use CELERIS in their lab — **ask for lab/PI + project details**.
- Issues opened: #1 C++ API docs, #2 Python docstrings, #3 v1.1.0, #4 arXiv long-form.
- **PR #5** (branch `docs/api-rcwa-optics`, part of #1): `docs/Doxyfile` (warnings =
  errors, HAVE_DOT=NO), `docs/api-overview.md`, Doxygen for core/rcwa/optics, `api-docs`
  CI job. CI all green. **Left OPEN for the author to review + merge**
  (`gh pr merge 5 --merge --delete-branch`).
- Venue question answered: stay JOSS (SoftwareX = only real alternative; SPIE
  proceedings as an add-on that also builds research impact).
- PR #5 merged by the author 2026-10-19.
- **2026-10-21:** PR #6 (branch `docs/api-design-core`, part of #1): Doxygen for design/
  phase_profile, metalens, optimize, system_opt, polar_metalens (listed file-by-file
  in Doxyfile INPUT). CI green. **Left open for the author to merge.**
- **2026-10-22:** merged #6, then **PR #7** (part of #1): Doxygen for design/
  `pb_metalens`, `achromatic`, `pb_achromatic` → **all of design/ documented**; Doxyfile
  INPUT now takes `src/celeris/design` as a directory. Full selftest 55/55, doxygen
  warning-free, CI green, **merged** (HEAD `329e33c`).
  CI flake seen: the Linux job's FetchContent clone of Eigen from gitlab.com failed
  ("GitLab ... unable to handle this request due to load"); a rerun passed. Real
  hardening option for a future slice: `apt install libeigen3-dev` in ci.yml so CI
  never hits GitLab (CMake already prefers a system Eigen ≥3.4).
- **Next session (2–3 days later, ~2026-10-24/25; one slice only):** branch
  `docs/api-analysis` → Doxygen for `src/celeris/analysis/*.hpp`, add it to Doxyfile
  INPUT + api-overview table. PR, part of #1. Then materials/, io/, cuda/, then #2.

**JOSS timing (verified against joss.readthedocs.io on 2026-10-19):**
- Hard rule: repo "public for more than six months". GitHub repo created
  2026-06-16 → **earliest submission 2026-12-17** (confirm it was public from creation).
- Desk-reject gates that are the REAL risk (ROADMAP §J):
  1. Bursty history — 160 commits on 12 days (104 in Jun 16–22), gap Aug 12 → Oct 9.
     Fix: steady weekly real work from now on. Never backdate/fake.
  2. 0 issues / 0 PRs — work through issues + PRs from now on.
  3. Research impact must be "compelling and specific, not aspirational" — need
     outside use / talk / preprint with a CELERIS result.
  4. API docs missing (Doxygen + pybind11 docstrings).
- Realistic target: **early–mid January 2027** if the above get ~8–10 weeks of real
  history; 2026-12-17 only if they are visibly in place by then.

**NEXT STEPS (in order):**
1. Open GitHub issues for the §J work (API docs, v1.1, research-impact items) and land
   each via a PR.
2. API docs (Doxygen config + header comments + bindings docstrings) → release v1.1.0.
3. Line up research-impact evidence (a labmate/UCF group using it; a talk or poster; an
   R1 result preprint); arXiv the long-form report (needs a physics.comp-ph endorser;
   install TeX and recompile `paper/longform/` first).
4. Fill the two paper TODOs; check the draft-pdf artifact; submit at joss.theoj.org on
   or after 2026-12-17.

---

## (HISTORY below — pre-2026-10-19, CPC-era. Kept for the record.)

## Update 2026-08-07
- **CPC eligibility audited — no JOSS/SciPost-style trap.** Confirmed against Elsevier's
  guidelines: (1) NO author-level gate — a solo undergrad can be corresponding author;
  (2) NO timing clock (unlike JOSS's 6-mo repo rule); (3) **Apache-2.0 is on CPC's approved
  open-source license list** — the old "CPC Non-Profit Use License Agreement" is the LEGACY
  (pre-2016) program-library model, NOT layered on new Mendeley-Data deposits, so commercial
  optionality is preserved. We are a **CPiP** (Computer Programs in Physics) submission.
  Two real (non-blocking) caveats: review is SLOW (~12 mo to first decision → the arXiv
  preprint does the near-term recruitment work); the real desk-reject risk is novelty/scope
  ("another RCWA solver"), mitigated by the pipeline framing. TODO before submit: a 5-min
  primary read of the Guide for Authors (ScienceDirect 403s bots) to confirm the Program
  Summary field list verbatim + the Mendeley deposit step.
- **CLI refactor (commit `06f547e`).** `main.cpp` was a 3325-LOC monolith (25% of the
  codebase). Split into a 33-line dispatcher + one TU per command family under `cli/`
  (`cli_common`, `selftest`, `cmd_design`, `cmd_polar`, `cmd_achromatic`, `cmd_reproduce`,
  `cmd_validate`, `cmd_materials`, `help`, `bench`); shared decls/includes in `cli/cli.hpp`.
  Verbatim move — behavior identical; builds clean (Ninja/GCC, GUI off), selftest passes all
  22 cases. Build dir used on this box: `build-linux` (CPU-only, no MKL → selftest ~3 min).
- **Paper `[TODO]`s RESOLVED + LaTeX conversion DONE** (commit `03297d8`). `paper/paper.md`
  is now TODO-free (stale SciPost research-impact bullet dropped; AI-disclosure slimmed to a
  one-sentence Elsevier-style "Declaration of generative AI"; optional-figure markers removed).
  **`paper/paper.tex` written in Elsevier `elsarticle`** — full conversion (frontmatter, CPC
  Program Summary block, comparison table, 4 figures, all `\cite` wired) and it **compiles
  clean**: `pdflatex paper && bibtex paper && pdflatex×2` → 10-page PDF, 0 undefined refs.
  Build needs `elsarticle.cls` (NOT in this minimal TeX Live; `texlive-publishers` provides it,
  or regenerate: `latex elsarticle.ins`). I fetched+gitignored the class + `elsarticle-num.bst`
  in `paper/`. **Bib fixes:** TORCWA title was WRONG (fixed); fmmax filled (Schubert & Hammond,
  arXiv:2308.08573); **stripped inline `%` comments after entry keys — BibTeX has no `%`
  comments so they were silently skipping 5 cited entries.** Remaining bib nit: empty `year`
  on `grcwa`/`meent` @misc (cosmetic warnings; verify in the final citation pass).
- **CI fixed + selftest parallelized** (commits `12d058e`, `1dedc9b`). CI had been RED on
  every push (pre-existing, not the refactor): `ubuntu-latest` default g++-13 lacks the C++23
  `<print>` header → now installs/uses **g++-14**. Also parallelized the self-test: it was
  ~serial (16 cores gave only 1.7x). Case [8] (2D RCWA convergence) alone was 85% of runtime;
  its independent solves now run via `std::async`, and the 22 cases run on a thread pool with
  per-case output buffers. **276s → 88s (3.1x) on 16 cores, stdout byte-identical** to the
  serial suite (diff-verified vs a golden run — physics gate intact). Added
  **`selftest --quick`** (fast subset [1]-[7]+[19], <1s); CI runs `--quick` on push/PR
  (build+test now **1m20s**, was failing ~9m43s) and the **full 22-case suite nightly**
  (schedule trigger, 07:00 UTC). NOTE the golden reference lives at scratchpad `st2.log`
  (session-scoped — regenerate via `./build-linux/celeris selftest` if re-verifying).
  Real remaining speed lever for the RCWA solve is MKL (build-config), not the selftest.
- **Release prep DONE** (commits through `15c68d0`): `paper.bib` warning-free (grcwa 2020,
  meent arXiv:2406.12904 2024 filled); `CHANGELOG.md` `[Unreleased]` updated for v1.0
  (retarget→CPC, CLI split, paper.tex, --quick, CI g++-14 fix, selftest parallelization).
  Working tree clean except the pre-existing loose `README.md`/`ROADMAP.md`/`imgui.ini`.
- **v1.0.0 RELEASED + archived (2026-08-11, commit `c38503c`).** GitHub release `v1.0.0`
  cut via `gh release create` (triggers Zenodo). Zenodo minted: **version DOI
  `10.5281/zenodo.21891346`** (this exact code), **concept DOI `10.5281/zenodo.21891345`**
  (always latest). Wired in: `paper.tex` Program Summary (version+concept), README badge +
  `CITATION.cff` (concept DOI, version 1.0.0, date-released). CHANGELOG stamped `[1.0.0]`.
- **Paper strengthened (commits through `214f3bc`).** Added a rigorous **§3 Method**
  (FMM eigenproblem, Li/Liu–Fan factorization, Redheffer S-matrix, PB spin-flip phase,
  group-delay achromat limit — correct standard equations, cited); fixed frontmatter
  (proper `\corref`/`\cortext` corresponding-author footnote). Paper now **14 pp**, still
  compiles clean (`\llbracket` defined locally via `\providecommand` — no stmaryrd dep).
  Format verified against the CPC/elsarticle template. Build order unchanged.
## Pre-submission hardening — 4-referee adversarial review (2026-08-11)
Ran 4 parallel hostile-referee agents (physics rigor / novelty-desk-reject / reproducibility /
presentation). No fatal flaw or fabrication found, but real issues. **DO NOT SUBMIT until the
list below is cleared.** Progress so far:
- **DONE wave 1 (commit ~round-1):** honesty/physics wording — PB rule `θ=φ/2` (was `σφ/2`);
  group-delay *span* not absolute; FWHM "consistent with" not "exactly" λf/D; energy demoted to
  necessary-not-sufficient check; GPU/CPU "single precision" not "max|Δ|=0"; dropped
  "only/complete/entire"; fixed Performance table column count (`lccccc`→`lcccc`); defined TMM/NA.
- **DONE wave 2 (this session):** (1) **BLOCKER — self-test now GATES**: `chk()` + atomic fail
  counter, `run_selftest` returns non-zero on any failed locked tolerance; cases [1]-[7] have real
  assertions; `--quick` runs 15 checks, exit 0. (2) **17 citations added to paper.bib**
  (Crossref-verified): li1997, lalanne1996, granet1996, moharam1995etm, yu2011, yu2014flat,
  kildishev2013, arbabi2015, berry1984, bomzon2002, aieta2015, wang2018, goodman, bornwolf, eigen,
  pybind11; fixed authorless meent. Factorization refs wired into Method; Validation wording now
  truthfully states the gating.
- **STATUS after session 2 (2026-08-11) — items #1–#5 + #7 DONE; only #6 (optional) left:**
  1. **Heavy-case gating — DONE** (commit `1972d12`): added `chk()` to [11],[12],[13],[14] (new
     tolerances read from real output with margin) and wired the existing `_ok` bools of
     [15/15b/15c],[16],[17],[18],[19],[20],[21] into the atomic counter. **Full suite = 55
     assertions, all PASS, exit 0; `--quick` = 20, exit 0.** Every case now gates.
  2. **Method↔code fix — DONE** (commit `3e987e5`): Eq.(2) rewritten to the H-field eigenproblem
     `M = diag(Eyy,Exx)(ω²I − J⟦1/ε⟧Jᵀ) − KKᵀ` with `J=[−Ky;Kx]`, matching
     `src/celeris/rcwa/rcwa2d.cpp:346-364` exactly; added the 1D TE reduction `M_TE=ω²⟦ε⟧−Kx²`
     as the sanity check; cite Liu–Fan (S4) + grcwa for the convention.
  3. **Intro + Conclusions + cites + Program Summary — DONE** (commit `49a8ea3`): new Introduction
     (metasurface/flat-optics context) and Conclusions (spine + outlook); **all 29 bib keys now
     cited (0 uncited)**; Program Summary filled with classification (flagged for EM form), repo
     link, No. of lines (~14k), distribution format, external libs, and a **measured Running time**
     (~2.5 s single design; ~90 s validation suite).
  4. **Novelty reframe — DONE** (commit `a962597`): group-delay design *limit* is now the
     methodological spine (abstract headline + a "capability not convenience" paragraph in Statement
     of need + "stages compose" in State of the field). Table 1 de-biased: added honest
     "Established user base / maturity" row (CELERIS the sole `✗`), symmetric `∼` on integrated-design,
     reproductions `\na`→`\no`, TORCWA license filled (**LGPL**, verified).
  5. **Reproducibility — DONE** (commit `9a20a03`): `find_package(Eigen3≥3.4)` + FetchContent
     fallback (verified: resolves to system 3.4.0); **ImGui pinned to `v1.92.9b-docking`** tag (GUI
     build verified to link); `reproduce_all.sh` now runs `make_figures.py` + `s4_crosscheck.py` with
     graceful skips when celeris/matplotlib/S4 absent; paper reworded (grcwa/S4 = locked literals, the
     script is the live head-to-head); **GCC≥14 documented** in README + Program Summary.
  7. **Polish — DONE** (commits `68b985c`, `2e0fb06`): defined OAM/OPD/ALD/AVX2; tightened the
     0.93333 claim to "within grcwa's last quoted digit (~5e-6)"; **added the pipeline schematic
     (Fig. 1, TikZ)** — the five-stage flow + coupling→group-delay-limit callout, the novelty thesis
     visualized (referenced from Statement of need). Figure caption units already present.
  6. **OPTIONAL / STRETCH — DONE** (commit `264dd7f`): (a) `fig_achromatic` regenerated at the
     REAL Chen-2018 device (NA=0.20, D=26.4 µm → f=64.7 µm, single H=600 nm etch, 470–670 nm) via
     a rebuilt venv; the absolute focus now lands near target and the achromat cuts drift 22.7→6.4 µm,
     with the residual being the group-delay ceiling (required ~4.4 fs > single-600 nm-nanofin ~3 fs
     span) — a real device, not a toy. Caption + text carry the true numbers. (b) The TM
     S4-vs-CELERIS residual (→3e-4) was ALREADY plotted in `fig_validation` (right panel) — verified
     by rendering it; the prose now points at it explicitly. S4 rebuild was therefore unnecessary.
     Only `fig_achromatic` was regenerated; the S4-included `fig_validation` is preserved untouched.
- Full referee reports were in the 2026-08-11 chat; the above is the distilled punch list.
- **Build note:** this box HAS a system Eigen3 3.4.0 (CMake now prefers it); GCC 16; `build-linux`
  is the CPU-only dir. LaTeX toolchain: `elsarticle.cls` + `elsarticle-num.bst` present in `paper/`;
  `tikz` + `arrows.meta`/`positioning` libs available for Fig. 1.

- **NEXT STEP = submission (HUMAN — needs Amarnath's accounts) — ONLY after the list above:**
  1. Submit to **CPC** via Elsevier Editorial Manager (upload `paper.tex` + `paper.bib` +
     `paper/figures/*.pdf`; solo corresponding author; `@ucf.edu` → 15% APC discount, NOT a waiver). At submission
     CPC creates the Mendeley Data / CPC Program Library deposit → fills the Program Summary
     "CPC Library link" field.
  2. Post the **arXiv** preprint (`physics.comp-ph` + cross-list `physics.optics`) same day —
     NEEDS A FACULTY ENDORSER for physics.comp-ph; line this up in advance.
  3. Fallback if CPC rejects → SoftwareX (minimal changes).
- Loose in working tree (pre-existing, untouched): `ROADMAP.md`, `imgui.ini`.

## Where we are in one line
CELERIS has a **content-complete first-paper draft** (`paper/paper.md`, 4 figures, verified
against grcwa + Stanford S4). The venue is now **Computer Physics Communications (CPC)**.
The remaining work is: convert the draft to Elsevier `elsarticle` LaTeX, tag a release +
Zenodo DOI, and submit. Software + validation are done and committed.

## THE VENUE DECISION (CPC-era, SUPERSEDED 2026-10-19 → JOSS; see top)
- Goal: a first publication for grad-school recruitment. Author is an **undergraduate**
  (sophomore), so venue must allow **solo undergrad submission**.
- **JOSS** → dropped: 6-month public-repo clock (repo public ~2026-06-16 → not submittable
  until ~Dec 2026) + light for physics.
- **SciPost Physics Codebases** → **DEAD for us**: registration to submit is restricted to
  "professional academics (PhD students and above)" — an undergrad cannot be the submitting
  Contributor. (A PhD+ co-author could submit, but we're going solo-capable.)
- **CPC (Computer Physics Communications)** → **THE TARGET.** Elsevier, IF~7, the
  computational-physics software journal; **no academic-level gate** (undergrad can be solo
  corresponding author); fits the author's "computational physicist" identity.
- **SoftwareX** → **pre-planned FALLBACK** if CPC rejects (Elsevier, IF~3, lower novelty
  bar, no gate). Paper barely changes between CPC and SoftwareX.
- **APC (CORRECTED 2026-10-19):** the old claim that UCF's Elsevier deal *waives* APCs
  was WRONG. Verified on guides.ucf.edu/OA/articlecharges: UCF corresponding authors get a
  **15% discount** (not a waiver) on OA APCs in eligible Elsevier journals, auto-applied via
  an @ucf.edu submission address; Cell/Lancet/some society titles excluded. UCF's OA
  Publishing Fund (up to $1,000/yr) covers grad students/postdocs only, not undergrads.
  SoftwareX APC ≈ USD 760 (DOAJ; one listing says 970) → ≈ $650 after 15%; it lists a
  waiver policy (ask on submission).
- A faculty **co-author is now OPTIONAL** (not required for CPC) but strategically valuable
  (champion + recommendation letter). Author leans solo for now.

## Author identity (baked into LICENSE/CITATION/CoC + git)
- Paper/citation author: **Amarnath Patel**, University of Central Florida, `am397421@ucf.edu`,
  ORCID **0009-0008-9460-082X**.
- Git commits authored as `jeebuscrossaint <thediamond270@gmail.com>` (matches existing
  history; set in repo-local git config).
- Repo: https://github.com/jeebuscrossaint/CELERIS (public).

## What shipped this session (all COMMITTED — persists)
- **Linux CPU-only build verified** (GCC 16 / CMake 4.4 / Ninja) — the whole plan rested on
  this; it builds + `selftest` passes (all 21 cases) + Python wheel installs + example runs.
- **3 real portability/perf bugs FIXED:** (1) pybind `solve_rcwa_2d` arg-count mismatch
  (broke Linux pip build); (2) `celeris_core` not `-fPIC` (broke the Python `.so` link);
  (3) MKL thread oversubscription — `eig.cpp` now pins `mkl_set_num_threads(1)` by default
  (MKL was ~5x SLOWER before; now **2.3x faster than AVX2** at M=8).
- **CUDA made cross-platform** (was Windows-only CMake): now builds on Linux (`/opt/cuda`,
  `libcudart_static.a` + `libculibos.a`), verified running on an RTX 4070.
- **Corrected a false claim:** README/ROADMAP said GPU far-field was "600-700x"; measured
  reality via `psfbench` is **~1-6x vs 16-core CPU** (kernel is memory-bound). Fixed everywhere.
- **S4 cross-check:** built Stanford S4 (phoebe-p fork) on Linux and matched CELERIS to
  **7e-8 (TE)** on an identical grating; three-way agreement CELERIS = grcwa = S4 = 0.93333.
- **Open-source/paper infra:** Apache-2.0 `LICENSE`, `CITATION.cff`, `CONTRIBUTING.md`,
  `CODE_OF_CONDUCT.md`, `CHANGELOG.md`, GitHub Actions CI (`.github/workflows/ci.yml`).
- **Paper:** `paper/paper.md` (full draft) + `paper/paper.bib`; `paper/reproduce_all.sh`;
  `paper/validation/s4_crosscheck.py`; `paper/figures/make_figures.py` + **4 committed PDFs**
  (fig_validation, fig_library, fig_psf, fig_achromatic). Competitor comparison table
  researched + verified. Honest limitations + AI-usage disclosure written.

## !!! SESSION-ISOLATION WARNING (read before continuing) !!!
The previous session's **scratchpad is GONE** in a new session (it lives under a
session-specific `/tmp/claude-.../<SESSION_ID>/scratchpad/`). That means the **built venv,
the installed `celeris`/`S4`/`matplotlib`/`mkl` wheels, and the S4 source build are NOT
available** to you. What PERSISTS: the whole repo (all commits above), and the
**system packages** installed via pacman: **openblas, suitesparse, boost** (system-wide).
To reproduce the Python/S4/figure work you must recreate a venv:
```
python -m venv .venv && . .venv/bin/activate
pip install .                       # the celeris module (needs network for Eigen/pybind)
pip install matplotlib numpy mkl-devel mkl-include
# S4 (optional, for the cross-check/validation figure): clone github.com/phoebe-p/S4,
#   patch NumPy-2: cast PyArray_ENABLEFLAGS((PyArrayObject*)Earr/Harr,...) in S4/main_python.c,
#   then: make S4_pyext BOOST_PREFIX=/usr BLAS_LIB=-lopenblas LAPACK_LIB=-lopenblas \
#         FFTW3_LIB=-lfftw3 CHOLMOD_LIB=-lcholmod CHOLMOD_INC=-I/usr/include/suitesparse \
#         PTHREAD_LIB=-lpthread   (see paper/validation/s4_crosscheck.py header)
```
The committed figures/scripts already capture the results, so you do NOT need to rerun any
of this unless regenerating figures or extending the validation.

## NEXT STEPS (in order) for the CPC submission
1. **Author reads `paper/paper.md`** and signs off on every claim (was the standing gate).
2. **Fill remaining paper `[TODO]`s:** AI-disclosure tool versions/date; optionally a
   Khorasaninejad-2016 efficiency figure (nice-to-have; pipeline already shown by Figs 2-4).
3. **Convert `paper/paper.md` → Elsevier `elsarticle` LaTeX** (`paper/paper.tex`), NOT SciPost.
   The CPC "Program Summary" block is already drafted at the top of `paper.md` — keep it.
   `paper/paper.bib` is BibTeX (verify the `[check]` competitor citations).
4. **Tag `v1.0` + mint a Zenodo DOI** for the exact commit; add the DOI to the paper + README.
5. **Submit to CPC** via Elsevier Editorial Manager (author is solo corresponding author;
   `@ucf.edu` for the 15% APC discount). Post the **arXiv preprint** (`physics.comp-ph` +
   `physics.optics`) the same day — needs a faculty endorsement for arXiv, so line that up.
6. If CPC desk-rejects/rejects → **SoftwareX** (fallback; minimal changes).

## Follow-on (future papers, NOT this one — keep scope off the SciPost paper)
- **Paper 2 (method, CPC or Optics Express):** the analytic **adjoint** (differentiable RCWA)
  — closes the one column CELERIS loses to fmmax/TORCWA/meent (autodiff). Derisk 1D first.
- **Arbitrary-polygon FFF** (Li normal-vector) to match S4's shape versatility.
- **GPU-batched library solve** (the real "make it fast" win; the current GPU only does
  far-field propagation, not the solve — MKL is the current solve-side lever).
- **Results papers** (Optics Express/Nanophotonics): achromat limit-pusher, wide-FOV doublet,
  inverse-designed device — co-authored, the source of letters.
- RULE: one code paper per venue; distinct content per paper; never re-publish the same paper.

## Honest framing to preserve (this is the credibility core)
- CELERIS is a **metalens design *pipeline*** (solver → library → design → analysis → GDSII),
  NOT the best raw solver. The GPU/autodiff-native tools (fmmax/TORCWA/meent) beat its
  *kernel*; CELERIS wins on the integrated, validated, fab-ready workflow none of them ship.
- Every number in the paper is measured and reproducible. Do NOT reintroduce hype (no
  "600-700x", no "beats Stanford"). The honest line is "matches S4 to 7e-8, from scratch,
  plus the whole pipeline." Do not fake commit dates, users, or results.
