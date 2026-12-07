# R1 → Applied Optics: dated master plan (set 2026-12-05)

Target: **submit ~2026-12-22** (author compressed 12-07; was 2027-01-12). Plan: night 2b 12-07, night 3 12-08, G3 + mock review #2 12-09, author writes 12-10..20, G4 ~12-21, the same day on Optica Open. Solo project. Claude does the
code, runs and analysis; **the AUTHOR WRITES ALL PAPER TEXT** (Optica forbids AI-generated text; see
`memory/ao-venue-research.md` ⚠ 2026-12-05). Claude may outline, edit the author's text, check numbers and
review. **The author decides at every ✋ gate** and must be able to defend every
number before submission. Checklist mirror: `ROADMAP.md` §R1-AO. Pre-registration: issue **#57**.
Regimen ideas adapted from `../Stardust` (DEVIATIONS log, prereg tag, task IDs with acceptance tests,
gates, results manifest).

Unit: **CS** = one Claude session (~2–4 h). **SPRINT MODE (2026-12-05):** do tasks back to back, several per
session; research scripts go straight to `main`; only C++ engine/bindings/CI changes use a PR (for CI).
Dates below are now upper bounds, not a cadence.

## Honesty rules (from 2026-12-06)
- **`DEVIATIONS.md`** (repo root, created in R1.1): every change to the model, thresholds, filters, configs
  or analysis made AFTER the #57 predictions is logged there: date, change, why, which results it affects.
  Results that depend on such a change are labelled **exploratory** in the paper.
- **Tag `r1-prereg-v1`** on the commit that adds the model scripts (their sha256 must match #57).
- **Results manifest** `research/r1/RESULTS_MANIFEST.json`: for every output the paper quotes, record path,
  sha256, config, M, git commit and date. The outputs are gitignored; the manifest is committed. The
  outputs are archived on Zenodo with the paper (data availability).
- Every prediction is reported pass or fail. Never edit the numbers in #57.

## ⚠ ORDER CHANGED 12-05: blindside checks FIRST, code only after G1
Day 1 (12-06): **W0** (author reads the bot-blocked Optica pages + Poulton 2023 full text), **W1 done 12-05**
(found Khalilian 2611.40198; see `memory/r1-literature-check.md`), **R1.1**, then **R1.2 = G1 against THREE
baselines**: Ren (mode phase n_eff), Khalilian (bulk n_g ceiling = our DLgr), and our Bloch group index. Only if
G1 passes do R1.3+ start (12-07 onward; the dates below slip by one day).

## Code + compute (week of Dec 6–12)
| ID | Date | Task | Acceptance test | Dep | Effort | Compute |
|---|---|---|---|---|---|---|
| R1.1 | DONE 12-05 | Commit the model scripts UNCHANGED to `research/r1/model/` + README; add `DEVIATIONS.md`; tag `r1-prereg-v1` | `sha256sum` matches #57 exactly; tag pushed | — | 0.5 CS | — |
| R1.2 | DONE 12-05 (G1 passed) | Baselines vs our model on the 36 libraries: Ren (H·Δn_eff/c, mode phase index), Khalilian (H·(n_g,bulk−1)/c ceiling + per-atom bulk n_g), Bloch group index (new script; the hashed ones stay untouched) | Table of RMS/R²/MAPE for all → **✋ G1** | R1.1 | 0.5–1 CS | L (no RCWA) |
| R1.3 | code DONE 12-05; run = overnight night1 | `sweep.py` `pw` config (period + min-feature overrides); run 4 TiO₂ prop libraries at M=10 | Each library pass/fail vs #57 [0.85, 1.05] → **✋ G2a** — DONE 12-06: 8/9 pass | R1.1 | 1 CS | ~1 h |
| R1.4 | code DONE 12-05; run = night1 | Hole libraries (pillar/background swap in `build_library_from_specs`) + cross; `shapes` config; run the shape test | Holes/cross/union vs #57; selftest passes; new APIs documented | R1.1 | 1–1.5 CS | ~1–2 h |
| R1.5 | code DONE 12-05; run = night1+2 | Efficiency in power units + 0.45 rad fit-RMS cut row in reports; finer D_S grid in `coverage.py` | Report shows both rows; the D_S grid resolves PB vs D_lib | — | 1 CS | ~1–2 h |
| R1.6 | code DONE 12-05 (PR #61 + lpa_check.py); run = night1 | Local-periodic-approximation check: multi-segment 1D layer in C++ (1D supercell RCWA) + selftest case + Doxygen | Supercell vs LPA phase/delay agree to a stated tolerance (or the gap is quantified) | — | 2–3 CS | minutes |
| R1.7 | manifest DONE 12-05 (`research/r1/manifest.py`, runs at the end of each night); Buisine/Yang-matched library DROPPED 12-05: Buisine = GaN h 1 µm, sapphire, p 350 nm, FDTD 400–800 nm, free-form C4 pixel atoms with 30 nm pixels (below our 60 nm rule), spans only in figures (n_p,max ≈ 1.7); Yang = abstract only. Khalilian (R1.9) is the independent check instead | Overnight: coverage reruns, a library matched to Buisine/Yang (GaN 600 nm/sapphire, holes), M=10 spot checks; write the results manifest | Manifest committed → **✋ G3 results freeze** | R1.3–R1.6 | 0.5 CS | one night |
| R1.9 | DONE 12-05 (Khalilian sharp, Chen consistency; see r1-coherence-review.md) | External validation (Driggers 2016 editorial: "validated … backed up by real independent results"): compare model + RCWA spans/delays with published numbers (Chen 2018 GaN library delays, Khalilian 2026 TiO₂ 2.83→3.46 fs spans at h 600 nm p 400 nm, Buisine/Yang where given). Analysis of published data; compute only if a matching library must be built (then queue it) | Table: published vs ours, with deviations explained | R1.1 | 1 CS | maybe (queued) |
| R1.8 | DONE 12-05 (PR #60) | (small) Linux RPATH to pip MKL | `import celeris` works without LD_LIBRARY_PATH | — | 0.5 CS | — |

## Writing method (author decision 2026-12-05): practice paper
First real paper for the author, so Claude writes a **private reference ("practice") version** of each section
as a learning model, with margin notes on WHY each paragraph is built that way. It lives ONLY in
`paper/ao-practice/` (local; listed in `.git/info/exclude`): never committed, never on Zenodo, never submitted.
The author then writes THEIR OWN section **closed-book** (read Claude's, close it, write from the outline),
never paraphrasing line by line. Claude then critiques the author's text as a referee and edits it (allowed
by Optica). Only author-written text goes in `paper/ao/`. Order per section: Claude practice → author →
Claude critique → author revision.

## Writing (parallel from Dec 6, main block Dec 13 → Jan 10)
| ID | Date | Task | Acceptance |
|---|---|---|---|
| W0 | DONE 12-05 | (read via the author's browser; see ao-venue-research.md "W0 DONE") **Author:** read the bot-blocked Optica pages (checklist, suggested reviewers, page limit, AI-disclosure placement, 2016 editorial) → update `memory/ao-venue-research.md` | No UNVERIFIED item left that affects the manuscript |
| W1 | by 12-20 | Repeat the targeted literature search (Optics Express, ACS Photonics, Nanophotonics) → `memory/r1-literature-check.md` | The novelty claim still stands, or it is reworded |
| W2 | skeleton DONE 12-05 (`paper/ao/`: r1-ao.tex structure only, r1.bib 23 verified refs, Makefile + Optica universal template; practice Methods/Model/Intro/Results-model/backmatter/cover letter in paper/ao-practice/; local compile needs texlive-fontsextra + texlive-latexextra) | Claude: Optica template skeleton (`paper/ao/`) + section outline (bullets of facts/numbers, no prose). **Author** writes Methods + Model in their own words; Claude edits | Compiles; ≤ 10 pages projected |
| W3 | 12-13→12-23 | Claude: all figures/tables from scripts + number sheets. **Author** writes the Results text. Results: the 36-library fit, the Ren comparison, the #57 tests (pass/fail), shapes, the D_S/LPA check, the design chart (η vs P, w); all figures | Every number traceable to the manifest |
| W4 | 12-27→01-05 | **Author writes**: Intro, prior work (Ren, Buisine, Yang, Moreno, Shastri–Monticone, Chen), discussion, limitations, conclusions; back matter (Funding, Disclosures, Data availability, AI disclosure per Optica 2025 policy: tool name, model, version, source, when and how; covers CELERIS + analysis/plot code written with Claude Code (Opus 5 then Opus 5.5); text edited only) | Full draft, every sentence author-written |
| W5 | 01-06→01-10 | Polish; fresh-text check against the Zenodo report (no verbatim reuse); cover letter (Zenodo report = our preprint; what is new) | **✋ G4: the author reads it all and can defend every number** |
| W6 | ~12-22 | Post to Optica Open + submit to AO through Prism, the same day | Submission confirmation saved |
| W7 | optional | Zenodo report v2 correcting Sec. 8 obs. 2 (the dispersion attribution) | — |

## Gates (the author decides)
- **G1 (after R1.2):** does our Bloch group-index model clearly beat BOTH Ren's phase-index form AND Khalilian's bulk-n_g estimate (and see the period, which they cannot)? If yes, the claim is
  "quantitative and predictive". If not, reframe around the period lever + validation (thinner, still
  publishable).
- **G2 (after R1.3/R1.4):** did the pre-registered predictions pass? If they mostly fail, the model is not
  predictive. Stop and rethink before writing results.
- **G3 (after R1.7):** freeze the results. What is in, what is cut. Anything run later goes in DEVIATIONS.
- **G4 (after W5):** submit or not.

## After submission
AO median received → accepted is 76 d (Crossref, n=114), so expect a decision ~late March to April. Then:
update `paper/paper.md` research impact → JOSS (ROADMAP §J).
