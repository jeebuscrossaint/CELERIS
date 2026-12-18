# CELERIS — Roadmap

> ## ⚑ CURRENT PLAN (2026-12-05): R1 → Applied Optics FIRST, then JOSS. See §R1-AO.
> JOSS screening data for 2026-01..08 showed 62 % of submissions desk-rejected, and CELERIS's profile (solo, no
> outside engagement, impact only from its own Zenodo report, Sep-2026 commit gap) matches the
> rejected cases. So the R1 study goes to **Applied Optics** first (free route). JOSS follows, with that
> peer-reviewed paper as its research-impact evidence. Evidence and reasoning: `memory/ao-venue-research.md`,
> `memory/r1-coherence-review.md`, `memory/r1-literature-check.md`, issue #57 (pre-registration).
>
> ## (superseded) VENUE DECISION (2026-10-19)
> The code paper now targets the **Journal of Open Source Software (JOSS)**. CPC was
> dropped for the code paper: its novelty bar is a stretch for a solo first paper, while
> JOSS reviews the *software* (scholarly effort, docs, tests, open development), which is
> where CELERIS is strong. `paper/paper.md` is now a JOSS-format paper (~1,000 words);
> the old CPC manuscript lives in `paper/longform/` as an **arXiv companion report**, not
> a second journal paper. **Earliest legal JOSS submission: 2026-12-17** (repo public
> 2026-06-16 + "more than six months"). See §J for the gate checklist — the 6-month clock
> is the easy part; the commit-burst history and zero issues/PRs are the real risks.

**The goal is a paper *portfolio* out of one codebase — done the way that adds up
instead of backfiring.** The rule that makes it work: **one paper per distinct piece
of content.** The same "here is CELERIS" paper cannot go to four journals (that's
redundant publication — a red flag, not a flex). But the *code paper*, a *method
paper*, and several *results papers* are genuinely different content, so they are
genuinely different papers. That's how the codebase becomes a factory.

`[x]` done · `[ ]` todo · `[~]` partial.

> **Licensing (decided):** permissive open-source — recommend **Apache-2.0**
> (permissive + explicit patent grant; MIT/BSD-3 are simpler and equally acceptable).
> Supersedes the old "closed IP for a sale" stance; a permissive license still allows a
> later sale/relicense. A `LICENSE` file gates every venue below — do it first (§0).

---

## The paper portfolio (this is the whole strategy)

| # | Paper | Venue | Content (why it's distinct) | Author | Status |
|---|-------|-------|------------------------------|--------|--------|
| **P1** | **Code paper** | **JOSS** (+ Zenodo long-form report) | "Here is CELERIS, the end-to-end pipeline." | **Solo** | Ready; **held until R1 is accepted** (§R1-AO) |
| **P2** | **Method paper** | Optics Express / CPC | "A from-scratch **differentiable/adjoint** RCWA." | Solo / +advisor | **Contingent on the adjoint (§3) landing** |
| **R1** | Results | **Applied Optics** | What limits the single-etch fraction of the achromatic bound: a zero-parameter Bloch-mode group-index model + pre-registered tests | **Solo** | **CURRENT PRIORITY** (§R1-AO) |
| **R2** | Results | Optics Express / Optica | Wide-FOV doublet / aplanatic design | +advisor | Needs a new result |
| **R3** | Results | Optics Express / ACS Photonics | An inverse-designed device (rides on the adjoint) | +advisor | Needs adjoint + result |

**Read this table honestly:**
- **P1 (JOSS code paper) is the solo, near-term win.** JOSS is free, reviewed in the
  open on GitHub, and judges the software. Its gates are calendar + process, not novelty.
- **P2 only exists if the adjoint (§3d) lands**, and it is *distinct content* from P1
  (a new method, not the tool again). Never resubmit the JOSS paper elsewhere.
- **R1–R3 are where the volume lives**, each needing a genuinely new result, usually
  co-authored with an advisor. Any of them, once public, is also P1's best
  research-impact evidence.

> **Reality check.** These are solid CV bricks that get cold emails **read and answered**
> — a peer-reviewed solo code paper + preprints in a subfield is most of what most
> undergrads never manage. They are not, by themselves, what makes a group fight over
> you. The paper earns the read; the summer, the vouching, and GRFP earn the fight.

---

## ⭐ Milestones

**R1-SUBMITTABLE (Applied Optics)** = every box in §R1-AO ticked. Target: ~Feb 2027.

**P1-SUBMITTABLE (JOSS)** = every box in §J ticked, AND R1 accepted (or at least under review) so
research impact rests on a peer-reviewed use. (Earliest legal date 2026-12-17 is no longer the driver.)

**P2-SUBMITTABLE** = §1 + the adjoint landing (§3d) + §3a–c. Contingent.

---

## R1-AO. The Applied Optics paper (CURRENT PRIORITY, set 2026-12-05; issue #58)

**Claim:** in single-etch, non-resonant libraries the delay span is H·(n_g,peak − n_g,min)/c, the
group-index contrast of the array's fundamental Bloch mode. A zero-parameter mode calculation predicts it
within ~8 % (36 libraries so far); the lattice period sets the ceiling, and shape, minimum feature and
substrate act only through it. Pre-registered predictions: **#57**. Closest prior work, which must be
cited and tested against: Ren 2022 (Nat. Commun., κ ∝ H·Δn_eff), Buisine 2026, Yang 2026 (AO 65, 11585).

### Code
- [x] Commit the model scripts UNCHANGED to `research/r1/model/` (sha256 in #57) + README.
- [x] Ren baseline: Bloch-mode PHASE-index span H·Δn_eff/c vs our group-index model (the deciding
      novelty check; no new RCWA).
- [x] `sweep.py` config for the (P, w) test (period + min-feature overrides).
- [x] Hole libraries (pillar/background swap in `build_library_from_specs`) + cross shapes; `shapes` config.
- [x] Efficiency in power units (|t|², |a×|²) and a 0.45 rad fit-RMS cut row in reports.
- [x] Finer D_S grid in `coverage.py`.
- [x] Local-periodic-approximation check: 1D supercell RCWA (multi-segment 1D layer in C++, ~1–2 days).
- [ ] (small) Linux RPATH to pip's MKL, so `import celeris` works without LD_LIBRARY_PATH.
- Every new public API is documented (Doxygen / docstrings), as always.

### Compute (MKL build, 22 cores, ~2.1–2.6× faster than before)
- [x] (P, w) test: 4 TiO₂ prop libraries at M = 10 (+ optional 1 PB) — pass/fail vs #57.
- [x] Shape test: holes-only, cross-only and union at P = 300, H = 1.0, + coverage — vs #57.
- [x] Power-efficiency + fine-D_S coverage reruns (~6 libraries). Then all libraries at 13 band points (nights 2a/2b) and D_S on all of them (night 3, 2026-12-14). **G3 freeze 2026-12-14** (`memory/r1-g3-freeze.md`).
- [~] One library matched to Buisine/Yang — DROPPED 12-05 (Buisine's 30 nm free-form pixels are below our 60 nm rule; Yang is abstract-only). Khalilian external check instead (`model/r19_external.txt`).
- [x] Supercell LPA check (minutes) and M = 10 spot checks on new libraries.
- Total: about one overnight run.

### Paper
- [x] (DONE 2026-12-18: Heiden & Jang 2022 must be cited; nothing new takes the claim) Before writing: repeat the targeted literature search (Optics Express, ACS Photonics,
      Nanophotonics) — `memory/r1-literature-check.md`.
- [ ] Before writing: read the bot-blocked Optica pages in a browser (submission checklist, suggested
      reviewers, page limit/overlength fee, AI-disclosure placement, 2016 simulation editorial) —
      `memory/ao-venue-research.md` "UNVERIFIED".
- [ ] ≤ 10 pages, Optica template (`opticajnl`). The model is the spine; the tests are reported pass or
      fail; a design chart (η vs P, w); comparison with Ren/Buisine/Yang; the LPA limitation; the
      corrected dispersion attribution (Sec. 8 obs. 2 of the Zenodo report was wrong). All text
      written fresh (no reuse from the Zenodo report).
- [ ] Back matter: Funding, Disclosures, Data availability (repo + Zenodo DOIs), AI disclosure (Claude
      Opus 5 then Opus 5.5 via Claude Code, with purposes; no invented switch date).
- [ ] Cover letter: name the Zenodo report as our preprint, and state what is new.
- [ ] Post to Optica Open and submit to AO the same day.
- [ ] (honest housekeeping) Zenodo report v2 correcting Sec. 8 obs. 2.

### Process
- [~] ~~Steady cadence: one slice per session~~ dropped 12-05 (sprint mode) through issues + PRs (the R1 work supplies them).
- [ ] After AO acceptance: update `paper/paper.md` research impact → submit JOSS (§J).

---

## J. JOSS submission gates (P1) — desk-reject criteria, check each honestly

Source: JOSS submission requirements + review criteria (read 2026-10-19,
joss.readthedocs.io). Any one failure = desk rejection (resubmittable once fixed).

- [~] **Public > 6 months.** GitHub repo created 2026-06-16 → **eligible from
      2026-12-17**. Confirm it was public from creation (if it was flipped public later,
      the clock starts at that date).
- [ ] **Sustained development, not bursts.** JOSS rejects history "concentrated into a
      few days or weeks". Today: 160 commits on 12 distinct days; 104 of them in
      2026-06-16…22; a 2-month gap (2026-08-12 → 2026-10-09). **Fix: steady, real work
      every week from now to submission** (small dated commits, not one sprint). Never
      fake or backdate commits.
- [ ] **Open development: issues + PRs.** Today: **0 issues, 0 PRs**, 1 release.
      **Fix:** file planned work as GitHub issues; land changes through PRs that close
      them (even solo — the PR template enforces the selftest check); answer any
      outside issue promptly. Cut **v1.1.0** (JOSS changes + API docs) and, near
      submission, a release that matches the paper exactly.
- [x] **Research impact — "compelling and specific, not aspirational".** Done 2026-11-28/29:
      the R1 study is a Zenodo report (10.5281/zenodo.24635652), cited in paper.md (PR #47).
      History below.
      Today: two published-device reproductions (author's own); no lab/PI use.
      Plan (2026-10-19): **solo** — the author's own study as a Zenodo report (DOI) is the
      evidence (JOSS: for single-author projects, evidence in the paper can substitute
      for repository signals). No outside users are expected; don't plan around them.
      **Need at least one of:**
      an outside user (labmate, a UCF group, a course project) using it for a real
      design; a talk/poster presenting results made with it; a preprint with a CELERIS
      result (e.g. R1, the achromatic-limit map); the arXiv long-form report.
      Then fill the paper's Research impact statement with links.
- [x] **API documentation** (issues #1, #2). `docs/Doxyfile` + `docs/api-overview.md`
      + CI job (warnings = errors) landed; `core`, `rcwa/`, `optics/` documented (PR #5),
      all of design/ (PRs #6, #7), all of analysis/ (2026-11-03), materials/ (PR #26),
      io/ + cuda/ (2026-11-27) — C++ reference complete, #1 closed. Python docstrings
      for every binding (#2, PRs #45 + this one); CI fails on a missing docstring
      (`tests/python/check_docstrings.py`).
- [x] Install docs with automated dependency handling (CMake + `pip install .`).
- [x] Example usage (7 Python examples, CLI recipes, published-device reproductions).
- [x] Automated tests in CI (`selftest`, 59 locked assertions; `--quick` per push).
- [x] Community guidelines (CONTRIBUTING with support section, CoC, issue/PR templates).
- [x] OSI license (Apache-2.0); Zenodo archive (v1.0.0; v1.1.0 cited in the paper).
- [~] **Paper (`paper/paper.md`)** — JOSS format, all required sections, ~1,000 words,
      2 figures, full journal names in `paper.bib`. TODO: Research impact evidence;
      confirm AI model versions in the disclosure; check the `draft-pdf` CI artifact.
- [ ] **arXiv** the long-form report (`paper/longform/`, physics.comp-ph + physics.optics;
      needs a faculty endorser). Optional, but a citable preprint before JOSS helps.
- [ ] **Submit** at joss.theoj.org with the repo URL, version, and archive DOI.

### J-schedule (set 2026-10-19) — one slice per week, each its own PR

| Week of | Work | Who |
|---|---|---|
| Oct 19 | Review + merge PR #5 (API docs: core/rcwa/optics) | author |
| Oct 26 | API docs: `design/` (#1) | Claude → PR, author merges |
| Nov 2 | API docs: `analysis/` (#1) | Claude → PR |
| Nov 9 | API docs: `materials/`, `io/`, `cuda/` → close #1 | Claude → PR |
| Nov 16 | Python binding docstrings (#2) | Claude → PR |
| Nov 23 | Study prep: read Presutti–Monticone 2020 + the 2 pre-emption papers; open the study issue | both |
| Nov 30 – Dec 14 | **The study**: single-etch fraction of the group-delay limit (forward RCWA sweeps), one PR per stage (sweep, figures, write-up) | Claude → PRs |
| Dec 14 | Release v1.1.0 (#3); study write-up → **Zenodo report (DOI)**, also kept in the repo as an example | Claude prepares, author uploads |
| optional | Poster of the study at UCF's spring undergrad research showcase (solo) | author |
| Dec 17 | JOSS eligibility date (6 months public) | — |
| early Jan 2027 | Paper: Research impact (cite the report + any outside use), AI model versions; release that matches the paper; **submit at joss.theoj.org** | both |

Optional, not on the critical path: #4 arXiv long-form (needs an endorser and a TeX
install; it can go to Zenodo instead).

---

## 0. Decisions (make these FIRST)

- [ ] **License** → permissive; recommend **Apache-2.0** (add `LICENSE` + SPDX headers).
      Repo currently says "TBD." **Every venue is blocked until this file exists** —
      SciPost, CPC, arXiv-with-code, all of it.
- [ ] **Get an ORCID** (free, 5 min) — required/expected by SciPost and CPC.
- [ ] **Commit steadily from here on.** The whole history is one June-2026 burst; a
      clean, distributed commit history over the coming months reads as a maintained
      project (matters for reviewers judging "is this real software"). Every §1/§3 task
      = its own dated commit, not another sprint.

---

## 1. Shared infrastructure — EVERY paper needs this (HIGHEST LEVERAGE)

Today the repo is MSVC / AVX2 / Windows-centric with **no LICENSE, no CI, no test
suite**. This is the single most likely point of failure — reviewers are on Linux and
they *will* clone, build, and run it.

- [ ] **`LICENSE` file** (§0) + a short license/copyright header convention.
- [ ] **Linux build, clean, one command.** `cmake` + build on a fresh Ubuntu box with
      documented apt deps. Make portability *true and tested*, not "should work."
- [x] **CPU-only build is first-class.** CUDA must **not** be a build requirement — most
      reviewers have no GPU. VERIFIED on Linux (GCC 16 / CMake 4.4 / Ninja): CPU-only
      configure+build+`selftest` all green; the CLI and Python wheel build with no CUDA/MKL.
- [x] **CUDA builds on Linux too** (was Windows-only CMake). The GPU far-field kernel now
      compiles via `nvcc` and links the Linux static runtime; VERIFIED running on an
      RTX 4070 (`cuda::available()`=true). This keeps the GPU perf claim **reproducible on
      Linux** for the paper's benchmark — but GPU stays an *optional accelerator with CPU
      auto-fallback*, never a build requirement. NOTE for CI: hosted runners have **no
      GPU**, so CI stays CPU-only; GPU timing numbers are produced **locally** on the 4070
      and reported in the §3b benchmark (a compile-only CUDA CI job is optional, later).
- [ ] **CI (GitHub Actions)** — `.github/workflows/` does not exist yet; create it. Every
      push: Linux CPU-only build + `celeris selftest` + run the Python examples. A green
      CI badge is the cheapest credibility signal there is.
- [ ] **Regression/unit test suite.** Wrap the existing `selftest` locked numbers as
      CI-enforced tests + a `pytest` layer over the Python bindings asserting
      diffraction-limited FWHM / energy = 1 / grcwa (and later S4) agreement.
- [ ] **One-command reproduction.** A `paper/reproduce_all.(sh|py)` that regenerates every
      number/table/figure the papers cite. SciPost wants benchmarks reproducible; CPC
      effectively requires it; it makes every rebuttal trivial.
- [ ] **Tagged releases + `CHANGELOG.md`** — cut `v0.x` tags as milestones land (a formal
      release process; reviewers look for it).
- [ ] **Zenodo DOI** for the exact commit each paper describes; pin dep versions (Eigen,
      MKL optional, CUDA optional, pybind11, grcwa/S4 for validation).

## 2. P1 — code-paper checklist (written for SciPost; superseded by §J for JOSS)

No calendar gate, no APC, physicist-respected. Once §1 is green this is mostly writing.
SciPost's acceptance checklist is the spec: **benchmarking tests, ≥1 detailed example
application, high-level code standards, a user guide, download/install/run docs, and a
demonstrable need for the community.**

### 2a. Software & repo (SciPost referee checks each)
- [ ] **Benchmarking tests** — your `selftest` + `validate` batteries, exposed and
      documented as the benchmark suite (energy conservation, 2D=1D, RCWA=TMM, grcwa/S4
      agreement, convergence vs M).
- [ ] **Detailed example application** — the **Khorasaninejad 2016 / Chen 2018
      reproductions** are exactly this: a worked, published-device design end-to-end.
      Foreground them as the flagship example.
- [ ] **Install/run docs** a stranger follows on Linux — clone → `pip install .`
      (scikit-build-core / `pyproject.toml` exist) → `import celeris` → first design;
      plus the native CLI/GUI build.
- [ ] **User guide** that contextualizes the tool and its added value (the pipeline gap).
- [ ] **API documentation** — Doxygen for the C++ core + docstrings on the pybind11
      bindings + a short "API overview." Proportionate, not exhaustive.
- [ ] **Community guidelines** — `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, issue/PR
      templates, a stated support channel.
- [ ] **Evidence it's used for research** (specific, not aspirational): the reproductions
      themselves + areal-world example; bonus if ≥1 other person runs a design before
      submit (the old "lab-ready" goal — a labmate / NSBP contact, not a metalens expert).

### 2b. `paper.md` / manuscript sections (all expected)
- [ ] **Summary** — high-level, non-specialist; author + ORCID + UCF affiliation.
- [ ] **Statement of Need** — who it's for + the *pipeline gap* solvers don't fill.
- [ ] **State of the Field** — comparison vs S4/grcwa/TORCWA/fmmax/meent/RETICOLO. Build
      the feature table (rows = those + CELERIS; columns = 1D / 2D-vectorial / GPU /
      autodiff / arbitrary-shape / integrated design / analysis battery / achromatic+PB /
      GDSII export / published-device reproduction / GUI). You *win decisively* on the
      design+analysis+fab pipeline. **That asymmetry is the paper.** (Reused by P2.)
- [ ] **Software Design** — architecture + trade-offs (C++23 core, RCWA/FMM + Li
      factorization + Redheffer S-matrix, GPU-far-field-only, pybind11 layer) and why they
      matter for the application.
- [ ] **Research Impact / demonstrable need** — reproductions + example + any external use.
- [ ] **AI-usage disclosure** *(required by JOSS/SciPost norms — non-disclosure is an
      ethical breach).* State plainly CELERIS was developed with AI assistance (Claude
      Code): tools + versions, where used (code gen, tests, docs), and confirm **you
      reviewed, validated, and made all core design decisions.** Honest and fine — just
      mandatory.
- [ ] **References** — Moharam–Gaylord, Li, Liu–Fan/S4, Redheffer, Rumpf,
      Khorasaninejad 2016, Chen 2018 + the software archive DOI.

### 2c. Submit
- [ ] **Post the arXiv preprint** (`physics.optics` + `physics.comp-ph`) the day the draft
      is ready — the instant, citable, cold-email-able win.
- [ ] **Submit to SciPost Physics Codebases** the same week: repo public, `LICENSE` in,
      CI green, tagged release, benchmarks + example + docs in place. Then a normal
      multi-month refereeing cycle (respond to referees within ~2 weeks each round).

## 3. P2 — CPC (the METHOD paper: differentiable/adjoint RCWA) — CONTINGENT

CPC is a *separate* paper from P1 **only** if the adjoint lands — that's what makes it
"a new differentiable-RCWA method" instead of "here's the tool again." Build the adjoint
first (§3d); if it fights, drop P2 and keep P1 + results papers. Never let CPC become a
reprint of the SciPost paper.

### 3a. Novelty & positioning
- [ ] **Frame around the adjoint**: from-scratch RCWA with *analytic adjoint gradients* —
      directly answers "why not TORCWA?" (autodiff) with "I am too, from scratch, and I'm
      the whole pipeline." Reuse the P1 comparison table but now you also **win the
      autodiff column.**
- [ ] **Statement of need** + **kill "why not just use X"** for each competitor.

### 3b. External validation (reviewers WILL demand it)
- [x] **Cross-check against S4 (Stanford `S⁴`) — DONE.** Built S4 (phoebe-p fork) on Linux
      (GCC 16 / Boost 1.91 / OpenBLAS / NumPy 2 — patched a NumPy-2 C-API bug) and ran it
      head-to-head with CELERIS on an identical freestanding n=1.5 grating: 0th-order T
      agrees to **7e-8 (TE)** at M=40, 3e-4 (TM, slower Fourier convergence in BOTH).
      Three-way agreement CELERIS = grcwa = S4 = 0.93333. Reproducible via
      `paper/validation/s4_crosscheck.py`; written into the paper's validation section.
      REMAINING (nice-to-have): add a metal grating + 2D meta-atom row.
- [ ] **Reproduce a canonical published RCWA benchmark to the digit** (Moharam–Gaylord /
      Li gratings, already cited in `rcwa2d.cpp`). Table: CELERIS vs published vs S4.
- [ ] **Convergence figure** (promote `validate §1`): efficiency & energy-defect vs M.
- [x] **Honest timing benchmark — DONE (re-done 2026-11-01, issue #11).** History: the
      original "600–700×" was "corrected" in 2026-07 to ~1.1–5.8×, but that correction was
      itself the bug — in a CUDA build `compute_psf` dispatches to the GPU, so `psfbench`'s
      "CPU" row was a second GPU run and "machine precision" was GPU vs GPU. Fixed: new
      `propagate_pillars_cpu` (CPU-only double sum, the one CPU path behind
      `compute_psf`/`propagate_pillars`); `psfbench` times it vs the kernel. Measured
      (Core Ultra 9 185H 22 thr vs RTX 4070 laptop): **~120–190×**, flat with grid size
      (92k/161²: 3.7 s → 31 ms); float kernel vs double ≤4.2e-5 (normalized PSF). The old
      "shrinks with grid / memory-bound" story was an artifact and is gone.
      Lesson (still): when a claim appears in more than one document, fix every copy in the
      same commit and grep for the stale number — AND check what the baseline actually runs.
      REMAINING: benchmark the RCWA *solve* vs S4/grcwa on
      identical hardware (the solve, not propagation, is the real cost — see MKL).

### 3c. Manuscript
- [ ] **CPC "Program Summary" block** (title, licensing, languages, nature of problem,
      solution method, restrictions, running time, dependencies).
- [ ] **Method section** (RCWA + Li + Liu–Fan + Redheffer + Rumpf + **the adjoint
      derivation**) → **Results** (adjoint-driven inverse design + reproductions +
      S4/grcwa agreement + timing) → **Limitations** (§3e).
- [ ] **arXiv update** (new version / new preprint for the method paper) on submit.

### 3d. The adjoint (the gate for P2 existing at all — derisk EARLY)
- [ ] **Prototype on the 1D solver first** — check every analytic gradient against the
      existing central-difference values you already trust.
- [ ] **Then 2D** — hard parts: eigendecomposition backward pass + degenerate/near-
      degenerate eigenvalues. Budget accordingly.
- [ ] **Validate adjoint gradients vs finite differences** as a locked CI test.
- [ ] **Decision point:** 1D+2D land cleanly → write P2 (CPC). Otherwise → **no P2**;
      the adjoint becomes "future work" in P1 and you lean on results papers instead.

### 3e. Honest limitations (turn weakness into credibility — carry into every paper)
- [ ] CPU eigensolve; GPU accelerates far-field propagation only (exact numbers).
- [ ] Curved shapes staircase-converge slowly — confirmed in *both* CELERIS and grcwa.
- [ ] Achromatic multi-height designs imply a grayscale etch; single-etch PB is fabricable.
- [ ] Scope is metalenses/metasurfaces via RCWA — NOT FDTD or ray-tracing (a boundary).

## 4. R1–R3 — results-paper pipeline (optics journals, +advisor)

Each is a *new optical result produced with CELERIS*, distinct content, individually
more impressive to a physics committee than another software paper. **Each needs a
genuinely new result — that's real work, and it needs an advisor's steer on what's worth
publishing.** Placeholders until scoped with a PI:

- [ ] **R1 — Achromatic limit-pusher.** A single-etch achromat that extends the group-
      delay/aperture trade-off past Chen 2018, using the existing achromatic + PB
      machinery. Target: Optics Express / Nanophotonics.
      - [x] Metric fixed (#23): η_PM = Δτ_lib / Presutti–Monticone (Tucker) bound, η_DL vs the
            delay line, D_lib via Buisine Eq. 15 (= Eq. 7). See `research/r1/metric.md`.
      - [x] Library filter for slipped/aliased group delays (#20); 3-pt aliasing fixed by adaptive unwrap refinement (#21, PR #29).
      - [x] Same filter for the propagation-phase library (#27, selftest [15d]).
      - [x] Sweep driver `research/r1/sweep.py` (#31): period rule (#30), fab fill limits,
            span-vs-efficiency curve, 2N−1 band convergence. Pilot TiO₂/SiO₂ run.
      - [x] Python access to GaN / sapphire / tabulated TiO₂, a-Si (#25).
- [ ] **R2 — Wide-FOV doublet / aplanatic.** The parked §P2 work: 2-surface corrector +
      lens, off-axis aberration correction. Classic design-paper format. Target: Optics
      Express / Optica.
- [ ] **R3 — Inverse-designed device.** A device showcase driven by the adjoint (§3d) —
      gated on the adjoint landing. Target: Optics Express / ACS Photonics.
- [ ] **Scope with an advisor first** — which of these is (a) novel enough to publish and
      (b) something a PI wants to co-author. This is the conversation that also starts the
      champion/letter relationship.

---

## Sequencing

1. **Week 1 — §0 decisions** (`LICENSE`, ORCID) + the §2b comparison table & statement of
   need. Cheap, pure thinking; reused by P1 *and* P2.
2. **Weeks 1–2 — §1 shared infra**: `LICENSE`, Linux build, CPU-only path, CI. Unblocks
   every reviewer and every paper at once.
3. **Weeks 2–3 — §1 test suite + one-command repro + Zenodo**; start §2 docs in parallel.
4. **Weeks 3–4 — §2 P1 code paper**: benchmarks + example + docs + `paper.md` →
   **arXiv preprint live → SUBMIT SciPost.** First win lands here (submit fast; acceptance
   is a normal multi-month cycle after).
5. **Weeks 2–8 (parallel) — §3d adjoint**, 1D then 2D. This is the fork that decides
   whether P2 (CPC) exists. Derisk early.
6. **Weeks 4–6 — §3b S4 cross-check + benchmark tables** (strengthens P1's benchmarks
   *and* seeds P2).
7. **If adjoint landed → Weeks 6–10 — §3a–c CPC method paper → SUBMIT CPC + arXiv.**
   If not → skip P2, go to R-pipeline.
8. **Ongoing — R1–R3** as new results materialize, scoped with an advisor.

---
---

## 5. P4 — Certified surrogate models (NEW, proposal) → see `SURROGATE.md`

A learned surrogate for the RCWA forward map, with **distribution-free (conformal) error
guarantees** and automatic fallback to the exact solver. This is the first item in the plan
that the autodiff-native tools (fmmax/TORCWA/meent) do **not** ship — the §3d adjoint, by
contrast, is catch-up on a column they already have.

- Gated strictly **after** the P1 JOSS submission is sent, and after/alongside §3d.
- Tier 1 = the meta-atom library map (low-dim, tractable). Tier 2 (freeform/operator
  learning) is optional and probably never.
- **Hard kill criterion:** if cubic-spline/RBF interpolation over the existing library grid
  matches the network inside tolerance at lower total cost, there is no P4. Evaluate the
  classical baseline BEFORE training anything.
- Full plan, honest novelty audit, baselines, locked-test plan and scope guard: **`SURROGATE.md`**.

---

# PRODUCT BACKLOG (PARKED)

> Everything below is the original product roadmap toward a Zemax/Lumerical competitor.
> It is **no longer the driver** — it is a record of what's built (paper-results material)
> and a quarry for future work. **Do not let it eat the semester.** The papers (§0–§4)
> come first. Items here that directly feed a paper are cross-referenced above.

The product goal posts were: **lab-ready** = usable by your lab for real designs;
**product-complete** = the Zemax bar (a buyer adopts it with no hand-holding). Scope
stays in the lane: **metalenses / metasurfaces via RCWA** — NOT general ray tracing,
NOT FDTD.

## P0. What's built (done) — the paper's results live here
- [x] **RCWA engine**: 1D (TE/TM, multilayer, S-matrix), 2D vectorial (P·Q), validated
      (energy=1, 2D=1D to 5e-12, RCWA=TMM, RCWA=EMT). Li/Liu–Fan inverse-rule 2D
      factorization (fixed the old Laurent solver that gave T≈0.07 where truth ≈0.96;
      transmittance spread over M 0.6→0.03, energy=1.000000 at every M).
- [x] **1D TE convergence fix** — half-space companion admittance sign (Y=−j·kz); the old
      +j·kz was the wrong branch for evanescent orders, so multi-order R/T split converged
      wrong (energy stayed conserved, masking it). Now subwavelength TE → 0.93333
      (|Δgrcwa|~4e-6); selftest **[5]** locks it. (CPC §3b material.)
- [x] **External cross-check vs grcwa** — square pillar, asymmetric rect (both pols),
      subwavelength TE/TM all match; baked into `selftest [8]`. (CPC §3b — *extend to S4*.)
- [x] **Meta-atom library**: rectangular pillars, fill sweep, 2D (fill_x, fill_y).
- [x] **Arbitrary meta-atom shapes** — 2D solver handles two-material shapes via sampled-
      grid Laurent factorization (`MetaShape` + `rasterize_eps` + `shape_operators`); CLI
      `design --shape circle|cross|ring`. Cross matches grcwa ~1e-3, energy conserved.
      HONEST: directional inverse-rule is unstable for non-separable shapes (→ Laurent,
      slower convergence); curved shapes staircase slowly in both CELERIS and grcwa.
      (CPC §3e limitation.) REMAINING: polygon/shape-aware GDS export; Li normal-vector FFF.
- [x] **Design**: hyperbolic focusing (amplitude-aware); polarization-multiplexed (bifocal).
- [x] **Pancharatnam–Berry (geometric-phase) design** — in-plane atom rotation, full 2×2
      Jones (`solve_jones`), HWP-atom finder, `pbdesign`. Geometric phase exact (~1e-15°),
      inherently diffraction-limited, capped by conversion (~0.64 TiO₂ square). Writes
      rotated-polygon GDS (`write_pb_gds`). Vortex/OAM & arbitrary-profile PB done.
- [x] **Arbitrary phase profiles** — focusing / vortex-OAM / deflector / axicon / freeform
      (`PhaseProfile` + `phase_profile_value()`), shared by both PB and propagation paths;
      `pbdesign --profile …` and `design --profile …`; freeform CGH via `--freeform-file`.
      selftest **[14]**.
- [x] **Achromatic / broadband design** — the high-value application, three paths:
      - Propagation-phase (`celeris achromatic`): dispersive fill×height library +
        two-objective (phase mod 2π **and** group delay) selection; drift 8.0→1.9 µm
        (4.2×). selftest **[15]**.
      - Single-etch (`--single-etch`): (phase, group-delay) plane spanned by **shape
        variety at one height** (square/circle/cross/ring × fill) — fabricable in one etch;
        drift 4.0→1.27 µm (3.2×). selftest **[15b]**.
      - Pancharatnam–Berry (`celeris pbachromatic`, modern recipe): PB rotation sets base
        phase *exactly*, a dispersive birefringent atom supplies group delay → decoupled
        objectives, base-phase RMS ~0. drift 4.64→1.90 µm (2.4×). selftest **[15c]**;
        rotated-rect GDS (`write_pb_rect_gds`). All three exposed in Python + a GUI
        Achromatic panel with a Library selector. (CPC §3e limitation: multi-height = grayscale etch.)
- [x] **Optimizers**: per-pillar Adam (inverse design), period×height (system). (FD-based —
      CPC §3d would replace with adjoint.)
- [x] **Analysis battery**: Strehl/FWHM/encircled, PSF, wavefront (OPD/Zernike/Maréchal),
      MTF, through-focus + caustic, chromatic, spot-vs-field, FOV, tolerance, birefringence,
      focal isolation.
- [x] **Field-resolved grids** (`analyze_field_grid` / `celeris fieldmap`) — Strehl + tan/sag
      FWHM across the full (θx,θy) field; selftest **[21]**.
- [x] **Efficiency breakdown** (`analyze_efficiency` / `celeris efficiency`) — per-order
      de_t/de_r, reflection, absorption = 1−R−T, useful-0th vs stray split; selftest **[20]**.
- [x] **Wide-FOV / off-axis (first cut)** — quadratic-phase lens (`design --profile quadratic`,
      `celeris widefov`): with an offset stop, quadratic stays coma-free where hyperbolic
      develops coma (±≥30° vs ±15.4° to Strehl 0.8); selftest **[17]**. (R2 seed.) REMAINING:
      doublet, aplanatic, GUI panel.
- [x] **Validation battery** (`celeris validate`) on real tabulated TiO₂ n,k (Siefke 2016):
      diffraction-limited focusing (phase Strehl 0.97, FWHM at λf/D), convergence tabulated.
- [x] **Published-device reproductions** (`celeris reproduce`) — **the P1/CPC headline**:
      - **Khorasaninejad 2016** (Science 352, 1190): NA=0.80 PB TiO₂ nanofins, transmitted-
        normalized conversion 96–99% (HWP quality), 2θ phase ~4–5° RMS, FWHM ~0.514·λ/NA;
        selftest **[16]** locks the 532 nm device.
      - **Chen 2018** (Nat. Nanotechnol. 13, 220): NA=0.20 D=26.4 µm broadband achromat,
        470–670 nm; reproduces the central physical limit — required group-delay span
        4.45 fs exceeds the ~2.6 fs CELERIS's single-etch 600-nm nanofin library spans
        (diameter is GD-limited); GD objective flattens drift 22.7 → 7.3 µm (3.1×) in
        one etch, conversion 0.52 → 0.31 (paper figure: n=2.40, BK7; re-run after the TM
        fix, #9; M=6 = M=8). CLI `reproduce --device chen2018` (ALD n,k, fused silica,
        12×12 fills): span 3.11 fs, drift 22.75 → 6.37 µm (3.6×);
        selftest **[18]**. The CLI `reproduce` still prints a hardcoded "~5 fs ceiling
        (paper)" literal — audit item 5.
- [x] **Materials**: named registry (`by_name`/`catalog`) — analytic Sellmeier (SiO₂, BK7,
      Si₃N₄, Al₂O₃, GaN) + real tabulated n,k (TiO₂, c-Si, a-Si, Au, Ag, Al; CC0 from
      refractiveindex.info) in `data/`; `celeris materials`; selftest **[19]**.
- [x] **GPU**: far-field propagation kernel (~120–190× over the multithreaded CPU path,
      measured with a true CPU baseline — *propagation only*, §3b; issue #11),
      CPU multicore library build.
- [x] **AVX2/FMA build** (default, ~2.7×) + **Intel MKL turbo** (opt-in, up to ~11× at
      high M; eigensolve is only ~15% — the cost is dense matmuls/inverses/S-matrix).
- [x] **I/O**: GDSII write (square + rectangular + rotated polygons), GDS read + in-app viewer.
- [x] **Python bindings (pybind11)** over celeris_core — full workflow, numpy maps;
      `pip install .` via scikit-build-core; 7 runnable examples. (P1 backbone.)
- [x] **GUI** (Dear ImGui, modularized celeris::gui): dockable workspace, all analyses,
      layout/library/polarization/achromatic panels, report export, project save/load, GPU
      indicator, dark mode, perf monitor.
- [x] **CLI**: design / polardesign / pbdesign / achromatic / pbachromatic / widefov /
      fieldmap / efficiency / materials / validate / reproduce / birefringence / selftest.
- [x] Honest negative findings recorded (GPU eigensolve, reference-LAPACK eigensolve).

## P1. Credibility & correctness (partly promoted to §1/§3b above)
- [x] Convergence studies documented (`validate §1`: metric vs M, vs sampling).
- [ ] Auto-convergence helper (suggest M for a target accuracy).
- [ ] Numerical edge cases hardened (Rayleigh anomalies, grazing orders, resonances).
- [ ] Regression/unit test suite + CI → **promoted to §1 (every paper needs it).**

## P2. Design quality & breadth
- [~] Full-2π libraries via height sweep (`design --auto-height`, `coverage()` metric) —
      TiO₂ square caps ~325–345°; closing the gap needs shape variety or higher index.
- [ ] Full Jones-matrix metasurfaces (arbitrary polarization transforms).
- [~] Wide-FOV → doublet (Arbabi 2016) + aplanatic; GUI panel. **(→ R2 results paper.)**
- [ ] Topology / freeform meta-atom inverse design (overlaps §3d adjoint / **R3**).
- [ ] Fab constraints baked into design (min feature, min gap, etch bias).

## P3. Productization
- [ ] Installer (WiX/NSIS) + code signing.
- [ ] One build, auto CPU/GPU at runtime → CPU-only path is **promoted to §1**; bundling
      is product-only.
- [ ] Example projects / templates gallery.
- [ ] User manual + tutorials + theory notes; **API docs (Doxygen) → promoted to §2 (P1).**
- [ ] Report export to PDF/HTML (today: txt + images).

## P4. Analysis & materials depth
- [ ] Polarization analysis maps (Stokes/Mueller, extinction-ratio map).
- [ ] Stray light / higher-order ghosts.
- [ ] Material editor in GUI (fit Sellmeier, anisotropic, thermo-optic); metals via
      analytic Lorentz–Drude (today tabulated).
- [ ] Fabrication-aware analysis (sidewall angle, corner rounding → performance).

## P5. GUI / UX polish
- [ ] ImPlot interactive charts (zoom/pan/hover).
- [ ] Parametric sweep / optimization UI, merit editor.
- [ ] Undo/redo, units management, validation, tooltips.
- [ ] 3D view (pillar array, field volume).
- [ ] Compare-designs side by side; recent files; drag-drop; DPI scaling.

## P6. I/O & formats
- [ ] GDS layers/datatypes + cell hierarchy (multi-material / multi-height masks).
- [ ] More export formats: DXF, OASIS, CIF; optional STL/3D.
- [ ] Import-and-analyze (GDS/phase-map → performance); foundry round-trip.
- [ ] Process/stack definition files.

## P7. Performance & scale
- [ ] GPU-batch the whole library/wavelength sweep in one launch.
- [ ] Out-of-core / mm-scale apertures (millions of pillars), memory streaming.
- [ ] Library/result caching; incremental recompute.
- [ ] Cancellable long runs; multi-GPU (later).

## P8. Ops / platform
- [x] **Linux build (CPU + CUDA) → DONE & verified (§1).** CPU-only and CUDA-on-Linux both
      build and run (RTX 4070); `selftest` green on GCC 16. CI workflow added. macOS optional.
- [ ] Versioning, release notes, changelog; crash reporting; auto-update.
- [ ] Licensing/activation if commercial → **superseded by the permissive-license decision.**
