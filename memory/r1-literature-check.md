# R1 literature check: is the Bloch-mode closure new? (2026-12-04)

The question: has anyone published a quantitative, zero-fit mode-model prediction of meta-atom LIBRARY
group-delay spans, validated across materials and heights, or shown that the lattice period sets the span
ceiling? (Model and pre-registration: [[r1-coherence-review]], issue #57.)

## Read in full (PDF text extracted, or HTML)
- **Ren, Jang, Li et al., Nat. Commun. 13, 4183 (2022), arXiv 2201.07158** (achromatic metafiber). Eq. 1:
  the TBP upper bound κ = (ω/c)·H·(n_eff,max − n_eff,min), "the phase difference between the waveguide
  modes with the slowest and fastest group velocities". It states the truncated-waveguide picture (group
  delay rises linearly with H, slope set by the transverse size via n_eff). **This is the closest prior.**
  It uses the PHASE effective index as a TBP bound, with no Bloch/group-index calculation, no quantitative
  validation of library spans, and no period study. It cites Presutti–Monticone. MUST CITE.
- **Buisine et al., arXiv 2610.08047 (2026)**: an effective-index phase relation φ = (ω/c)·n_p(ω)·h; the
  estimate Δτ ≈ (n_mat − 1)·h/c; dispersion from FDTD. No mode solve, no quantitative span prediction,
  period fixed at 350 nm, no P–M benchmarking (agent read ~40 k of 165 k chars verbatim; the rest is a
  summary).
- **Shastri & Monticone, arXiv 2204.09154 (2022)**: delay-line model, a Miller-type bound
  Δω ≤ κ/ΔT_max. Purely analytic; no library, no mode model, no period study.
- **Moreno, Basilio-Ortiz et al., arXiv 2604.06512 (2026)** (aperiodic identical nanocylinders): phase
  controlled by local period through n_eff(p); notes period-dependent n_eff and passive chromatic
  suppression. Period as a PHASE lever, qualitative and FDTD-based; no span or bound study. Cite for
  "period changes n_eff".

## Seen via search (abstract/snippet only)
- Chen et al., Nat. Nanotechnol. 13, 220 (2018): group delay = nanofin height / group velocity
  (qualitative truncated waveguide).
- arXiv 2412.12028 (heterogeneous freeform metasurfaces): a bilayer that decouples n and n_g. Cite as the
  way past the single-etch limit.
- Yang, Appl. Opt. 65, 11585 (2026): ΔOPL design principle (abstract only).

arXiv API searches for abstracts combining group delay + metasurface + group index / Bloch / lattice
period / delay-bandwidth returned only 2412.12028.

## Verdict
- **Not new:** the truncated-waveguide picture, τ ∝ H·n/c, and κ ∝ H·Δn_eff (Ren 2022 Eq. 1).
- **Not found anywhere:** (1) a Bloch-mode GROUP-index calculation with zero fitted parameters that
  predicts library spans quantitatively (RMS 0.50 fs, R² 0.96 over 36 RCWA libraries); (2) the period and
  fill range as the lever that sets the span ceiling, with pre-registered tests; (3) library spans placed
  against the P–M bound across materials and mechanisms.
- **Claim the paper can make:** "the known truncated-waveguide picture, made quantitative and
  predictive". Do NOT claim the picture itself.

## Action items this creates
1. **Add Ren's form as a baseline**: a Bloch-mode PHASE-index span, H·Δn_eff/c with mode n_eff, next to our
   group-index model, to show the group index is what matters. The agent's DLph baseline used the bulk
   index, not the mode n_eff, so this comparison is still missing. It needs no new RCWA (n_eff is in the
   model cache).
2. Cite Ren 2022, Chen 2018, Buisine 2026, Yang 2026, Moreno 2026, Shastri & Monticone 2022, and arXiv
   2412.12028.

## Limits of this check
Google Scholar and the Optica, Wiley and ACS full texts were not searched (bot checks or no access).
Coverage: 4 web searches, 5 arXiv API queries, 4 papers read. Before submitting, re-run a search for
"group index" + "nanopillar" + "library" in Optics Express, ACS Photonics and Nanophotonics.

---
# RE-CHECK W1 (2026-12-05): ONE BLINDSIDE FOUND

OpenAlex searches (7 queries, titles + abstracts, 2017+), then full read of the top hits.

## Khalilian, Khalilian, Malik, Yi, arXiv 2611.40198v1 (posted 2026-11-30) — CLOSEST PRIOR NOW
"Large language model agents for dispersion engineering of visible achromatic metalenses". Read via the arXiv
HTML: ~40 k chars verbatim, the rest as a summary.
- Setup: TiO₂ (ALD) h = 600 nm on silica, **p = 400 nm fixed**, PB phase, 470–670 nm, NA 0.2. Lumerical RCWA +
  an open FMM; full-lens checks by 3D FDTD.
- **States our qualitative claim:** "a pillar behaves as a short section of waveguide", τ ≃ (h/c)·n_g (Eq. 5);
  the span is set by "the range of modal group indices that its shapes reach". Ceiling Eq. 6:
  Δτ_max ≈ (h/c)(n_g,TiO₂ − 1) ≈ 3.6 fs with BULK n_g = 2.79, "not a strict bound". Compares with the
  delay-bandwidth bound [Presutti–Monticone] as N_F ≈ 8.4 vs their N_F,max ≈ 3.8.
- The agent widens the span from 2.829 fs to 3.463 fs. Short end: pairs of 50 nm fins with 80–100 nm gaps,
  n_g 1.43–1.59 ("mode largely in air"). Long end: one smooth pillar, 6.29 fs. Certified cells span
  n_g 1.43–3.17.
- Period: not studied. They speculate a smaller period "might narrow" the span, untested.
- No zero-parameter mode calculation, no multi-material/height/mechanism validation, no fraction-of-bound map.

**What it takes from us:** the qualitative "group-index range sets the span" idea, and the bulk-n_g ceiling.
**What still stands:**
1. The quantitative zero-parameter Bloch-mode closure: RMS 0.50 fs, MAPE 8 %, 36 libraries, 3 materials,
   prop + PB. Their bulk-n_g ceiling is our DLgr baseline, which does MUCH worse on our data: MAPE 23 %,
   overpredicts PB by 23 %, and cannot see the period. This is a ready-made head-to-head.
2. The period/fill lever with pre-registered tests (#57). They hold p fixed and only speculate.
3. The fraction-of-bound map across materials and mechanisms.
4. Side point: p = 400 nm on silica is NOT subwavelength at 470 nm (our issue #30: up to 25 % into substrate
   orders). That may matter for their 3.6 fs estimate. Raise it politely, as a reason for our period rule.

Their result does not contradict the model: wider span = lower n_g,min (air-dominated fin pairs) and higher
n_g,max. Our shape prediction in #57 is for pillars/holes/crosses at P = 300, w = 60, not freeform cells.

## Poulton, Zeisberger, Schmidt, Opt. Express 31(26), 44551 (2023), doi 10.1364/OE.506336 — NOT READ
Abstract: an analytical coupled-waveguide model of nanopillar metasurfaces that "explicitly takes into account
the effect of the lattice geometry", silicon; predicts phase and transmission better than the isolated-cylinder
model. The full text is bot-blocked (Optica) and not in PMC. **The author must read it in a browser:** does it
compute GROUP delay or dispersion, or the span? Likely phase only, but UNVERIFIED. This is the closest
"lattice-aware modal model" prior; cite it either way.
**Update 12-05:** the open repository copy (db-thueringen, dbt_derivate_00062411) sits behind a proof-of-work
bot wall; Europe PMC has no full text; CORE 403. Still NOT read. Indirect evidence that it is PHASE ONLY: the
title says "computing phase and transmission"; the abstract mentions only phase and transmission (silicon,
mode content vs fill fraction); 3 citing works by 2026-12 (Sb2S3 flat optics, inverse-design review, beam
shaping), none about group delay; no author follow-up on dispersion found in OpenAlex. Likely safe; the
author confirms in a browser.
**FULL TEXT READ 2026-12-05 (author's browser via Claude in Chrome).** Silicon cylinders in air on glass,
square lattice, ONE operating wavelength (1 µm), PHASE and transmission only; a lattice-dipole correction
(lattice sums) to the isolated-cylinder transcendental equation; validated vs 3D FEM; the second-mode
cutoff radius vs pitch predicts where lattice resonances appear. **No group delay is computed.** But the
Discussion ("future directions") says the model "enables the direct calculation of group delay and group
velocity dispersion of the dipolar mode within the lattice geometry", "particularly significant for …
broadband achromatic metalenses". So the IDEA that the lattice (Bloch) mode's group delay matters for
achromats is stated by Poulton as a future direction; nobody has carried it out. **Paper framing:** cite
Poulton for proposing it; we are the first to compute it, validate it on 36 libraries, and turn it into the
span law + period lever. Do NOT claim the idea of a lattice-mode group delay as ours.

## Also seen (abstracts; not threats)
Moreno & Basilio-Ortiz, Opt. Express (2026) doi 10.1364/OE.615422 (published version of 2604.06512); Wu et
al., Nat. Commun. (2026) ultra-dispersive convergence-phase; Hasegawa et al., LPR (2026) TSF RGB; Zhang/Bai/Sun
C. R. Phys. (2021) review.

## Updated verdict (amended 12-05 after reading Poulton: the lattice-mode group-delay IDEA is Poulton's
future-direction remark; computing + validating it, and the period lever, remain ours)
The novelty is thinner than on 12-04. The defensible claim is now: "**a quantitative, zero-parameter, lattice-
aware (Bloch-mode) theory of the single-etch delay span, validated over 36 libraries, which outperforms the
waveguide estimates of Ren 2022 (phase n_eff) and Khalilian 2026 (bulk n_g), and identifies the lattice
period as the lever, confirmed by pre-registered tests**". Gate G1 now compares THREE baselines.

## 2026-12-14 refresh (agent search: arXiv API, PubMed, OpenAlex, Crossref, Semantic Scholar, web)
Verdict: no HIGH-overlap scoop. Each item was seen by the agent as a search result or opened page; the
ones marked metadata-only still need reading.
- **READ FIRST (author, in the browser):** Ye, Zhong, Yang, Zheng, Tang, Li, "Physics-Constrained Device-Level
  Screening of Single-Layer Visible-Light Broadband Achromatic Metalenses," JOSA B (2026-12-08),
  doi 10.1364/JOSAB.619255. Metadata only (no public abstract). Possible MEDIUM overlap with the
  fraction-of-bound / aperture results.
- Park … Rho, Nat. Nanotechnol. (2026-12-14), doi 10.1038/s41565-026-02346-3: monolithic height-graded
  achromatic metalens array; "single-layer structures provide limited group delay". LOW; cite as motivation
  and as a route past single etch. News & Views: Wang & Ding, doi 10.1038/s41565-026-02357-0.
- Wu … Li, Wu, Infrared Phys. Technol. (~2026-12), doi 10.1016/j.infrared.2026.107082: "decoupled meta-atom
  lattice … local field tailoring". Metadata only; LOW–MEDIUM; skim.
- Lee … Rho, Adv. Opt. Mater. (2026-11-24), doi 10.1002/adom.72066: bilayer RGB. LOW.
- Khalilian arXiv 2611.40198: still v1, no journal.
- Missed older items a referee will expect: **Lalanne et al., JOSA A 16, 1143 (1999)** (blazed-binary, the
  fundamental Bloch-mode effective index + period choice: credit it) and "Waveguiding in blazed-binary
  diffractive elements," JOSA A 16(10) (1999); Sacchi et al., Nano Lett. (2025), doi
  10.1021/acs.nanolett.5c04960 (low-index meta-optics, Bloch-mode bounds); Chang et al., Nat. Commun. (2024),
  doi 10.1038/s41467-024-53701-8 (multilayer group delay ~40 fs); Miller & Monticone tutorial, arXiv
  2605.24738 (§5.9, Fig. 47: metalenses vs delay-bandwidth bound); Engelberg & Levy, Optica 8, 834 (2021);
  Shrestha et al., Light Sci. Appl. 7, 85 (2018) (phase–group-delay coverage: prior art for "coverage binds").
- Editor-referee also expects: Lalanne & Chavel LPR 2017; Presutti & Monticone Optica 7, 624 (2020); Wang
  Nat. Commun. 2017 + Nat. Nanotechnol. 2018; Chen Nat. Nanotechnol. 2018 + Nat. Commun. 2019; Arbabi Optica
  4, 625 (2017); Khorasaninejad Nano Lett. 17, 1819 (2017); Chung & Miller OE 28, 6945 (2020); Pestourie OE
  26, 33732 (2018) (LPA validity). Verify every reference against the DOI before it enters r1.bib.

## 2026-12-17 — Buisine et al. arXiv:2610.08047 read in full (HTML; PDF text not retrievable; HTML chars ~80k–140k summarized only)
"Beyond Group Delay: Fundamental Limits of Achromatic Metasurfaces" — R. Buisine, N. Kossowski (equal), A. Patoux,
P. Genevet, R. Colom, S. Khadir (Université Côte d'Azur, CNRS-CRHEA; Genevet also Colorado School of Mines).
- What they do: GaN pixelated C4 atoms (10×10 of 30 nm pixels, 2^15 atoms), h 1 µm, Al₂O₃, **P fixed 350 nm**, FDTD
  (Lumerical) 400–800 nm; ~4000 atoms after |t|min ≥ 0.9; phase/GD/GDD correlation shown visually (Fig. 3b), no
  coverage metric. Span is SAMPLED, not predicted; only analytic span = "first approximation" Δτ ≈ (n_mat − 1)h/c
  (= our bulk baseline family). No PB, no period sweep.
- **Their Eq. 15 is our D_lib / span → aperture formula**: D = 2f√([1 + (c/f)Δβ]² − 1). CITE IT as the source of the
  perfect-regime size bound; our D_pred adds a measured Strehl-0.8 tolerance term (span + τ_tol) — that addition and
  the PB/prop split are ours. Quasi-achromatic regime: their Eq. 14 (Strehl expansion, V_mn variances/covariances).
- Their conclusion: aperture "exactly determined by the range of group delay" (achromatic/quasi boundary); GD range
  "necessary but not sufficient", atoms "must share the same effective index dispersion" = the coverage idea.
  So "coverage binds prop" CONFIRMS Buisine/Shrestha inside our mechanism split; not a discovery.
- What stays ours: zero-parameter Bloch-mode span predictor (beats the bulk-index family out of sample), the period
  lever, pre-registered tests, PB span-limited vs prop coverage-limited split with measured coverage, the tolerance term.
- Also cite: Dong & Yan, npj Nanophotonics 3, 28 (2026-05-22), review: GD span "fundamentally limited by the structure
  height and its group index" (qualitative law, no model) — https://www.nature.com/articles/s44310-026-00127-3.
- Presutti & **Monticone**, Optica 7, 624 (2020) (not Capasso): map D_lib onto their delay-bandwidth bound (physics referee).
- Ye et al. JOSA B 10.1364/JOSAB.619255: still unread (author must read in browser).

## W1 repeat (2026-12-18, agent search: WebSearch, OpenAlex ≥ 2026-09, arXiv API, Crossref, Europe PMC/BioC)
**Verdict: no paper from 2026-10 onward takes the span model, the period lever or the PB span- vs prop
coverage-limited split. One MISSED older paper must be cited and narrows one phrase.**
- **MUST CITE: Heiden & Jang, Nanophotonics 11(3), 583–591 (2022), doi:10.1515/nanoph-2021-0638 (PMC11501271).**
  Si hexagonal pillars (h 8 µm, p 2 µm, 6–8.5 µm band); each pillar = truncated waveguide; phase + group delay
  from the fundamental-mode n_eff(ω) of an eigenmode solve (no fitted parameter); 4040-atom library; library
  boundary in the phase–group-delay plane → "library-limited diameters" 100/120 µm. No period variation, no
  span prediction/validation across materials, PB rejected. Overlap: (1) per-atom mode-solver delay —
  partial/direct; (3) boundary → diameter — partial (cite with Shrestha 2018 + Buisine Eq. 15).
  **Wording consequence:** never claim "first to compute atom group delay from a mode model". Safe claim: the
  lattice (Bloch) mode group index predicts the LIBRARY'S SPAN quantitatively across materials, heights,
  periods and mechanisms, plus the period lever. **Supplement READ 2026-12-18** (Europe PMC API
  `PMC11501271/supplementaryFiles`, j_nanoph-2021-0638_suppl.pdf, §S2 "Meta-element library"): "The model
  considers each element as a truncated waveguide with a fundamental mode frequency-dependent effective
  refractive index neff(ω)". The supplement never mentions a period, lattice, Bloch mode or inter-element
  coupling → isolated-waveguide model. "Lattice-aware (Bloch-mode)" stays a valid stated difference; their
  Fig. S2 = linear-in-ω phase (1 % RMS interpolation error), Fig. S3 = library boundary → coverable phase.
- Yang AO 65(32) 11585 (2026-11-06): abstract read. GaN 600 nm/sapphire, ΔOPL figure of merit, aperture from
  required phase ≤ 2π (not a span bound). Cite (target journal).
- Ye et al. JOSA B (accepted 2026-12-08, doi:10.1364/JOSAB.619255): abstract read; screening workflow (prop +
  relative GD + PB, TiO₂, 5 FDTD devices, η 16.8–30 %). No model/period/bound. Optional cite.
- Wu et al. Infrared Phys. Technol. 161, 107082 (2027), doi:10.1016/j.infrared.2026.107082: NOT VERIFIED (no
  abstract anywhere); title suggests near-field coupling. Author: skim in browser.
- No threat, optional: Lee/Colburn Optica 2026 (doi:10.1364/optica.613697, RGB ghosting); Zhang et al. Nat.
  Commun. 16, 7485 (2025, Si₃N₄ aspect ratio 43 for more GD — qualitative "span ∝ H" support); Han eLight 6, 30
  (2026); Wei LPR e72001; arXiv 2610.17587, 2512.22812, 2511.06053, 2507.16366, 2202.02636 (Hooper; applies
  Presutti–Monticone qualitatively).
- Re-confirmed unchanged: Khalilian 2611.40198 v1, Buisine 2610.08047, Poulton OE 31 44551, Moreno OE.

## 2026-12-20 refresh (Claude, inline: arXiv API + physics.optics/app-ph past-week listings 12-14..12-18, arXiv RSS, Crossref ≥ 2026-12-10, OpenAlex, web search)
**Verdict: nothing new takes the span model, the period lever or the PB span- vs prop coverage-limited split.**
- Khalilian 2611.40198 and Buisine 2610.08047: still v1, no journal ref/DOI (arXiv API 12-20).
- arXiv physics.optics + physics.app-ph past week (12-14..12-18, 176 + 86 entries): metasurface titles only
  2612.24150 (PT-symmetric Brewster), 2612.19304 (MgF₂ FUV metaoptics), 2612.17910 (MXene absorber) — none relevant.
  (The arXiv search API index lagged: newest "metalens" hit 12-14; the listings were used instead.)
- **Optional cite (context): Park, Jeon, Choi, … Baek, Nat. Nanotechnol. (online 2026-12-14),
  doi:10.1038/s41565-026-02346-3** + News & Views Wang & Ding doi:10.1038/s41565-026-02357-0. Abstract read
  (nature.com meta): "single-layer structures provide limited group delay, whereas multilayer stacks require precise
  interlayer alignment" → monolithic 3D-printed polymer height-graded terrace + nanopillars, 420–740 nm, η 77.3 %
  (NA 0.2) / 32.2 % (NA 0.7). Not single-etch, no model/period/bound. Supports the motivation sentence (single-layer
  group delay is the limit); a 2026 high-profile example of the multi-height workaround.
- Title-only, no abstract indexed, low threat by title: Luo et al. Physica B 2027 doi:10.1016/j.physb.2026.419825
  (rectangular-void-etched hexagonal prisms, achromatic library); Tu et al. Opt. Lasers Eng. 2027
  doi:10.1016/j.optlaseng.2026.110132 (dual-NN inverse design, high-NA visible); OME doi:10.1364/ome.620136
  (stretchable bilayer varifocal); Opt. Commun. doi:10.1016/j.optcom.2026.134094 (NIR differentiable design).
- Limits: no Google Scholar; Elsevier/Optica abstracts not read (bot-walled/not indexed yet). Author: skim
  Luo Physica B in the browser if time (library-design paper; check it does not fit a span model).
- **Luo et al. Physica B 748, 419825 (2027) READ 2026-12-20** (abstract + intro + section snippets, ScienceDirect via
  the author's browser): MWIR 3.7–4.5 µm Si-on-CaF₂ device paper; one meta-atom topology (hexagonal prism with a
  through rectangular void) mixing PB and propagation phase; 81 µm, NA 0.38 (AFE 37.8 %), rotation-only carrier
  reconfiguration to NA 0.83. Library curated by linear phase fitting; no span model, no period study, no bound.
  **No overlap.** Not cited (different band, device paper).
