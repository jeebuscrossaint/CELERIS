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
