# Applied Optics: venue research (2026-12-04)

Why this file exists: we spent months aiming at JOSS from its *docs*, then found that its *practice*
(the 2026 desk-reject data) contradicts them. This file records, for Applied Optics (AO), what is
**verified**, how it was verified, and what is still **unverified**. Re-check the unverified items before
writing the submission.

## Verified (with source)

**Cost.** The subscription route is free. AO page charges are "Voluntary Page Charges (AO, JOSA A, JOSA B,
OL)" and "Payment is neither an obligation nor a prerequisite for publication" (Optica
publication-charges page, read 12-04). Optional open access costs $2,300. The 2023 schedule charged
$300/page over 10 pages; whether that overlength fee is mandatory in 2026 is UNVERIFIED, so keep the
paper ≤ 10 pages. Printed colour costs $650 + $325/fig and applies only if printed in colour; online colour
is free.

**Review criteria** (AO Research Article criteria PDF, Sept 2021, metadata modified 2024-02):
- The criteria are appropriateness, quality/depth/completeness, significance, and presentation.
  **"Manuscripts judged by reviewers as moderate in the first three criteria … will not be accepted."**
  We need High on all three.
- The completeness criterion asks: "Does the topic provide design guidelines or explain limitations on
  implementations of theory?" R1 is exactly this (the fraction of a theoretical bound reachable by a
  single etch). Frame it that way.
- "Is the topic covered completely, e.g., theory, simulation, experimentation, and analysis?" We have no
  experiment, so a theory/model section plus simulation must carry it.
- "papers considered to be incremental, incomplete, or lacking in scientific or technical relevance are
  likely to be rejected." This is the main risk (closest priors: Buisine 2026, Yang 2026).
- "Applied Optics articles are minimally copy-edited": the writing quality is on us.
- Custom code and design files are welcome as supplementary material. A supplemental PDF is allowed, but
  the paper must be coherent without it.

**2016 editorial (EiC Driggers), AO 55(28) ED10**, "Simulation papers must show significant, accurate
results to be considered by Applied Optics". Full text is bot-blocked. Search summary: incremental
simulation papers can be rejected WITHOUT review. Screens: is it applied optics, does it add new science or
technology, does it apply theory to applied-optics technology, and is there enough detail to reproduce it.
UNVERIFIED whether this is still the current policy.

**AI policy** (SUPERSEDED by the stricter 2025 general-policies text above; Optica ethical guidelines,
revised April 2023, item 12, read from the PDF): AI tools cannot be
authors. "Any use of such tools must be disclosed in the paper and must include the type of tool used
(including the name, model, and version) and the purpose(s)". The author certifies that everything is
accurate and free of plagiarism. → Disclose Claude Opus 5 then Opus 5.5 (Claude Code) for code (and text
if used). Use the same facts as the JOSS AI statement, and do not invent a switch date.

**Prior publication** (ethics guidelines): the manuscript "must contain significant new content not
previously published". Self-plagiarism means "unacceptably close replication of the author's own previously
published text or results, even a few sentences, without proper citation", judged by a "reasonable person"
standard. Preprints are allowed on "Optica Open, arXiv, or other preprint servers" (copyright page, via
search). The R1 results (Tables 3–4) are ALREADY in the Zenodo report 10.5281/zenodo.24635652. So:
**cite it as our preprint, say so in the cover letter, write the text fresh (no verbatim reuse), and make
A+B+C plus the model the substantial new content.** Zenodo is not named in Optica's preprint policy
(UNVERIFIED edge case).

**Review model and real timing** (Crossref assertions for AO metasurface/metalens papers, published
2025-01 to 2026-12, n=114):
- Single blind: 109/114.
- Received to accepted: median **76 d**, p25 45, p75 98, p90 117, max 173.
- JOSA B (n=51): median 64 d, p75 86, p90 102.
- Optica medians for 2025: first decision AO 35 d, publication 97 d.
- Author mix: AO solo 3/114, ≤2 authors 18/114, no funder listed 25/114. Solo and unfunded papers do
  get published.
- Simulation-only is the norm: 88/109 AO abstracts (and 38/50 JOSA B) contain no
  fabricate/experiment/measure/sample words. This is a keyword heuristic, so treat it as approximate.

**Acceptance rate: NOT published** for AO, JOSA A or JOSA B. No reliable public number exists, so do not
quote one.

**Template**: Optica LaTeX on Overleaf, `\documentclass[9pt,twocolumn,twoside]{opticajnl}`,
`\journal{opticajournal}`; the length-check template approximates final pages. Back matter must come in
this order: Funding / Acknowledgment / Disclosures / Data availability (a DAS is required for all
submissions) / Supplemental document. Exactly one corresponding author. Disclosures: "The authors declare
no conflicts of interest."

**Optica Open** (preprint server): free, gives a DOI, screening within 1 business day, not peer reviewed.
Endorsement or affiliation requirements are not stated. Posted preprints cannot be deleted.

**JOSA B S2O**: the 2026 volume is open access with no APC. Papers submitted by 2026-12-31 and accepted keep
the APC waiver. 2027 is conditional. (Not relevant to AO.)

## W0 DONE 2026-12-05 — read on Optica's own pages (author's Helium browser via Claude in Chrome)
- **AI policy** (General Policies page): identical to the mirror text below. CONFIRMED.
- **Text Recycling** (General Policies page): reusing our own published text ("generative recycling") is
  allowed within limits: **Methods descriptions may be recycled as needed**; Introduction/background only a
  "small proportion"; everything else (results, discussion) "very rare", limited to hard-to-reword technical
  language. Be transparent: tell the editor at submission AND add a statement to readers that the paper
  contains recycled material, citing the source (our Zenodo report). If more is needed, consult the editor
  rather than rewording to dodge the rule.
- **Submission checklist:** Disclosures (conflicts) statement and Data Availability Statement are
  required; review the ethics guidelines; funding; a cover letter is required only for *Optica* (AO: not
  required, we send one anyway); supplemental material labelled per the guidelines.
- **Fees (Publication Charges page):** AO overlength **$300 per page exceeding 10 pages** (listed under
  mandatory charges; the $220/page 11–15 line is JOCN). Voluntary page charge $125/page suggested ("neither an
  obligation nor a prerequisite"). Optional OA $2,300. Print colour $650 + $325/fig; online colour free.
  Estimate length with the AO template. → **Keep ≤ 10 pages.**
- **2016 editorial (Driggers, AO 55(28) ED10), full text read.** An incremental simulation paper "can be
  rejected without review". Two failure modes: (1) incremental improvement on previous research; (2) no clear
  way to determine accuracy/error — the simulation must be **verified** and **validated** ("backed up by
  real independent results") over the correct parameter range; "corroboration of simulations by actual
  measurements is crucial"; explain deviations. A significant simulation paper has results that are
  "surprising and unexpected" yet clearly correct. Editors' screening questions: applied optics focus? new
  science (increased understanding or novel application)? theory applied to technology? enough detail to
  reproduce? significance clear?
  **Consequences for R1:** (a) quantify every error source (M convergence, band sampling, LPA check R1.6);
  (b) validate against independent published results — CELERIS already matches S4/grcwa and reproduces
  published metalenses; ADD a comparison of the model/library spans with published experimental or
  published-library group delays (e.g. Chen 2018 GaN, Khalilian TiO₂ spans) → new task R1.9; (c) lead with
  the surprising results: the bulk-n_g "ceiling" is broken by 14/36 libraries; holes/crosses do not widen
  the span; the period, not the shape, sets it.
- **Templates page (read 12-05):** since **3 Nov 2026** Optica uses a single **"Universal Template"** (Word
  .docx/.dotx; LaTeX on Overleaf "universal-manuscript-template-for-optica-publishing-group-journals" or ZIP
  `opg.optica.org/resources/author/templates/latex-universal-template.zip`). "Following the visual styling
  is optional. Each manuscript will be formatted in a consistent way during production." The Length Check
  template is now for Letters/Memoranda (OL, Optica) — AO uses the universal template; the fee page still
  says to estimate AO length "with the appropriate manuscript template". BibTeX style `opticajnl.bst`.
  LaTeX rules: ONE .tex file (no \\include), standard LaTeX, no custom macros, file-name case must match
  \\includegraphics callouts, include nonstandard style files, upload as .zip/.tar/.tgz with files at the
  root (subfolders OK, no nested archives). Prism compiles via Overleaf (free for submission). The older
  `opticajnl` 2-column template notes above are SUPERSEDED.
- Since 12-05 the author's own browser passes Optica's bot check; Claude may read Optica pages through Claude
  in Chrome (Helium) when needed. Never via headless automation.

## ⚠ BLINDSIDE FOUND 2026-12-05: Optica forbids AI-GENERATED TEXT
Source: Optica "General Policies" §"Use of Generative Artificial Intelligence in Manuscript Preparation and Peer
Review" (opg.optica.org/content/author/portal/item/review-general-policies/#gai), read VERBATIM from a mirror
(sites.google.com/view/3doelab/newsevents/post153, linked from an Optica Jan-2025 author-services email).
The Optica original is CAPTCHA-blocked for us; the author should confirm it in a browser. Key lines:
- "Use of LLMs and AI tools to generate text is **not permitted** but they can be used to enhance and edit
  original text."
- Use "to generate figures, images, media, or **code** must be properly documented in the paper upon
  submission and must include the type of tool used (including the name, version, model, source) and a
  description of when and how the tool was used."
- Gen-AI tools cannot create, alter or manipulate research data/results (plots, measurements). Any gen-AI
  tool used to make figures from data goes in the **figure caption**.
- Editing/grammar help needs no disclosure. Editors "may decline to move forward" if AI is used
  inappropriately.
**Consequence:** the AUTHOR writes every sentence of the AO paper. Claude may edit/tighten the author's own
text, review it, check numbers, and write code (disclosed). Claude must NOT draft paper text. CELERIS code
and the analysis scripts were written with Claude Code: disclose (name, model, version, source, when/how) in
the paper. Figures are made by our own plotting scripts (deterministic code, not a gen-AI image tool), but the
scripts were AI-written: say so in the disclosure, and keep the scripts in the repo.

## Verified 2026-12-05 via search (Optica originals CAPTCHA-blocked)
- **Suggested reviewers: 3.** Optica's reviewer-portal "Overview of the Peer Review Process": authors are
  "instructed to suggest three potential suitable reviewers". (Search snippet.)
- **Overlength:** the current publication-charges page (search snippet) still lists an AO overlength fee
  (~$300/page past 10 pages; the snippet is muddled about pages 11–15). Keep ≤ 10 pages. >15 pages needs EiC
  approval.
- **2016 editorial** = Driggers, AO 55(28) ED10, doi 10.1364/AO.55.00ED10. Only the abstract is reachable
  ("explains the standards that must be met by a simulation paper in order to be peer reviewed"). Full text
  still unread.
- Prism lets authors add a comment to the editorial office at submission.

## UNVERIFIED (bot-blocked: opg.optica.org HTML pages sit behind a Radware bot check; read them in a browser)
- The submission checklist: suggested reviewers (required? how many?), cover-letter rules, ORCID.
- The current AO page or word limit, and whether the overlength fee is mandatory.
- The full 2016 simulation editorial text.
- The general-policies page original (the mirror text above says code IS covered; placement = "in the
  paper", figure captions for figures).
- NOTE: since 2026-12-05 all of opg.optica.org shows a Radware CAPTCHA to this network (UCF IP). Never
  solve or evade it with automation; the author opens it in their own browser.
- Whether a rejected AO paper can transfer to another Optica journal.

Data: the session scratchpad `ao_josab_dates.json` (volatile). Regenerate from Crossref
`journals/2155-3165/works` with `select=assertion`.

## W0b DONE 2026-12-20 — read on opg.optica.org in the author's browser (Claude in Chrome; no CAPTCHA this time)
- **Preprints** (Copyright page §Preprint Posting Policy): "Authors may post their manuscripts on our preprint
  server, Optica Open, arXiv, or other preprint servers prior to submission". Zenodo is not named; our Zenodo
  report is covered as "other preprint servers" in spirit → keep the plan: cite it, tell the editor, Text
  Recycling statement. After acceptance a preprint may be updated to the Accepted Manuscript (copyright transfer).
- **AI policy** (General Policies, current): text generation "not permitted" but AI "can be used to enhance and
  edit original text"; editing/grammar needs no disclosure. Code/figures/media made with AI must be documented
  "in the paper upon submission": tool type, name, version, model, source, when and how. AI may not create or
  alter data/plots; "Any generative AI tools used to create figures from data ... should be listed in the figure
  caption" (ours: deterministic matplotlib scripts, written with AI → covered by the back-matter statement; no
  caption line needed). Sample statement: "The authors used GitHub Copilot to assist with development and
  debugging of Python simulation scripts ... independently validated by the authors." r1-ao.tex Acknowledgment
  follows this form.
- **Disclosures/funding**: exact no-conflict wording "The authors declare no conflicts of interest." (singular
  used for a solo author). "Other support (such as specialist statistical or writing assistance) should be
  disclosed" → AI statement in Acknowledgment covers it. Order: Funding, Acknowledgment, Disclosures, DAS.
- **DAS**: required; for an external repository: "Data underlying the results presented in this paper are
  available in Ref. [3]." Datasets should be in the reference list; first mention in text may use "Dataset 1
  (Ref. [N])"; code "Code 1 (Ref. [N])".
- **Supplement**: separate document from the Optica *supplemental document template* (LaTeX/Word), converted to
  PDF, peer reviewed, NOT copyedited; items numbered Fig. S1, Table S1, Eq. (S1); own reference list allowed;
  the line "See Supplement 1 for supporting content." goes at the bottom of the manuscript just before the
  references. The article must be coherent without it.
- **Peer review**: single-anonymous, two reviews; editors may decline without review if "out of scope,
  fundamental flaws, duplicative, incremental, poor quality of English, excessively wordy"; "incremental" = does
  not convincingly add new and important results. **Authors are asked to suggest THREE potential reviewers.**
- **Transfers**: only editor-initiated (out of scope) or to Optics Continuum (author option within 3 weeks of
  certain decisions, reviews carried over). Rejected papers may be revised and resubmitted to another Optica
  journal with a cover letter + response, but the reviewer page says resubmitting rejected manuscripts to other
  Optica journals is "strongly discourage[d] ... except by invitation".
- **Checklist** (re-read): Disclosures + DAS required; funding agencies; cover letter required only for *Optica*;
  supplemental material labelled per guidelines; fees.
- Still unread: ORCID requirement (Prism decides at submission), the full 2016 simulation editorial (done
  12-05, see W0). Luo et al. Physica B (ScienceDirect) hit an Elsevier CAPTCHA 12-20: author clicks it, Claude reads.
