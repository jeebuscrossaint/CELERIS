# R1 paper for *Applied Optics*

`r1-ao.tex` is a **structure-only skeleton**: the author writes every sentence (Optica
does not permit AI-generated text). Claude maintains the skeleton, `r1.bib`, the figures
and the numbers, and reviews/edits the author's text. Private practice drafts live in
`../ao-practice/` (excluded from git, never shared or submitted).

## Optica template (not committed)
The class and style files come from Optica's **Universal Template** (3 Nov 2026):
`https://opg.optica.org/resources/author/templates/latex-universal-template.zip`
(sha256 `72f37240c2fdd289cda4b05c44e92d74a460ca66cbadd628a4c71d4532f7baa7`, 534 651 bytes).
Unzip it and run `make template ZIP=/path/to/latex-universal-template.zip`; it copies
`optica-article.cls`, `opticajnl.bst`, `jabbrv*.{sty,ldf}` and `styles/` here. They are
gitignored (Optica's files, licence not stated).

## Build
    make figs      # copy research/r1/out/figs/*.pdf to the root (Optica: figures at root)
    make tables    # paste research/r1/out/tables/*.tex between the "% >>> generated" markers
    make           # r1-ao.pdf + r1-supp.pdf (latexmk if installed, else tectonic)

`r1-supp.tex` is Supplement 1 (figS1-S4; Optica numbers supplement items Fig. S1, Table S1).
LaTeX numbers tables by position: the estimator table comes first (Table 1), the registered-
verdict table second (Table 2); refer to them by label (tab:estimators, tab:registered).

## Optica rules that shape the file
- One `.tex` file, no `\include`; standard LaTeX, no custom macros; figure file names
  match `\includegraphics` exactly; submit a .zip/.tar with files at the root.
- Abstract ~100 words. Back matter order: Funding / Acknowledgment / Disclosures /
  Data availability. Funding text is generated from the Prism entry.
- **Length:** AO pages ≈ 0.6 × pages in this template (template §"Assessing final
  manuscript length"). Over 10 AO pages costs $300/page, so keep ≤ ~16.5 pages here.
- References: up to three authors, then *et al.* (opticajnl.bst does it).
