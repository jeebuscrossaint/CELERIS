TEX = r1-ao
SUPP = r1-supp
FIGS = $(wildcard ../../research/r1/out/figs/*.pdf)
# latexmk if installed, else tectonic (this machine has only tectonic)
LATEX ?= $(shell command -v latexmk >/dev/null 2>&1 && echo "latexmk -pdf -interaction=nonstopmode" || echo "tectonic -X compile")

all: $(TEX).pdf $(SUPP).pdf

%.pdf: %.tex r1.bib optica-article.cls
	$(LATEX) $<

tables:
	python3 sync_tables.py $(TEX).tex $(SUPP).tex

figs:
	cp $(FIGS) .

template:
	@test -n "$(ZIP)" || (echo "usage: make template ZIP=/path/to/latex-universal-template.zip"; exit 1)
	rm -rf .tpl && mkdir .tpl && unzip -q -d .tpl "$(ZIP)"
	cp .tpl/optica-article.cls .tpl/opticajnl.bst .tpl/opticajnlnt.bst .tpl/jabbrv.sty .tpl/jabbrv-ltwa-*.ldf .
	mkdir -p styles && cp .tpl/styles/*.sty styles/
	rm -rf .tpl

clean:
	rm -f *.aux *.bbl *.blg *.log *.fls *.fdb_latexmk $(TEX).pdf $(SUPP).pdf

.PHONY: all figs tables template clean
