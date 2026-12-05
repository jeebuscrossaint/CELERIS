TEX = r1-ao
FIGS = $(wildcard ../../research/r1/out/figs/*.pdf)

all: $(TEX).pdf

$(TEX).pdf: $(TEX).tex r1.bib optica-article.cls
	latexmk -pdf -interaction=nonstopmode $(TEX).tex

figs:
	cp $(FIGS) .

template:
	@test -n "$(ZIP)" || (echo "usage: make template ZIP=/path/to/latex-universal-template.zip"; exit 1)
	rm -rf .tpl && mkdir .tpl && unzip -q -d .tpl "$(ZIP)"
	cp .tpl/optica-article.cls .tpl/opticajnl.bst .tpl/opticajnlnt.bst .tpl/jabbrv.sty .tpl/jabbrv-ltwa-*.ldf .
	mkdir -p styles && cp .tpl/styles/*.sty styles/
	rm -rf .tpl

clean:
	latexmk -C $(TEX).tex

.PHONY: all figs template clean
