#!/bin/bash
# Build the article (plan 0e). TeX Live 2020 by its direct path: the Anvil `texlive` module
# prepends .../bin instead of .../bin/x86_64-linux, so its binaries are not found.
set -e
cd "$(dirname "$0")"
export PATH=/apps/spack/anvil/apps/texlive/20200406-gcc-11.2.0-eeavxnm/bin/x86_64-linux:$PATH
export TEXINPUTS=./jfm//:
export BSTINPUTS=./jfm//:
PY=/apps/anvil/external/apps/anaconda/2025.06/bin/python3
$PY tools/ledger2tex.py
cp -p ../steps/0_infrastructure/0e_article_methods/figures/figA1_cutcell_validation.pdf figures/
cp -p ../steps/1_reference/1a_persistence/figures/fig06_excess_ice_R1.pdf \
      ../steps/1_reference/1b_mechanism_twins/figures/fig06_mechanism_1b.pdf \
      ../steps/1_reference/1c_credibility/figures/figB1_credibility_1c.pdf figures/
pdflatex -interaction=nonstopmode -halt-on-error main >/dev/null || { grep -A5 '^!' main.log; exit 1; }
bibtex main >/dev/null || { cat main.blg; exit 1; }
pdflatex -interaction=nonstopmode -halt-on-error main >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error main >/dev/null
echo "errors: $(grep -c '^!' main.log)  undefined refs/cites: $(grep -c 'undefined' main.log)  \
missing ledger keys: $(grep -c 'Missing ledger key' main.log)  overfull: $(grep -c 'Overfull' main.log)"
grep -o 'Output written.*' main.log
$PY tools/check_numbers.py "$@"
