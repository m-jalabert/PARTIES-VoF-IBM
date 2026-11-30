#!/bin/bash
# Build the ACCESS Discover request PDFs (main document <= 2 pages, progress report <= 3 pages).
# figures/columns_D3mm.pdf comes from the S6 runs (see make_columns_figure.py); the other
# figures are copied from ARTICLE_JCP_2026/article_V2_07212026/figures.
set -euo pipefail
cd "$(dirname "$0")"
for doc in main_document progress_report; do
    pdflatex -interaction=nonstopmode "$doc.tex" > /dev/null
    pdflatex -interaction=nonstopmode "$doc.tex" | grep -E 'Output written|Overfull|Error' || true
done
rm -f ./*.aux ./*.log ./*.out
