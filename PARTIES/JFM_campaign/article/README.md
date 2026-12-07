# Article (local LaTeX)

`./build.sh` regenerates `generated/ledger_macros.tex` from the merged ledgers, copies the
assembled figures, compiles `main.pdf` with the official JFM class (`jfm/`, downloaded
2026-12-07 from the JFM author instructions) and runs the number checker.

| Path | Role |
|---|---|
| `main.tex`, `macros.tex`, `sections/`, `tables/` | the paper; numbers only through `\LG{<ledger key>}` |
| `refs_sources.tsv`, `refs_overrides.json` → `tools/make_bib.py` → `refs.bib` | references from verified DOI/ISBN metadata only |
| `tools/ledger2tex.py`, `tools/formats.json` | ledger → `\LG` macros and their number formats |
| `tools/check_numbers.py`, `tools/number_allowlist.tsv` | refuses any numeral that is not a ledger value (allowlist reviewed in 0e) |
| `figures/` | figures used by the text (final assembly in step 9c) |

Sub-step 0e wrote §2, §3, Table 1 and Appendix A; the other sections are stubs that name the
plan step filling them.
