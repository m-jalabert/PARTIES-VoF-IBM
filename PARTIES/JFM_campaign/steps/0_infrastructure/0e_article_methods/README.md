# Sub-step 0e: article skeleton and Methods

**Plan:** `JFM_campaign/PLAN.md` §7 (step 0, row 0e), §5 (figure map: App. A),
§6.3 (ledger, figures, git). **Inputs:** 0c (`jfm.mplstyle`, `jfmfig`,
`ledger.py`, `results/jfm_guidelines.md`, R0 ledger), 0b (reduced R0 decks
and `case.json`), 0a (`build_jfm_v6` sha256). Sources for the text: the P1b
record `docs/md_files/NASA-JPL/YANG_ECCO_B3_P1b_SHELF.md` (§2–3, §8.14),
`P1b_shelf/media/cut_pair_24_32/presentation.md` (§3–6, equations),
`publication_captions_and_methods.txt`, the frozen `build_jfm_v6` source, and
the dev6/dev7 result files `P1b_shelf/results/dev{6,7}_*/`.
**State:** done, accepted 2026-12-07. Details in State at the end.

## Goal

Give the paper a home that compiles, and write the parts that do not wait
for new runs:
- `article/` with the official JFM class, `main.tex`, one file per section,
  `refs.bib`, and a build script;
- full drafts of **§2 Formulation**, **§3 Numerical method** (resolved IBM,
  Cahn–Hilliard phase field with melting, Yang salt operator, **moving cut
  cells** for salt and tracer), **Table 1** (set-up and parameters) and
  **Appendix A** (cut-cell validation, dev6/dev7) with its figure;
- the mechanism that enforces "every number comes from the ledger": numbers
  enter the `.tex` only through a ledger macro, and a checker refuses any
  other numeral.

Other sections (introduction, results, discussion, App. B) get headings and
a short "to be written in step N" note only.

## Runs

None. **0 SU.** Everything runs on the login node (TeX, small Python).

## What gets written

**`article/`** (local LaTeX; plan §6.1):

| Path | Content |
|---|---|
| `main.tex` | `\documentclass[lineno]{JFM-FLM_Au}`, title (working title §1.1), author/affiliation placeholders, abstract placeholder, `\input` of the sections |
| `sections/01_introduction.tex` | heading + "step 10a" note |
| `sections/02_formulation.tex` | **draft**: problem and geometry; three-equation interface state and the initial sublayer (erf profiles, ℓ = 2δ/√π); nondimensionalisation; Navier–Stokes with nonlinear EOS buoyancy and Darcy ice rigidity; particle equations; phase field with melt source and liquidus; heat with latent heat; Yang salt; passive meltwater tracer; boundary conditions; grain − control convention (§1.3 limits) |
| `sections/03_numerics.tex` | **draft**: grid, time stepping (RK3, CFL, `max_dt`), IBM (Breugem-type, direct forcing), CH band (Cn, ε, Pe_CH, Darcy τ), Yang operator W = F + δ, **cut cells** (exact α and A_f, open-face flux F = u_f − (1 − A)U·n, small-cell merging, per-stage swept blocking, tracer-velocity projection, Jacobi PCG), strip controls and diagnostics; the 24/32 resolution pair |
| `sections/04_…09_*.tex` | headings and the step that fills them (results by group, discussion, conclusions) |
| `sections/appA_cutcells.tex` | **draft**: the test problems (mini box, uniform tracer, no-ice twin S + c = 1, closed-cell content, 24/32 transport against build_v4), the declared criteria and the scores |
| `sections/appB_credibility.tex` | heading + "step 1c / 9c" note |
| `tables/tab01_setup.tex` | **generated** from the ledger: dimensional inputs, interface state, nondimensional groups, numerics, both grids |
| `figures/figA1_cutcell_validation.pdf` | copied from `steps/0_infrastructure/0e_…/figures/` (final assembly is 9c) |
| `refs.bib` | the references §2–3 and App. A cite (estimated 20–30), **each DOI verified** |
| `generated/ledger_macros.tex` | **generated**: one macro per ledger key (merged 0a–0e) |
| `build.sh` | TeX Live 2020 from its direct path (the `texlive` module puts the wrong `bin/` on `PATH`), `pdflatex → bibtex → pdflatex ×2`, then the number checker |
| `tools/ledger2tex.py` | merged ledger → `\LG{key}` (formatted value) and `\LGu{key}` (value + unit, `siunitx`); refuses unknown keys at compile time |
| `tools/check_numbers.py` | scans every `.tex`: any digit outside `\LG{}`, `\ref`, `\cite`, `\label`, comments and an explicit, reviewed allowlist (formula constants such as 1, 2, ½ and exponents, inside math) is an error |

**`steps/0_infrastructure/0e_article_methods/`:** `scripts/methods_numbers.py` (writes the
ledger), `scripts/figA1_cutcell_validation.py`, `figdata/figA1_*.npz`,
`figures/figA1_*.pdf|png`, `results/` (compile log, checker output, DOI
check, equation-to-source traceability table), `ledger.json`, `REPORT.md`.

**New ledger keys** (prefix by family; each with unit, definition, source):
- `setup.*`: pressure, T_M, S_M, u\*, Γ_T, Γ_S, d, ρ_s, ρ₀, ν, κ_T, D_S,
  c_p, L; S_b, T_b, interface meltwater fraction, three-equation melt rate,
  δ_T, δ_S, ℓ_T, ℓ_S; box, grain start position, gap, ice thickness;
- `nondim.*`: U_ref, t_ref, Re, Pr, Sc, Pe_T, Pe_S, St, Ga, ρ_s/ρ, Re_p and
  w_s (Schiller–Naumann), EOS and liquidus fit coefficients and errors;
- `numerics.*`: cells per d and grid at 24/d and 32/d, Cn, `melt_band_eps`,
  Pe_CH, `darcy_tau`, δ, `max_dt`, CFL, merge threshold, PCG tolerance,
  output intervals;
- `valid.dev6.*`, `valid.dev7.*`: every App. A number (uniform-tracer
  deviation, max |S + c − 1|, closed-cell content, 24/32 transport
  difference cut vs build_v4, settling change, bit-identical regressions).

**Sources and precedence.** The decks of `R0_n24`/`R0_n32` (read through
`jfm_lib.io.Run`, reduced provenance) and the frozen source win. The
presentation warns that early text and `case.json` keep some historical
numerical settings (`darcy_tau = 1e-3`, T_END = 30, a masked S formula);
`methods_numbers.py` reads physical scalings from `case.json` and every
numerical setting from the deck, and lists each disagreement it finds.

## Figure

**`figA1_cutcell_validation`** (→ App. A, figure A1; JFM style, full width):
(a) uniform tracer max |c − 1| against t (U24); (b) no-ice twin
max |S + c − 1| (NT24); (c) tracer in closed cells, 24/d and 32/d;
(d) excess meltwater below 2 d at 24/d and 32/d, build_v4 against cut cells.
Panels (a)–(c) come from `dev6_full.json`/`dev7_full.json` (in git). Panel
(d) needs the time series of four mini-box runs that exist **only on
scratch** (`ECCO_StageB3/P1_Attempts/P1b_shelf/dev{4b,5a,6a,6b}_*`, last
accessed 2026-11-03, so **already past the 30-day purge age**). The first
action after approval is to save their `ecco_profiles.csv`/`mobile.dat`
(≈ 20 MB) to `steps/0_infrastructure/0e_…/figdata/sources/` — or only the 4 extracted
curves (< 1 MB) if you prefer to keep git small. No raw field is copied.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Compiles | `build.sh` with the official class: 0 LaTeX errors, 0 undefined references or citations, 0 missing ledger keys; warnings listed in the report |
| C2 | Ledger-only numbers | `check_numbers.py`: 0 numerals outside `\LG` in §2, §3, Table 1 and App. A, apart from the allowlist (which is printed in the report for you to review) |
| C3 | Ledger values | Every `setup/nondim/numerics` value is read from the deck or `case.json` by script, never typed. Shared values equal in both R0 decks; derived groups (Re, Pe, St, Ga, δ/d, ℓ) recomputed from the dimensional inputs agree with the deck to ≤ 10⁻⁶ relative; any disagreement between `case.json` and the deck is listed and the deck value is used |
| C4 | Validation numbers | Every `valid.*` value equals its dev6/dev7 JSON field exactly (or the stated arithmetic on it); figure A1 panel (d) reproduces 0.81% and 2.62% (P1b record) to the printed digits |
| C5 | Equation fidelity | Each numbered equation of §2–3 has a row in `results/traceability.md`: equation → `build_jfm_v6` file and function (and deck key). An equation with no source row is removed or marked as a modelling statement |
| C6 | References | Every `refs.bib` entry resolved at doi.org (title, year and journal match); no entry without a verified DOI or ISBN; the result in `results/doi_check.json` |
| C7 | Style and ledger | Figure A1 passes `jfmfig.check_pdf` (vector, fonts embedded, ≤ 5 MB); `ledger.py --check` passes on 0a–0e; `tests/test_reference.py` untouched and still passing (no library change) |

## Analysis and deliverables

- **Figures:** `figA1_cutcell_validation` (figdata → script → PDF/PNG).
- **Ledger keys:** `setup.*`, `nondim.*`, `numerics.*`, `valid.dev6.*`,
  `valid.dev7.*` (≈ 80 keys).
- **Article:** `article/` compiling to `main.pdf` (§2, §3, Table 1, App. A
  drafted; ≈ 8–12 pages). `main.pdf` is not committed (regenerable); a
  preview copy goes in `steps/0_infrastructure/0e_…/results/` for review.
- **REPORT.md** follows the template.

## Resources

| SU (estimate / cap) | Scratch peak | Project (reduced) | Granite |
|---|---|---|---|
| 0 / 0 | 0 (reads only) | 0 (reads only) | — |

Balance on 2026-12-07: 399,825.7 SU. Project 94.9% (nothing written). Git
additions ≈ 2–5 MB (class files, figure, figdata).

## Decisions for you (my default in bold)

1. **The JFM class files** (`JFM-FLM_Au.cls`, `jfm.bst`, `lineno-FLM.sty`,
   downloaded 2026-12-07 from the link in the guidelines; the class header
   restricts its use to CUP papers). The repository is public. Options:
   **commit them under `article/jfm/` (they are a public download)**, or
   keep them out of git with `article/get_class.sh` (URL + sha256).
2. **Authors and affiliations:** **placeholders** until you give them.
3. **Spelling:** **British** (CUP house style), used consistently.
4. **dev-run rescue** (above): **the full small files (≈ 20 MB) in figdata/sources**, or extracted curves only.

## State

- 2026-12-07: P0 done (memory card, README status, PLAN §7, 0c REPORT;
  balance 399,825.7 SU; tree clean at 37ec6c65). JFM template downloaded and
  test-compiled with TeX Live 2020 (`FLMguide`, 15 pages, 0 errors).
  dev4b/5a/6a/6b/7a/7b still on scratch, past the purge age. Plan written;
  waiting for approval.
- 2026-12-07: **approved by the user.** Decisions: class files committed
  (public repo is fine); authors **Maxime Jalabert and Eckart Meiburg**;
  British spelling; dev-run small files rescued. Saved to
  `figdata/sources/` (deck, `p_*.inp`, `ecco_profiles.csv.gz`, `mobile.dat`,
  `dthistory.dat`, `timesteps.dat`, `run.sha256`, plus `SOURCE_SHA256` and
  `SOURCE_PATH`; 2.0 MB; decompressed profile sha256 = source sha256 for all four).
- 2026-12-07: P2–P6 done (no runs, 0 SU).
  - `article/` compiles: 10 pages; 182 `\LG` calls; 0 numerals outside the ledger.
  - Ledger: 156 keys.
  - Figure A1 is drawn.
  - 22 verified references.
  - Traceability table: 16 equations, 5 draft statements corrected.
  - C1–C7 PASS (`results/scores.json`).
- 2026-12-07: P7, REPORT.md written. Open for the user:
  - the C2 allowlist;
  - the affiliation and e-mail;
  - correcting the PLAN §3 "3.8 d" (it is 3.5 d).

  Next: P8, commit and push after review. There is no scratch to delete: the dev raw runs are
  validation runs and are left to the purge.
- 2026-12-07: P8, accepted by the user (allowlist approved; affiliation and e-mail stay TODO in `main.tex`; PLAN §3 corrected to 3.5 d). Committed and pushed.
