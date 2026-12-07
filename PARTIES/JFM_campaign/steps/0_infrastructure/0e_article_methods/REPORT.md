# Sub-step 0e: article skeleton and Methods — report

**Date:** 2026-12-07. **Status:** accepted by the user 2026-12-07.

## 1. Goal

Give the paper a home that compiles, write the parts that do not wait for new runs (§2
Formulation, §3 Numerical method, Table 1, Appendix A with its figure), and enforce the
campaign rule that every number in the article comes from the ledger.

## 2. Runs (no simulation)

**0 SU.** Everything ran on the login node. Reused data:
- R0 decks, `p_mobile.inp` and `case.json` (reduced provenance of `R0_n24`, `R0_n32`,
  `R0_n24_ctrl`, through `jfm_lib.io.Run`);
- the dev6/dev7 result files of the P1b record (`P1b_shelf/results/dev{6,7}_*/`);
- the time series of four mini-box runs rescued from scratch before the purge (below).

**Rescue.** `dev4b_21653656/A4_tau1e-4`, `dev5a_21682352/M32_A4`, `dev6a_21782733/C32` and
`dev6b_21782734/C24` existed only on scratch and were last accessed on 2026-11-03, past the
30-day purge age. Their decks, `p_*.inp`, `ecco_profiles.csv` (gzipped), `mobile.dat`,
`dthistory.dat`, `timesteps.dat` and `run.sha256` are now in `figdata/sources/` (2.0 MB), each
with `SOURCE_PATH` and `SOURCE_SHA256`. The decompressed profiles match the source sha256 for all
four. No raw field was copied. The raw dev runs (~140 GB) remain on scratch and will be purged.
They are validation runs, so under the campaign rule they are not archived.

## 3. Method

**Article** (`article/`, see its README):

| Item | What was done |
|---|---|
| Class | Official JFM template `JFM-FLM_AUTemplate` (zip sha256 `e63159f7…`), files in `article/jfm/` (committed, user decision). The template guide compiles with TeX Live 2020: 15 pages, 0 errors |
| TeX | Anvil's `texlive/20200406` module puts `…/bin` instead of `…/bin/x86_64-linux` on PATH; `build.sh` uses the direct path |
| Numbers | `tools/ledger2tex.py` writes one `\LG{key}` macro per merged-ledger key (249); an unknown key is a LaTeX error. `tools/check_numbers.py` refuses any other numeral |
| References | `tools/make_bib.py` writes `refs.bib` only from Crossref (DOI) or OpenLibrary (ISBN) metadata; 4 documented overrides (`refs_overrides.json`) |
| Text | §2 Formulation, §3 Numerical method, Table 1, App. A drafted; §1, §4–9, App. B are stubs naming their plan step |

**Ledger** (`ledger.json`, 156 keys, written by `scripts/methods_numbers.py`):
- `setup.*`: dimensional inputs, interface state, geometry, end state;
- `nondim.*`: scales, groups, EOS and liquidus fits;
- `numerics.*`: both grids, band, timestep, tolerances, cut-cell constants;
- `valid.*`: every App. A number, the declared dev criteria and the mini-box geometry.

Each value is read by script:
- physical values from `case.json`;
- numerical settings from the deck;
- build constants from the frozen source;
- validation values from the dev JSON (the criteria thresholds are parsed from the declared
  plan text).

**Figure A1** (`scripts/figA1_cutcell_validation.py`): panels (a)–(c) come from the dev JSON
files. Panel (d) is recomputed from the rescued profiles using the method of the P1b
`series_below`.

**Deviations from the plan:**
1. **Table 1 is written by hand with `\LG` macros, not generated.** The guarantee is the same
   (every value is a ledger macro, checked by C2), and the layout is easier to tune.
2. **The ledger has 156 keys, not ≈ 80.** It includes the declared dev criteria and the
   mini-box geometry, so that App. A states its thresholds from the ledger too.
3. **Figure numbering.** The class numbers figures continuously, so figure A1 prints as
   "Figure 2". The file and script names keep `figA1`.
4. **Fig. 1 is a placeholder box.** The set-up schematic belongs to step 9c.

## 4. Declared criteria and scores (`results/scores.json`)

| # | Criterion | Result | Verdict |
|---|---|---|---|
| C1 | Compiles | `build.sh`: 0 errors, 0 undefined references or citations, 0 missing ledger keys; 10 pages. The only overfull boxes are the three `\output` boxes that the official template guide produces too (class artefacts). The class prints red page-limit banners on pages 4 and 10 (Focus on Fluids, Rapids), as in the guide | **PASS** |
| C2 | Ledger-only numbers | 182 `\LG` calls, **0** numerals outside the ledger (`results/c2_numbers.json`). Allowlist below | **PASS** |
| C3 | Ledger values | 18 derived groups recomputed from the dimensional inputs agree with the deck and `case.json` to **3.8 × 10⁻¹⁶**. The 29 shared deck keys are equal in both R0 decks. 14 `case.json`/deck disagreements, all historical settings the presentation had flagged; deck used (`results/c3_consistency.json`) | **PASS** |
| C4 | Validation numbers | Every `valid.*` value equals its JSON field. Panel (d) recomputed from the rescued profiles gives 0.808% (cut cells) and 2.620% (build_v4): **bit-identical** to the dev6 verdict (`results/c4_figA1.json`) | **PASS** |
| C5 | Equation fidelity | 16 numbered equations, 16 source rows (`results/traceability.md`). **Five draft statements were wrong and were corrected** (below) | **PASS** |
| C6 | References | 22 entries, all resolved (21 DOI, 1 ISBN) and all cited (`results/doi_check.json`) | **PASS** |
| C7 | Style and ledger | Figure A1: vector, 4 fonts embedded, 0 Type 3, 17.5 kB. `ledger.py --check`: 249 keys, 0 problems. `test_reference.py`: C1 61/61 bit-identical, C2 pass (no library change) | **PASS** |

**Allowlist for C2 (please review).** These numerals are not data and need no ledger key:

| Pattern | Matches | Why |
|---|---|---|
| integers 0, 1, 2 inside mathematics | (structural) | 1 − f, m = 0, √2, s + c = 1 |
| `\tfrac{a}{b}` | CH potential | 3/2, 1/2 |
| exponents `^{-1}`, `^2`, `^{1/2}` | units, formulas | kg m⁻³, (…)^{1/2} |
| single digit before `\sqrt`, `\delta`, `\pi`, `\nu` | 2δ/√π, 2√2 Cn | formula coefficients |
| `\pi d^3/6`, `d^2/10` | sphere | volume, moment of inertia |
| `0.15 Re_p^{0.687}`, `Ga^2/18` | Schiller–Naumann | published correlation (Clift et al. 1978) |
| numeric subscripts | ρ₀ | index labels |
| `TEOS-10` | name | standard's name |

**Corrections found by C5 (the text was fixed before this report):**
1. **The release ramp does not act when F_release = −1.** The draft said the grain was held for
   the first 50 steps; it is free from the first step.
2. **Breugem's (2012) rigid-body inner-fluid treatment could not be confirmed in the source.**
   Breugem is now cited for the multidirect forcing only, which the run log confirms.
3. **The salt step advances s, not ∂(Ws)/∂t.**
4. **The cut-cell salt content is α s.** Its inventory and its merging use α W s.
5. **The penalisation time is not "two orders below the viscous cell time"** (the factor is
   ≈ 14). The sentence now compares τ_D with the timestep only.

A sixth overstatement was caught by checking App. A against the JSON. At t = 2 the grain is
still accelerating and is still inside the salinity sublayer: its speed is 82% of terminal,
3.7 d below the interface. The text no longer says it has left the sublayer.

## 5. Results

| Quantity | Value | Ledger key |
|---|---|---|
| Interface state | S_b = 21.30 g/kg, T_b = −1.670 °C | `setup.S_b`, `setup.T_b` |
| Sublayers | δ_T = 12.7 d, δ_S = 3.23 d | `setup.delta_T_d`, `setup.delta_S_d` |
| Groups | Re 0.812, Pe_T 10.4, Pe_S 56.8, St 0.0200, Ga 6.17 | `nondim.*` |
| Refinement | Cn = 0.75 cells, ε and Pe_CH scaled; max_dt halved | `numerics.*.n24/n32` |
| Uniform tracer | max\|c − 1\| = 2.8 × 10⁻⁶ (criterion 10⁻²) | `valid.dev6.uniform_max_dev` |
| No-ice twin | max\|s + c − 1\| = 1.2 × 10⁻⁶ (criterion 10⁻⁴) | `valid.dev7.S_plus_c_max` |
| Closed cells | tracer ≤ 2.5 × 10⁻¹¹ V_g, salt ≤ 7.3 × 10⁻¹¹ (criterion 10⁻⁴); build_v4 support 0.053 | `valid.dev6.closed_tracer_max.*`, `valid.dev7.closed_salt_max.*` |
| Transport 24/32 | 0.81% (cut cells) vs 2.62% (diffuse support) | `valid.dev6.transport_diff_pct`, `…v4_transport_diff_pct` |
| End state | D16, grain bottom 3.5 d above the wall | `setup.end_depth`, `setup.end_height_above_bottom` |

**PLAN inconsistency (not edited, outside this sub-step's row).** PLAN §3 says D16 is "3.8 d above
the bottom wall". The deck gives a grain-centre height of 4 d at D16, so the grain bottom is 3.5 d
above the wall (`setup.end_height_above_bottom`). Corrected in PLAN §3 with the user's approval.

## 6. Figures

- **`figures/figA1_cutcell_validation.pdf`** (→ App. A). Data: `figdata/figA1_cutcell_validation.npz`
  (+ `figdata/sources/`); script: `scripts/figA1_cutcell_validation.py`; also in
  `article/figures/`. *Caption:* the one in `sections/appA_cutcells.tex`.
- **Article preview:** `results/main_preview.pdf`, 10 pages.

## 7. Limits and caveats

- **Affiliation and e-mail are placeholders** (`main.tex`, marked TODO). The affiliation shown is
  Eckart Meiburg's; please confirm or give Maxime Jalabert's.
- **App. A's mini box (4 × 13 × 4 d) is the old P1b box, run to t = 2.** It is not a convergence
  study. Appendix B (step 1c) carries the grid, timestep and band separation.
- **Allowlist judgement.** The C2 allowlist is a policy choice (table above). Step 10d reuses
  the checker.
- **The JFM class is the 2020-era template** (`v1.27` header, lineno 2020). JFM may update it
  before submission; step 10d should re-download it.

## 8. Decision and consequences

The article compiles, and §2, §3, Table 1 and App. A are drafted with ledger-only numbers.

For later sub-steps:
- **Every later sub-step** adds its numbers to its own `ledger.json` and cites them with
  `\LG{key}`.
- `./build.sh` must stay at 0 numerals outside the ledger.
- New references go through `refs_sources.tsv` and `make_bib.py`, never by hand.
- **10a** fills §1. **10b** fills §4–8 from the sub-step reports. **9c** replaces the Fig. 1
  placeholder and assembles the figures.
- **10d** re-downloads the class, checks the page-limit banners against the article type, and
  reruns the C2 checker.
