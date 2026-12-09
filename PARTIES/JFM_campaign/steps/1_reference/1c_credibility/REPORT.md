# Sub-step 1c: credibility (R2 timestep, R3 grid at fixed band, R6 bottom wall) — report

**Date:** 2026-12-09. **Status:** accepted by the user, 2026-12-09 (option 1: keep dt = 0.005, quote the R2 and R3−R2 differences as the numerical uncertainty).

## 1. Goal

Do the timestep, the grid at a fixed phase-field band width, and the bottom
wall change the reference numbers by less than the declared screens
(PLAN §4.0, §7 step 1; Appendix B)?

## 2. Runs

| Case | Job | Change from R0 n24 (checked by diff) | t_D16 | SU used | Health |
|---|---|---|---|---|---|
| `R2_n24` (+ctrl 22598700) | 22598695 | `max_dt` 0.005 → 0.0025, `cfl` 0.3 → 0.15 (median dt 0.0025 vs 0.005, `dthistory.dat`) | 8.29 | 5570.7 | PASS |
| `R3_n32` (+ctrl 22598701) | 22598696 | 32 cells/d, Cahn number of the 24/d deck (`--cn-from 24`); the builder also sets `max_dt` 0.0025 at 32/d, as in R0 n32 | 8.19 | 12131.8 | PASS |
| `R6_n24` (+ctrl 22598703) | 22598697 | H = 30 d (box 8 × 30 × 8, interface at y = 28 d) | 8.17 | 4767.9 | PASS |

**Total 22470 SU** (`1c.su_used`; estimate 20.5k, cap 26k; R6 used 4.8k
against 3.4k estimated). Analysis on the login node, 0 SU.

## 3. Method

- D1, D2, D4 from `jfm_lib`, unchanged; every pair ends at its own D16.
  Time series from **raw** (`JFM_ALLOW_RAW=1`), as in 1a/1b.
- **D8 (C6) reads the reduced grain crops** on scratch
  (`scripts/_setup.crop_run`), since crops exist only in reduced products.
  They passed `jfm_reduce.py --verify` bit-exact; only the archived-sha256
  check (Granite) is pending. R0 rows are 0c's (`d8_rows_R0_n*.json`).
- **Definitions** (fixed in `scripts/_setup.py` before scoring):
  C2 = mean grain speed over grain depth 4 d … end, relative;
  C3 = peak M_D (`d4.dragdown`), relative; C4 = ΔV_I at the end, relative;
  C5 = late melt-rate enhancement (last of ten intervals), difference in
  percentage points; C6 = mean Sh_ex over grain depth 12–16 d, relative.
  0c used depth ≥ 12 d up to t* = 8.3 (slightly past D16), so R0's Sh_ex
  here is 18.33 rather than 0c's 18.35; all runs use the same window.
- **R6 (C7):** scored with both R6 and R0 truncated at grain depth 12 d
  (Sh window 8–12 d). The same quantities at D16 are the wall effect.
- The R0 32/d vs 24/d row is computed with the same definitions for
  context (not scored).

## 4. Scores (difference from R0 n24 unless stated; screens in the header)

| Comparison | C2 settling ≤ 1 % | C3 M_2 ≤ 3 % | M_4 | M_8 | C4 ΔV_I ≤ 5 % | C5 late enh. ≤ 0.5 pp | C6 Sh_ex ≤ 10 % |
|---|---|---|---|---|---|---|---|
| **R2** (dt/2) | **−1.28 ✗** | **+3.97 ✗** | **+3.54 ✗** | **+8.60 ✗** | +4.10 | +0.05 | −4.38 |
| **R3** vs n24 (grid, fixed band) | −0.13 | +1.09 | +0.65 | +1.59 | +1.66 | +0.02 | −0.32 |
| **R3** vs n32 (band width) | +0.01 | +2.57 | +0.43 | +0.08 | +3.46 | +0.06 | +0.02 |
| **R6** to 12 d (C7) | 2e-5 | −7e-5 | −3e-5 | −2e-4 | −3e-4 | −2e-5 | 8e-4 |
| R6 at D16 (wall effect, not scored) | +0.009 | −7e-5 | −3e-5 | −0.002 | −0.009 | 3e-5 | +0.02 |
| R0 n32 vs n24 (context) | −0.13 | −1.44 | +0.22 | +1.51 | −1.73 | −0.04 | −0.34 |
| R3 vs R2: grid at fixed dt = 0.0025 and fixed Cn (added after review, not scored) | +1.16 | −2.77 | −2.79 | −6.45 | −2.34 | −0.03 | +4.24 |

| # | Verdict |
|---|---|
| C1 health | **PASS** (6/6) |
| C2 settling | R3, R6 PASS; **R2 FAIL** (−1.28 %) |
| C3 drag-down | R3, R6 PASS; **R2 FAIL** (+3.5 … +8.6 %) |
| C4 ice loss | **PASS** all (R2 +4.1 %, closest) |
| C5 late enhancement | **PASS** all (≤ 0.06 pp) |
| C6 Sh_ex | **PASS** all (R2 −4.4 %, closest) |
| C7 R6 | **PASS** (every quantity ≤ 1e-3 %) |

## 5. Findings

1. **The timestep is the largest numerical error, and it is in the grain
   coupling.** Halving dt slows the grain by a uniform 1.3 % from release to
   D16 (w ratio 0.985 at 2 d, 0.987 from 4 d on; Fig. B1a), so the terminal
   speed itself depends on dt. With a slower grain at equal depth, more
   meltwater is below each plane: M_2, M_4 +3.5–4 %, M_8 +8.6 % (the M_8
   front arrives with the grain, so it amplifies the shift). Melt
   quantities hardly move (ΔV_I +4.1 %, late enhancement +0.05 pp), and the
   exchange Sh_ex drops 4.4 %, in line with the lower grain speed. The order
   of the error is unknown from two dt; if it is first order, the dt → 0
   speed is a further ≈ 1.3 % lower than R2.
2. **Corrected after the first review: the 24/32 agreement is a
   cancellation of a dt error and a grid error.** Every 32/d deck (R0 n32,
   R3) already runs at dt = 0.0025, R2's timestep. So R3 vs R0 n24 changes
   both h and dt, and does *not* show grid convergence. At fixed dt (R3 vs
   R2) the finer grid makes the grain 1.2 % faster, while at fixed grid (R2
   vs R0 n24) the smaller dt makes it 1.3 % slower; the two nearly cancel
   between R0 n24 and R0 n32 (−0.13 %). The same holds for the drag-down
   (grid −2.8 / −2.8 / −6.5 %, dt +4.0 / +3.5 / +8.6 % for M_2 / M_4 / M_8)
   and the ice loss (−2.3 %, +4.1 %). The band width at fixed h and dt
   (R3 vs R0 n32) changes ΔV_I by 3.5 % and the rest by ≤ 2.6 %.
   The 0c screens, built on the 24/32 pair, therefore understate each
   error taken alone by a factor of up to ~5 (speed).
3. **The bottom wall is immaterial.** Down to 12 d, R6 equals R0 to
   ≤ 1e-3 %. Only in the last ≈ 2 d does the wall (4 d below the grain in R0)
   slow the R0 grain, by 0.17 % at D16; all scored quantities at D16 change
   by ≤ 0.02 %. H = 22 d is enough for the D16 rule.

## 6. Figure

| Figure | Draft caption | figdata | Script |
|---|---|---|---|
| `figures/figB1_credibility_1c.pdf` (R-c, Appendix B) | (a) Grain speed over R0 (24/d) at equal depth; (b) excess meltwater below 4 d and (c) below 8 d against grain depth; (d) ice-loss enhancement over the matched control against t*. R0 at 24/d and 32/d, R2 (dt/2), R3 (32/d with the 24/d Cahn number), R6 (H = 30 d). The grey line marks 12 d, the end of the R6 scoring window | `figdata/figB1_credibility_1c.npz`, `figdata/metrics_1c.json` | `scripts/fig_credibility_1c.py` |

The PDF passes `jfmfig.check_pdf` (fonts embedded, no Type 3, 40 kB).
`scripts/build_ledger.py` writes `ledger.json` (keys `R2.diff_pct.*`,
`R3.diff_pct.vs_n24.*`, `R3.diff_pct.vs_n32.*`, `R6.diff_pct.*`,
`R6.wall_effect.D16.*`, `1c.baseline.R0_n32_vs_n24.*`, `R{2,3,6}.t_D16`,
`1c.su_used`) and `results/scores.json`; `ledger.py --check`: 357 keys,
0 problems. Reproduce: `python d8_run.py; python fig_credibility_1c.py;
python build_ledger.py` (≈ 1 min).

## 7. Limits

- Two timesteps only: the order (and so the dt → 0 limit) of the dt error is
  not measured.
- R2 also halves the CFL number; the run is limited by `max_dt` almost all
  the time, so the change is a dt change.
- Raw data and unreleased reduced crops (as in 1a/1b); rerun without
  `JFM_ALLOW_RAW` once `REDUCED_OK` exists, and check that `ledger.json` is
  unchanged.

## 8. Decision and consequences (proposed; the user decides)

- **Quoted uncertainties (Appendix B):** timestep: settling 1.3 %,
  drag-down 4 % (M_2, M_4) and 9 % (M_8), ice loss 4 %; grid at fixed dt:
  settling 1.2 %, drag-down 3–6.5 %, ice loss 2.3 %; band width: ≤ 3.5 %;
  bottom wall: none. The dt and grid errors have opposite signs, so the
  production pair (24/d at 0.005, 32/d at 0.0025) agrees better than either
  error alone. The melt headline (Q2: ΔV_I, enhancement) is credible
  within 5 % on every axis. The drag-down headline (Q1) carries a dt
  uncertainty of 4–9 %, in one direction (a smaller dt gives more
  drag-down).
- **For later groups, three options:**
  1. *(recommended)* keep dt = 0.005 and quote the R2 differences as the
     timestep uncertainty. Every group compares runs at the same dt
     (ratios such as R5/R0), where much of a systematic coupling error
     should cancel; the R5/R0 drag-down ratios (1.08–1.21) are larger than
     the dt effect. Cost: 0 SU.
  2. Measure the order: one short run at dt/4 to D8 (≈ 5 k SU), then quote
     a Richardson-extrapolated value.
  3. Run all later 24/d groups at dt/2: ≈ 2.2 × the SU of every 24/d grain
     run (R2 used 5.6 k against 2.5 k). Steps 2–8 (139 k planned) would
     grow to ≈ 250–300 k, more than the 25 % contingency and the ≥ 100 k
     referee reserve allow within the 365 k left. It would also not converge
     the result: at dt/2 the grid error (1.2 %) is no longer offset.
- **Group order (§9 item 2):** no change. H = 22 d stays.
- **Housekeeping:** the Granite archive of the 1c runs is due by
  2026-12-21; then `REDUCED_OK` and a rerun without raw.
