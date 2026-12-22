# Sub-step 3a: dense arrays (C04, C06)

**Plan:** `PLAN.md` §7 step 3, §4.3 (group C). **Inputs:** 0a–0c (tools, jfm_lib),
1a–1c (R0 = cut24 = C08, its control `R1_n24_ctrl`, the dt/grid errors, the core/ring finding),
2b (core/ring bookkeeping, early-suction metric, ×1.5 cost factor).
**State:** done, accepted by the user 2026-12-22 (3b = C12 + C16); see State at the end and REPORT.md.

## Goal

The box is periodic in x and z, so every run is an infinite square array of grains, one per
L × L cell, released together. R0 is the L = 8 d member (n_A d² = 0.0156). 3a runs the two
denser arrays to answer, for the dense end (Q4):

1. **Settling.** How much slower does a denser array settle at equal depth?
2. **Drag-down per grain.** Is M_D/V_g independent of n_A, or sub-linear (the old `conc4`)?
3. **Melt per grain.** Is the extra ice loss per grain, ΔV_I/V_g, independent of n_A (the
   area-averaged enhancement E is then linear in n_A), or does it saturate or amplify?
4. **Overlap.** Do neighbouring footprints overlap? At L = 4 d the half-cell is 2 d, barely
   past the core radius 1.6 d.

3a also decides the 3b design (below).

**Physical expectation, declared now.** Mass conservation fixes the net upward volume flux
returned through any horizontal plane: it equals the grain's own flux, whatever L is. Only
its distribution changes. The mean return velocity over the cell is
u_r/w ≈ (π/4)(d/L)² / (1 − (π/4)(d/L)²): 5.2 % for C04, 2.2 % for C06, 1.2 % for R0. So:
- the lab-frame settling speed should fall by at least about u_r relative to R0. That is
  ≈ 4 % for C04 and 1 % for C06, before any confinement drag from the lateral images;
- the supply of meltwater cannot limit drag-down. The sublayer holds L²δ_S ≈ 52 d³ per grain
  even at C04, about 100 V_g, against a dragged volume of order V_g. Any sub-linearity must
  come from the return flow and the wake overlap, not from depletion;
- the ice loss per grain could stay close to R0's (same total suction, spread over a smaller
  area), unless the overlapping cores or the confined return flow change the melt
  nonlinearly. This is the hypothesis O3 tests.

## Runs

| Case | Change from the R0 deck | L/d | n_A d² | Cells | t_end | Nodes × wall | SU est. (builder ×1.6) | Raw GB | Control |
|---|---|---|---|---|---|---|---|---|---|
| `C04_n24` | `--L 4 --t-end 10.5` | 4 | 0.0625 | 96 × 528 × 96 (4.9 M, 0.25 R0) | 10.5 | 1 × 16 h | 1.16k | ≈ 175 | `R1_n24_ctrl` |
| `C06_n24` | `--L 6 --t-end 10.0` | 6 | 0.0278 | 144 × 528 × 144 (10.9 M, 0.56 R0) | 10.0 | 3 × 11 h | 2.49k | ≈ 375 | `R1_n24_ctrl` |

- **Command:** `jfm_case.py --case C04_n24 --group C --L 4 --t-end 10.5 --no-strip`, and the
  same for C06.
- **Deck check** (dry build 2026-12-13 against a default R0 build): only `xmax`, `zmax`, `NXM`
  and `NZM` change in `parties.inp`, plus the grain's x and z in `p_mobile.inp` (the cell
  centre, L/2). The grain depth (y = 19.15), the gap 0.35 d, `p_fixed.inp`, `stop.inp` and
  `Boundary.scenario.h` are unchanged. Apart from the title line, the built strips are
  identical to R0's strip. So the control is `R1_n24_ctrl`, run to t* = 30 and area-scaled to
  each box by `jfm_lib.pairing` (it reads the area from the deck).
- **Longer t_end.** The D16 rule gives 9.14, but a hindered array takes longer to reach D16.
  t_end gets +15 % for C04 and +9 % for C06, and the analysis truncates at D16 as usual.
- **Build:** `build_jfm_v6`, no solver change, no regression needed. 24/d, dt = 0.005 (1c).
- **Ranks.** About 38k cells per rank for C04 and 28k for C06 (R0: 30k), so the per-rank load
  stays close to R0's. The decomposition is automatic (`Grid_find_best_NP`). The wall time
  allows 1.7× the scaled estimate.
- **Tools.** The tools are box-size generic: `pairing`, `d2_melt` and `d3_footprint` read the
  area from the deck. The 4 d grain crop wraps periodically; at L = 4 d it covers the whole
  box exactly once. D3's radial profile reaches √(area)/2 = 2 d for C04.

## Gates (before any result)

| # | Gate | Requirement |
|---|---|---|
| G1 | Health | `jfm_health.py` PASS within the first hour (if a session is open) and at the end (D9 screens) |
| G2 | Reaches D16 | Grain centre at 16 d before t_end. If not, extend by restart is **not** possible (restart not exact, memory); score at the deepest common depth and report it |
| G3 | Periodic pairing | `R0` re-scored by the 3a scripts reproduces the 2b ledger values (ΔV_I, M₄, core/ring) to 10⁻⁶ |

## Declared criteria (before any result)

All metrics are grain − control (`R1_n24_ctrl`, area-scaled) at equal time. Runs are compared
with R0 at **equal grain depth** (settling, drag-down) and at D16 (ice loss), using ratios at
the same grid and dt. Uncertainty from 1c: ice loss ±4 %, drag-down ±9 %. Ratios between runs
on the same grid and dt cancel most of this, as in 2a.

| # | Quantity | Definition | Reading declared now |
|---|---|---|---|
| O1 | Hindered settling | w(C)/w(R0) at equal depth, 6–16 d (mean and range); speed at D16 | **Hindered** if slower by > 2 % (the 2b numerical gate). Compared with the return-flow floor u_r (4 %, 1 %) |
| O2 | Drag-down per grain | M_D^peak/V_g for D = 2, 4, 8 d, ratio to R0 | **Sub-linear** if the ratio is < 0.8 (2 × the drag-down error, the 2a threshold); **linear** if within ±20 % |
| O3 | Ice loss per grain | ΔV_I/V_g at D16, ratio to R0 (E_C). Also E = ΔV_I/V_I,ctrl in %, against n_A d² | **Linear** if E_C is within ±10 % (the 2a threshold); **saturating** if < 0.9; **amplifying** if > 1.1 |
| O4 | Core / ring | The O3 ratio for the core (r < 1.6 d, minimum-image distance to the release axis) and for the ring (the rest of the cell), at D16 and at t* = 2 | Reported; no threshold. Also the radial profile δh_I(r) per unit area, so the change is not an artefact of the fixed 1.6 d split |
| O5 | Early suction | Peak upward velocity at the near-ice plane above the grain, t* < 2, ratio to R0; and the cell-mean upward velocity at the plane | Reported, with its rank against E_C (2b: rank correlation 1 with E_H) |

**3b decision (declared now; 3b gets its own P1):**
- **C16 is kept in every case.** It is the isolated-grain limit and the box-size test for R0.
- If C04 and C06 are both **linear** in O2 and O3, 3b runs **C16 only** (saves C12, ≈ 7.8k SU).
- Otherwise 3b runs C12 + C16, to locate where the curve leaves the dilute line.

## Analysis and deliverables

**Figures** (`figures/`, JFM style, data in `figdata/3a_metrics.npz`):

| Figure | Content |
|---|---|
| C-a preview | w/w_R0 against depth, and terminal ratio against n_A d², with the return-flow line |
| C-b preview | M₂, M₄, M₈ per grain against depth (C04, C06, R0); peak ratios against n_A d² |
| C-c preview | E against n_A d², with the linear line through R0; E_C against n_A d² |
| C-d preview | Footprint maps δh_I at t* = 2 and D16 for C04, C06 and R0, on a shared colour scale and a shared physical window (2 × 2 periodic images for C04), so overlap is visible; radial profiles |

**Ledger keys:**
- `C{04,06}.settling.ratio_R0.{mean,min}` and `C{04,06}.settling.speed_D16_ratio`;
- `C{04,06}.dragdown.per_grain.D{2,4,8}` and `C{04,06}.dragdown.ratio_R0.D{2,4,8}`;
- `C{04,06}.melt.excess_ice_loss.D16`, `C{04,06}.melt.enhancement_pct.D16` and `C{04,06}.melt.ratio_R0.D16`;
- `C{04,06}.footprint.{core,ring}_ratio_R0.{t2,D16}` and `C{04,06}.footprint.r50`;
- `C{04,06}.suction.ratio_R0`;
- `C.return_flow.{04,06,08}`;
- `3a.decision`, `3a.su_used`.

P5 (reduce + Granite archive) is the user's job. The analysis reads raw data with
`JFM_ALLOW_RAW=1`, or the reduced products if they exist.

## Resources

| SU (estimate / wall cap) | Scratch raw | Granite |
|---|---|---|
| 3.65k / 6.3k (PLAN 1.9k; ×1.6 machine factor, longer t_end) | ≈ 0.55 TB | ≈ 0.55 TB |

Balance 2026-12-13: 346.6k SU left of 400k. Scratch 7.1 / 100 TB.

## State

- 2026-12-13: plan written (decks dry-built in the session scratchpad only); waiting for approval.
- 2026-12-13: plan approved by the user. Decks built in `inputs/`; diffs against the default R0 deck as declared, plus `time_max` (10.5 / 10.0). Strips not built (`--no-strip`; control = `R1_n24_ctrl`). Submitted `C04_n24` job 22695622 (wholenode 1 × 16 h), `C06_n24` job 22695623 (wholenode 3 × 11 h). Builder SU 726 / 1555 (×1.6 → 1.16k / 2.49k). **Next:** first-hour `jfm_health.py` if a session is open, G1/G2 at the end; analysis from raw (`JFM_ALLOW_RAW=1`); P5 by the user.
- 2026-12-13: both COMPLETED (C04 5.4 h, 690 SU; C06 2.6 h, 999 SU; 1.69k SU total, under the 3.65k estimate).
- 2026-12-22: health PASS ×2 (end of run; no first-hour check, no session open), G2 PASS (D16 at t* 9.63 / 8.51), G3 PASS (R0 re-scored = 2b). runs.csv edited by hand (done, su_used, health). Analysis from raw: ice maps (`jfm_icemap_raw.py`), early near-ice plane (`scripts/near_plane_raw.py`), `analyse_3a.py`, `figs_3a.py` (C-a…C-f), `build_ledger.py` (76 keys). Result: O1 hindered (−17.5 %, −5.0 %), O2 sub-linear, O3 linear at D16 (equal time: C04 0.86); confinement law puts R0 at 0.92 of an isolated grain. Declared rule → 3b = C12 + C16. **Next:** user review; P5 by the user (archive limit 2026-12-27).
- 2026-12-22: accepted by the user. Next: 3b (C12 + C16) in a new conversation; P5 by the user (archive limit 2026-12-27).
