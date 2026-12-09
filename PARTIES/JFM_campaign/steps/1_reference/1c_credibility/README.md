# Sub-step 1c: credibility (R2 timestep, R3 band width, R6 bottom wall)

**Plan:** `PLAN.md` §7 step 1, §4.0 (R2, R3, R6). **Inputs:** 0b, 0c (R0
24/32 differences). **State:** done, accepted 2026-12-09; see State at the end. Runs are submitted in the joint Step-1 batch
([../README.md](../README.md)).

## Goal

Timestep, grid-at-fixed-band and bottom-wall errors stay below the declared
screens, so the reference numbers are credible for a JFM referee (Appendix B).

## Runs

| Case | Change from the reference deck | Grid | Nodes × wall | SU est. | Raw GB | Control |
|---|---|---|---|---|---|---|
| `R2_n24` | `max_dt = 0.0025`, `cfl = 0.15` (dt halved) | 192×528×192 | 5 × 12 h | 5.1k | ≈ 610 | `R2_n24_ctrl` (same dt) |
| `R3_n32` | 32/d with the 24/d Cn (`--cn-from 24`) | 256×704×256 | 5 × 23.5 h | 12.0k | ≈ 1,440 | `R3_n32_ctrl` |
| `R6_n24` | H = 30 d (box 8×30×8) | 192×720×192 | 5 × 9 h | 3.4k | ≈ 830 | `R6_n24_ctrl` |

Ends at D16 (the default `--t-end`) for all three.

## Declared criteria (before any result)

Each is a difference from R0 n24 (R3: also from R0 n32), at equal depth,
up to D16. The screens are set from the R0 24/32 differences (0.43%, ≤ 1.5%,
2.1%, 8.1%) with a margin.

| # | Quantity | Screen |
|---|---|---|
| C1 | Health | PASS on every run |
| C2 | Settling speed w(depth), mean over 4–16 d | ≤ 1% |
| C3 | Drag-down peaks M_D, D = 2, 4, 8 d | ≤ 3% |
| C4 | Excess ice loss ΔV_I at D16 | ≤ 5% |
| C5 | Late melt-rate enhancement | ≤ 0.5 percentage points |
| C6 | Near-grain flux peak (D8 Sh) | ≤ 10% |
| C7 | R6 only: the same screens for depth ≤ 12 d; the depths 12–16 d are reported separately (the wall effect) | as above |

A failed screen is not a failed sub-step: it becomes the quoted
uncertainty, and the REPORT proposes the consequence (e.g. a smaller dt or
a taller box for later groups).

## Analysis and deliverables

- **Figures:** R-c credibility panel (D1, D2, D4 for R0 24, R0 32, R2, R3,
  R6) → Appendix B, plus the table of relative differences against the
  screens.
- **Ledger keys:** `R2.diff_pct.{settling,dragdown.D{2,4,8},ice_loss,late_enh,sh}`,
  the same for `R3` (vs n24 and vs n32) and `R6`, `R6.wall_effect.D16`,
  `1c.su_used`.

## Resources

| SU (estimate / cap) | Scratch peak | Scratch (reduced) | Granite |
|---|---|---|---|
| 20.5k / 26k | ≈ 2.9 TB | ≈ 35 GB | ≈ 2.9 TB |

## State

- 2026-12-07: plan written; waiting for approval.
- 2026-12-07: plan approved; `R2_n24` 22598695 (+ctrl 22598700), `R3_n32` 22598696 (+ctrl 22598701), `R6_n24` 22598697 (+ctrl 22598703) submitted. **Next:** first-hour health, then reduce on completion.
- 2026-12-09: all six runs done, health PASS (22470 SU). Analysed from raw time series + the reduced grain crops on scratch (D8). C1, C4–C7 PASS; R2 fails C2 (−1.28 %) and C3 (+3.5…+8.6 %). REPORT.md written; **next:** user review, Granite archive by 2026-12-21, then `REDUCED_OK` and a rerun without raw.
- 2026-12-09: **accepted by the user.** Conclusions in [../README.md](../README.md) (Step-1 conclusions); article §4 / App. B drafted from the ledger; raw runs archived to Granite (see the step README).
