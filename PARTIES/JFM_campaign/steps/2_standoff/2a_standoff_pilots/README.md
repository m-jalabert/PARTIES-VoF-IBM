# Sub-step 2a: standoff pilots (H025, H300)

**Plan:** `PLAN.md` §7 step 2, §4.1 (group H). **Inputs:** 0a–0c (tools, jfm_lib),
1a–1c (reference R0, its control `R1_n24_ctrl`, the measured dt/grid errors).
**State:** done, accepted by the user 2026-12-10 (**GO** for 2b); see State at the end and REPORT.md.

## Goal

Bracket the standoff effect with the two ends of the sweep before paying for
it. The reference grain starts with its top 0.35 d below the interface,
inside the salt sublayer (δ_S = 3.2 d). Does the ice loss and the drag-down
change enough between a grain almost touching the ice (g = 0.25 d) and one
starting at the edge of the salt layer (g = 3 d) to justify H075/H150/H600?

## Runs

| Case | Change from the reference deck | g/δ_S | Grain centre depth | t_end (D16 rule) | Nodes × wall | SU est. | Raw GB | Control |
|---|---|---|---|---|---|---|---|---|
| `H025_n24` | `--gap 0.25` (only `p_mobile.inp` changes) | 0.08 | 0.75 d | 9.20 | 5 × 7 h | 2.54k | ≈ 620 | `R1_n24_ctrl` |
| `H300_n24` | `--gap 3.0` (only `p_mobile.inp` changes) | 0.93 | 3.5 d | 7.66 | 5 × 7 h | 2.12k | ≈ 520 | `R1_n24_ctrl` |

`jfm_case.py --case H025_n24 --group H --gap 0.25 --no-strip`, same for H300.
The control is the reference strip already run to t* = 30 (a strip has no
grain, so the gap does not enter it; checked by diffing the two built strip
decks against R1_n24_ctrl's, `time_max` aside). Build `build_jfm_v6`, no solver
change, no regression needed. dt = 0.005, 24/d, as decided in 1c.
The builder's estimates were within 1–3 % for the comparable Step-1 runs
(R4 2526 est. / 2493 used).

## Gate (before any result)

| # | Gate | Requirement | Expected |
|---|---|---|---|
| G1 | Initial overlap, H025 | max ice fraction 1 − F inside the grain volume at t = 0 ≤ 5 × 10⁻³, read from the first `Data` output (not only the analytic profile) | analytic tanh profile: 3.5 × 10⁻³ at the grain top (R0: 3.6 × 10⁻⁴) |
| G2 | Health | `jfm_health.py` PASS within the first hour and at the end (D9 screens of Step 1) | — |
| G3 | No ice tongue / penalisation artefact near the grain (memory: hard ice-penal threshold tongues) | H025 ice map at t* = 0.5, 1, 2: no ice growth below the initial interface above the grain | — |

G1 or G3 FAIL on H025 → cancel H025, report, and propose g = 0.3 d instead.

## Declared criteria (before any result)

All metrics are grain − control (`R1_n24_ctrl`) at equal time; runs are compared
with R0 (cut24) at **equal grain depth** and, for the ice loss, also at equal
time t* = 7.66 (H300's D16), because the deeper start shortens the run.
Uncertainty band from 1c: drag-down ±9 %, ice loss ±4 % (dt), plus the grid
error of opposite sign; ratios between runs at the same dt and grid
cancel most of it, so the screens are on ratios to R0.

| # | Quantity | Definition |
|---|---|---|
| O1 | Ice-loss ratio | E_H = ΔV_I(H)/ΔV_I(R0), at D16 and at t* = 7.66; core (r < 1.6 d) and ring reported separately (1a finding) |
| O2 | Drag-down ratio | M_D^peak(H)/M_D^peak(R0), D = 2, 4, 8 d |
| O3 | Settling | w/w_SN against depth; H300 must reach R0's terminal speed within 2 % below 6 d (check) |
| O4 | Early suction | peak upward velocity at the ice plane above the grain, t* < 2 (H-f preview) |

**Go/no-go for 2b (declared now):**
- **GO** if E_H025 or E_H300 differs from 1 by more than **10 %** (2.5 × the dt
  error on ice loss), **or** M_4 / M_8 ratio of H300 differs from 1 by more
  than **20 %** (2 × the worst drag-down error).
- **NO-GO** if both ends are within these bands: the standoff is a weak
  parameter; 2b is cancelled (−5.9k SU) and H025/H300 become a robustness
  row in the paper. 2c is then also reconsidered.
- **Mixed** (only one end moves): GO with a reduced 2b on that side only.

## Analysis and deliverables

- **Figures:** H-a (D2 time series: H025, R0, H300), H-c (footprint maps
  δh_I at t* = 2 and D16, shared colour scale, ring at the grain radius),
  O4 preview of H-f.
- **Ledger keys:** `H025.gate.overlap_max`, `H{025,300}.melt.excess_ice_loss.{D16,t766}`,
  `H{025,300}.melt.ratio_R0.{D16,t766}`, `H{025,300}.footprint.{core,ring}_pct`,
  `H{025,300}.footprint.r50`, `H{025,300}.dragdown.peak.D{2,4,8}`,
  `H{025,300}.dragdown.ratio_R0.D{2,4,8}`, `H{025,300}.suction.peak`,
  `2a.decision`, `2a.su_used`.

## Resources

| SU (estimate / cap) | Scratch peak | Scratch (reduced) | Granite |
|---|---|---|---|
| 4.7k / 5.5k (plan 4.1k; D16 rule +10 %) | ≈ 1.1 TB | ≈ 14 GB | ≈ 1.1 TB |

Balance 2026-12-09: 365.0k SU left of 400k. Scratch 6.1 / 100 TB.

## Note on 2c (for later, not part of this approval)

1c showed every 32/d deck runs at dt = 0.0025, so `H025_n32` against
`H025_n24` mixes the dt and grid errors (they cancel). 2c should be scored as
the ratio H025/R0 at 32/d (R0 n32 exists) against the same ratio at 24/d.

## State

- 2026-12-09: plan written; waiting for approval.
- 2026-12-09: plan approved by the user. Decks built in `inputs/`; diffs against the default R0 deck: only
  `time_max` and `p_mobile.inp` (grain y 19.25 / 16.5 vs 19.15). The built strips equal `R1_n24_ctrl`'s apart
  from `time_max`, so they were dropped (control = `R1_n24_ctrl`). Submitted `H025_n24` job 22631755,
  `H300_n24` job 22631756 (wholenode, 5 × 7 h). **Next:** G1 overlap on the first `Data` output, first-hour
  `jfm_health.py`, G3 ice maps; reduce on completion (≤ 7 d), archive (≤ 14 d).
- 2026-12-10: both runs COMPLETED (H025 6.3 h on slow nodes, 4032 SU; H300 3.2 h, 2054 SU; total 6.09k > cap 5.5k).
  Health PASS both; G1 PASS (slab ice 3.9e-3 at the grain top; method deviation in REPORT §1); G3 PASS.
  Reduced on the login node (3 + 2 min) into `reduced/`; ice-map caches in `work/`. Analysis: `scripts/analyse_2a.py`,
  `figHa_ice_2a.py`, `figHc_footprint_2a.py`, `build_ledger.py` (51 keys). Result: H025/R0 ice loss 1.10 (marginal),
  H300/R0 0.04–0.06, drag-down M4 0.27 → **GO**. **Next:** user review; Granite archive by 2026-12-23,
  then `jfm_reduce.py --verify` → REDUCED_OK; 2b in a new conversation.
- 2026-12-10: accepted by the user; PLAN §4.1/§7 updated (H600 → H200; 2c scored as ratios, to reconsider). Archive to Granite still due 2026-12-23.
