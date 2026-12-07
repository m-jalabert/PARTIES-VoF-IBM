# Sub-step 1a: persistence of the melt enhancement (R1)

**Plan:** `PLAN.md` §7 step 1, §4.0 (R1). **Inputs:** 0b (raw + reduced
cut24), 0c (D1–D9, D3 core/ring). **State:** P4, gate and control
submitted 2026-12-07; see State at the end. Runs are submitted in the joint Step-1 batch
([../README.md](../README.md)).

## Goal

After the grain lands (t* ≈ 10), does the excess ice loss saturate, decay
or keep growing? Does the 0c core/ring footprint (suppressed core r < 1.6 d,
weak outer ring) persist? On what timescale does the water column
restratify?

## Runs

| Case | Change from the reference deck | Grid | Nodes × wall | SU est. | Raw GB | Control |
|---|---|---|---|---|---|---|
| `R1gate_n24` | resume of cut24 from output 82 (t* = 8.2) to t* = 8.3 | 192×528×192 | 5 × 1 h | ≈ 30 | 7 | — (compared with archived `Data_83`) |
| `R1_n24` | resume of cut24 from output 83 (t* = 8.3) to t* = 30; output every 0.25 | 192×528×192 | 5 × 14 h | 6.0k | ≈ 575 | `R1_n24_ctrl` |
| `R1_n24_ctrl` | fresh strip to t* = 30 (strips write every 2.0); identical to `R0_n24_ctrl` otherwise. Also the control of `R5_n24` (1b) | 4×528×4 | shared, 8 ranks × 4 h | ≈ 20 | < 1 | — |

`python tools/jfm_case.py --case R1_n24 --group R --resume-from <R0_n24 raw> --resume-index 83 --t-end 30 --output-dt 0.25`.
The control is rerun from t = 0 rather than resumed: it costs a few SU and
avoids a second restart path.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Health | `jfm_health.py` PASS on R1 and its control. A dt drop at landing is reported, not a failure |
| C2 | Restart gate | `R1gate_n24` `Data_83.h5` bit-identical to the archived cut24 `Data_83.h5` (every field), and its `mobile.dat` row at t* = 8.3 too. If it is not bit-identical but ≤ 1e-10 relative, report it and ask the user. Otherwise R1 is not submitted |
| C3 | Continuity | The joined R0 ∪ R1 series of D1, D2 and D4 has no jump at t* = 8.3 beyond the step-to-step change |
| C4 | Control | `R1_n24_ctrl` reproduces `R0_n24_ctrl` `ice_volume` bit for bit up to t* = 8.3 |
| C5 | Landing | The grain stops on the bottom wall with a gap ≥ 0 and no solver failure; its rest position is reported |
| O1 | Outcome (classified, not passed or failed) | Over 25 ≤ t* ≤ 30, the excess-loss rate dΔV_I/dt is compared with its value at t* = 8.3: **saturating** if < 10%, **decaying** if ΔV_I falls by more than the 24/32 difference (2.1%), **growing** otherwise |
| O2 | Restratification timescale | e-folding time of the D6 mean S/T anomaly integral after landing |

## Analysis and deliverables

- **Figures:** R-a (D2 over 0–30 with the grain's depth on a twin axis) →
  Fig. 6 long panel. R-d (D6 profiles at t* = 8, 15, 30, cumulative D7) →
  Fig. 10 part. D3 footprint map at t* = 15 and 30, with core/ring radii.
- **Ledger keys:** `R1.excess_ice_loss.t{10,15,20,30}`,
  `R1.enhancement_pct.t30`, `R1.late_rate_ratio`, `R1.class`,
  `R1.footprint.core_pct.t30`, `R1.footprint.ring_pct.t30`,
  `R1.restrat_timescale`, `R1.landing.gap_d`, `R1.landing.t`, `1a.su_used`.
- REPORT.md follows the template.

## Resources

| SU (estimate / cap) | Scratch peak | Project (reduced) | Granite |
|---|---|---|---|
| 6.1k / 7.5k | ≈ 0.6 TB | ≈ 8 GB (crop every 0.5 after landing) | ≈ 0.6 TB |

## State

- 2026-12-07: plan written; waiting for approval.
- 2026-12-07: plan approved, with the joint Step-1 batch. Gate `R1gate_n24` = job 22598690 and `R1_n24_ctrl` = job 22598698 submitted. **Next:** gate check (C2) → submit `R1_n24`.
