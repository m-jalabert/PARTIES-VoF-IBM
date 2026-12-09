# Sub-step 1b: mechanism twins (R4 melting off, R5 passive scalars)

**Plan:** `PLAN.md` §7 step 1, §4.0 (R4, R5). **Inputs:** 0b, 0c.
**State:** done, accepted by the user 2026-12-09; see State at the end. Runs are
submitted in the joint Step-1 batch ([../README.md](../README.md)).
**Decision point after 1b:** re-weigh Q1 against Q2 and the group order (§9).

## Goal

How much of the drag-down and of the extra ice loss needs active melting
(R4), and how much does buoyancy (the meltwater stratification) shape the
drag-down and the settling (R5)?

## Runs

| Case | Change from the reference deck | Grid | Nodes × wall | SU est. | Raw GB | Control |
|---|---|---|---|---|---|---|
| `R4_n24` | `stefan = 0` (melt source off; the initial boundary layer is still there) | 192×528×192 | 5 × 7 h | 2.5k | ≈ 610 | `R4_n24_ctrl` (same key) |
| `R5_n24` | `eos_betaT = eos_betaS = 0` (no scalar buoyancy; melting on; the grain settles under its own weight) | 192×528×192 | 5 × 7 h | 2.5k | ≈ 610 | `R1_n24_ctrl` (1a): the strips already run without buoyancy, so R5's strip deck equals the reference one |

`jfm_case.py --case R4_n24 --stefan-off`, `jfm_case.py --case R5_n24 --passive`.
Both are existing deck keys (`VOF_DIFFUSE.c:1867`, `Velocity.c:2253`).

**Caveat on R4.** With no melt, ΔV_I ≡ 0 by construction. R4 therefore
measures the melting-free drag-down of the initial layer and the excess
interfacial heat flux (the would-be melt, from `flux_vT` at the
interface). It does not give an ice loss.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Health | `jfm_health.py` PASS on the 4 runs (the R4 heat-budget check is adapted to no latent sink) |
| C2 | Key check R4 | `ice_volume` constant to ≤ 1e-12 relative in R4 and its control |
| C3 | Key check R5 | The R5 grain reaches a terminal speed within 2% of R0's (a check, not a result: in the bulk, the fluid density is the same) |
| O1 | Melt share of drag-down | s_melt(D) = 1 − M_D^R4 / M_D^R0 at the peak, D = 2, 4, 8 d. Called significant if \|1 − ratio\| > 3 × the R0 24/32 difference for that D |
| O2 | Buoyancy effect | M_D^R5 / M_D^R0 (peak), w^R5 / w^R0 vs depth, and ΔV_I^R5 / ΔV_I^R0 at D16, with the same significance rule (ice loss: 3 × 2.1%) |
| O3 | Flux route | Excess interfacial heat flux, R4 vs R0, at equal time: does the grain raise the flux without melt feedback? |

## Analysis and deliverables

- **Figures:** R-b mechanism panel (D2 and D4 for R0, R4, R5 on shared axes)
  → Fig. 6 mechanism panel; the passive-twin drag-down → Fig. 3.
- **Ledger keys:** `R4.dragdown.peak.D{2,4,8}`, `R4.melt_share.D{2,4,8}`,
  `R4.excess_heatflux.D16`, `R5.dragdown.peak.D{2,4,8}`,
  `R5.dragdown_ratio.D{2,4,8}`, `R5.settling_ratio`,
  `R5.excess_ice_loss.D16`, `R5.ice_loss_ratio.D16`, `1b.su_used`.

## Resources

| SU (estimate / cap) | Scratch peak | Scratch (reduced) | Granite |
|---|---|---|---|
| 5.1k / 6.5k | ≈ 1.2 TB | ≈ 15 GB | ≈ 1.2 TB |

## State

- 2026-12-07: plan written; waiting for approval.
- 2026-12-07: plan approved; `R4_n24` 22598693, `R4_n24_ctrl` 22598699, `R5_n24` 22598694 submitted. **Next:** first-hour health, then reduce on completion.
- 2026-12-08: runs done, health PASS on all three; reduced on the login node into `reduced/` on scratch (no `REDUCED_OK` yet: Granite archive first).
- 2026-12-09: analysed from raw (`scripts/`, as 1a): C1 PASS, C2 FAIL as declared (R4 control drift 2.4e-11 > 1e-12; immaterial), C3 PASS; O1 s_melt ≈ 0; O2 drag-down +8…21 % without buoyancy, ice loss +4 % (n.s.); O3 heat into the ice +1.9 % with melting off. O3 method deviation recorded in REPORT §3. **Next:** user review; Granite archive of R4, R4 ctrl, R5 by 2026-12-21; then `REDUCED_OK` and the reduced-product rerun.
- 2026-12-09: accepted by the user (C2 as an immaterial FAIL, O3 heat-into-ice measure). **Open:** Granite archive of R4, R4 ctrl, R5 by 2026-12-21; then `REDUCED_OK` and the reduced-product rerun.
