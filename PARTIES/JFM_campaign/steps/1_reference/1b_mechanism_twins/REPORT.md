# Sub-step 1b: mechanism twins (R4 melting off, R5 passive scalars) — report

**Date:** 2026-12-09. **Status:** draft, awaiting the user's review.

## 1. Goal and questions

How much of the drag-down and of the extra ice loss needs active melting
(R4, `stefan = 0`)? How much does the scalar buoyancy of the meltwater
shape the drag-down and the settling (R5, `eos_betaT = eos_betaS = 0`)?
(PLAN §4.0, §7 step 1.)

## 2. Runs

| Case | Job | Deck change from R1/R0 (checked by diff) | SU used | Health |
|---|---|---|---|---|
| `R4_n24` | 22598693 | `stefan = 0` (+ `time_max`, output interval) | 2492.8 | PASS |
| `R4_n24_ctrl` | 22598699 | strip, `stefan = 0` | 0.1 | PASS |
| `R5_n24` | 22598694 | `eos_betaT = eos_betaS = 0` (+ `time_max`, output interval) | 2496.5 | PASS |
| control of R5 | (1a) 22598698 | `R1_n24_ctrl`: strips run without buoyancy, so R5's strip deck is the reference one | — | PASS (1a) |

**Total 4989 SU** (`1b.su_used`; estimate 5.1k, cap 6.5k). Analysis on the
login node, 0 SU. The reference is `R0_n24` (cut24) with its own strip.

## 3. Method

- D1 (settling), D2 (excess ice loss), D4 (drag-down M_D) from `jfm_lib`,
  unchanged. Every run ends at its own D16 (R0 8.18, R4 8.18, R5 8.03).
- **Raw data**, as in 1a (`JFM_ALLOW_RAW=1`, `scripts/_setup.py`): the
  reductions exist on scratch but have no `REDUCED_OK` yet (Granite archive
  first).
- **Significance screens** (declared): 3 × the R0 24/32 difference, from the
  0c ledger, `R0.dragdown.diff_pct.D{2,4,8}` = 1.45 / 0.36 / 1.51 %, so
  4.3 / 1.1 / 4.5 %. Ice loss: 3 × 2.1 % = 6.3 % as declared (the 0c ledger
  value at D16 is 1.76 %, which would give 5.3 %; no score changes).
- **Deviation, O3 (how it is put into numbers).** The plan named `flux_vT`
  at the interface. That is the advective covariance ⟨v'T'⟩, which vanishes
  at the rigid interface, so it cannot carry the would-be melt. In R4 the box
  conserves heat exactly (total `T_integral` constant to 1e-13: no latent
  sink, adiabatic walls) and the ice conducts heat (`kappa_ice_ratio` T = 1).
  The heat that would have melted ice is therefore the heat that has
  crossed the initial interface plane into the ice:
  Q(t) = Σ_{y > y_i} T_integral(t) − Σ_{y > y_i} T_integral(0).
  It is scored as grain − area-scaled control and compared with R0's
  ice-loss enhancement. I chose this after a first look at the R4 integrals
  (the grain and control totals), before computing the enhancement.

## 4. Declared criteria and scores

| # | Score | Detail |
|---|---|---|
| C1 health | **PASS** | R4, R4 control, R5 (`results/health_*.json`) |
| C2 key check R4 | **FAIL as declared** (R4 PASS, control FAIL) | R4: max \|ΔV_ice\|/V_ice = 7.4e-15. The strip control drifts to 2.4e-11 (tolerance 1e-12): it grows between t* ≈ 4 and 6.5 and then levels off. Area-scaled, it is −5.7e-9 V_g, six orders below R0's excess loss (6.0e-3 V_g); no score below depends on it |
| C3 key check R5 | **PASS** | w(R5)/w(R0) at D16 = 1.016. Over depth it peaks at 1.024 (grain depth ≈ 5 d), above the 2 % bound, which applies to the terminal speed |
| O1 melt share of drag-down | **not significant: s_melt ≈ 0** | Peak M_D(R4)/M_D(R0) − 1 = 2e-7, 8e-7, −5e-7 at D = 2, 4, 8 d; the curves differ by ≤ 8e-6 relative over the whole descent. The grain speed differs by 1e-9 |
| O2 buoyancy effect | **significant on drag-down; not on ice loss** | M_D(R5)/M_D(R0) = 1.21 / 1.17 / 1.08 (D = 2 / 4 / 8). In R5 every plane peaks at the end, while R0's M_2 and M_4 peak at t* = 5.5 and 6.4 and then decline. Ice loss: 1.042 at D16 (below the 6.3 % screen); at equal time, 1.067 (supplementary, not scored) |
| O3 flux route | **yes: the grain raises the heat flux without melt feedback** | Heat into the ice, R4 grain − control at D16: +1.91 % (0.071 T d³ per V_g). R0's ice-loss enhancement at D16 is +1.77 %, ratio 1.08 |

## 5. Results

| Quantity | R0 | R4 (melting off) | R5 (passive) | Ledger key |
|---|---|---|---|---|
| Peak M_2 / V_g | 0.431 | 0.431 | 0.520 | `R{4,5}.dragdown.peak.D2` |
| Peak M_4 / V_g | 0.970 | 0.970 | 1.133 | `…D4` |
| Peak M_8 / V_g | 0.212 | 0.212 | 0.228 | `…D8` |
| Melt share s_melt (D = 2, 4, 8) | | −2e-7, −8e-7, 5e-7 | | `R4.melt_share.D{2,4,8}` |
| Drag-down ratio to R0 (D = 2, 4, 8) | | 1.000 | 1.206, 1.168, 1.076 | `R5.dragdown_ratio.D{2,4,8}` |
| Grain speed at D16 / R0 | 1 | 1.000 | 1.016 (max 1.024) | `R5.settling_ratio`, `.max` |
| Excess ice loss at D16 / V_g | 0.00600 | 0 | 0.00626 | `R5.excess_ice_loss.D16` |
| Ice-loss ratio to R0 (D16; equal time) | | | 1.042; 1.067 | `R5.ice_loss_ratio.{D16,equal_time}` |
| Enhancement over control at D16 | 1.77 % (ice) | 1.91 % (heat into ice) | 1.88 % (ice) | `R4.heatflux_enhancement_pct.D16` |

**Findings.**
1. **Drag-down does not need melting during the descent.** R4 reproduces
   R0's drag-down to 1e-6 and its settling to 1e-9. The meltwater the grain
   drags down is the pre-existing layer: the initial tracer inventory is
   97 V_g, while melting adds only 0.35 V_g over the whole box up to D16.
   The meltwater produced during the descent, and its extra buoyancy,
   change nothing that reaches the grain within t* ≈ 8. So drag-down (Q1)
   is a property of the grain and the existing layer, not of the melt rate.
2. **Buoyancy limits the drag-down and slows the grain.** Without scalar
   buoyancy, 8–21 % more meltwater ends up below each plane. The effect is
   largest near the interface. In R0, M_2 and M_4 fall after their peaks
   because the dragged light water rises back; in R5 it stays down
   (Fig. 3b: deeper, larger positive lobe at 5–8 d, and a stronger deficit
   at 1–3 d). The buoyant shell also slows the grain by 1.6 % at D16
   (2.4 % at most), so its effect on the settling is small but measurable.
3. **The melt enhancement is a heat-flux effect.** With melting off, the
   grain still raises the heat conducted into the ice by 1.9 % over the
   control, the same size as R0's 1.8 % ice-loss enhancement. The extra
   melt therefore comes from the grain's stirring of the heat supply. Melt
   feedback (the cold, fresh meltwater it adds) trims it by about 7 %.
   Buoyancy hardly matters for the ice loss: +4 % without it at D16,
   below the screen.

## 6. Figures

| Figure | Draft caption | figdata | Script |
|---|---|---|---|
| `figures/fig06_mechanism_1b.pdf` (R-b, Fig. 6 mechanism panel) | Excess meltwater below (a) 2 d and (b) 4 d against grain depth for the reference (R0), melting off (R4) and passive scalars (R5); R4 lies on R0. (c) Grain speed over R0's at equal depth. (d) Enhancement over the matched control: ice loss for R0 and R5, heat conducted into the ice for R4 | `figdata/fig06_mechanism_1b.npz` | `scripts/fig06_mechanism_1b.py` |
| `figures/fig03_passive_twin_1b.pdf` (Fig. 3, passive twin) | (a) Excess meltwater below 2, 4 and 8 d against time, R0 (solid) and R5 (dashed). (b) Excess meltwater per unit depth at D16 | `figdata/fig03_passive_twin_1b.npz` | `scripts/fig03_passive_twin_1b.py` |

Both PDFs pass `jfmfig.check_pdf` (fonts embedded, no Type 3, < 20 kB).
`scripts/build_ledger.py` writes `ledger.json` and `results/scores.json`;
`ledger.py --check`: 311 keys, 0 problems.

## 7. Limits and caveats

- **R4 keeps the initial layer.** It removes the melt source, not the
  meltwater. Finding 1 is about the descent window (t* ≲ 8). Over longer
  times, or in a layer built only by melting, the produced meltwater would
  matter; the layer-thickness group (5a) tests the dependence on δ.
- **One resolution.** The screens come from the R0 24/32 pair. The twins
  have no 32/d check, which is acceptable for differences of 1e-6 (R4) and
  8–21 % (R5).
- **C2 tolerance.** The R4 strip control misses the declared 1e-12 by a
  factor 24 (round-off-sized phase-field relaxation in a 4 × 4 strip). It
  is immaterial for every number here, but it is a FAIL as declared.
- **O3 method deviation** (§3): the heat budget replaces `flux_vT`. It is
  exact in R4 but has no counterpart in R0, where the heat goes into latent
  heat, so the comparison is between two enhancements, not two fluxes.
- **Peaks at the end in R5.** R5's M_D still increases at D16, so its
  "peak" is its D16 value; the ratio to R0 would grow with a longer run.
- **Raw-data analysis.** As in 1a; it should reproduce exactly from the
  reduced products once `REDUCED_OK` exists.

## 8. Decision and consequences (decision point after 1b, PLAN §7)

- **Q1 vs Q2.** The two mechanisms separate cleanly. Drag-down (Q1) is
  set by the grain and the pre-existing layer, and limited by buoyancy.
  The melt enhancement (Q2) is a heat-flux effect that does not need
  melt feedback or buoyancy. This supports keeping them as **co-equal,
  independent headlines** (§9 item 1). R5 makes Ri-type buoyancy control
  of Q1 credible (the Ri_L collapse, D-b), and R4 lets the Q2 groups be
  read as heat-flux enhancement.
- **Group order (§9 item 2):** no change proposed (R > H > C > D > S > F > M).
  Group F (layer thickness, 5a) gains weight, because drag-down depends on
  the existing layer, not on the melt.
- **To do when the reductions are released:** `REDUCED_OK` for R4, R4 ctrl
  and R5 → rerun the three scripts without `JFM_ALLOW_RAW` and check that
  `ledger.json` is unchanged.
- **Open for the user:**
  - accept C2 as an immaterial FAIL, or tighten nothing and note it;
  - accept the O3 measure (heat into the ice) in place of `flux_vT`;
  - the Granite archive of the 1b runs is due by 2026-12-21 (14 d).
