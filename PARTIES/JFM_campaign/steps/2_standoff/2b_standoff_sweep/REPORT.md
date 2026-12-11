# Sub-step 2b report: standoff sweep (H075, H150, H200)

**Runs:** `H075_n24` (job 22644077, g = 0.75 d), `H150_n24` (22644078, 1.5 d), `H200_n24` (22644079, 2 d),
all against `R1_n24_ctrl`. Scored with 2a's H025 and H300 and with R0 = cut24 (g = 0.35 d): six gaps,
0.25–3 d (0.08–0.93 δ_S). Build `build_jfm_v6`, 24/d, dt = 0.005.
**Analysis:** login node, 0 SU. Profiles and ice maps from raw (`JFM_ALLOW_RAW=1`, as in 2a). Early
near-ice plane from raw for the 2b runs (`scripts/near_plane_raw.py`, which uses jfm_reduce's own
functions; on H025 it is bit-identical to the reduced plane). The numbers below are in `ledger.json`
(87 keys; `ledger.py --check`: 0 problems). The 2a values for H025, R0 and H300 come out identical when
re-scored by `analyse_2b.py`.

**Verdict:** all criteria scored, with no surprises. The collapse is monotonic. It follows an
exponential in g, with e-folding gap ℓ = 0.83 d (0.26 δ_S), not a power law. Half of R0's ice loss is
gone at g₅₀ ≈ 1.0 d (0.31 δ_S).

## 1. Gates and health

| # | Result | Value |
|---|---|---|
| G2 health | **PASS** ×3 | H1–H10 PASS; tracer ≥ −6.4 × 10⁻⁸, salt drift ≤ 1.4 × 10⁻⁷, meltwater budget ≤ 3.4 × 10⁻⁵, closed cells ≤ 1.5 × 10⁻¹⁶ V_g, dt = 0.005 throughout, ice rows rigid (≤ 1.1 × 10⁻⁵ U) |
| G4 settling | **PASS** ×4 | max \|w/w_R0 − 1\| at equal depth, 6–16 d: H075 0.03 %, H150 0.05 %, H200 0.25 %, H300 1.5 % (limit 2 %). Speed at D16 = R0's to 10⁻⁴ for all |

Health was scored only at the end of the runs, because the runs finished between sessions.

## 2. Results (ratios to R0 at the same dt and grid)

| | H025 | R0 | **H075** | **H150** | **H200** | H300 |
|---|---|---|---|---|---|---|
| g/d (g/δ_S) | 0.25 (0.08) | 0.35 (0.11) | 0.75 (0.23) | 1.5 (0.47) | 2 (0.62) | 3 (0.93) |
| ΔV_I/V_g at D16 | 0.00662 | 0.00600 | 0.00396 | 0.00169 | 0.00091 | 0.00023 |
| enhancement at D16 | 1.93 % | 1.77 % | 1.21 % | 0.55 % | 0.31 % | 0.08 % |
| **E_H** D16 / t* = 7.66 | 1.103 / 1.089 | 1 | **0.660 / 0.691** | **0.282 / 0.323** | **0.152 / 0.187** | 0.039 / 0.057 |
| core / ring loss, ratio to R0 | 1.01 / 1.06 | 1 | 0.99 / 0.80 | 0.74 / 0.48 | 0.54 / 0.32 | 0.25 / 0.13 |
| innermost annulus at t* = 2 / D16 | −166 / −77 % | −84 / −54 % | −29 / −33 % | −11 / −18 % | −6 / −12 % | −2 / −5 % |
| drag-down ratio M₂, M₄, M₈ | 1.06, 1.02, 1.01 | 1 | 0.76, 0.91, 0.95 | 0.35, 0.70, 0.85 | 0.16, 0.55, 0.76 | 0.00, 0.27, 0.58 |
| early suction ratio (time of peak) | 1.29 (0.1) | 1 (0.2) | 0.41 (0.2) | 0.12 (0.5) | 0.08 (0.9) | 0.05 (1.5) |

### Declared criteria

| # | Criterion | Result |
|---|---|---|
| O1 | E_H between 1.0 and 0.06 for the 2b gaps | **Yes:** 0.66, 0.28, 0.15 (D16). Core and ring are reported separately (table) |
| O2 | E_H decreasing in g; any rise > 4 % reported | **Monotonic** at D16 and at t* = 7.66; no rise |
| O3 | Power law vs exponential; g₅₀ expected in 0.75–2 d | **Exponential:** ℓ = 0.83 d (0.26 δ_S), A = 1.58, rms of ln E 0.065. Power law: exponent −1.22, rms 0.42, rejected. At t* = 7.66: ℓ = 0.94 d, rms 0.051. **g₅₀ = 0.99 d** (1.07 d at t* = 7.66) = 0.31 δ_S, **inside** the expected range |
| O4 | Drag-down ratios; the gap where M₂ vanishes | M₂ falls like the ice loss and reaches 0 at 3 d. M₄ and M₈ fall much more slowly (M₈ still 0.58 at 3 d) |
| O5 | Rank correlation of the early suction with E_H | **Spearman 1.0** over the six gaps |

**Figures** (`figures/`, JFM style, data in `figdata/2b_metrics.npz`; `scripts/figs_2b.py`):

| Figure | Content |
|---|---|
| `figHa_ice_2b` (H-a) | ΔV_I(t) and M₄ against grain depth, six gaps |
| `figHb_collapse_2b` (H-b, paper Fig. 7) | E_H against g/d (top axis g/δ_S) on a log scale, with both fits; core/ring/total ratios |
| `figHc_footprint_2b` (H-c) | Footprint maps for g = 0.25, 0.75, 3 d at t* = 2 and D16 |
| `figHd_radial_2b` (H-d) | Radial profiles at t* = 2 and D16, six gaps |
| `figHe_dragdown_2b` (H-e, paper Fig. 8) | Peak M₂, M₄, M₈ over R0 against g/δ_S |
| `figHf_suction_2b` (H-f) | Early suction against t*; E_H against the suction ratio |

## 3. What it means

1. **One length controls the collapse, and it is shorter than the salt layer.** E_H ≈ 1.6 exp(−g/0.83 d)
   across a factor of 25 in E_H. The e-folding gap is about one grain diameter, a quarter of δ_S. The
   residuals have a systematic sign pattern (−, −, +, +, +, −; at most 9 % in ln E). So the curve
   flattens a little next to the ice and steepens past 2 d; the exponential describes it well but is
   not an exact law. ℓ ≈ d suggests that the grain's own near-field flow sets the length, not δ_S. **Group D
   (step 4) can decide this:** it changes d/δ_S, so ℓ/d and ℓ/δ_S cannot both stay constant.
2. **The net ice loss is a difference of two opposing parts.** Under the grain the core is a melt *deficit*;
   the ring outside 1.6 d is an *excess*. The ring decays faster with g (×0.13 at 3 d) than the core deficit
   (×0.25), so the net decays faster than either. For example, at g = 0.75 d the core is unchanged (0.99) while
   the net has already fallen by a third. A paper statement on "melt enhancement" therefore needs both terms.
3. **The early suction sets the outcome.** The ranking of the peak upward velocity at the ice plane for t* ≤ 2
   matches E_H exactly (Spearman 1). The suction falls faster than E_H (0.41 against 0.66 at 0.75 d). For g ≥ 1.5 d
   the suction no longer peaks impulsively at release (t* 0.1–0.2); it rises slowly and peaks at t* 0.5–1.5.
   This is consistent with 1b's heat-flux mechanism: the enhancement comes from near-ice flow in the first t*.
4. **Drag-down has two parts.** M₂ (interface water) collapses with the ice loss. M₈ keeps 58 % at g = 3 d: deep
   drag-down is mostly the light layer that the grain crosses, which every gap below δ_S still crosses. So group H
   changes melt enhancement strongly and deep drag-down only weakly.

## 4. Deviations and cost

- **SU: 10.79k against 7.09k estimated, over the 8.5k cap (+52 %).** H075 3520, H150 3963, H200 3302. Elapsed time
  was 5.2–6.2 h against the builder's 3.5–3.9 h, on three different node sets. This is the same slowdown as H025 in
  2a (+59 %), now on every run. The builder's basis (14.2 SU/Mcell/t*, measured on cut24 and confirmed by R4 in
  Step 1) no longer matches the machine. **Proposal:** raise the per-run estimate by ×1.5 for planning until a run
  comes in on the old basis; re-budget steps 3–6 (70.5k planned, ≈ +35k SU if it persists). Balance check at the next P0.
- Health was scored only at the end of each run (no first-hour check), because the runs finished between
  sessions.
- **P5 (reduce, archive) is done by the user** (decision 2026-12-11). This analysis did not wait for it; the
  near-plane for the 2b runs came from raw.
- **Equal time:** t* = 7.66 is past the D16 time of H150 (7.45) and H200 (7.18); their runs continue to 8.5 and
  8.22, so the equal-time values are measured, not extrapolated.

## 5. For 2c (H025_n32), decided now as declared at 2b's P1

The criterion was: if 2b shows a plateau below g ≈ 0.75 d, then 2c is not needed. 2b shows the near-ice
end *flattening* (E_H 1.10 → 1.00 → 0.66; the exponential over-predicts H025 by 6 %). The headline
numbers ℓ and g₅₀ are set by the 0.75–3 d points, and 2c would not change them. **Recommendation: skip 2c**
(saves ≈ 12–16k SU: R3_n32 used 12.1k; 10.7k × 1.5 at the current node speed). Grid credibility for group H is already covered
by 1c's R3 (grid error +1.2 %, uniform), which ratios to R0 largely cancel.
**Decision (user, 2026-12-11): 2c skipped.**

## 6. Data

Raw on scratch: `/anvil/scratch/x-mjalabert/JFM_campaign/steps/2_standoff/2b_standoff_sweep/runs/` (3 runs,
≈ 1.7 TB). Caches in `work/` (`ice_thickness.h5`, `near_ice_plane_early.h5`). Reduction and Granite archive:
by the user (14-day archive deadline 2026-12-25).
