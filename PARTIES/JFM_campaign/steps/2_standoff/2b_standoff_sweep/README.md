# Sub-step 2b: standoff sweep (H075, H150, H200)

**Plan:** `PLAN.md` §7 step 2, §4.1 (group H). **Inputs:** 2a (H025, H300, GO; H600 → H200),
1a–1c (R0 = cut24, control `R1_n24_ctrl`, the measured dt/grid errors).
**State:** done, accepted by the user 2026-12-11 (2c skipped); see State at the end and REPORT.md.

## Goal

2a found that the standoff effect saturates near the ice (H025/R0 ice loss 1.10) and collapses
by g = 3 d (H300/R0 0.04–0.06; M₄ ×0.27). The local slope steepens with g, so the collapse is not
one power law. 2b fills the unresolved drop with three gaps, which gives six points
(0.25, 0.35, 0.75, 1.5, 2, 3 d) for the shape of ΔV_I and of the drag-down against g/δ_S.

## Runs

| Case | Change from the reference deck | g/δ_S | Grain centre depth | t_end (D16 rule) | Nodes × wall | SU est. | Raw GB | Control |
|---|---|---|---|---|---|---|---|---|
| `H075_n24` | `--gap 0.75` | 0.23 | 1.25 d | 8.92 | 5 × 8 h | 2.47k | ≈ 600 | `R1_n24_ctrl` |
| `H150_n24` | `--gap 1.5` | 0.47 | 2.0 d | 8.50 | 5 × 8 h | 2.35k | ≈ 570 | `R1_n24_ctrl` |
| `H200_n24` | `--gap 2.0` | 0.62 | 2.5 d | 8.22 | 5 × 8 h | 2.27k | ≈ 550 | `R1_n24_ctrl` |

`jfm_case.py --case H<g>_n24 --group H --gap <g> --no-strip`. Dry builds (2026-12-10) differ from the
2a H025 deck only in `p_mobile.inp` (grain y 18.75 / 18.0 / 17.5) and `time_max`. Same control as 2a
(the strip has no grain, so the gap does not enter it). Build `build_jfm_v6`, 24/d, dt = 0.005 (1c).
**Wall 8 h, not 7 h:** H025 needed 6.3 h on the slow node set (a364–a398) at t_end 9.2; H075 at 8.92
would need ≈ 6.1 h there. Only the used time is charged.

H200 rather than H225: at g = 2 d the grain still starts inside the salt layer (0.62 δ_S), and 2 d sits
halfway (in log g) between 1.5 and 3 d.

## Gates (before any result)

| # | Gate | Requirement |
|---|---|---|
| G2 | Health | `jfm_health.py` PASS in the first hour and at the end (H1–H10, as 2a) |
| G4 | Settling | w/w_SN reaches R0's terminal speed within 2 % below 6 d (as 2a O3) |

G1 (overlap) and G3 (ice tongues) were H025-specific; at g ≥ 0.75 d the ice fraction at the grain top
is < 10⁻⁵ (analytic profile), so they are not repeated.

## Declared criteria (before any result)

All metrics are grain − control at equal time; ratios to R0 at the same dt and grid (errors from 1c:
ice loss ±4 %, drag-down ±9 %, mostly cancelled in ratios). Ice loss at D16 **and** at equal time
t* = 7.66 (all three runs reach it).

| # | Quantity | Definition / expectation |
|---|---|---|
| O1 | Ice-loss ratio E_H(g) | ΔV_I(H)/ΔV_I(R0); core (r < 1.6 d) and ring separately. Expected: between 1.0 and 0.06 |
| O2 | Monotonicity | E_H decreasing in g over the six points. A non-monotonic step larger than 4 % is reported as a finding, not fitted away |
| O3 | Shape | Fit E_H against g/δ_S with (a) a power law in g/d and (b) an exponential exp(−(g−g₀)/ℓ); report both, the residuals, and the half-gap g₅₀ (E_H = 0.5) by interpolation. Expected from 2a: g₅₀ between 0.75 and 2 d |
| O4 | Drag-down | M_D^peak/V_g and its ratio to R0, D = 2, 4, 8 d; the gap at which M₂ vanishes (2a: 0 at 3 d) |
| O5 | Early suction | peak upward velocity at the ice plane, t* ≤ 2; rank correlation with E_H over the six points (2a: it tracked the ice loss) |

No go/no-go: 2b ends the H sweep at 24/d. **2c** (H025_n32) is decided separately (below).

## Analysis and deliverables

Scripts reuse 2a's (`analyse_2a.py`, `figHa_ice_2a.py`, `figHc_footprint_2a.py`), generalised to the
six-point sweep, in `scripts/`. Reading as in 2a (profiles and ice maps from raw with
`JFM_ALLOW_RAW=1`, near-ice plane from the reduced products).

- **Figures (§4.1):** H-a (D2 time series, all gaps), H-b (E_H against g/d and g/δ_S, both fits),
  H-c (footprint maps at t* = 2 and D16 for g = 0.25, 0.75, 3 d), H-d (radial profiles; core and ring,
  no r₅₀), H-e (M₄, M₈ peak against g/δ_S), H-f (early suction against t*). Paper Figs. 7 and 8.
- **Ledger keys:** `H{075,150,200}.melt.excess_ice_loss.{D16,t766}`, `….melt.ratio_R0.{D16,t766}`,
  `….footprint.{core,ring}_pct`, `….dragdown.peak.D{2,4,8}`, `….dragdown.ratio_R0.D{2,4,8}`,
  `….suction.peak`, `H.fit.{powerlaw,exp}.{param,rms}`, `H.g50`, `H.suction_rank_corr`, `2b.su_used`.

## Resources

| SU (estimate / cap) | Scratch peak | Scratch (reduced) | Granite |
|---|---|---|---|
| 7.09k / 8.5k (+20 %, slow-node margin from 2a) | ≈ 1.7 TB | ≈ 7 GB | ≈ 1.7 TB |

Balance 2026-12-10: 358.4k SU of 400k. Scratch 7.2 / 100 TB. Pending archives: 1b, 1c due 2026-12-21;
2a due 2026-12-23.

## 2c (H025_n32): recommendation, not part of this approval

Hold, decide after 2b. Its realistic cost is ≈ 12k SU (R3_n32 used 12.1k against 10.7k planned), and it
would test the one point that 2a found marginal (H025/R0 = 1.10, the size of the dt/grid errors). The
group-H headline is the collapse (×0.04 at 3 d), which no 4 % error changes. If 2b shows a plateau below
g ≈ 0.75 d, the near-ice point is not needed at 32/d; if 2b shows a sharp near-ice rise, 2c earns its SU.

## State

- 2026-12-10: plan written (dry builds in the session scratchpad); waiting for approval.
- 2026-12-10: plan approved by the user (2c held, decided after 2b). Decks built in `inputs/` (identical to the dry
  builds). Submitted `H075_n24` job 22644077, `H150_n24` 22644078, `H200_n24` 22644079 (wholenode, 5 × 8 h).
  **Next:** first-hour `jfm_health.py` (G2), end-of-run health and G4; reduce on completion (≤ 7 d), archive (≤ 14 d);
  then analysis.
- 2026-12-11: all three COMPLETED (5.2–6.2 h; 10.79k SU, over the 8.5k cap, slow machine as H025). Health PASS ×3
  (end of run), G4 PASS. Reduction + archive are done by the user (decision 2026-12-11). Analysis from raw: ice maps
  (`jfm_icemap_raw.py`), early near-ice plane (`scripts/near_plane_raw.py`, bit-identical to reduced on H025),
  `analyse_2b.py`, `figs_2b.py` (H-a…H-f), `build_ledger.py` (87 keys). Result: monotonic exponential collapse,
  ℓ = 0.83 d, g₅₀ = 0.99 d; suction rank corr 1. REPORT proposes skipping 2c. **Next:** user review.
- 2026-12-11: accepted by the user; 2c (H025_n32) skipped. PLAN §4.1/§7 and the status table updated. Reduce + archive by the user.
