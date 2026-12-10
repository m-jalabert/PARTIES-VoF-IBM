# Sub-step 2a report: standoff pilots (H025, H300)

**Runs:** `H025_n24` (job 22631755, g = 0.25 d) and `H300_n24` (22631756, g = 3 d), both against
`R1_n24_ctrl`; reference R0 = cut24 (g = 0.35 d). Build `build_jfm_v6`, 24/d, dt = 0.005.
**Analysis:** login node; profiles and ice maps from raw (`JFM_ALLOW_RAW=1`, as in Step 1),
near-ice plane from the reduced products. Numbers below are in `ledger.json` (51 keys).
**Verdict: GO for 2b.** Both ends move beyond the declared bands. H025 is only just past its band;
H300 is far past it.

## 1. Gates and health

| # | Result | Value |
|---|---|---|
| G1 overlap (H025) | **PASS** | slab ice fraction at the grain-top height, t = 0: 3.9 × 10⁻³ (limit 5 × 10⁻³; R0 3.8 × 10⁻⁴). No ice inside the grain at t = 0 (C_S + C_L = 1 there); ice within 2 cells of it 2.5 × 10⁻⁵ V_g, gone by t* = 0.2 |
| G2 health | **PASS** both | H1–H10 PASS; tracer ≥ −7 × 10⁻⁸, salt drift ≤ 2.5 × 10⁻⁷, meltwater budget ≤ 5 × 10⁻⁵, closed cells ≤ 2.3 × 10⁻¹⁶ V_g, dt = 0.005 throughout |
| G3 ice tongues (H025) | **PASS** | no ice ever stands above its lateral median by > 1.4 × 10⁻⁷ d up to t* = 1. The apparent local "growth" (≤ 4.9 × 10⁻⁴ d) is the t = 0 dip in the grain's own column (the reduction masks cells where the grain overlaps the interface tail) filling back in; the later positive anomaly is the suppressed-melt core, smaller than R0's |

**G1 method deviation.** The plan said "1 − F inside the grain volume". F and 1 − C_S − C_L inside the sphere
measure the grain's own representation (≈ 0.55 in all three runs, regardless of the gap). So G1 was
scored on the slab's ice fraction at the grain-top height, which is the quantity the 5 × 10⁻³ limit was
derived from, plus the ice near the grain (`scripts/g1_overlap.py`).

## 2. Results (ratios to R0 at the same dt and grid)

| | H025 (g = 0.25 d) | R0 (0.35 d) | H300 (3 d) |
|---|---|---|---|
| g/δ_S | 0.08 | 0.11 | 0.93 |
| ΔV_I/V_g at D16 | 0.00662 | 0.00600 | 0.00023 |
| ratio to R0, D16 / t* = 7.66 | **1.103 / 1.089** | 1 | **0.039 / 0.057** |
| enhancement at D16 | 1.93 % | 1.77 % | 0.08 % |
| core (r < 1.6 d) / ring loss, ratio to R0 | 1.01 / 1.06 | 1 | 0.25 / 0.13 |
| innermost annulus at t* = 2 / D16 | −166 % / −77 % | −84 % / −54 % | −2 % / −5 % |
| peak M₂, M₄, M₈ / V_g | 0.455, 0.988, 0.214 | 0.431, 0.970, 0.212 | 0.000, 0.261, 0.122 |
| drag-down ratio M₂, M₄, M₈ | 1.06, 1.02, 1.01 | 1 | **0.00, 0.27, 0.58** |
| grain speed at D16, ratio | 1.0000 | 1 | 1.0000 |
| early suction (max upward v at the ice plane, t* ≤ 2), ratio | 1.29 | 1 | 0.05 |

Figures: `figures/figHa_ice_2a.pdf` (H-a: ΔV_I(t); M₄ against grain depth),
`figures/figHc_footprint_2a.pdf` (H-c: footprint maps at t* = 2 and D16, shared scale per row).

**Go/no-go (rule declared in README):** H025 ice ratio 1.103 at D16 > 1.10 → moves (at equal time 1.089,
just inside the band: **marginal**); H300 ice ratio 0.04–0.06 and M₄/M₈ ratios 0.27/0.58 → moves
strongly. Both ends move → **GO** (full 2b).

## 3. What it means

1. **The standoff effect is strong, but on the far side.** Starting the grain at the edge of the salt layer
   (g ≈ δ_S) removes ≈ 95 % of the melt enhancement and three quarters of the drag-down below 4 d, at the
   same settling speed. Bringing it closer than R0 (0.35 → 0.25 d) adds only ≈ 10 %. So the effect saturates
   near the ice and collapses somewhere between g = 0.35 and 3 d.
2. **Not one power law.** The local slope of ΔV_I against g is about −0.3 between 0.25 and 0.35 d and about −1.5
   on average from 0.35 to 3 d. The decay steepens with g, which suggests that g/δ_S (or an exponential in g/δ_S)
   is a better variable than g/d. The 2b points (0.75, 1.5 d) fall exactly in the unresolved drop.
3. **Mechanism hint (O4):** the early suction at the ice plane scales with the ice loss (×1.29 and ×0.05). The
   melt enhancement is set in the first few t*, while the grain is still close to the ice, which is consistent with 1b
   (a heat-flux effect).
4. **H300's drag-down is mostly wake fluid that started below 2 d.** M₂ ≈ 0, M₄ dips negative at first, then
   recovers to 0.26 V_g: the grain drags the lower part of the light layer that it starts in, not the interface water.

## 4. Deviations and cost

- **SU:** H025 4032 SU (est. 2543, +59 %), H300 2054 (est. 2117); total **6.09k**, above the 5.5k cap. H025's
  wall time per output was uniformly ≈ 245 s against ≈ 148 s for H300 and for R4 in Step 1, from the first output on,
  with the same steps and Poisson iterations. It ran on a different node set (a364–a398), so the cause is node
  speed, not the physics. Nothing was rerun.
- **Equal time:** t* = 7.66 is H300's run end (builder's D16 + 10 %); its actual D16 is t* = 6.66. The equal-time
  comparison stays at 7.66 as declared (all runs reach it).
- **r₅₀** is ill-conditioned when the box-integrated extra loss is small and the core is negative (H300: 5.07 d > the
  uniform 3.19 d). Use core/ring for group H, not r₅₀.

## 5. For 2b (proposal, decided at 2b's P1)

- Keep H075 and H150; they sit in the steep drop.
- **Swap H600 for H200 or H225.** At g = 3 d the enhancement is already 4 % of R0's, so H600 would measure zero.
  Points between 1.5 and 3 d would resolve the collapse better. H600 would cost the same.
- 2c (H025_n32): H025 differs from R0 by only ≈ 10 %, about the size of the 24/32 errors. Score it as the ratio
  H025/R0 at 32/d against the same ratio at 24/d (see README note), or reconsider whether it earns 10.7k SU.

## 6. Data

Raw on scratch (`runs/`, 1.1 TB), reduced on scratch (`reduced/`, 2.4 + 2.2 GB; `--verify` and `REDUCED_OK`
after the Granite archive). **Archive to Granite due 2026-12-23** (14 d). Raw ice-map caches in `work/`.
