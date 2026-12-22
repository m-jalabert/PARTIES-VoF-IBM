# Sub-step 3a report: dense arrays (C04, C06)

**Runs:** `C04_n24` (job 22695622, L = 4 d, n_A d² = 0.0625) and `C06_n24` (22695623, L = 6 d, 0.0278).
Both are scored against `R1_n24_ctrl` (area-scaled) and compared with R0 = cut24 = C08 (L = 8 d, 0.0156).
Build `build_jfm_v6`, 24/d, dt = 0.005.
**Analysis:** login node, 0 SU. Profiles and ice maps were read from raw (`JFM_ALLOW_RAW=1`). The early
near-ice plane comes from raw via `scripts/near_plane_raw.py` (2b's script). The numbers below are in
`ledger.json` (76 keys); `ledger.py --check` over all ledgers reports 0 problems.

**Verdict:** gates PASS. The dense arrays are **strongly hindered** (O1) and **drag down less meltwater per
grain** (O2, sub-linear). The extra ice loss per grain **at D16 is linear** (O3, within ±10 %). At equal
time, however, C04 is 14 % below R0, because its grains need 18 % longer to reach D16. Following the
declared rule, **3b = C12 + C16**.

One unplanned result matters for the whole campaign. A confinement law fitted through the three terminal
speeds extrapolates to an isolated-grain speed **0.4 % above Schiller–Naumann**, and it places **R0 at
0.92 of an isolated grain**. So the reference settles about 8 % slower than an isolated grain, because
of its 8 d periodic box.

## 1. Gates and health

| # | Result | Value |
|---|---|---|
| G1 health | **PASS** ×2 | H1–H10 PASS. Tracer ≥ −1.1 × 10⁻⁷; salt drift ≤ 7.2 × 10⁻⁷; meltwater budget ≤ 1.8 × 10⁻⁵; closed cells ≤ 6 × 10⁻¹⁷ V_g; dt = 0.005 throughout; ice rows rigid (≤ 2.3 × 10⁻⁵ U); lateral grain drift ≤ 5.5 × 10⁻⁵ d |
| G2 reaches D16 | **PASS** ×2 | D16 reached at t* = 9.63 (C04) and 8.51 (C06); R0's is 8.18. Runs end at 17.4 d and 18.7 d depth |
| G3 periodic pairing | **PASS** | R0 re-scored by the 3a scripts equals the 2b scores exactly (max relative difference 0) |

**Cost:** 1.69k SU (C04 690 SU, 5.4 h on 1 node; C06 999 SU, 2.6 h on 3 nodes). The plan estimated 3.65k.
The machine ran at the builder's basis rather than at 2b's slow speed, so the ×1.6 factor was not needed this time.

## 2. Results (ratios to R0, same grid and dt)

| | **C04** | **C06** | R0 (C08) |
|---|---|---|---|
| L/d, n_A d² | 4, 0.0625 | 6, 0.0278 | 8, 0.0156 |
| return flow u_r/w | 5.2 % | 2.2 % | 1.2 % |
| **O1** w/w_R0 at equal depth, 6–16 d (min) | **0.825** (0.822) | **0.950** (0.949) | 1 |
| terminal w/w_SN (10–16 d mean) | 0.759 | 0.875 | 0.922 |
| t* at D16 | 9.63 | 8.51 | 8.18 |
| **O2** peak M₂, M₄, M₈ per grain / R0 | **0.50, 0.40, 0.31** | **0.85, 0.75, 0.68** | 1 (0.43, 0.97, 0.21 V_g) |
| **O3** ΔV_I/V_g per grain at D16 (/ R0) | 0.00621 (**1.035**) | 0.00617 (**1.028**) | 0.00600 |
| ΔV_I/V_g per grain at t* = 8.18 (/ R0), supplementary | 0.00518 (0.862) | 0.00587 (0.977) | 0.00600 |
| area-averaged E at D16 | 6.20 % | 3.10 % | 1.77 % |
| **O4** core deficit (r < 1.6 d) / R0, t* = 2 / D16 | 0.47 / 0.23 | 0.93 / 0.87 | 1 |
| ring excess (rest of cell) / R0, t* = 2 / D16 | 0.76 / 0.68 | 0.98 / 0.96 | 1 |
| centre annulus at D16 (% of control thinning) | −45 % | −51 % | −54 % |
| cell-edge strip (outer 0.5 d), t* = 2 / D16 | +9.1 / +14.2 % | +2.9 / +7.5 % | +1.0 / +4.0 % |
| r₅₀ at D16 (uniform value) | 2.04 d (1.60) | 3.04 d (2.39) | 3.98 d (3.19) |
| **O5** peak suction / R0 | 1.14 | 1.01 | 1 |
| peak cell-mean upwelling / R0; per grain | 3.89; **0.97** | 1.77; **1.00** | 1 |

### Declared criteria

| # | Criterion | Result |
|---|---|---|
| O1 | Hindered if slower than R0 by more than 2 % | **Hindered**, both. Slowdown 17.5 % (C04) and 5.0 % (C06), 4.5× and 5× the return-flow floor (3.9 %, 1.0 %). So the slowdown is mostly confinement drag from the periodic images, not the mean return flow |
| O2 | Sub-linear if a peak ratio is below 0.8 | **Sub-linear**, both (C04 M₄ 0.40; C06 M₄ 0.75, M₈ 0.68). The deeper the plane, the stronger the loss |
| O3 | Linear if E_C is within ±10 % | **Linear** at D16, both (1.035, 1.028). At equal time (not declared) C04 is 0.86 and C06 0.98 |
| O4 | Core and ring reported separately | The near-cancellation is preserved, but both parts shrink in C04: the deficit ×0.23 and the excess ×0.68 at D16 |
| O5 | Suction reported, with its rank against E_C | The peak suction barely changes (1.14, 1.01). The peak upwelling volume flux per grain is the same (0.97, 1.00); only its area changes. E_C does not vary enough to rank |
| 3b | C16 only if C04 and C06 are linear in both O2 and O3 | **C12 + C16** (O2 is sub-linear) |

**Figures** (`figures/`, JFM style; data in `figdata/3a_metrics.npz`; script `scripts/figs_3a.py`):

| Figure | Content |
|---|---|
| `figCa_settling_3a` (C-a) | w/w_SN against depth; terminal speed against d/L with the confinement law, the return-flow-only curve and the C12/C16 predictions |
| `figCb_dragdown_3a` (C-b) | M₄ and M₈ per grain against depth; peak ratios against n_A d² |
| `figCc_melt_3a` (C-c) | E against n_A d² with the line through R0; ΔV_I(t) per grain; total, core and ring ratios |
| `figCd_footprint_3a` (C-d) | Footprint maps on a shared 8 d × 8 d window, with periodic images, at t* = 2 and D16 |
| `figCe_radial_3a` | Radial profiles (minimum-image distance), with the cell half-widths marked |
| `figCf_suction_3a` | Peak upward v and the upwelling per grain at the near-ice plane, t* < 2 |

## 3. What it means

1. **Settling is the strongest effect, and it reaches back to R0.** The three terminal speeds follow
   w = w∞[1 − 2.18 (d/L)^1.58]. The fit has three parameters for three points, so it has no residual to
   judge it by. Its independent check is w∞ = 2.144 U against Schiller–Naumann 2.136 U (+0.4 %); the
   fit was not given that value. The law gives **R0 at 0.918 of an isolated grain**, and predicts
   C12/R0 = 1.042 and C16/R0 = 1.059, which 3b tests.
   - The mean return flow explains only about a fifth of the slowdown (3.9 of 17.5 %, 1.0 of 5.0 %).
   - The 8 % offset of R0 is larger than the dt and grid errors of 1c (−1.3 %, +1.2 %). The paper's
     settling statements (Q3) should therefore quote R0 against the isolated limit, through C16 or the law.
2. **Drag-down per grain falls with density, and the deeper planes lose the most.** C04 carries 40 % of
   R0's M₄ and 31 % of its M₈, although its grains are slower. Supply cannot be the cause: the sublayer
   still holds ≈ 100 V_g per grain.
   - The likely cause is the upward return flow between the grains, 5 % of w in C04. It rises through the
     dragged meltwater and works against it. The deeper planes see the integrated effect.
   - Per unit area, drag-down still increases: M₄ n_A is ×1.6 for a ×4 density from R0 to C04. So the
     dependence is sub-linear, not saturated.
3. **Ice loss per grain is linear at equal depth, but this is partly a coincidence of timing.** The
   ΔV_I(t) curves overlap until t* ≈ 4. After that the C04 curve grows more slowly (−14 % at t* = 8.18),
   and its later arrival at D16 makes up the difference.
   - In the footprint, the core deficit shrinks and the ring excess spreads over the whole cell: the cell
     edge loses 14 % more than the control at D16, against 4 % in R0. At L = 4 d the footprints
     overlap; there is no unperturbed ice left between the grains (C-d).
   - Every grain sends the same peak upward volume flux towards the ice (0.97–1.00 per grain). Only its
     area changes. This is the mass-conservation expectation of the plan, confirmed.
4. **For upscaling (Q4).** The area-averaged enhancement E is close to linear in n_A up to n_A d² = 0.06
   when it is measured at D16, and 14 % below the line for C04 at equal time. **Which clock the
   upscaling should use is a decision for the paper.** Equal depth follows a debris layer that rains out
   in a fixed thickness. Equal time follows a release event observed at a fixed time.

## 4. Proposed for 3b (to settle at its P1)

- **C12 + C16**, as the declared rule says. C16 is also the box-size test for R0's ice loss and the direct
  measurement of R0's settling offset. C12 tests the law's prediction between the two.
- **Score at both clocks** (D16 and equal time) from the start, with equal time as a declared criterion.
- **Cost.** At this session's machine speed the builder basis is right: C12 ≈ 5.2–5.9k and C16
  ≈ 9.2–10.5k SU (t_end at the D16 rule; C12/C16 settle faster than R0, so no extra time is needed). Keep
  the ×1.5 cap for safety.

## 5. Caveats

- The confinement law fits three points with three parameters. Its value lies in the Schiller–Naumann
  check and in the C12/C16 predictions, not in the goodness of fit.
- The 1.6 d core radius covers half of C04's cell, so core and ring are not the same physical regions as
  in R0. The radial profiles (`figCe`) are the definition-free view.
- All C runs share R0's grid and dt, so the 1c errors (dt: drag-down +3.5…+8.6 %, ice loss +4.1 %; grid
  opposite in sign) largely cancel in the ratios. The step-7 confirmation C04_n32 remains in the plan.
- P5 (reduce + Granite archive) is the user's job; the runs ended 2026-12-13, so the 7-day reduce mark has passed and the 14-day archive limit is 2026-12-27.
