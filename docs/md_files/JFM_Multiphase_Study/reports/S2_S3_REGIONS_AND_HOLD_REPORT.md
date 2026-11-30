# S2 / S3 — Per-region volume constraint (C1-B) and the hold stage (V5)

Study plan and roadmap: [`../WET_AGGREGATE_COLLAPSE_STUDY.md`](../WET_AGGREGATE_COLLAPSE_STUDY.md)
Previous stage: [`S1_VERIFICATION_REPORT.md`](S1_VERIFICATION_REPORT.md)
Runs: `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S2_regions`, `runs/S3_hold`; figures in `analysis/figures/`.

Status: **complete**, 2026-10-05. All S2 and S3 runs have ended (two at their walltime just short of the target time, one square-pore case on a solver failure at t = 3.52; details below). The restart regression passed on 2026-10-02. Production continues in the [S4 report](S4_PRODUCTION_INTERIM_REPORT.md); the 2026-10-02 recovery is in the [health report](SIMULATION_HEALTH_2026-10-02.md).

Setup throughout (decisions A/B, S1 report §6.6–6.7):
- water: A_w = 0.021 at grain–grain contacts, 0.6 × A_w at grain–wall contacts;
- contact angles: θ = 20° and 60° tested;
- D = 1 mm, D/h = 100, Cn = 0.75 h, Pe = 120.

---

## 1. Code since S1

| Binary | Change |
|---|---|
| s2e | C1-B per-region constraint (`Eulerian/VOF_DIFFUSE_regions.c`; roadmap §5 C1) |
| s2f | C1-B bisection on interface cells only: step cost 0.20 s against 0.38 (pocket box; 0.18 without C1-B) |
| s3a | `[vof] bridge_area_wall_factor` (grain–wall wedges get a fraction of A_w) |
| s3c | `[vof] region_every`: C1-B every N steps. The rank-0 labelling of 0.96 M cells cost ~0.6 s/step in V5 (2.0 s/step against 1.33). The "lost" total now counts only constrained regions; one-cell fragments that flicker every step had dominated it |

## 2. S2: does C1-B keep pores and bridges?

### 2.1 Static pocket, before the fix (S1 V1(a), r = 0.1 D, Pe = 120, t = 20)

| | Gas left | Contour area |
|---|---|---|
| Code | 0.757 | 0.443 |
| 1D model (plan §6.2) | 0.756 | 0.428 |

The 1D model predicts the real code's cavity loss to within 1%.

**After the fix** (`runs/S2_regions/V1a_pocket/r010_Pe120`, binary s3a, ended at its walltime at t = 19.83 of 20):

| | Gas region (sharp area) / target | Contour area (C_G ≥ 0.5) | Fluid ∫C_G | Budget (liquid, D²) |
|---|---|---|---|---|
| Before (S1) | — | 0.443 | 0.757 | clip +0.0079 |
| After (C1-B) | 1 − 1.2×10⁻⁶ (worst over the run) | 1.000 | 1.058 | clip +0.0108, C1-B −0.0127 |

The pocket is held for 20 t_g. Two things C1-B does not do:
- **It conserves geometry, not gas.** The clip still destroys gas inside the pocket (+0.011 D² of liquid). C1-B puts back slightly more (−0.013) to hold the sharp contour, while CH dissolution keeps moving gas into the liquid as a small bulk deficit. The fluid gas integral therefore ends 6% *above* its start, all of the excess dissolved in the liquid.
- **Its correction rate is high.** It moves 0.013 D², 40% of the pocket, over 20 t_g.

### 2.2 Square pore: four fixed touching grains, t = 5

Figure: `analysis/figures/S2_square_pore_before_after.png`

| Case | Pore area at t = 5 | Liquid area (C_L ≥ 0.5) at t = 5 | Budget |
|---|---|---|---|
| θ = 20°, no constraint | 0.708 | 1.82 | MCL +1.25, clip −0.95 |
| θ = 60°, no constraint | 0.952 | 0.79 | MCL +1.60, clip −1.67 |
| θ = 60°, C1-B | **1.000** | 0.93 | C1-B +0.26 |
| θ = 20°, C1-B (to t = 3.52, then failed) | **1.001** (t = 3.5; sharp area/target 0.998) | 1.02 (t = 3.5; no constraint: 1.69 at t = 3.5) | C1-B −4.30 against MCL +12.4, clip −8.0 |

**Without the constraint**, the plan's §6.3 bias appears at full strength:
- **wetting grains gain water:** at θ = 20° the liquid grows 82% in 5 t_g and the pore shrinks 29%;
- **less-wetting grains lose it:** at θ = 60° the liquid falls by 21%.

**The θ = 20° C1-B rerun** (job 502187, binary s3a) held the pore to 0.2% and its liquid to +2% until t = 3.52. Without the constraint, at the same time, the pore was at 0.73 and the liquid at +69%. The run then **failed in one step**: the momentum solves jumped from 5 to ~50 iterations and PCG broke down (residual 0.01–1.5 after 2 iterations). The convective limit stayed at the capillary floor to the last step, so there was no velocity growth beforehand. Unlike the production failures (S4 report §3), the cause is not identified. The column runs at θ = 20° have not shown it (t = 8.9). Before the failure the fluid ∫C_L had grown 23% while the C_L ≥ 0.5 area grew only 3%: at θ = 20° liquid accumulates outside the sharp interface (wider band, haze), which C1-B does not measure. The same drift is seen at θ = 20° in production (S4 report §2.2).

**With C1-B** the pore is held exactly. The remaining 7% drop of the C_L ≥ 0.5 area at θ = 60° is liquid that sat inside the diffuse contact channels. The channels empty and each contact's liquid splits into separate inner and outer wedges, which is the sharp 2D topology. The constraint does not count channel liquid (it lives at C_S ≥ 0.05).

### 2.3 Moving disk past a pocket

Baseline without the constraint (S1): the pocket loses 4.8% in 4.8 t_g. The moving-solid clip removes 0.016 and the MCL projection adds 0.014.

**After the fix** (`runs/S2_regions/V1c_moving/U050_gap010`, ended at its walltime at t = 4.76 of 4.8):
- **The pocket is held.** Its sharp area stays within 2.5×10⁻⁴ of target (worst 2.2×10⁻³, in the first 0.01 t_g), and the contour area is 0.992 of its start (S1 baseline: 0.952). The moving-grain bookkeeping (families, band assignment while the disk sweeps the diffuse band) works.
- **The gas integral is not conserved.** The fluid ∫C_G grows by 40% of the pocket (0.127 → 0.177). C1-B removes 0.057 D² of liquid near the pocket against MCL +0.032, moving-solid clip −0.019 and per-stage clip −0.008. The excess sits as a ~0.4% bulk deficit in the 11 D² of liquid. As in the static pocket, C1-B fixes the contour and leaves the phase integrals free.

## 3. S3: V5 hold stage on column-20

Column-20, 16 D × 6 D, grains held at rest with gravity on for t ≤ 2, C1-B every step (binary s3a), 40 cores. Figures: `analysis/figures/S0_smoke/V5_th020_seed.png`, `analysis/figures/S3_hold/V5_hold.png`.

**Seed:**
- 35 contacts (31 grain–grain, 4 grain–wall);
- 12 closed square pores of 0.130 D² (the 3 wall pores touch the wall row and are counted as constrained gas regions by C1-B);
- at θ = 20° the wedges join into one liquid network around every pore (S1 report §6.7 caveat); at θ = 60° the 35 bridges stay separate.

**Over the hold** (both complete to t = 2; θ = 60° ended 2026-10-02 20:32):

| | θ = 20° | θ = 60° |
|---|---|---|
| Enclosed pore area (C_G ≥ 0.5), t = 2 | 1.0005 of initial | 1.0004 |
| Sum of constrained liquid targets | +0.08% (max excursion 0.4%) | exactly constant |
| Constrained gas area / target | 0.998 | 1.000 |
| Liquid area (C_L ≥ 0.5) | +0.13% | −5.8% (channel liquid as contacts split) |
| Liquid bodies | 1 network (+ fragments) | 35 → 66 (contacts split into inner and outer wedges as the channels empty) |
| Capillary + IBM force on held grains, end of hold | F_y ∈ [−25, +11] W′, F_x ∈ [−35, +30] W′ | F_y ∈ [−11, +5] W′, F_x ∈ [−10, +10] W′ |

W′ is a grain's net weight per span. At θ = 20° the drift of the targets comes from free fragments merging into constrained regions. The forces on held grains are the loads the contacts will carry at release: tens of grain weights at θ = 20°, a few at θ = 60°.

**Open caveat: a large numerical liquid exchange at θ = 20°.** Over the 2 t_g hold the all-cell budget shows MCL +83 D², clip −57 and C1-B −26. The MCL projection injects ~41 D²/t_g into the solid rim at the contact lines, and the clip and the constraint take it back out. That is about 30× the ~1.4 D² of constrained liquid per t_g, and ~20× the exchange at θ = 60° (MCL +2.4 over 1 t_g). The pore and bridge areas stay right because the terms cancel. Whether this churn biases the interface motion or the grain forces at strong wetting is not yet known. It is to be checked against a θ = 20° pair force run with C1-B (V2w gave 60–70% of the model at A_w = 0.014). The grain forces also show brief spikes (up to ~±100 W′) near t ≈ 1.45–1.5 at θ = 20°, probably a liquid fragment pinching off or merging. To be traced in the field outputs.

**Cost:** 2.0 s/step on 40 cores with C1-B every step. s3c with `region_every = 5` should bring it to ~1.45 s/step.

## 4. Production and restart check (submitted 2026-10-02 09:50; outcome in the [S4 report](S4_PRODUCTION_INTERIM_REPORT.md))

**Restart regression: passed** (checker 503237, 2026-10-02 14:18). At t = 1, grain positions agree to 1.3×10⁻⁶ D and velocities to 1.1×10⁻⁴; the fluid liquid integral differs by 0.10% and the C_L ≥ 0.5 area by 0.05%. Locally max |ΔC_L| = 0.10, consistent with targets restarting from the current areas. P-A θ = 20° and 60° started from their V5 checkpoints right after.

Placement:
- θ = 40° runs on largemem (node103);
- θ = 75° and dry run on batch across two shared nodes, 40 ranks each. θ = 75° gives 1.45 s/step. The dry run gave 1.27 s/step after a requeue: its first placement stalled on a node shared with another user's job;
- **Recovery, 2026-10-02 13:30 PDT:** θ = 20° and 60° are now jobs 503238 and 503239, pending successful checker 503237; θ = 60° also depends on hold job 499977. Restart continuation 503234 is advancing with the light-output reader fix (binary s3d). The old held jobs and checker were replaced. The t = 1 regression is still pending; see [health/recovery details](SIMULATION_HEALTH_2026-10-02.md).

- **Restart regression** (`runs/S4_production/_restart_test`): four mobile grains (2 × 2) on the wall, θ = 40°, C1-B, released at t = 0.2. They run to t = 1 straight through, and again stopped at t = 0.6 (contacts active) then restarted. Plan §4.4 required this before any run relies on a restart.
- **P-A sweep** (`runs/S4_production`, binary s3c for running fresh starts; s3d for the repaired θ = 20°/60° continuations, t = 12): θ = 20° and 60° continue the V5 runs from their t = 2 restart files; θ = 40°, 75° and dry start at t = 0. Generator: `tools/gen_S4_production.py`.
