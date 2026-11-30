# S4 — Production P-A (D = 1 mm) and the launch of P-B (D = 3 mm)

Study plan and roadmap: [`../WET_AGGREGATE_COLLAPSE_STUDY.md`](../WET_AGGREGATE_COLLAPSE_STUDY.md)
Previous stages: [`S1_VERIFICATION_REPORT.md`](S1_VERIFICATION_REPORT.md), [`S2_S3_REGIONS_AND_HOLD_REPORT.md`](S2_S3_REGIONS_AND_HOLD_REPORT.md), [`SIMULATION_HEALTH_2026-10-02.md`](SIMULATION_HEALTH_2026-10-02.md)
Runs: `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S4_production`. Figures: `analysis/figures/S4_production/`. Script: `analysis/scripts/analyze_S4_production.py`.

Status: **complete**, 2026-10-20. Every S4 run has ended.
- The static columns (θ = 20–60° at D = 1 mm) ended cleanly.
- Every wet run in which the grains moved failed on the pressure solve 1–3 t_g after the motion started: θ = 75° at D = 1 mm, twice, and all three P-B runs at D = 3 mm. Both dry runs failed too.
- §1 is the final run table. §2–§6 are the interim analysis of 2026-10-05. §7 analyses the runs that ended after it, and §8 lists the decisions they raise.
- The dry reference rerun approved under decision E was submitted on 2026-10-20.

**Interpretation updated on 17 November 2026.** The gas-area constraint produced haze before the S4 columns deformed. Use the dated runs below to diagnose that failure. S6 gives the liquid-only onset observations, and its folding runs terminate before arrest. The reanalysis also qualifies the apparent angles obtained from the earlier fixed-pair contour fits. [S5 §8](S5_C1B_MOVING_GRAINS_REPORT.md#8-the-3-mm-column-with-c1-b-on-liquid-only-2026-10-28) · [S8–S9 force audit](S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)

Setup (decisions A/B): column-20 (4 × 5 square packing), D/h = 100, A_w = 0.021 at grain–grain contacts and 0.6 × A_w at grain–wall contacts. Grains are held for t ≤ 2 with gravity on and released at t = 2. C1-B runs every 5 steps, global restoration is off, and dt = 5 × 10⁻⁵ (constant).

---

## 1. Run status (final, 2026-10-20)

| Case | Job | t reached | End | Remark |
|---|---|---|---|---|
| P-A θ = 20° | 503238 | 9.0 | stopped (decision C) | static; continues V5 from t = 2 |
| P-A θ = 40° | 502209 | 12.0 | completed | static. The t = 9 stop was never written (the watcher had ended), so it ran 2 days longer (§7.1) |
| P-A θ = 60° | 503239 | 9.0 | stopped (decision C) | static; continues V5 from t = 2 |
| P-A θ = 75° | 502210 | 2.875 | **Poisson failure** | dt = 5×10⁻⁵ |
| `PA_th075_r1` | 514334 | 3.248 | **Poisson failure** | from t = 2, dt = 2.5×10⁻⁵ (§7.3) |
| `PA_th075_d1_noC1B` | 514340 | 2.7 | completed (diagnostic) | C1-B off (§7.3) |
| P-A dry | 502211 | 5.914 | **Poisson failure** | |
| `PA_dry_r1` | 514339 | 5.917 | **Poisson failure** | from t = 5, dt = 2.5×10⁻⁵ (§7.5) |
| `PA_dry_s3e` | 529411 | — | **pending** (submitted 2026-10-20) | decision E: s3e, from t = 0 (§7.5) |
| `PB_D3mm_th020` | 514349 | 8.609 | **Poisson failure** | §7.2 |
| `PB_D3mm_th040` | 514350 | 6.656 | **Poisson failure** | §7.2 |
| `PB_D3mm_th060` | 514348 | 5.192 | **Poisson failure** | §7.2 |
| `V2t_transition` θ = 20–85° | 514343–6, 514605, 514613–5 | 1.5 | completed | §5.1, §7.4 |
| `V4i_impact` T1–T3 | 514393–5 | 1.6 | completed | §7.5 |

## 2. Results at D = 1 mm

Figures: `PA_column_history.png` (height, base width, centre-of-mass drop, kinetic energy, displacement, contacts) and `PA_snapshots.png`. All values are in units of D. W′ is one grain's net weight per span.

| Case | Time after release | Column height H | Base width B | Centre-of-mass drop | Max displacement | Kinetic energy (W′D) |
|---|---|---|---|---|---|---|
| θ = 20° | 6.9 | 5.000 | 4.02 | −0.0001 | 0.009 | 7 × 10⁻⁷ |
| θ = 40° | 5.5 | 5.000 | 4.02 | −0.0001 | 0.0004 | 1 × 10⁻⁶ |
| θ = 60° | 6.8 | 5.000 | 4.02 | −0.0001 | 0.0003 | 2 × 10⁻⁸ |
| θ = 75° | 0.87 (crash) | 5.12 | 4.55 | **+0.010** | 0.43 | 8.9 |
| dry | 3.9 (crash) | 4.64 | 6.57 | −0.42 | 1.47 | 6.8 |

**θ = 20°, 40° and 60°: the column stands.** Within 0.25 t_g of release the grains move ≤ 0.0004 D (40°, 60°). At θ = 20° the column leans by up to 0.009 D: the bottom row slides 0.39 h along the wall and rows 3–5 shift 0.9 h, then everything stops. After that, no grain moves for 5.5–6.9 t_g. The kinetic energy is the noise floor of the spurious currents (10⁻⁶–10⁻⁸ W′D), and all 31 grain–grain contacts stay closed.

**Dry: slow toppling, then collapse.** The perfect lattice with ≤ 0.01 D row shifts leaves equilibrium within one t_g. The base widens to 4.2 D at +1, 4.6 at +2 and 5.4 at +3 t_g. From +3 t_g the column falls: H drops to 4.64 and B reaches 6.6 at +3.9, when the run failed.

**θ = 75°: the column is pushed apart.** It does not fall; it rises and widens:
- the centre of mass goes **up** by 0.01 D, and the top by 0.12 D;
- the column splits horizontally between rows 2 and 3, where the contacts open to 3.4 h by +0.4 t_g and 5.4 h by +0.5;
- the capillary + IBM force on a row-3 grain is +26 to +34 W′ upward. At θ = 60° it is +4 W′.

*Revised after §5:* this is **not** pair repulsion. The 2D wedge model gives −1.3 W′ per contact at θ = 75°, but with the production numerics the code's pair force is still attractive (+1.8 W′, §5.1). The split follows the lower pores opening to the outside air while the upper pores stay sealed in suction (§5.2).

### 2.1 Reading

- **Column outcome: stands at ≤ 60°, fails at 75°.** *Revised after §5:* at 75° the failure is not a loss of pair cohesion. The code's pair pull vanishes only near 80–85°, against 71.7° in the model (θ₀ = 90° − β/2 for A_w = 0.021). The failure comes from the pores opening (§5.2). Model values:

| θ | 20° | 40° | 60° | 65° | 70° | 72° | 75° |
|---|---|---|---|---|---|---|---|
| model pull per contact, D = 1 mm (W′) | +15.2 | +10.7 | +4.3 | +2.5 | +0.6 | −0.1 | −1.3 |
| same, D = 3 mm (W′) | +1.7 | +1.2 | +0.48 | +0.28 | +0.07 | −0.02 | −0.14 |

  The code transmits only ~58% of the wedge Laplace pressure (§5.1). Its pull per contact at D = 1 mm is therefore about 7 W′ at 60° and +1.8 W′ at 75°; at D = 3 mm, about 0.7 and 0.2 W′.
- **At D = 1 mm the outcome is binary.** Every wetting case keeps a margin of ≥ 4 W′ per contact, so the columns stand without moving. The θ-dependence that the study is after (partial failure, lean, runout) needs gravity and capillarity to be of the same order. That is P-B at D = 3 mm (Bo = 1.21), where the pull per contact is 0.5–1.7 W′, the order of the ~5 W′ load on the bottom row.
- The remaining time of the θ = 20–60° runs (to t = 12) only extends a static record. Stopping them at t ≈ 9 would free three 40-core slots for P-B and the resolution check P-R. This is left to the user (§6).

### 2.2 Liquid and pores during the production runs

Pores are held by C1-B in every case. The 12 interior and 3 wall pores stay constrained: the summed gas is within 0.34% (θ = 20°), 0.22% (40°) and 0.09% (60°) of target, the worst single pore within 0.3–0.65%, and the 70 constrained liquid regions are exactly on target. The liquid split shows a θ-dependent drift that C1-B does not see:

| Case (t = 2 → end) | fluid ∫C_L | C_L ≥ 0.5 area | bulk (C_L ≥ 0.95) | interface band (0.05–0.95) | haze (C_L < 0.05) |
|---|---|---|---|---|---|
| θ = 20° (→ 8.9) | **+5.7%** | +0.5% | 0.93 → 0.84 | 0.48 → 0.58 | 0.03 → 0.08 |
| θ = 40° (→ 7.5) | +0.9% | −0.1% | 0.94 → 0.95 | 0.43 → 0.42 | 0.008 → 0.017 |
| θ = 60° (→ 8.8) | −2.6% (between t = 2 and 3 as the haze clears, then flat) | +1.1% | 0.97 → 1.03 | 0.43 → 0.36 | 0.030 → 0.006 |

At θ = 20° the sharp areas are held, but liquid moves from the bulk into a wider interface band and a localized haze. The band's integral grows by 0.10 D² over 5 t_g, so the interfaces are thickening or roughening. This is the same strong-wetting churn seen in the hold: after release the MCL projection injects ~15 D²/t_g into the solid rim, and the clip and C1-B remove ~10 and ~5 D²/t_g (41, 28 and 13 during the hold). Spurious currents follow the same order: the peak |u| in the pores at the end of the runs is 25–37 √(gD) at θ = 20°, ~27 at 40° and 11–15 at 60°. These currents are steady and the columns do not move, but at θ = 20° they also spin the fluid inside the grains (solid-body rings in `failure_velocity_maps.png`). P-R (D/h = 150) is the test of whether this matters for forces.

## 3. The two production failures

Both runs stopped with "Poisson solver did not converge": the outer pressure loop stalls (divergence stuck at 5 × 10⁻⁶ for 10 iterations) after a local velocity explosion. Figures: `failure_velocity_maps.png`, `th075_pore_onset_zoom.png`.

### 3.1 Dry, t = 5.914: a grain impact in air closes a sub-cell gap

1. **Impact.** At t ≈ 5.893 grain 12 falls onto grain 8 at 1.13 √(gD). The collision model barely acts (F_coll = 0.03, no contact registered). The **IBM force** reverses the grain instead, with a spike of 4.4 code units (~200 W′), and sends it off at (−0.6, +0.8).
2. **Second approach.** The rebound carries grain 12 towards grain 13 at a closing speed of 0.49. As the gap closes to 0.7 h, the IBM force on grain 12 grows exponentially while grain speeds stay ≈ 1: 0.1 at t = 5.899, 0.6 at 5.911, 2.2 at 5.913, and 9.8 at the last logged step.
3. **Blow-up.** The air velocity in the gap reaches 60 √(gD), the convective limit drops from 2.6 × 10⁻⁵ to 3.6 × 10⁻⁷ in 100 steps, and the pressure solve fails.

**Cause.** ACTM switches on at zero gap (`ROUGH_COLLISION` is off). The 2D lubrication force in air is 0.1–1 W′ at these speeds over the last cell (gap 0.7 h down to the roughness floor 0.15 h). Grains therefore reach sub-cell gaps at full speed, and the IBM forcing stencils of the two grains overlap. *(Corrected 2026-11-16: they do not overlap; `LAG_MARKER_FLAG` switches off the markers within 3 h of the other grain, so the gap is unforced. Roadmap finding 11.)* In water the lubrication force slows the approach, and none of the wet runs saw this. Physically a grain–grain impact in air should be handled by the contact model. Here the IBM conflict did it, which also affects how trustworthy the dry rebound statistics are (§6).

### 3.2 θ = 75°, t = 2.875: instability inside a closed pore of a separating column

- **The split.** From t ≈ 2.2 the contacts between rows 2 and 3 open: the lower pores have opened to the outside air while the pores above stay in suction (§5.2).
- **The time step.** From t = 2.384 the convective limit falls below the imposed dt. For the last 0.5 t_g the run went on at an effective CFL of 0.5–0.9 (required dt 1.0–1.6 × 10⁻⁵, imposed 5 × 10⁻⁵).
- **The pore.** The velocity explosion starts inside **one closed pore** (x = 9, y = 3; contacts around it still closed), not at a contact. At t = 2.3 the pore is quiet (gas 50 code units below the liquid, smooth menisci). By t = 2.4 the pore gas has dropped to −200, the four menisci are corrugated, and a four-lobed vortex at |u| ≈ 100 fills the pore. A second pore follows at t = 2.5. By t = 2.8, 7,700 cells exceed |u| = 20.
- **What was unchanged.** C1-B kept all 15 gas regions closed and on target to 0.5–0.8% throughout. The θ = 60° pore at the same time is quiet.

**Common factor.** Every P-A run uses dt = 5 × 10⁻⁵, about 2× the code's own capillary criterion `cfl·√((ρ1+ρ2)h³We/4π)` = 2.59 × 10⁻⁵ (`Dtime.c`, flagged in the 2026-10-02 health report). The standing columns tolerate it. The two runs that moved fast did not.

### 3.3 S2 square pore θ = 20° (C1-B), t = 3.52

Static, four fixed grains. The momentum solves jump from 5 to 50 iterations in one step, then PCG breaks down (residual 0.01–1.5 after 2 iterations). There was no velocity growth beforehand, and the pore was held to 0.17%. No production run has shown this, so it is recorded only (details in the S2/S3 report §2.2).

## 4. Recovery, diagnostics and new runs (submitted 2026-10-05 09:10–09:25)

Generators: `tools/gen_S4_recovery.py`, `tools/gen_S4_transition.py`, `tools/gen_S4_PB.py`. Binary s3d. Job IDs are in `runs/S4_production/submitted.txt`.

| Run | Job | Purpose | Setup |
|---|---|---|---|
| `PA_th075_r1` | 514334 | θ = 75° continuation | from t = 2.0 (release); **dt = 2.5 × 10⁻⁵, Ndt_coll = 20**; t = 12 (~7 days at 1.55 s/step) |
| `PA_dry_r1` | 514339 | dry continuation | from t = 5.0; same change; t = 12 (~4.4 days) |
| `PA_th075_d1_noC1B` | 514340 | does the pore instability need C1-B? | from t = 2.0 at the original dt = 5 × 10⁻⁵ with C1-B off; to t = 2.7, output every 0.02 |
| `V2t_transition/pair_Aw0021_th{060,065,070,075}_C1B` | 514343–6 | the code's zero of the pair force | touching pair, A_w = 0.021, production numerics (C1-B every 5 steps, no restoration, dt = 5 × 10⁻⁵), t = 1.5 |
| `PB_D3mm_th{020,040,060}` | 514348–50 | **P-B**, D = 3 mm | see below |
| `V4i_impact/T1–T3` | 514393–5 | who does a dry grain–grain impact in air (decision E) | 3 D × 3 D box; grain dropped 0.64 D onto a grain on the wall, 0.38 D offset (the dry run's failing impact); T1 s3d dt = 5×10⁻⁵, T2 s3d dt = 2.5×10⁻⁵, T3 s3e (`ROUGH_COLLISION` + `DRY_COLLISION`, roughness 0.02) |

**Why Ndt_coll = 20.** ACTM and LIN_TAN set the collision time to Ndt_coll · dt (× 15 with SUBSTEP). Doubling Ndt_coll at half the dt keeps the contact stiffness and damping identical to the running θ = 20–60° runs. The restarts are logged without a gap: the copied `grains.dat`, `regions.dat` and `vof_mass.dat` are cut at the checkpoint time. The adaptive time step (`constant_dt = 0`) was avoided because it can shrink dt by only 5% per step. Its branch in `Dtime.c` also has a dangling `else`, so the `max_dt` cap is skipped after a 5% reduction.

**P-B (D = 3 mm: Re = 513.6, We = 1.21).**
- **Seed.** θ = 20°, 40° and 60° start from the D = 1 mm hold states at t = 2 (V5 for 20° and 60°, `PA_th040` for 40°), which still carry `startup_flag = 1`. The hold liquid configuration does not depend on Bo: a wedge's local Bond number is ~Bo·(0.1)² ≈ 0.01, and the CH and MCL parameters depend on h only.
- **Re-equilibration.** Grains stay held until t = 2.5 so pressure and spurious currents re-equilibrate at the new Bo, then the run continues to t = 12.
- **Time step.** dt = 5 × 10⁻⁵ is below the D = 3 mm capillary criterion of 7.8 × 10⁻⁵. Ndt_coll = 10 keeps the P-A collision time in t_g units.
- **Cases dropped.** θ = 75° is repulsive at any D, and dry at D = 3 mm differs from D = 1 mm only through the air's Re.
- **Scheduling.** Each run waits on one of this study's own jobs, so it starts where cores free up without stalling the `batch` queue (sched/builtin, no backfill): θ = 60° after the diagnostic, θ = 20° after P-A θ = 20° (batch), θ = 40° after P-A θ = 60° (largemem).

At the first check (t + 6 min), both dt = 2.5 × 10⁻⁵ continuations run without timestep warnings.

## 5. Results of the diagnostics

### 5.1 Pair force across the transition, production numerics (V2t, complete 2026-10-05 11:14)

Two fixed touching disks, A_w = 0.021, C1-B every 5 steps, no restoration, dt = 5×10⁻⁵, t = 1.5. Script: `analyze_V2_bridge.py --out=V2t_transition --fig=S4_production`. Figure: `V2t_transition_force.png`; data in `analysis/data/V2t_transition_summary.csv`. Forces are attraction per contact (two wedges), in code units per span, averaged over t = 1.0–1.5. One W′ at D = 1 mm is 2.08.

| θ | Code total | Code contact-line part (F_CCF) | Code pressure part (F_IBM) | Model total | Model 2σ | Model −2σκs | Pressure transmitted | Meniscus κ (code / model) | Apparent θ |
|---|---|---|---|---|---|---|---|---|---|
| 60° | +14.2 (**drifting**: 11.5 at t = 0.1 → 14.7 at 1.5) | +17.2 | −3.1 | +9.0 | 14.9 | −5.9 | 52% | 1.14 / 1.27 | 59.1° |
| 65° | +9.22 | +14.8 | −5.6 | +5.2 | 14.9 | −9.6 | 58% | 2.02 / 2.07 | 64.5° |
| 70° | +6.60 | +14.5 | −7.9 | +1.3 | 14.9 | −13.4 | 59% | 2.86 / 2.90 | 69.5° |
| 75° | **+3.73** | +14.1 | −10.4 | **−2.7** | 14.9 | −17.5 | 59% | 3.76 / 3.74 | 74.8° |

**Reading:**
- **The code's pair force stays attractive at 75°** (+1.8 W′ at D = 1 mm), where the model is repulsive (−1.3 W′). Extrapolating 70°→75° (−0.57 per degree) puts the code's zero near 81°.
- **The shapes are right:** curvature within 2% and apparent angle within 1°.
- **The contact-line part is right:** the CCF carries the interface tension 2σ = 14.9 within 0–15%.
- **The Laplace pressure is under-transmitted.** The momentum equation receives only 55–60% of the wedge's Laplace load: CSF is off where C_S > 0.05 (S1 §4.3), and most of the wedge lies in the diffuse rim.
- **This one rule explains every pair test so far.** With F_code ≈ 2σ + 0.58·(−2σκs), the S1 V2w runs with restoration (A_w = 0.021) are predicted at 78%/86%/128% of the model at θ = 20°/40°/60°; measured: 73%/85%/121%. Below θ ≈ 52° (κ < 0) the Laplace load attracts, so the code is too weak. Above it the load repels, so the code is too attractive.
- **The force-vs-θ curve is flattened** and its zero moves from 72° (model) to ~80–85°. The cohesion contrast across the sweep is under-estimated at both ends.
- **θ = 60° is not steady:** the force climbs 2.1 per t_g while the rim liquid (C_S ≥ 0.05) drains 1.7%; θ = 65–75° are flat from t = 0.2. With restoration instead of C1-B (S1 V2w) it was 10.9 and slowly decaying.
- **Running to complete the curve:** θ = 20°, 40°, 80° and 85° (jobs 514605, 514613–5). θ = 80°/85° locate the code's zero directly. *Done: §7.4. The zero is at 81.6°, and the 58% rule fails for wetting wedges.*

### 5.2 Why the θ = 75° column split (revised)

The pair result rules out pair repulsion: in the code a θ = 75° contact still pulls by +1.8 W′. Pore gas pressure relative to the outside air (median over each pore, C_G ≥ 0.9, from the Data files):

| t | liquid | pores y ≈ 1 | pores y ≈ 2 (rows 2/3) | pores y ≈ 3 | pores y ≈ 4 |
|---|---|---|---|---|---|
| θ = 60°, 2.0–2.3 | +8 to +9 | −2 | −1 to −3 | −6 to −8 | −3 to −7 |
| θ = 75°, 2.0 | +19 | −9 | −9 to −11 | −9 to −10 | −8 to −9 |
| θ = 75°, 2.1 | +18 | −8 to −9 | **−32 to −33** | −22 to −23 | −14 to −16 |
| θ = 75°, 2.2 | +14 | (open to the outside) | **+3 to +4** (open) | −23 to −26 | −13 to −36 |
| θ = 75°, 2.3 | +3 | (open) | +2 to −24 | −35 to −64 | −11 to −34 |

After release the θ = 75° pores go into strong suction. Between t = 2.1 and 2.2 the bottom two pore rows **open to the outside air** (pressure back to ≈ 0, no longer enclosed) while the pores above stay sealed at −23 to −36. Row 3 is then pulled up by the suction of the pores above it with no balancing suction below, and it separates from row 2. The +26 to +34 W′ on row-3 grains is consistent with ~25–30 units of suction acting over the pore boundaries.

At θ = 75° the gas reaches the outside through the diffuse contact channels, as S1 saw in the pair tests with restoration (V2w: "gas invades the contact channel"). At θ = 60° the channels stay liquid-filled and the pores stay sealed at a few units of suction. **Whether opening the pores at 75° is physical is open.** The Concus–Finn argument says a θ < 90° liquid should keep filling the cusp at the contact point, in which case pores stay sealed. The channel opening is then a diffuse-contact artefact and so is the split, while a sealed incompressible pore resisting deformation is physical. The C1-B-off diagnostic (`PA_th075_d1_noC1B`) shows what the column does without the constraint.

## 6. Decisions (user, 2026-10-05) and open points

1. **Stop P-A θ = 20–60° at t = 9: yes.** `tools/stop_at_time.sh` stops each run cleanly after its t = 9.0 checkpoint. P-B θ = 20° and 40° start as P-A θ = 20° and 60° end.
2. **dt below the code's capillary criterion: yes.** dt ≤ 2.5×10⁻⁵ at D = 1 mm, with Ndt_coll·dt = 5×10⁻⁴. P-B (D = 3 mm) keeps 5×10⁻⁵, below its 7.8×10⁻⁵.
3. **Dry impacts in air: approved if `PA_dry_r1` fails at an impact.**
   - *Fix:* binary **s3e** = s3d + `ROUGH_COLLISION` + `DRY_COLLISION`, roughness = 0.02. The contact starts 1 h before touching, and the fluid force is off during collisions with St = (2/9)ρ_s g_n R Re > 5.
   - *Dry only:* St uses the liquid Re, so in wet runs `DRY_COLLISION` would also remove capillary forces at fast contacts.
   - *No restart:* touching grains would start in overlap, so the dry reference would be rerun from t = 0 with grains spaced 1 h apart.
   - *Checked now:* the `V4i_impact` tests T1–T3 decide, before `PA_dry_r1` reaches its impact (~23:00), whether dt = 2.5×10⁻⁵ alone lets the contact model do the collision. If it doesn't, the dry rebounds in `PA_dry_r1` are IBM-driven even if the run survives.
   - *Outcome (§7.5):* `PA_dry_r1` failed at t = 5.917 in the same sub-cell approach. The s3e rerun `PA_dry_s3e` was submitted on 2026-10-20.
4. **θ = 75°:** the column fails by pores opening through the diffuse contact channels, not by pair repulsion (§5.2). The code's pair force there is attractive. Until the channel behaviour is understood, θ = 75° does not measure loss of cohesion.
5. **θ = 20° interface thickening** (§2.2) and the strong-wetting MCL churn: to be checked by P-R (D/h = 150).
6. **P-B collapses may include grain–grain impacts through air.** Contacts inside liquid bridges are lubricated by water, but a fast impact at a dry contact can hit the same IBM problem as the dry run.

---

## 7. Outcome of the runs submitted on 2026-10-05 (analysed 2026-10-20)

**Sources.**
- *Figures:* `PA_column_history.png` and `PA_snapshots.png` (now with the recoveries as dashed curves), `PB_column_history.png`, `PB_snapshots.png`, and `V2t_transition_force.png` (8 angles).
- *Tables:* `analysis/data/PA_column_summary.csv`, `PB_column_summary.csv`, `V2t_transition_summary.csv`.
- *Script:* `analyze_S4_production.py` now also covers P-B (release at t = 2.5). It plots the liquid area C_L ≥ 0.5 and the fluid ∫C_L relative to release.
- *Note (2026-10-21):* `area_CL05` in `vof_mass.dat` counts every cell with C_L ≥ 0.5, including the diffuse solid rim. It is not a fluid-only area. The fluid measures are ∫C_L over C_S < 0.05 and C1-B's per-region sharp areas. In this section "liquid area" means `area_CL05`.

### 7.1 P-A at D = 1 mm: the standing columns

θ = 20° and 60° stopped at t = 9 as decided. θ = 40° ran to t = 12. The `stop_at_time.sh` watcher had ended before that run passed t = 9, so its `stop.inp` stayed 0 and the run used 40 cores for 2 more days.

The run stayed static to t = 12:
- maximum displacement 4×10⁻⁴ D;
- kinetic energy ≤ 1.4×10⁻⁶ W′D;
- all 31 contacts closed;
- liquid area (C_L ≥ 0.5, all cells) within 0.2%.

The static D = 1 mm result for θ ≤ 60° is complete: 7–10 t_g at rest.

### 7.2 P-B at D = 3 mm: graded onset, then failure

> **Superseded (2026-10-28).** With C1-B on liquid only, the θ = 60° column at D = 3 mm stands motionless where this run collapsed. The onset below follows a burst of liquid haze that C1-B's gas-pocket pass puts into the pores after the release settling; it is not a property of the column. See the [S5 report](S5_C1B_MOVING_GRAINS_REPORT.md) §8.

Times are measured from release (t = 2.5). Displacements and widths are in D. "Liquid" is the liquid area (C_L ≥ 0.5, all cells) and the fluid integral at the crash, relative to release.

| θ | First contact opens | Max displacement at +1 / +2 / +3 | Base width at crash | Crash | dt warnings from | Liquid area / integral |
|---|---|---|---|---|---|---|
| 60° | +0.4 (31 → 27 contacts) | 0.086 / 0.27 / — | 4.90 | +2.69 | +1.5 | +36% / +77% |
| 40° | +1.7 (31 → 29) | 0.001 / 0.038 / 0.18 | 4.48 | +4.16 | +3.45 | +14% / +39% |
| 20° | none (31 closed to the end) | 0.020 / 0.044 / 0.063 | 4.24 | +6.11 | +5.6 | −2% / −2% |

- **The ordering is the graded θ-dependence the study is after.**
  - 60°: the bottom rows spread outward as soon as the grains are released (base 4.02 → 4.16 → 4.52 D at +1 and +2).
  - 40°: the column holds for 1.7 t_g, then the bottom-right corner gives way.
  - 20°: the column creeps (0.065 D in 4 t_g, all contacts closed) and accelerates from +5. At 20° the wedges of each pore join into a liquid ring (S2/S3 report).
- **The pair force does not explain the 20°/40° contrast.** The code's pull per contact at D = 3 mm (§7.4) is 0.96 W′ at 20°, 0.98 at 40° and 0.75 at 60°. With equal pulls at 20° and 40°, the difference must come from the ring structure at 20°.
- **No run reaches a final state.** 60° and 40° crash 2.3–2.5 t_g after their first contact opens; 20° crashes 1.1 t_g after its acceleration at +5, with the base still widening.

### 7.3 Why every deforming wet run fails

All five wet runs that moved end the same way: θ = 75° at D = 1 mm twice, and the three P-B runs.
- The stable time step falls below dt.
- The run continues for 0.5–1.7 t_g at an effective CFL above the limit.
- The stable step then drops to ~10⁻⁷ within a few steps, and the pressure solve fails.

The sequence leading there:

1. **Liquid droplets nucleate in the pores of the deforming rows.**
   - P-B 60°: liquid bodies with < 20 cells go from 0 (t = 2.8) to 127 (t = 4.0).
   - P-B 40°: from 22 to 71.
   - The static P-A 60° column keeps exactly its 70 liquid bodies to t = 9.
   - They show as speckled pores in `PB_snapshots.png`.
2. **C1-B adopts them into its targets.** Bodies under `region_min_cells` = 20 are free (target = area), and a region without ancestors is born with its current area as target. So liquid joins the constrained targets as droplets grow or merge past 20 cells.
   - P-B 60°: the summed liquid target rises from 1.397 to 2.275 D² (+63%) while every region stays within 8×10⁻⁴ of its target. The liquid area (C_L ≥ 0.5, all cells) grows 36% and the fluid integral 77%.
   - P-B 40°: area +14%, integral +39%.
   - The water content of a deforming column is therefore not fixed.
3. **The velocity blows up in the gas of these pores.** One output before each P-B crash, the fastest cells lie in enclosed gas (C_G ≈ 1) at 20–55 √(gD). The gas pockets multiply too (60°: 15 → 62).

**Halving dt does not help.** `PA_th075_r1` (dt = 2.5×10⁻⁵):
- split exactly like the original (31 → 22 contacts by +0.5);
- started its warnings at t = 2.393 (original: 2.384);
- crashed at t = 3.248 instead of 2.875.

**Without C1-B** (`PA_th075_d1_noC1B`, t = 2.0–2.7, dt = 5×10⁻⁵):
- no droplets form (70 bodies throughout);
- the peak fluid speed stays ≤ 14 √(gD), against 120 with C1-B at t = 2.5;
- the column does not split (31 contacts closed, base 4.08 D).

Instead the bridges drain. The liquid area (C_L ≥ 0.5, all cells) falls 19% and the fluid integral 24% in 0.7 t_g: the plan's §6.3 bias at full strength. With C1-B, over the same window, they rise 5% and 25%.

**Reading.**
- **The present method holds a static wet column but cannot follow a deforming one at fixed water content.** With C1-B the liquid grows and the run blows up; without it the liquid drains.
- **Mechanism not identified.** Droplets appear only with C1-B on, so the constraint may contribute to their nucleation. But C1-B corrects interface bands only, and its net rate at P-B 60° (±0.1–0.3 D²/t_g) is small next to the MCL injection (+3 to +6) and the clip (−3 to −6). The C1-B-off column also moved less, so the comparison is not clean.
- **Likely source of the extra liquid:** the MCL projection's exchange with the solid rim of moving grains (roadmap finding 2).

### 7.4 Pair force, complete curve (V2t, 8 angles)

Touching pair, A_w = 0.021, production numerics (C1-B every 5 steps), averaged over t = 1.0–1.5. Forces are in code units per span (one W′ at D = 1 mm = 2.08; divide by 9 for D = 3 mm).

| θ | Code total | F_CCF | F_IBM | Model total | Laplace load transmitted | κ code / model | Apparent θ |
|---|---|---|---|---|---|---|---|
| 20° | +17.96 | 14.32 | +3.64 | +31.62 | 22% | −4.49 / −3.75 | 5.5° (one wedge; other fit failed) |
| 40° | +18.46 | 15.93 | +2.54 | +22.39 | 34% | −2.26, −2.46 / −1.65 | 35.2°, 33.6° |
| 60° | +14.15 | 17.20 | −3.04 | +9.01 | 52% | 1.14 / 1.27 | 59.1° |
| 65° | +9.22 | 14.83 | −5.60 | +5.22 | 58% | 2.02 / 2.07 | 64.5° |
| 70° | +6.59 | 14.51 | −7.92 | +1.31 | 58% | 2.86 / 2.90 | 69.5° |
| 75° | +3.73 | 14.12 | −10.39 | −2.68 | 59% | 3.76 / 3.74 | 74.8° |
| 80° | +0.87 | 13.61 | −12.75 | −6.73 | 59% | 4.66 / 4.58 | 80.0° |
| 85° | −1.86 | 13.07 | −14.93 | −10.80 | 58% | 5.51 / 5.42 | 84.9° |

- **The code's zero of cohesion is at θ ≈ 81.6°** (linear between 80° and 85°), against 71.7° in the model.
- **For θ ≥ 60° (κ > 0) §5.1 holds.** The shapes match (κ within 2%, θ within 1°), the CCF carries 2σ = 14.9 within 16%, and 52–59% of the Laplace load is transmitted.
- **For wetting wedges (κ < 0) the 58% rule breaks.**
  - At 20° and 40° only 22% and 34% of the Laplace load reaches the grains.
  - The menisci are 20–50% more curved than the model, and the apparent angle is 5–15° below the imposed one.
  - The code's pull is flat between 20° and 40° (8.6 and 8.9 W′ at D = 1 mm), where the model's drops by 30%.
  - Across 20–60° the model's cohesion falls by 3.5×, the code's by 1.3×.
- **C1-B and global restoration differ for wetting wedges.** With restoration (S1 V2w), the same pairs gave 73% and 85% of the model at 20° and 40°. With C1-B they give 57% and 82%.

### 7.5 Dry impacts and the dry reference

**V4i T1–T3: the failing impact replayed in a 3 D × 3 D box.** In all three the contact model does the collision, not the IBM.

| | T1 (s3d, dt = 5×10⁻⁵) | T2 (s3d, dt = 2.5×10⁻⁵) | T3 (s3e, dt = 2.5×10⁻⁵) |
|---|---|---|---|
| Peak force, contact / IBM (W′) | 3,750 / 350 | 3,660 / 450 | 3,680 / 450 |
| Impulse, contact / IBM | 0.038 / 0.012 | 0.039 / 0.012 | 0.040 / 0.012 |
| Minimum gap | −0.02 h | −0.02 h | +0.98 h |
| Rebound speed (√(gD)) | 0.57 | 0.54 | 0.51 |

The momentum at impact is 0.023 in every case.

- **The contact force acts for 7.5×10⁻⁴ t_g at both dt**, i.e. 15 and 30 steps. The Ndt_coll scaling therefore keeps the collision time, as intended.
- **An isolated impact needs neither s3e nor a smaller dt.**
- **§3.1's "F_coll = 0.03, no contact registered" may be a logging artefact.** The production `grains.dat` is written every 20 steps, so it samples a collision at most once and can miss its peak.

**The dry failure is the approach after the impact.** `PA_dry_r1` failed at t = 5.917, against 5.914 at twice the dt, in the same sequence as §3.1 step 2:
- grain 12 moves at ~1 √(gD) towards a neighbour;
- its IBM force grows from 37 to 185 W′ in 0.005 t_g, then to 1,240 W′;
- no contact force acts until the last logged step.

This sub-cell approach is what s3e's contact start at 1 h prevents.

**Decision E applied.** `PA_dry_s3e` was submitted on 2026-10-20 (job 529411, `tools/gen_S4_dry_s3e.py`):
- binary s3e, roughness 0.02;
- every grain–grain and grain–wall surface gap 1 h at t = 0, with the same row-shift seed;
- otherwise as `PA_dry_r1` (dt = 2.5×10⁻⁵, Ndt_coll = 20, hold to t = 2, t = 12).

It is pending in `batch`. The head job there is another user's 32-core job waiting for a free node, and about 800 cores of higher-priority jobs are eligible, so the start may take days (§8 G).

## 8. Decisions needed (2026-10-20)

**F. How to follow a deforming wet column.** This is the core of the study: it covers P-B, θ = 75° and any collapse. Options:
- (i) **Fix C1-B for moving grains, then rerun P-B.** First reproduce the droplet nucleation on a small case: the S2 square pore with one grain pulled out at a prescribed speed, C1-B on and off, to find the source. Then conserve the liquid budget across births: debit newborn liquid regions from the families they overlap, or fold droplets below `region_min_cells` inside a gas pocket back into the pocket. Days of code and a few small runs, then P-B again (~3 days per run to t = 12).
- (ii) **Reframe as a stability study.** Measure "stands / fails" and the onset time against θ and Bo, using only data from before the liquid budget departs. Existing data: stands at D = 1 mm for θ ≤ 60°; at D = 3 mm onset at 60° < 40° < 20°. Add D = 2 mm (Bo = 0.54) to bracket the transition. This works with the present code but gives up the collapse dynamics and runout.
- (iii) **Run without C1-B after onset.** The liquid drains (−19% in 0.7 t_g at 75°). Not recommended.

  Recommendation: (i) first, keeping (ii) as the fallback.

**G. Queue for `PA_dry_s3e`.**
- Leave it pending in `batch`, where it blocks no one but may wait days.
- Or move it to `largemem` with fewer ranks (24 free cores on node103/105 now). That rank count is untested and ~1.6× slower; 40 ranks need ~8 days to t = 12.

**H. Open: wetting-wedge pull (§7.4).** The code's cohesion is nearly flat from 20° to 40° and compressed 2.7× across 20–60°. Any θ trend measured with this code is therefore weaker than the physical one. The cause is the known CSF cutoff in the diffuse rim (C7; raising the cutoff was destructive). Either state it as a limitation in the paper or revisit C7.
