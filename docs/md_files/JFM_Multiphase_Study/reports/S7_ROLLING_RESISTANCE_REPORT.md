# S7 — Rolling resistance in the contact model

Study plan and roadmap: [`../WET_AGGREGATE_COLLAPSE_STUDY.md`](../WET_AGGREGATE_COLLAPSE_STUDY.md)
Previous stage: [`S5_C1B_MOVING_GRAINS_REPORT.md`](S5_C1B_MOVING_GRAINS_REPORT.md) (§8.10 shows why; §8.8 listed this as option J)

**Locations.**
- *Runs:* `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S7_rolling` (job IDs in `submitted.txt`).
- *Figures:* `analysis/figures/S7_rolling/`. *Tables:* `analysis/data/V6q_h50_summary.csv`, `V6_rolling_resistance_summary.csv`, `S7_columns_summary.csv`.
- *Scripts:* `analysis/scripts/analyze_V6_rolling.py` (tests) and `analyze_S7_columns.py` (columns). Generators `tools/gen_S7_rolling.py` (tests) and `tools/gen_S7_columns.py` (columns).
- *Binary:* `bin/parties_s3k` (= s3j + the rolling term; uncommitted, like the rest).

**Final status on 17 November 2026.** At D = 3 mm and μᵣ = 0.1, all three 20-disk columns stood through t = 12. The maximum displacement at the last observation was 8.1×10⁻⁴ D. The five follow-ups listed in §4.2 were cancelled before starting. The fixed-pair audit motivated a switch to smaller finite-gap tests. [S9 report](S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)


---

## 1. Why

Every 3 mm column of S6 starts to move by its base grains rolling on the wall without slip (S5 report §8.10).
- **20°** rolls off its base row and folds.
- **40°** stands but swings on the rolling base, and the swing grows.
- **60° and 75°** fold with their base rows rolling out.

The contact model (ACTM normal, LIN_TAN tangential) resists sliding but not rolling. LIN_TAN's `ROLLING` state only means that a contact does not slide. Real sand grains resist rolling through their shape and their pinned contact lines. So the 3 mm outcomes, including which angle stands, may belong to perfectly round disks only.

## 2. Code: `lin_tan_rolling()` (`Lagrangian/collision_models/lin_tan.c`)

**Model.** An elastic–plastic rolling spring, the rolling analogue of the LIN_TAN tangential spring (Iwashita & Oda 1998; model C of Ai et al. 2011). Planar 2D only.

```
v_r    = R_r (ω_p − ω_p2)            relative rolling velocity
ζ_r    = ζ_r,old + v_r Δt_sub         rolling displacement
F_r    = −k_t ζ_r − d_t v_r,   |F_r| ≤ μ_r F_n
torque on p: +R_r F_r        torque on p2: −R_r F_r
```

- **R_r** = R R₂/(R + R₂): R at a wall, R/2 between equal disks.
- **Stiffness and damping** are the contact's tangential ones (k_t, d_t), so the rolling stiffness is k_t R_r². No new numerical parameter.
- **At the cap** the spring is reset to the capped force, as LIN_TAN does when a contact slides.
- **A pure couple.** The two torques are equal and opposite, and no force is added.
- **F_n is the ACTM contact force.** A contact that stands open by any gap carries no rolling resistance, like friction.

**One physical parameter:** `[particle] mu_r` (default 0). The largest resisting torque is μ_r R_r F_n.

**What changed.**

| File | Change |
|---|---|
| `collision_models/lin_tan.c` | `lin_tan_rolling()`; returns at once for μ_r ≤ 0 |
| `Collision.c` | called after `lin_tan()` for grain–grain and grain–wall contacts |
| `DataTypes.h` | `params->mu_r`; `zeta_r`, `zeta_r_old` in the collision structure |
| `Lagrangian.c` | `zeta_r_old` saved with `zeta_t_old` at the start of a step |
| `ParticleOutput.c`, `ParticleInput.c` | the spring is checkpointed in the `zeta_t[2]` slot, which is always zero in planar 2D |
| `default.inp`, `Display.c` | the input and its echo |

- **The checkpoint layout is unchanged.** Old checkpoints restart with s3k and read a zero rolling spring. That is right for the hold checkpoints that seed the columns: their grains have not moved.
- **Not in 3D.** With μ_r > 0 a 3D build stops with an error.

## 3. Tests (V6): dry disks under tilted gravity

**Setup.** Dry disks in air on the bottom wall, with gravity tilted by α so the wall is an incline. 3 mm parameters (Re = 513.6, We = 1.21). The quick set `V6q_h50` halves the resolution and keeps the collision time: D/h = 50, dt = 10⁻⁴, Ndt_coll = 5. It ran on the `short` partition in 8–28 min per case. The set `V6_rolling_resistance` repeats the tests with the production numerics (D/h = 100, dt = 5×10⁻⁵, Ndt_coll = 10) and ran in batch on 11-13/14.

Figures: `analysis/figures/S7_rolling/V6q_h50_rolling.png` and `V6_rolling_resistance_rolling.png`. Left: one disk on the incline against the model (dashed). Middle: one disk below the threshold. Right: two stacked disks.

### 3.1 Results

| Test | What it checks | Model | D/h = 50 | D/h = 100 |
|---|---|---|---|---|
| A0 / A1 | s3j against s3k with μ_r = 0 | identical | `grains.dat` identical byte for byte | identical byte for byte |
| A1 | one disk, tan α = 0.2, μ_r = 0 | a = ⅔ g′ sin α = 0.1307 | 0.1278 (−2.2%) | 0.1291 (−1.2%) |
| A2 | same with μ_r = 0.1 | a = ⅔ g′ (sin α − μ_r cos α) = 0.0653 | 0.0644 (−1.5%); A2/A1 = 0.504 against 0.500 | 0.0650 (−0.6%); A2/A1 = 0.503 |
| A3 | one disk, tan α = 0.05 < μ_r | stays | travel 7×10⁻⁸ D in 1 t_g; speed ≤ 9×10⁻⁶ | travel 2×10⁻⁸ D; speed ≤ 1×10⁻⁷ |
| C1 / C2 | one disk on a fixed disk, tan α = 0.2, μ_r = 0 / 0.1 | a = ⅔ g′ (sin α − ½ μ_r cos α); ratio 0.750 | 0.1290 and 0.0968 (−1.3%, −1.2%); ratio 0.7506 | 0.1304 and 0.0976 (−0.2%, −0.4%); ratio 0.7487 |
| B2 | two stacked disks, tan α = 0.03 < μ_r/2 | stand | at rest to 10⁻⁷ D until t = 0.6, then lost to §3.3 | at rest to 4×10⁻⁷ D to t = 1 |
| B3 | two stacked disks, tan α = 0.07 > μ_r/2 | tip as a rigid pair, dω/dt = g′(4 sin α − 2 μ_r cos α)/(11R) = 0.01450 at t → 0 | 0.01431 (−1.3%) over t = 0.1–0.4; the two disks turn together to 0.4% | 0.01511 (+4.2%); together to 0.1% |
| B1 | as B2 with μ_r = 0 | falls | the top disk moves 0.013 D off the bottom one by t = 1, turning against it (ω_top/ω_bottom = −0.17) | 0.008 D off by t = 1 |
| A4 / A5 | restart at t = 0.5 with a loaded rolling spring | identical | identical to the last digit over t = 0.5–1 | not run |

g′ = 1 − ρ_air/ρ_s. Accelerations in g, speeds in √(gD).

### 3.2 Reading

- **Off means off.** μ_r = 0 gives the s3j results exactly.
- **The wall term is right.** Above the threshold the resistance removes the expected half of the acceleration, to 1% at both resolutions. Below it the disk stays, creeping 3×10⁻⁸ D per t_g at D/h = 50.
- **The grain–grain term is right,** with R_r = R/2 (C2/C1 to 0.2% at both resolutions).
- **A contact below its cap locks the relative rotation.** In B3 the stacked disks tip as one rigid body; without rolling resistance (B1) they counter-rotate.
- **The 2% deficit of A1 is not the rolling term.** A1 is s3j. The single disk without rolling resistance already accelerates 2.2% below the rigid-body value at D/h = 50, and 1.2% below at D/h = 100.
- **A restart is exact,** so the spring is checkpointed correctly.

### 3.3 Side result: a dry disk on a dry disk is unstable at rest

B2 and B3 failed on the pressure solve at t = 0.85 and 0.80, and B1 gave 77 CFL warnings from t ≈ 0.8. Two controls without tilt separate this from the rolling term.

| Control | μ_r | Bottom disk's tangential contact force | At t = 1 |
|---|---|---|---|
| D1 | 0 | grows from round-off, e-folding in 0.098 t_g | 2% of the weight; the disk has rolled 3×10⁻⁴ D |
| D2 | 0.1 | grows the same way, e-folding in 0.102 t_g | 4% of the weight; the disk is held (10⁻⁸ D) |

- **The growth is the same with and without rolling resistance,** and D1 never calls the new code. It is not caused by it.
- **It is in the fluid force on the bottom disk.** That force grows at the same rate, and the contact forces follow it. The bottom disk has two closed contacts, with the wall and with the upper disk. Marker flagging removes forcing near both closures. The observed growth does not establish its cause.
- **Tilt only seeds it.** B2 starts from tangential forces of 3% of the weight instead of round-off. It stands until t = 0.62, then tips and fails at t = 0.85. All three tilted runs go wrong at t = 0.8–0.85.
- **This is finding 11 without an impact:** dry grains in air with sub-cell gaps. It limits what the stacked tests can show, to t ≈ 0.6 here.
- **At D/h = 100 it is slower but still there.** In B2 the fluid force on the bottom disk drifts from +0.8% of the weight to −5% between t = 0.5 and t = 1. The disks stay in place (4×10⁻⁷ D), and no run of the D/h = 100 set gave a CFL warning by t = 1.
- **Open.** Whether it bears on the boxed-in-grain failures of finding 20, where one of the closing contacts was dry each time.

## 4. Columns with rolling resistance

**Runs.** The S6 columns at D = 3 mm repeated with the input unchanged except `mu_r`. Numerics as in S6: s3k, `region_gas` = 0, D/h = 100, dt = 5×10⁻⁵, held to t = 2.5, released, t = 12. Batch, 40 ranks each.

**Why μ_r = 0.1 first.**
- **What it means.** μ_r is the slope (tan α) below which a single disk will not roll: 5.7° for 0.1. DEM models of sand commonly use values of this order to stand in for grain shape; no source was checked here.
- **Against the drive of the rolling mode.** The 40° block of S6 accelerates at 0.012 g just after release and at up to 0.017 g at its turns. μ_r = 0.1 resists about 0.09 g on the block (0.875 μ_r g, from the wall and base–row-1 contacts under five and four grain weights, capillary load not counted). μ_r = 0.01 would resist 0.009 g, about the size of the drive.

### 4.1 Interim, 2026-11-15: with μ_r = 0.1 nothing moves

**Source.** `analyze_S7_columns.py` (figure `S7_columns.png`, table `S7_columns_summary.csv`). Jobs 547136–547138 started on 11-14 after five days in the queue and run at 1.35–1.44 s/step.

| Run | t reached | Largest displacement since release | Fastest grain, last t_g | Contacts | S6 run (μ_r = 0) at the same time |
|---|---|---|---|---|---|
| 20° `PB_D3mm_th020_s3k_mur010` | 5.82 (+3.3 t_g) | 8.1×10⁻⁴ D | 7×10⁻⁵ | 31/31 | block 0.030 D off and rolling at 0.05 |
| 40° `PB_D3mm_th040_s3k_mur010` | 5.81 (+3.3 t_g) | 3.2×10⁻⁴ D | 2×10⁻⁴ | 31/31 | block 0.027 D off, swinging at 0.009 |
| 60° `PB_D3mm_th060_s3k_mur010` | 5.58 (+3.1 t_g) | 5.0×10⁻⁴ D | 8×10⁻⁵ | 31/31 | fold started: 0.011 D, grains at 0.03 |

Speeds in √(gD).
- **All three columns are at rest.** Their positions have not changed in the fourth digit since t = 4 (20°) and t = 3 (40°, 60°). The residual speeds are a vibration, not a drift.
- **20° settles first.** It moves by up to 0.003 D in the first 1.5 t_g (0.007 D in S6), comes back to 0.0008 D and stops. In S6 that early motion turned into the roll-off.
- **60° has passed the point where S6 began to fold** (2.7 t_g after release), without rocking.
- **The water is held.** Liquid targets 0.999–1.000 of release; pore haze 0.06–0.09 D², as in S6.
- **Not final.** The runs reach t = 12 around 11-17. S6's 20° opened its first contact 7.2 t_g after release, so the late times matter.

**Reading, provisional.** With a sand-like rolling resistance the 3 mm columns stand at 20°, 40° and 60° alike. The non-monotonic outcome of finding 22 (only 40° stands) then belongs to perfectly round disks, and at D = 3 mm the answer for θ ≤ 60° is the same as at 1 mm: the column stands.

### 4.2 Follow-up runs queued on 2026-11-15

Decided on 11-15 (the user left the choices to this analysis). The batch queue was five days long, so they were queued before the μ_r = 0.1 runs end. The per-user limit is 320 cores, eight such runs.

| Run | Job | Question |
|---|---|---|
| `PB_D3mm_th075_s3k_mur010` | 555272 | Does 75° at 3 mm still fold? Its pull is 0.20 W′ per contact against 0.76 at 60°. If it folds, the stand/fail transition with rolling resistance lies between 60° and 75°. |
| `PB_D3mm_th020_s3k_mur001` | 555273 | μ_r = 0.01: is a marginal rolling resistance enough, or does the roll-off return? |
| `PB_D3mm_th040_s3k_mur001` | 555274 | μ_r = 0.01: does the swing return? |
| `PB_D3mm_th060_s3k_mur001` | 555275 | μ_r = 0.01: does the fold return? |
| `PA_th075_s3k_liq_mur010` | 555276 | 75° at 1 mm, never run with liquid-only C1-B (the S4 run split by pore suction under the gas constraint, then failed). μ_r = 0.1, dt = 2.5×10⁻⁵ with Ndt_coll = 20 (decision D), from the S4 run's own t = 2 checkpoint. |

- **Generator:** `tools/gen_S7_columns.py s3k <mu_r> [theta ...]`, and `--1mm` for the last one.
- **Cost:** about 3 days each at 3 mm and 6–7 days for the 1 mm run (twice the steps), once started.
- **Not queued:** a larger grain (D = 5 mm, Bo = 3.4) with μ_r = 0.1. If 75° is the only angle that fails at 3 mm, a larger Bond number is where a graded θ-dependence should reappear, since the pull per contact falls as 1/Bo. It needs its own hold test first.

**Stopping early.** `echo 1 > stop.inp` in a run folder ends that run cleanly.

### 4.3 Final columns on 17 November

Jobs 547136–547138 reached t = 12, or 9.5 gravitational times after release. The displacement below is measured at the last sample relative to release. The speed column is the maximum over all grains and the last gravitational time. Neighbour counts use the 0.005 D geometric tolerance of the original analysis. [S7 measurement table](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S7_columns_summary.csv)

| θ | Displacement / D | Peak late speed / √(gD) | Grain–grain pairs | Width / D | Height / D | Liquid target / release |
|---|---:|---:|---:|---:|---:|---:|
| 20° | 0.000807 | 0.000120 | 31 | 4.0169 | 4.9997 | 1.0002 |
| 40° | 0.000320 | 0.000176 | 31 | 4.0161 | 4.9997 | 1.0005 |
| 60° | 0.000503 | 0.000072 | 31 | 4.0163 | 4.9997 | 1.0000 |

At μᵣ = 0, the 20° and 60° columns folded and 40° retained the square arrangement. The sensitivity to rolling resistance is established for this configuration. The standing runs do not locate a critical contact angle. Jobs 555272–555276 in §4.2 were cancelled while pending after the S8 fixed-pair audit.

## 5. Open points

The 75° response at 3 mm and the μᵣ = 0.01 comparisons in the original touching geometry remain unmeasured. The cause of the dry fluid instability in §3.3 and the final dry deposit at 1 mm remain open. The finite-gap series uses a four-disk dry control and four wetting angles. [S8–S9 report](S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)
