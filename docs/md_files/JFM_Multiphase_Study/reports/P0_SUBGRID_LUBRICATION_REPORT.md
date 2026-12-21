# Phase 0: subgrid lubrication across the contact gap (design, code, tests)

Plan: [JFM_PAPER_STUDY_PLAN.md](../JFM_PAPER_STUDY_PLAN.md) §1.5, §2.4, §5 (Phase 0). Started 6 December 2026.

Runs: `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/Phase0/<test>/<case>` (generator `tools/Phase0/gen_phase0.py`, job IDs in `runs/Phase0/submitted.txt`).
Analysis: `analysis/Phase0/<test>/`, shared modules in `analysis/Phase0/lib/`.

> **21 December 2026: this report describes p0a and p0b. The paper binary is `p1`** ([plan §1.1](../JFM_PAPER_STUDY_PLAN.md)). In `p1`, `lub_in_contact` no longer exists, `lub_subgrid_tangential` defaults to 0, and a fast contact removes the fluid force for one collision time only (`dry_contact_time`).

## 1. Code (binary `parties_p0a`)

`bin/parties_p0a` = commit `7f3014f0` (= `c2d2b282` + the rim switch of s3w, commit `a21afe7e`) + the diff in `bin/parties_p0a.diff`:

| Input | Default | Meaning |
|---|---|---|
| `[particle] lub_subgrid` | 0 | 1: subgrid lubrication across `contact_gap`. Replaces the `lub_range` branch, which never acts once the gap is 0.05 D. Needs `contact_gap > 0`; planar 2D only. |
| `[particle] lub_subgrid_range` | 0.1 | s_act (length, D units): acts while s = gap − g_c < s_act |
| `[particle] lub_resolved_fraction` | 1.0 | α: share of the analytical force at the real gap the grid resolves (set by T1) |
| `[particle] lub_in_contact` | 0 | 1: keep the force during contact, film held at δ_r |
| `[particle] lub_subgrid_tangential` | 1 | 2D Couette tangential correction too (only with `lub_subgrid = 1`) |
| `[flow] startup_hold` | 0 | time-based STARTUP: velocity zero until this time, then `startup_velocity` (lets a bridge relax before a prescribed pull) |

Force (code units, per slab), with s = gap − g_c, film h_f = max(s,0) + δ_r, real gap g = max(s,0) + g_c, δ_r = `roughness`·R:

- normal: F = −3√2π (μ/Re) R_eff^{3/2} [φ(s) − φ(s_act)] · slab · g_n, φ(s) = h_f^{−3/2} − α g^{−3/2};
- tangential: F = −√2π (μ/Re) R_eff^{1/2} [χ(s) − χ(s_act)] · slab · g_t,cp, χ(s) = h_f^{−1/2} − α g^{−1/2};
- μ is the local mixture viscosity at the contact point (the existing 3×3 sample). The force acts on approach and on separation.

All switches off: same code path as s3w. T4 checks this bitwise.

## 2. Design points (plan §1.5) as settled for p0a

| Point | Choice | Why |
|---|---|---|
| s_act and continuity | s_act = 0.1 D (two contact gaps); φ(s_act) is subtracted, so the force starts at zero | φ decreases monotonically. Cutting it at 0.1 D loses 4% of the rough-grain impulse (table in §3). |
| Resolved part | α = 1 until T1 measures the resolved fraction against δ and h | The input exists, so T1 can set it without code changes. |
| Force during contact | off (`lub_in_contact = 0`) | ACTM already imposes e_dry over T_c = N_dt_coll·dt. The closed form treats the contact as instantaneous, and Biegert et al. (2017) found that keeping the force over-damps. One T2 run has it on. |
| Sub-stepping | evaluated in each of the 15 particle sub-steps, like the contact force | Explicit and stable: c·dt/m ≈ 0.003 at 3 mm and 0.014 at 1 mm, at film δ_r and dt = 5×10⁻⁵ |

## 3. Closed-form targets (`analysis/Phase0/lib/lub_theory.py`)

In 2D the squeeze impulse ∫F dt = k ∫ d^{−3/2} dd does not depend on the speed. An approach from gap d₀ therefore loses Δv = J/m, and e_eff = e_d − (1 + e_d)(J/m)/v₀. Release gap d₀ = 0.25 D, e_d = 0.9, m = ρ_s π R²:

| Floor impact, v₀ (St) | 0.1 (15) | 0.3 (45) | 0.6 (91) | 1.0 (152) | 1.3 (197) |
|---|---|---|---|---|---|
| Rough grains (film to δ_r) | 0 | 0 | 0.24 | 0.51 | 0.60 |
| p0a model as designed | 0 | 0 | 0.27 | 0.52 | 0.61 |
| Resolved only (switch off) | 0.49 | 0.76 | 0.83 | 0.86 | 0.87 |

Impulse Δv: 0.208 (rough) / 0.199 (model) / 0.022 (off) on the floor, and 0.073 / 0.070 / 0.008 against a fixed disk (R_eff = R/2). Without the subgrid model the grid gives about 10% of the lubrication impulse.

## 4. Tests submitted on 6 December (34 jobs; binary p0a unless stated)

"Liquid" means a dry domain whose gas has the liquid's density and viscosity (ρ₂ = μ₂ = 1). That gives one phase with no clip/MCL cycle.

| Test | Cases | Purpose / pass criterion |
|---|---|---|
| T1 resolved squeeze | `sq_h{100,150,200}`: disk driven at v = 0.04 toward a fixed disk, gap 0.25 → 0.05 D, liquid, dt 5×10⁻⁵; `*_ref`: the same disk alone (outer drag) | Resolved force minus reference against 3√2π μ v (R_eff/δ)^{3/2} for δ ≤ 0.2 D. It sets α. |
| T2 wet impact | `w{01,03,06,10,13}_{on,off}` floor, liquid; `w{03,06,10}_on_h150`; `p{03,06,10}_on` against a fixed disk; `w06_on_inc` (`lub_in_contact = 1`); `b60_{on,off}` settling through a 60° wall bridge under gravity | e_eff against §3; grid independence between D/h 100 and 150 |
| T3 opening contact | `o60_v{00,05,20,50}`: bridged pair at 60°, held to t = 0.5 at gap 0.05 D, then pulled apart at v = 0, 0.05, 0.2, 0.5 | Viscous resistance above the static bridge force (v = 0 control and wedge model at the current gap) |
| T4 regression | `pair75_{off,on}` (c075_ctl to t = 0.1, `short`); `drop_s3w_off`, `drop_p0a_{off,on}` (S10 dry drop to t = 1.5) | Off is bitwise equal to s3w. On: the fixed pair is bitwise equal, and the dry drop is unchanged within the 55× weaker gas viscosity. |

## 5. Other Phase 0 items

- **`wedge_theory.beta_for_area` at 30°: fixed.** The bracket end β = 60° is where θ + β = 90°: the meniscus is flat and κ = 0, and the arc formulas divided by zero. The flat case is now handled; the area is continuous across it. With gap 0.05 D and 0.021 D² per half-bridge, 30° gives β = 30.6° and F/σ = 2.19, between 25° (2.32) and 35° (2.05).
- **Pair force output: `output_time_interval = 0.05`.** `grains.dat` logs mobile grains only, so a fixed disk's force is in `Particle_N.h5` at output times. At D/h = 100 a `Data_N.h5` is 8.7 MB, so 31 outputs to t = 1.5 cost ~270 MB per pair.
- **Shared provenance check: `analysis/Phase0/lib/provenance.py`.** Checks the binary md5 against `bin/` and allows input differences only in the grid keys plus a script's swept keys. It reproduces the S13 same-code set and rejects a wrong binary or an extra input (e.g. `Pe_CH`).
- **Static model of the four-disk stack (plan §3.2): first version** (`analysis/Phase0/static_model/static_model.py`).
  - **Method.** A linear program on the S11 stack: 6 contacts (2 floor, 2 lateral, 2 vertical), each with a normal force N ≥ 0, Coulomb friction |T| ≤ μ_s N and rolling |M| ≤ μ_r R_r N, as in LIN_TAN. The capillary force acts along each contact normal: the pair bridge from `wedge_theory` (gap 0.05 D, 0.021 D²); the floor bridge as half of its mirror image (the floor is a neutral 90° wall). The LP gives the smallest capillary multiplier λ for which some contact-force set balances every disk. The stack can stand if λ ≤ 1.
  - **Result.** The dry stack cannot stand, as in S9/S11. With μ_s = 0.8 and μ_r = 0.1, standing needs F_cap/W′ ≥ 0.112. That gives θ_c = 79.4° at 3 mm and 81.9° at 1 mm. Near the 1 mm value the pair force changes sign (82°), so θ_c(1 mm) is set by the zero of the force, not by the weight. The limits reached at θ_c are rolling at almost every contact plus sliding at the lateral top contact (2–3): rolling failure, as observed since S6.
  - **Against the simulations.** At 3 mm the stack folds at 75° (S11), where F_cap/W′ = 0.29, about 2.6× the static minimum (λ = 0.39 at 75°). The static bound is therefore 4–9° too permissive.
  - **Sensitivity.** The required cohesion depends strongly on friction: F_cap/W′ = 0.112 (μ_r 0.1), 0.153 (μ_r 0.05), 0.199 (μ_r 0) at μ_s = 0.8; 0.306 at μ_s = 0.5, μ_r = 0.
  - **Reading.** The LP picks the most favourable force distribution of a statically indeterminate stack (18 unknowns, 12 equations). The elastic contacts and the release from the hold need not reach it. The dry DEM below tests whether the release dynamics explain the gap: they do, through kinetic friction.
- **Dry DEM of the four-disk stack, no CFD** (`analysis/Phase0/dem_four_disk/dem_four_disk.py`, figure `dem_four_disk.pdf`).
  - **Method.** The S11 stack released from rest, with the code's contact laws copied from `actm.c` and `lin_tan.c`: ACTM normal force set at contact opening, LIN_TAN tangential spring with μ_s = 0.8 while sticking and μ_k = 0.15 once sliding, rolling spring capped at μ_r = 0.1, 15 sub-steps per dt = 5·10⁻⁵. Capillary bridges at the 6 initial contacts only, F(gap) from `wedge_theory` at constant area, the same pair and floor laws as the static model, broken beyond 0.3 D. Run to t = 10 t_g; a disk moving more than 0.2 D counts as a fold. 97 runs, 5 min on 16 cores.
  - **Result: the DEM reproduces the S11 fold.** At 3 mm the stack stands up to 70° and folds from 70.5°; 70° still stands at t = 30. S11 folds between 70 and 75°. At 1 mm it stands up to 80° and folds from 81°, against a static bound of 81.9°.
  - **Cause of the 9° gap at 3 mm: kinetic friction.** With μ_k = μ_s the DEM stands up to 77.5° and folds at 80°, matching the static bound of 79.4°. Without it, a contact that slips during the release transient switches to μ_k = 0.15 and does not stick again: the stack needs about 9° more cohesion than its best static force distribution. The rupture distance plays no role (0.15 D gives the same result). μ_r = 0.05 moves the fold to 62.5–65°.
  - **Consequence for the paper.** The fold angle of the stack is set by the bridge force, μ_r **and** μ_s/μ_k, the friction drop of LIN_TAN. A CFD-free model predicts it within the S11 bracket, so G2 can be designed with this DEM (cheap sweeps) and checked with a few CFD runs. The friction values must be stated and justified in the paper, or varied.
  - **Not in the model:** air drag and lubrication (the CFD stack is quasi-static until it folds), bridges forming at new contacts, the error of the CFD bridge force, contact-angle hysteresis, the state of the contacts at the end of the S11 hold.
- **Analysis scripts, tested on the partial data:** `analysis/Phase0/T1_squeeze/T1_squeeze.py`, `T2_impact/T2_impact.py`, `T3_opening/T3_opening.py` and `T4_regression/T4_regression.py`. Each first runs the provenance check, then writes a CSV and a figure (T4 writes `T4_regression.txt`).
- **Note on T3.** The constant-area circular-arc bridge has no rupture: its neck thins (2y_n = 0.03 D at gap 0.6 D) and F → 2σ. The rupture distance in T3 comes from the diffuse neck pinching at a few Cn, the grid-dependent limit of plan §7.

## 6. Status

6 December, 12:33: 33 of 34 jobs running (`w13_on` pending on the 320-core cap); prescribed motions verified in `grains.dat` at start.

6 December, about 13:00: **T4 fixed pairs pass.** With the switch off and on, `Data_1.h5` and `Particle_1.h5` at t = 0.1 are bitwise equal to s3w's `c075_ctl`, and so are all 101 lines of `vof_mass.dat`. The D9 premise holds: fixed pairs are identical on s3w and on p0a. The dry drop with the switch off is bitwise equal to s3w so far (t ≈ 0.15). Every other run is projected to end within its wall limit (T1 at D/h 200 and `w03_on_h150` in ~28 h). `w13_on` waits on the 320-core cap.

6 December, afternoon: **dry DEM of the stack done** (§5): it reproduces the S11 fold (70–70.5° at 3 mm), and kinetic friction (μ_k = 0.15) explains the 9° gap to the static bound. **Figures moved to a JFM style** (`/bigscratch/mjalabert314/jfm_style.py`): designed at the printed width, 8–9 pt Times, lines ≥ 0.5 pt, vector PDF with editable text. Multi-panel figures carry (a), (b) and are also saved one file per panel (`<fig>_panels/<fig>_a.pdf`) for production.

7 December, 10:00: **32 of 34 runs done** (`o60_v05` at t = 5.8 of 9.5, ETA ~35 h of its 36 h limit; `sq_h200` at t = 3.2 of 5, ETA ~34 h). Script fixes: T4 called the rebound tool with `-I`, which hides its sibling imports; T2's `done` test missed the last output step, and `e_eff` (speed back at the release gap) cannot be measured in liquid, where no disk gets back there: replaced by `e_peak` = peak rebound speed / v0.
- **T4 passes.** Drop with the switch off: all 30 002 lines of `grains.dat` and every `Data_N.h5` bitwise equal to s3w; fall −0.99839, rebound 0.8974. Switch on: identical to t = 1.1842, where the surface gap is 0.1500 = g_c + s_act; rebound 0.8942 (gate 0.85–0.92).
- **T1.** The logged subgrid force matches its formula (max rel. error 10⁻³). The resolved squeeze force is above the leading-order 2D theory and converges with the grid: α = 1.41 / 1.30 at gap 0.0525 (D/h 100 / 150); 1.20 / 1.17 / 1.15 at gap 0.1275 (D/h 100 / 150 / 200). The excess changes the total impulse below s_act by < 3 %, so α = 1 is kept.
- **T2, approach.** The subgrid impulse to contact, integrated from `grains.dat`, is 0.990–1.015 × the closed form at all speeds. Its effect on the speed is speed-independent, as 2D theory says (v_c off − on = 0.103–0.106 at v0 = 0.3–1.3), but only 0.59 × J/m: in liquid the disk carries added mass (m_eff = 1.69 m, C_a ≈ 1.8 near the wall), which the closed form omits. With the model, v_c at D/h 100 and 150 agree to 0.001 (0.150/0.149, 0.424/0.424, 0.794/0.795). `w01_on` stops before contact (s_min = +0.0006), as the closed form predicts. `lub_in_contact = 1` changes nothing (`w06_on_inc`).
- **T2, rebound: depends on the grid.** The disk leaves the contact at 0.42–0.51 v_c at D/h 100, with or without the model (`w06_off` 0.44, `w10_off` 0.51), and at 0.62 v_c at D/h 150 (dry e_d = 0.9). Peak rebound e_peak = 0.38 → 0.46 (w06_on → h150), 0.43 → 0.51 (w10). The contact spans Ndt_coll = 10 fluid steps at D/h 100 and 20 at D/h 150 (same Tc), so the time resolution of the fluid–contact coupling is the first suspect. Not yet separated from the subgrid model: no `off` run at D/h 150.
- **T3** (without `o60_v05` complete). Held force F/σ = 2.43 against 2.16 for the wedge model (+12 %, the known CFD bridge excess). The bridge pinches off at gap 0.447 D (v = 0.2) and 0.498 D (v = 0.5; the run ends during the fall); `o60_v05` has not got there yet. (Corrected 7 December: the first version of the script missed both and this entry said “no rupture”.) The force ripples with a wavelength of one cell (0.010–0.011 D, rms 0.02–0.04 σ): the IBM crossing cells; bins of one cell remove it. The speed-dependent part F(v) − F(0.05) is 0.04–0.10 σ at v = 0.2 and 0.2–0.33 σ at v = 0.5, i.e. 3 × the gap-lubrication theory near contact and ~20 × at 0.3 D; per unit speed difference both speeds collapse on ≈ 0.6 σ, nearly flat in gap (linear in v): the opening resistance comes from the bridge (meniscus, contact lines), not from the film in the gap, and is at most ~10 % of the static force at v = 0.5.

7 December, 11:00: **figures redrawn** around what each test must show. T1: α(δ) per grid and α against h/D at fixed gaps. T2: (a) speed lost on the approach, (b) the model impulse against the closed form and the part the disk keeps (Δv_c off − on), (c) the speed leaving the contact against e_d; every series in one legend. T3: binned force over the raw trace with the pinch-off marked, and the speed-dependent force per unit speed difference against film lubrication. Panel labels now sit above the axes (`jfm_style.panel_labels`).

7 December, 10:31: **two rebound runs submitted** (user's go; batch, `short` is capped at 2 h): `w06_off_h150` (575725, model off at D/h 150: is the rebound grid-dependent without the model?) and `w06_on_dt25` (575726, D/h 100 with dt/2 and Ndt_coll 20: same Tc, 20 fluid steps per contact as at D/h 150: is it the time resolution of the contact?). Both differ from `w06_on` only in those keys; binary md5 = p0a. `T2_impact.py` plots them as their own series.

7 December, 11:30: **videos** for presentations (`analysis/Phase0/make_videos.py`, list in `analysis/Phase0/README.md`): T3 opening at v = 0.2 and 0.5, b60 settling on vs off, four-disk DEM 70° vs 72.5°. The b60 video shows the model's effect plainly: off, the disk bounces four times on the floor; on, once (to gap 0.063) and then rests.

7 December, 22:45: **rebound runs past the impact** (`w06_off_h150` at t = 0.78, `w06_on_dt25` at t = 0.87 of 2; contact at t ≈ 0.687). Exit speed / contact speed, from `T2_impact.measure` (in brackets, both speeds interpolated at s = 0):

| run | D/h | dt | Ndt_coll | model | v_exit / v_c |
|---|---|---|---|---|---|
| `w06_on` | 100 | 5e-5 | 10 | on | 0.42 (0.51) |
| `w06_off` | 100 | 5e-5 | 10 | off | 0.44 (0.47) |
| `w06_on_dt25` | 100 | 2.5e-5 | 20 | on | 0.71 (0.74) |
| `w06_on_h150` | 150 | 2.5e-5 | 20 | on | 0.62 (0.66) |
| `w06_off_h150` | 150 | 2.5e-5 | 20 | off | 0.62 (0.63) |

- **The subgrid model is not the cause.** On and off agree at each resolution.
- **The time step is.** Halving dt at D/h 100 (Tc fixed, 20 fluid steps per contact) raises the ratio from ≈ 0.45 to ≈ 0.72; the finer grid at the same dt lowers it a little (0.62–0.66).
- **Not converged in dt.** A run at dt = 1.25e-5 (Ndt_coll 40) would show whether it levels off.
- **`grains.dat` is too coarse to resolve the contact.** It is written every 5 steps, so the contact spans only 2–4 lines; the bracketed values show the sensitivity.
- **This is a property of the base ACTM contact in liquid**, not of Phase 0. It matters for the wet-aggregate runs, which use dt = 5e-5 at D/h 100.

7 December, 22:47: **`w06_on_dt125` submitted** (user's go; 576437, batch, 2.5 d limit). It is `w06_on` with dt/4 (1.25e-5) and Ndt_coll 40: same Tc, 40 fluid steps per contact. Does v_exit/v_c level off? `grain_log = 1`, so the contact spans ~40 lines of `grains.dat`. The inputs differ from `w06_on` only in dt, Ndt_coll and grain_log; binary md5 = p0a. Expected ~30 h of run time (`w06_on_dt25` needs ~15 h).

8 December, 10:45: **all runs done except `w06_on_dt125`** (t = 0.66, impact at 0.687). T1–T3 scripts rerun on the full data.
- **T1, D/h 200 added.** α at gap 0.0525 = 1.41 / 1.30 / 1.25 (D/h 100 / 150 / 200), and 1.20 / 1.17 / 1.15 at 0.1275. Extrapolated to h → 0 it is 1.07–1.18, so the resolved force stays 10–20 % above the 2D leading-order theory: a converged excess, not grid error. α = 1 is kept (impulse below s_act changes < 3 %).
- **T2.** `w06_off_h150` and `w06_on_dt25` added to panel (c) (see 22:45 entry).
- **T3, `o60_v05` added.** Pinch-off gap 0.421 / 0.447 / 0.498 D at v = 0.05 / 0.2 / 0.5: rupture moves out with speed. Panel (b) now stops one cell before the earlier pinch-off of the two runs it differences (it showed spurious points past the v = 0.05 rupture).

8 December, 11:10: **more videos** (`make_videos.py squeeze impact opening`): `opening_v005`, `T1_squeeze/videos/squeeze_resolved_force.mp4`, `T2_impact/videos/impact_w06_time_step.mp4` and `impact_speeds_on_vs_off.mp4`. The T1 and T2 floor runs are single-phase liquid with 10–20 field outputs, so these videos draw the disks from `grains.dat` (25 fps).

8 December, 11:10: **Biegert et al. (2017, JCP 340, 105) on the contact in liquid** (`docs/papers/2017_JCP_Biegert_Vowinckel_Meiburg.pdf`). They give no fluid time step for a correct bounce. Their recipe:
- **Contact duration:** T_c = 10 Δt (after Kempe & Fröhlich).
- **Contact integration:** a predictor–corrector scheme. Forward Euler at T_c = 10 Δt overshoots u_out by 12 %; the predictor–corrector error is 0.17 %.
- **Particle substeps:** 15 per fluid step, so the contact gets 150 steps; the hydrodynamic force is frozen over the substeps.
- **Fluid forces off during contact above St_crit = 5** (§4.5, §5): with them on ("wet" contact) the rebound is over-damped (their figure 8).
- **Their Gondret runs:** 19 cells per D, Δt = 2.5e-4 s and 8.9e-5 s, CFL 0.5.

In p0a, `SUBSTEP` is defined (actm.c multiplies T_c by 15 inside the dt/15 substeps, so the contact still lasts Ndt_coll fluid steps). `DRY_COLLISION` (Boundary.h:330, "turn off fluid forces for large St collisions", `Collision_above_critical`) is **#undef**. So our contacts are "wet", the case Biegert et al. show over-damps, and the over-damping depends on the fluid steps per contact. This is the likely cause of v_exit/v_c = 0.45–0.72 against e_d = 0.9. Test to propose: `w06_on` with `DRY_COLLISION` defined (new binary), at dt and dt/2.

8 December, 11:25: **p0b built and two runs submitted** (user's go). p0b = p0a + `#define DRY_COLLISION`, nothing else: the `.diff` files differ only in that line of Boundary.h, and the source tree is restored to p0a (diff md5 999eba55). With the flag on, the whole force on the particle is zeroed while a contact has St > 5: resolved fluid force, capillary force (F_CCF) and the rigid-body term. That does not matter for these liquid runs, but it does for bridged contacts and must be checked before any aggregate use.
- `w06_on_dry` (576838): dt 5e-5, Ndt_coll 10.
- `w06_on_dry_dt25` (576839): dt 2.5e-5, Ndt_coll 20.
- Both use `grain_log 1`; otherwise the inputs equal `w06_on`. `T2_impact.py` accepts p0b and plots them as their own series.

8 December, 11:25: **correction to the 10:45 T1 entry.** "A converged excess, not grid error" overstates it:
- At every grid, α rises as the gap closes (≈ 1.0 at δ = 0.2 D up to 1.25–1.41 at 0.0525 D), and that rise shrinks with refinement. Only 5–10 cells span the gap at 0.05 D, so this is at least partly grid error.
- The three-grid extrapolation gives α = 1.07–1.18, but the fitted orders disagree (0.7 and 1.6), so it is not a reliable converged value.
- What is safe to say: the resolved force exceeds the 2D leading-order theory by 25–41 % at the closest gap on the grids we use. That excess shrinks with the grid and vanishes at δ ≈ 0.2 D. Its effect on the impulse below s_act is < 3 %, so α = 1 stands.

9 December, 10:30: **contact resolution settled in part** (`w06_on_dt125`, `w06_on_dry`, `w06_on_dry_dt25` done; new figure `analysis/Phase0/T2_impact/T2_contact_dt.pdf`; speeds interpolated at s = 0).

| run | fluid force in contact | steps / contact | v_exit / v_c | v(t_exit + 0.01) / v_c | gap at t = 2 |
|---|---|---|---|---|---|
| `w06_on` | on | 10 | 0.51 | 0.45 | 0.13 |
| `w06_on_dt25` | on | 20 | 0.74 | 0.59 | 0.23 |
| `w06_on_dt125` | on | 40 | 0.82 | 0.66 | 0.28 |
| `w06_on_dry` (p0b) | off | 10 | **0.896** | 0.64 | 0.27 |
| `w06_on_dry_dt25` (p0b) | off | 20 | **0.901** | 0.75 | 0.33 |

- **Biegert et al. confirmed for the contact itself.** With the fluid force off during contact, the disk leaves at e_d = 0.9 at both time steps. With it on, the exit speed rises with the fluid steps per contact (0.51 → 0.74 → 0.82) toward the same value.
- **A re-coupling kick remains.** When the fluid force comes back at the end of the contact, it starts at the large value it had during contact (−54 at dt, −32 at dt/2, in grains.dat units) and decays over ~4 fluid steps. At dt this takes the disk from 0.90 to 0.66 v_c (partly recovered to 0.76); at dt/2 only to 0.88. So the post-contact speed and the rebound height still depend on dt: 0.64 vs 0.75 v_c at t_exit + 0.01, and a gap of 0.27 vs 0.33 at t = 2. Not yet converged.
- **T2 main figure:** the time-step and p0b variants are moved out of panel (c) into `T2_contact_dt`.
- **Video:** `impact_w06_time_step.mp4` now shows the six runs.

9 December, 10:40: **`DRY_COLLISION`, decisions and state at hand-over.**
- **What the switch does** (`Collision.c`, `Lagrangian.c`).
  - When a contact opens (gap ≤ g_c while approaching), it stores St = (2/9) ρ_s u_in R Re (= 151.5 u_in here; St > 5 ⇔ u_in > 0.033 √(gD)).
  - While any contact of a grain has St > 5, the fluid force on that grain is zeroed before its motion update: the IBM force, F_CCF (capillary) and the rigid-body term.
  - The grain keeps its buoyant weight, the contact forces (ACTM, LIN_TAN, rolling) and the subgrid lubrication (a collision force; only in contact with `lub_in_contact`). The fluid still sees the grain.
  - The record is deleted when the gap reopens beyond g_c, so "dry" lasts as long as the contact, not T_c. One dry contact silences the fluid on all the grain's contacts.
- **b60 contacts on p0a** (from `grains.dat`).
  - Of 13 contacts, only #1 (St 59) and #2 (St 16) exceed 5.
  - During those, the capillary impulse is 0.1–0.2 % and the fluid impulse 13.5 % of the contact impulse.
  - The final resting contact starts at St ≈ 0, so it stays wet.
- **`b60_on_dry` submitted** (577555, p0b; inputs identical to `b60_on`).
  - It checks landing, settling and rest on a bridge, the bridge force at rest (p0a: F_ccf,y ≈ −0.017), and the force return after a fast contact with a bridge present.
  - It cannot check an enduring contact that began fast (aggregates). For that, a safeguard (dry only for the first Ndt_coll steps) is to be decided at the freeze.
- **The dt/4 check (`w06_on_dry_dt125`) is dropped** (user). The post-contact speed difference between dt and dt/2 (0.64 vs 0.75 v_c) is documented as a limitation.
- **Rule: every run folder keeps the `Boundary.h` of its binary** (user, 9 Dec).
  - `tools/build_parties.sh` now writes `bin/parties_<tag>.Boundary.h`, and `gen_phase0.py` copies it into each run.
  - `tools/backfill_boundary_h.py` rebuilt it for all 34 recorded builds (HEAD + the Boundary.h hunks of the .diff; checked against the flags in .info) and copied it into 346 run folders.
  - 12 runs in `R1_jcp_sinking` and `R2_fix_check` have binaries with no build record.
- **Open for the next conversation.**
  1. Analyse `b60_on_dry` (compare with `b60_on`: contacts, bounce heights, F_ccf at rest; a video like `settling_b60_on_vs_off`).
  2. Decide the freeze: p1 = p0b with or without the onset safeguard; dt (dt or dt/2); `lub_in_contact`.
  3. Then commit and push Phase 0 (code + runs/analysis tree) on the user's go, and start Phase 1.

10 December: **`b60_on_dry` done** (577555, p0b, 4 h 05; `output.log` confirms "Fluid forces during contact: no").

| | `b60_on` (p0a) | `b60_on_dry` (p0b) |
|---|---|---|
| contacts | 13 | 13 |
| #1: u_in, St, peak rebound speed, bounce top gap | 0.391, 59, 0.334, 0.0630 | 0.391, 59, **0.346**, 0.0641 |
| #2: u_in, St | 0.104, 16 | 0.112, 17 |
| contacts #3–13 | St 4.6 → 0 (wet) | St 4.9 → 0 (wet) |
| resting contact begins | t = 1.266 | t = 1.283 |
| at rest (t > 2.5): gap, F_ccf,y, F_coll,y, F_ibm,y | 0.05000, −0.01663, 0.04471, −0.01426 | 0.05000, −0.01662, 0.04471, −0.01426 |

- **No artefact with a bridge.** The disk lands, settles and rests exactly as on p0a. The resting contact begins at St ≈ 0, so it stays wet, and the bridge force at rest is unchanged to 4 digits.
- **The effect is small in this case:** the rebound speed is 3.6 % higher. Here the disk is in air, and the fluid force at the reversal peaks at −8.4 (−54 for the fully immersed `w06`). The capillary impulse dropped during the two dry contacts is 0.1–0.2 % of the contact impulse.
- **The return of the fluid force after contact is mild here:** −5.9 decaying over 4 output rows, the same on p0a and p0b.
- **Not tested:** an enduring contact that began at St > 5.

10 December: **video** `T2_impact/videos/settling_b60_dry_collision.mp4` (`make_videos.py settling_dry`). It shows b60 with the model on, on p0a and on p0b, and with the model off. Fields come every 0.1; the gap traces have a zoom on t = 0.85–1.35, where the p0b bounce is 0.0641 against 0.0630. **User decision: `lub_in_contact` is not needed and is to be removed from the code.**
