# JFM paper: study plan

**Working title:** *Wettability-controlled stability and collapse of wet granular aggregates*

**Status, 21 December 2026.** `p1` is frozen (md5 `d8287ad2`) and Phase 0 is committed. Steps 1–3 of §5 are done (§3.4, §1.1). Next: step 4 (opening bridges, 82° pairs, water pairs) and step 5 (four disks, with seeded contact gaps). The plan was rebuilt on 20 December around a testable failure mechanism, after an independent review ([full text](reports/STUDY_REVIEW_2026-12-20.md)). No job of the study is running. Progress log: roadmap §0.

## 0. The story

**Central question.** Why does a wet aggregate collapse while its liquid bridges still attract, and while a static equilibrium still exists?

| Criterion (3 mm, gap 0.05 D) | Critical angle | Source |
|---|---|---|
| The pair force stops attracting | 82.2° | bridge model |
| Static equilibrium becomes impossible | 79.4° | static model (§3.2) |
| The reduced DEM folds | 70–71° | `dem_four_disk` |
| The resolved four-disk stack folds | 70–75° | S11: older binary, one grid, provisional |

**Hypothesis.** Wettability sets the capillary load on the contacts, and that load sets how much sliding and rolling they resist. The stack fails when the upper contact slides and the two inclined contacts roll at their limit. The liquid then controls what follows: rearrangement, dissipation and arrest.

**Proposed criterion** (derivation and limits in §3.3): `F_cap/W′ ≈ (sin α − ½ μ_r cos α) / (μ_k + ½ μ_r)`. It gives 70.4° for the 3 mm baseline.

**Four parts, ten figures:**

| Part | Question | Content | Figures | Plan |
|---|---|---|---|---|
| I. Capillary cohesion of a pair | How does wettability set the force of a bridge? | static bridge against θ, gap and water; opening bridge from repulsion to attraction; work to separate two grains | 1–2 | §2.1–2.7 |
| II. Film and contact | How does the liquid modify an encounter? | squeeze in water; impact in water with an air reference; landing on a bridge | 3 | §2.8 |
| III. **Failure mechanism (heart of the paper)** | Which contacts fail, and when? | four disks, static bound, sliding and rolling criterion, tests that change one parameter | 4–7 | §3 |
| IV. Collective collapse | Does the mechanism carry over to a larger aggregate? | twenty-disk column: onset, propagation, runout, arrest | 8–10 | §4 |

- **Figures 4–7:** failure sequence at 68° and 75°; contact forces and torques; prediction against simulations; regime diagram.
- **Figures 8–10:** collapse sequences; collective failure; final shape.
- The article may open with the 68° and 75° sequences side by side, to state the question before the pairs.
- **Appendix:** detailed squeeze results, grid, time step, interface width.
- **Keep onset and arrest separate everywhere.** A run that folds shows the onset. It does not give a final deposit unless the grains have stopped.

**What is new.** Wet-column collapse already has quasi-2D experiments (Artoni et al. 2013), experiments with DEM (Wang et al. 2024) and finite-size effects (Wu et al. 2023). Ours links a resolved bridge force to a failure criterion that can be proved wrong, then tests it on a larger aggregate. This is not yet a checked novelty claim (§6.2).

---

## 1. Fixed for the whole paper

### 1.1 One code

All paper runs use one frozen binary. The S13 figure could only use 8 of the existing pair runs, because the others ran on four older binaries.

**Paper binary `bin/parties_p1`** is built from these parts, committed as the user:
- commit `c2d2b282`;
- the `[vof] rim_cycle_off_after` switch (the s3w diff, default off);
- the subgrid lubrication across the contact gap of §1.5 (input switch, default off);
- the contact changes, force diagnostics and analysis fixes below.

**Code changes before the freeze.** Checked in the source on 20 December, except where noted.

| # | Priority | Problem | Change |
|---|---|---|---|
| C1 | Critical | With `DRY_COLLISION`, a contact with St > 5 removes the whole fluid force and torque from the grain for as long as the contact lasts (`Collision_above_critical`, `Lagrangian.c` ~660). | Stop after one contact duration T_c = `Ndt_coll`·dt, or when the contact opens. Use elapsed physical time, because the motion is solved in 15 substeps. Keep each contact's onset time through MPI exchange and checkpoint files. |
| C2 | Critical | `F_IBM` and `F_CCF_cum` are accumulated before that removal, so the logs show a capillary force that the grain does not feel. | Also write the force and torque actually applied, a suppression flag and the omitted impulse. |
| C3 | High | The code starts every contact as sliding, so μ_k applies at first (`Collision.c:941`, `1017`). The DEM starts them sticking. | **Settled 20 December: keep the code's rule.** No effect on the fold angle (§3.4). |
| C4 | High | The subgrid lubrication force is not in the lubrication diagnostics (`Fl_norm`, `Fl_tan`), and `POST_PROCESS` is off (from the review). | Write normal, tangential, rolling, subgrid and applied fluid contributions separately. Check their sum and action–reaction on a moving pair. |
| C5 | High | `dem_four_disk.py` uses Re = 513.6 for both sizes. | **Done in `release_tests.py`:** the transition does not move (§3.4). |
| C6 | Medium | `T2_impact.py` uses two rules for the contact crossing: `w06_on_dry` reads 0.83 in the CSV and 0.896 by interpolation. | Interpolate everywhere, with `grain_log = 1`. Report release St and contact St separately. |
| C7 | Medium | `T3_opening.py` fixes θ = 60° and has the wrong sign on the separate subgrid force. The existing IBM + CCF curve is not affected. | Read θ and positions from the inputs, fix the sign, and detect rupture from liquid connectivity, since the model force changes sign above 82°. |
| C8 | Medium | `pairs.py` takes D/h from the folder name and does not enforce the minimum run time. | Check grid, geometry, particles, water seed, switches and end time too. |

**Status, 21 December 2026: C1–C8 reviewed by the user, `p1` built, 11 checks finished ([results](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/Phase0/T5_p1_checks/p1_checks.txt)). Frozen by the user, with one accepted exception.**
- **10 pass.** Fixed pairs and squeeze bitwise equal to s3w and p0a; exit/contact speed 0.896 (dt) and 0.901 (dt/2) in water, 0.901 in air; force off for one T_c, also on a grain that has another bridge; oblique contact as the DEM, within 0.001 of the velocities.
- **`fast_contact_held_closed_restarted` does not give the same result.** The contact part is identical, but the applied fluid force differs by up to 0.3% just after the restart, then ~0.1%.
- **Cause: the per-region liquid constraint, not C1.** The checkpoint does not hold the liquid targets, so a restart takes the current areas (known since S3). With `region_constraint = 0` the same restart is bitwise equal, inside the dry period too; with 1 it differs from the first constraint step on ([test](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/Phase0/T5_p1_checks/restart_cause/result.txt)).
- **Accepted by the user, 21 December.** Rule for the paper runs: never restart a stack run between its release and its outcome. In the S3 restart test the same effect changed grain speeds by about 10⁻⁴ √(gD).
- **C1:** `[particle] dry_contact_time = 1.0` (in units of T_c; < 0 = whole contact, as p0b). The code stores the contact's **age**, not its onset time, because time restarts inside the particle substeps. The age is exchanged and checkpointed. Contacts from older checkpoints count as old, so they keep their fluid force.
- **C2:** `grains.dat` gains, after the old columns: `Ffluid`, `Tfluid`, `Fext`, `dry_fraction`, `Jomit` and the contact force now (`Fc`, `Tc`).
- **C4:** new `contacts.dat` (`[output] contact_log`): gap, velocities, normal, tangential, rolling and subgrid forces, sliding and rolling-limit flags, St and age of each contact. `fine_log_start` and `fine_log_end` write both logs every step in a time window.
- **Smoke tests at D/h = 50, login node:** bitwise equal to p0b with `dry_contact_time = -1` and to p0a with 0; fluid force off for exactly one T_c in a contact held closed; restart during that period bitwise equal; momentum closes to ~10⁻⁸; contacts sum to the applied force to ~10⁻¹¹.
- **C6:** exit ratios need `grain_log = 1`. Logged every 5 steps, they are uncertain by about ± 0.15: this affects 22 of the 25 impact runs on p0a and p0b.
- **C7, C8:** no published number changed, no run newly excluded.

Settled with them: `lub_in_contact` is removed, and `lub_subgrid_tangential` is off by default. Every run states its final switches.

**How much C1 matters.** Less than first thought for the stacks: of about 46,000 pair contacts saved in the S4, S7, S9 and S11 runs, only 2 had St > 5. Bounces shorter than the output interval are not in this count. C1 is still needed for impacts and late rearrangement, but it should not move the transition.

**Checks before the freeze (short runs):**

Generator: `tools/Phase0/gen_p1_checks.py`. Folder: `runs/Phase0/T5_p1_checks/`.

| Check | Run | Pass |
|---|---|---|
| Fixed pair, switches off and on | `fixed_pair_75deg_lub_off`, `_lub_on` | bitwise equal to s3w (closes D9) |
| `sq_h100`, with the original tangential setting stated in the input | `squeeze_in_water` | bitwise equal to p0a; then quantify the new default |
| `w06` in water, at dt and dt/2 (`Ndt_coll` doubled) | `impact_in_water`, `impact_in_water_half_dt` | leaves the contact at ≈ 0.90 of its contact speed |
| `b60` landing on a bridge | `landing_on_floor_bridge` | settles as on p0b |
| Air drop | `drop_in_air` | restitution 0.9 |
| **New:** fast contact held closed | `fast_contact_held_closed` | applied capillary force returns after T_c |
| **New:** fast contact on a grain that already has another bridge | `grain_falls_on_bridged_grain` | same, and the momentum budget closes |
| **New:** held contact, run straight through and restarted | `fast_contact_held_closed_restarted` | same result (**not met**, see the status above) |
| **New:** one oblique contact, code against DEM | `oblique_impact_in_air` | same friction history |

Freeze only when they all pass (done 21 December; the restart difference is the accepted exception). The time-step sensitivity of the rebound *after* contact can remain a stated limitation, provided the aggregate outcome does not depend on it (gate G2).

**Every analysis script checks provenance before it plots.**
- Each run's binary md5 must equal `parties_p1` (or s3w for the pairs, if D9 is accepted).
- Its `parties.inp` may differ from the reference case only in: the angle, the grid (`NXM`, `NYM`, `zmax`, slab), the time step and `Ndt_coll`, the pressure preconditioner, and `resume`.
- The check is already in `analysis/scripts/S13_pair_force_vs_theta.py`; factor it into a shared module.

**Earlier runs are not reused as paper data.** They are kept as history.

**Where everything lives (user, 20 December 2026).** Root: `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY`.

| Folder in `runs/` | Content | Status |
|---|---|---|
| `Phase0/T1`–`T4` | tests on p0a and p0b | done |
| `Phase0/T5_p1_checks/` | checks before the freeze | done, 11 runs |
| `Phase1/pairs/`, `Phase1/min_gap/` | static bridges; the 82° pairs go in `pairs/` | 24 + 12 done |
| `Phase1/water/`, `Phase1/opening/` | water pairs at 75°; opening bridges | to create |
| `Phase1/contact/` | impacts, air drop, bounce on a bridge | to create |
| `Phase2/four_disk/` | four-disk stacks | to create |
| `Phase3/columns/` | columns | to create |

- `analysis/PhaseN/` mirrors these folders, and `tools/PhaseN/` holds the generators.
- **DEM tests** (no Slurm run): `analysis/Phase0/dem_four_disk/release_tests/`, with their own script, CSV and figure. The existing `dem_four_disk.py` results stay untouched.

**What is rerun on `p1`:**
- **Not rerun if one fixed pair is bitwise equal to s3w:** the 24 pairs and 12 gap runs.
- **Not rerun if `sq_h100` is bitwise equal to p0a:** the squeeze runs.
- **Rerun:** opening at 60° and v = 0.2 (check), impacts, air drop, `b60`, all four-disk stacks and columns.

### 1.2 Scaling and physical inputs

L = D, U = √(gD), t_g = √(D/g). Then Re is the Galileo number and We is the Bond number. Fr = 1.

| | D = 3 mm (main) | D = 1 mm (second size, stacks only at first) |
|---|---|---|
| Re = Ga = √(gD³)/ν | 513.6 | 98.8 |
| We = Bo = ρ_L g D²/σ | 1.21 | 0.1345 |
| Oh = √We/Re | 0.0021 | 0.0037 |
| Ca = We/Re (at U = √(gD)) | 2.4×10⁻³ | 1.4×10⁻³ |
| Collision St = (ρ_s/ρ_L) Re v/9 at v = √(gD) | ≈ 150 | ≈ 29 |
| W′/(2σ): one grain's weight over two σ lines | 1.26 | 0.14 |

The fluids are water and air, and the grains are quartz (ρ_s/ρ_L = 2.655, ρ_G/ρ_L = 0.0012, μ_G/μ_L = 0.0181). These inputs are physical.

### 1.3 Model and numerical inputs (constant across runs unless swept)

| Input | Value | Real sand | Status in the paper |
|---|---|---|---|
| Surface gap at contact (`contact_gap`, pair placement) | 0.05 D | roughness ~10⁻³ D | **Stated parameter of the study** (effective grain spacing, §1.4). Constant in D at every grid. The bridge model uses the same gap. Smallest gap that works ≈ 4–5 h (§1.4, tested in §2.5). |
| Roughness for the lubrication force δ_r | 0.003 R | ~10⁻³ D | Value tuned against wet-impact experiments by Biegert et al. (2017), already the code's `roughness`. Sensitivity in §3.5. |
| Water per half-bridge (`bridge_area_per_wedge`) | 0.021 D² (floor 0.6×) | pendular | Filling angle β ≈ 25–30° at gap 0.05 D. Upper pendular regime; neighbouring bridges stay separate. |
| Interface width Cn | 0.75 h | nm | Regularisation, removed by the convergence study (§2). |
| CH mobility Pe | 0.9/Cn | — | Model parameter. Sensitivity at one angle (§3.5). |
| Contact angle | static θ, no hysteresis | 10–30° hysteresis | Stated limitation. |
| Friction μ_s / μ_k, rolling μ_r | 0.8 / 0.15, 0.1 | DEM range μ_r ≈ 0.05–0.3 | μ_r stands in for grain shape. μ_k and μ_r enter the failure criterion directly (§3.3); tested in §3.5. |
| Restitution (dry, at asperity contact) | 0.9 | — | Wet restitution follows from the dry value plus lubrication, as in Biegert et al. (2017) and Costa et al. (2015). |
| Lubrication | resolved flow above 0.05 D, subgrid model across the gap (§1.5) | — | Replaces the old `lub_range = 2` branch, which never acts once the gap is 0.05 D. |
| C1-B region constraint | liquid only (`region_gas = 0`) | — | As in S6–S13. |
| Particle coupling | `ccf_disk_rim = 1`, `ibm_face_reaction = 1`, `ibm_weight_interior = 1` | — | As in S11–S13. |

### 1.4 The 0.05 D gap: a stated parameter

**How the article presents it (user, 20 December 2026).** The gap is an effective grain spacing that we choose and state, not a value that the bridge model justifies. Two separate statements:
- **It is resolved.** The pairs match the bridge model from 3 cells up (§2.5), and 0.05 D is 5 cells at D/h = 100.
- **It changes the physics.** In the bridge model (0.021 D² per half-bridge), the angle where the pair force changes sign moves with the gap:

  | Gap | 0 | 0.02 D | **0.05 D** | 0.1 D | 0.15 D |
  |---|---|---|---|---|---|
  | Sign change | 71.7° | 75.5° | **82.2°** | 96.4° | 115.7° |

The article shows this sensitivity openly. 0.05 D is 150 µm for a 3 mm grain, far above real roughness, so transition angles are quoted *at this gap*. The four-disk runs at 0.1 D (§3.5) test whether the transition moves as the failure criterion predicts (82.0°). The pair force changes sign at 96° there, so the two ideas give different answers.

**Where it comes from.**
- Until S7 the grains touched. Contact started at zero gap, and the old lubrication model acted over the last 2 h, with its force floored at 0.003 R.
- Touching pairs gave a bridge force with the wrong dependence on θ (findings 5–6).
- On 16 November the user asked for a finite gap. S8 measured three gaps at D/h = 100, and 0.05 D was the first that reproduced the theory:

  | Gap | Cells | Force vs model at 20° | 40° | 60° | 20°/60° ratio, code (model) |
  |---|---|---|---|---|---|
  | 0 | 0 | 57% | 82% | 157% | 1.27 (3.51) |
  | 0.02 D | 2 | 51% | 74% | 119% | 1.23 (2.84) |
  | 0.05 D | 5 | 118% | 116% | 114% | 2.34 (2.25) |

- No value between 2 and 5 cells was tried. §2.5 does it.

**Why small gaps fail.**
- The solid is diffuse. Between touching grains the solid fraction only reaches about 0.08 at the contact point, so the liquid model sees an open channel through the contact.
- Immersed-boundary markers within 3 h of the other grain are switched off (`LAG_MARKER_FLAG`), and their forcing spreads over 1.5 h. Below about 3 h the fluid at the contact is forced by neither grain.
- At 5 h both disks' markers are active, the gap fluid is resolved, and the solid fraction at mid-gap is 0.008 (0.032 at 2 h).
- Dry impacts that reached a sub-cell gap blew up (finding 11).

**Why the moving grains need it too.**
- **A standing structure is made of pairs at rest.** In a moving run, `contact_gap` is where the contact spring starts, so resting grains sit 0.05 D apart: the configuration the pairs calibrate. With contact at zero gap, every resting contact would carry the uncalibrated touching force.
- **Approaches stop while the gap is still resolved.** Contact at 5 h means an approach never crosses the band where the fluid is unforced.

**Why it is fixed in D and not in cells.** The gap changes the physics at leading order. With a 5-cell gap at every grid, the bridge model gives:

| Gap | Equivalent | 75° force (F/σ) | Force zero |
|---|---|---|---|
| 0.05 D | 5 h at D/h = 100 | 0.73 | 82.2° |
| 0.033 D | 5 h at D/h = 150 | 0.36 | 78.4° |
| 0.025 D | 5 h at D/h = 200 | 0.17 | 76.6° |

A grid study at a gap fixed in cells would therefore measure a change of physics, not discretisation error. The interface width Cn is different: it is meant to vanish, so it scales with h.

**This limitation is known.**
- **Hydrodynamics:**
  - Costa et al. (2015) state that "for smaller gap-widths (<~Δx) the IBM under-predicts this force".
  - Biegert et al. (2017) state that "the fluid grid cannot resolve this process as soon as ζ < 2h" and switch off overlapping markers.
  - Both add a lubrication model below that gap.
- **Capillary bridges with diffuse solids:**
  - The Washino group (volume penalisation with a controlled interface thickness) report that the model error "can be characterised only by the ratio between the gap and the interface thickness" (Adv. Powder Technol. 2020). They tie accurate capillary forces to interface-thickness control (Adv. Powder Technol. 2021) and propose mesh- and thickness-independence criteria (Chem. Eng. Sci. 2023).
  - In our code the solid profile and the interface width both scale with h, so the same statement becomes a minimum gap in cells.
  - No paper found gives a minimum gap for liquid bridges. §2.5 quantifies it for this code.

### 1.5 Subgrid lubrication across the contact gap

**Problem.** With contact at 0.05 D, the lubrication film can never get thinner than 0.05 D. Real grains with roughness δ_r ≈ 0.003 R keep thinning it.
- The 2D squeeze impulse missing between 0.05 D and δ_r is about 4–5 times the resolved part above 0.05 D. Approaches slower than ≈ 0.13 √(gD) (2.3 cm/s at 3 mm) would be stopped by lubrication in reality, and ours are not.
- This does not change the static cohesion or the stand/fold transition, since viscous forces vanish at rest.
- It does change rebounds, rearrangement, runout and the deposit.

**Model (the Costa/Biegert subgrid correction, shifted to the contact gap).**
- Let s = δ − g_c be the distance left to contact, with g_c = 0.05 D. The grains are treated as real rough grains whose film thickness is h_f = max(s, 0) + δ_r.
- The correction adds what the grid cannot give: the analytical 2D force at h_f minus the analytical force at the real gap δ, which the grid resolves.
  - Normal: F_n = 3√2 π μ_mix v_n R_eff^{3/2} [h_f^{-3/2} − δ^{-3/2}] per unit span, times the slab thickness.
  - It is active for s < s_act and set to zero continuously at s_act (as Costa et al. subtract the force at their threshold).
  - It is off during contact (settled in Phase 0; `lub_in_contact` is removed from the code).
  - It acts on separation too, giving viscous adhesion.
- **Tangential:** the 2D Couette force √2 π μ_mix v_t (R_eff/h_f)^{1/2} with the same shift. This enables the existing `LUBRICATION_TANGENTIAL` 2D branch.
- **Floor:** R_eff = R for grain–wall contacts.
- **Viscosity:** μ_mix comes from the local liquid fraction, as the code already does. The force is real inside a bridge and about 55 times weaker in air.
- **Positions are unchanged.** Grains never get closer than 0.05 D (minus the spring overlap, < 1% of R). The bridge, the markers and the resolved fluid always see at least 0.05 D. Only the force history of the last cells before contact changes, which gives the impulse and dissipation of grains with roughness δ_r.
- **What stays approximate:**
  - The final spacing is offset by 0.05 D per contact. A 5-row column is about 0.25 D taller.
  - The flow pattern inside the gap is that of a 0.05 D film. Only the net force is corrected.
- **Design points to settle in a short design note before coding:**
  - s_act and the continuity at s_act;
  - whether the resolved part at δ ≥ g_c is close enough to the analytical force (measured by test T1);
  - keeping or removing the fluid force during contact (Biegert et al. found that keeping it over-damped their Gondret cases);
  - the interaction with `Ndt_coll` sub-stepping.

**Verification (Phase 0, before the freeze).**

| Test | Setup | Pass criterion |
|---|---|---|
| T1 resolved squeeze | One disk driven at constant v toward a fixed disk in liquid, gap 0.3 → 0.05 D, Re·v·δ ≤ 1, D/h = 100/150/200 | Resolved force against F′ = 3√2 π μ v (R_eff/δ)^{3/2} for δ ≤ 0.2 D. Report the resolved fraction against δ and h. It sets the subtraction in the model. |
| T2 wet impact | A free disk released toward a fixed disk and toward the floor, through a bridge and fully in liquid, several speeds (St ≈ 5–200), D/h = 100 and 150, model on/off | Effective restitution against St matches the 2D lubrication theory integrated down to δ_r with dry restitution 0.9 (closed form). Grid-independent between 100 and 150. Qualitatively consistent with the 3D experiments of Gondret et al. (2002) and Joseph et al. (2001) (no rebound below St ≈ 10). |
| T3 opening contact | Prescribed separation of a bridged pair at several speeds | Viscous resistance against theory, added to the static bridge force |
| T4 regression | Fixed pair 75° and dry drop, switch off / on | Off: bitwise equal to s3w. On: fixed pair bitwise equal (no mobile grains), dry drop unchanged in air within the expected 55× smaller viscous force |

Cost: about 1–2 weeks of coding and testing, small boxes, ~3–5 node-days.

---

## 2. Parts I and II: pairs, film and contact

### 2.1 Runs

- **Setup:** two fixed disks, gap 0.05 D, 0.021 D² per half-bridge, no grain gravity, box 3 D × 2 D. Same inputs as `runs/S13_open_points/c075_ctl` (S11 pair70 inputs). Bridge Bond number ≈ 0.05, so leaving gravity out is harmless.
- **Angles:** 30°, 45°, 60°, 75°, 90°, 105°, 120°, plus **70°**, which brackets the four-disk transition. 80° is optional.
- **Grids:** D/h = 100, 150 and 200, with Cn = 0.75 h and Pe = 0.9/Cn (grid and interface width refined together).
- **Optional:** 75° at D/h = 150 with Cn fixed at 0.0075, to separate grid error from width error.

| D/h | dt | Ndt_coll | Pressure solve | Wall time to t = 1.5 | Runs | Node-hours |
|---|---|---|---|---|---|---|
| 100 | 5×10⁻⁵ | 10 | PCG + PFMG | ~3 h | 8 | ~25 |
| 150 | 2.5×10⁻⁵ | 20 | PFMG + SMG fallback (`f090_b`) | ~9 h | 8 | ~70 |
| 200 | 1.25×10⁻⁵ | 40 | SMG, or PFMG + SMG fallback | ~26 h | 8 | ~210 |

Total ≈ 300 node-hours, plus extensions (§2.2). Which runs are done and which remain: §2.6. The D/h = 200 runs need `largemem` or the GPU nodes (≥ 48 h walls) and a restart at t = 1.0 if needed (rename the last Resume_N.h5 to Resume.h5).

### 2.2 Run length: a steadiness criterion, not a fixed time

The 1.5 t_g length was inherited from S8 to match its tables. The s3w histories show:
- 75°–120° are steady by t ≈ 0.5 (within 0.3%);
- 70° and 90° at D/h = 150 are steady within ±0.5%;
- **40° at D/h = 100 still drifts by −3% per t_g at t = 1.5.**

**Rule:**
- Run to at least t = 1.5.
- Accept a run when the mean force over the last 0.5 t_g differs from the mean over the 0.5 t_g before it by < 0.5%, and the fluid liquid area drifts by < 0.5% over the same window.
- Otherwise extend by resume in steps of 0.5 t_g, up to t = 3.
- Report every run's drift. Average over the last 0.5 t_g.

**Before submitting:**
- Check whether the fixed-disk force can be logged more often than every 0.1 t_g (5 samples per window now). If not, set `output_time_interval = 0.05` for the pairs.
- ~~Fix `wedge_theory.beta_for_area` at θ = 30°~~: fixed on 6 December (flat-meniscus case, roadmap §0). Post-processing only: the simulation seeds the bridge by area in C (`init_type 28`) and never calls the model. Checked on 11 December: the model is finite at every angle from 20° to 130° in steps of 0.25°, at gaps of 0 to 0.05 D.

### 2.3 What is reported

For every run:
- **Force:** F/σ and the bridge model at the imposed θ, the error F − F_model **in units of σ**, and the error as an angle (θ_F − θ, the angle whose model force equals the code's). The relative error (F − F_model)/F_model goes in tables only: near the zero crossing (~80°) the pull is a small difference of the line and pressure loads, so a small error reads as a large percentage (s3w, 90°: +14.5 % is −0.11σ).
- **Force parts:** the contact-line part (`F_CCF_cum`) and the fluid part (`F_IBM`) against the model's line load 2σ sin(θ + β) and its pressure part.
- **Apparent angle:** θ_app (mean over the last five outputs) and the error against the model at θ_app.
- **S13 diagnostics:** bulk and band-integrated pressure jump against σκ, Kψ dipole, |v| in the band, liquid budget.
- **Convergence:** at each angle, the observed order where the three grids are monotonic. Otherwise the spread, quoted as a bias in degrees.

**Paper figure (user, 10 December 2026): the total bridge force, not percentages.**
- **Main panel:** F/σ (`F_IBM + F_CCF_cum` per span, mean pull of the two disks, last 0.5 t_g) against the imposed θ, with the `wedge_theory` curve at the same water area and gap. Points coloured by D/h (100, 150, 200), with time-spread error bars. Optional hollow markers at θ_app, to show how much of the distance to the curve is the meniscus angle.
- **Companion panel:** the contact-line part and the fluid part against their model values. The S10 replays put the line part within ~2 % with `ccf_disk_rim`, so the remaining error is in the pressure load.
- **Error numbers:** F − F_model in σ, or as an angle offset. No relative-error panel in the article.
- **Appendix:** the angle offsets (θ_F − θ and θ_app − θ) and the error against D/h.

This is panel (a) of `analysis/figures/S13/S13_pair_force_vs_theta.png`, extended to all angles on one binary. `analysis/scripts/pair_benchmark_history.py` has the same diagnostics for every pair since S1 (code-version history, not paper data).

**Gate G1 (20 December 2026).** The original criterion, bias ≤ 1.5° over 60°–90°, **fails at 60°**. Angle whose model force equals the measured one, minus the imposed angle:

| D/h | 45° | 60° | 70° | 75° | 90° | 105° | 120° |
|---|---|---|---|---|---|---|---|
| 100 | −10.1° | −3.6° | −0.8° | −0.1° | +1.1° | +2.2° | +3.8° |
| 150 | −5.6° | −1.6° | −1.4° | −1.0° | +0.2° | +0.4° | +1.3° |
| 200 | −6.0° | −1.7° | −0.9° | −0.4° | −0.1° | +0.4° | +0.8° |

**Decision:**
- D/h = 100 is accepted provisionally at the tested angles 70°, 75° and 90°. This certifies neither the angles in between nor moving grains: G2 does that for the stacks.
- Add a pair at 82° on D/h = 100 and 150, to locate the sign change. Near zero force, judge steadiness in σ, not in %.
- State the bias at 45° and 60°, which remains on the fine grids. A coarse run at these angles has too much cohesion, and no later correction of the plot changes its trajectory.
- Keep 30° out of any quantitative fit until the liquid loss is understood (§2.6).

### 2.4 Lubrication tests

Tests T1–T4 of §1.5. They run in Phase 0 because they decide the frozen binary.

### 2.5 Minimum resolved gap

This documents the limit of §1.4 for liquid bridges, which the literature states only in general terms.

| Runs | Purpose | Cost |
|---|---|---|
| Gaps 0.03 and 0.04 D at D/h = 100 (3 and 4 cells), θ = 45°, 75°, 105° | Smallest gap that works at the production grid (wetting, near-transition and non-wetting bridges) | 6 × ~3 h |
| Gap 0.03 D at D/h = 150 and 200 (4.5 and 6 cells), θ = 75° | Whether a smaller gap becomes correct once it has enough cells, i.e. whether the limit is a number of cells | ~9 h + ~26 h |

About 55 node-hours. The bridge model is evaluated at each gap.

**Touching and 0.02 D (proposed 10 December 2026, run in batch 1, done 12 December).** The article opens with the pairs to set up the gap, so it needs the cases that show why a gap is needed, and §1.1 does not reuse earlier runs. Add touching disks and gap 0.02 D at D/h = 100, θ = 45°, 75° and 105°: 6 × ~3 h, ~18 node-hours. Expected from S8 (s3k, 20/40/60°): touching gives 57/82/157 % of the model and a 20°/60° contrast of 1.27 against 3.51; 0.02 D is close to touching; 0.05 D gives 114–118 %. With the gaps above, this makes one figure: force against gap at three angles.

**Result (12 December 2026, D/h = 100, 45°/75°/105°; roadmap §0 has the table).** From 3 cells (0.03 D) up, the force matches the model as well as at 5 cells at 75° and 105°; at 2 cells and touching it is wrong by 0.5–1.4σ toward attraction. At 45° the error grows with the gap (+0.17σ at ≤ 2 cells to +0.69σ at 0.05 D), the known coarse-grid excess at wetting angles. By the reading rules below: the limit is below 3 cells, so 0.05 D has a margin of 2 cells at D/h 100, and the 0.03 D runs at D/h 150/200 are not needed. Figure: `analysis/Phase1/min_gap/min_gap_force_vs_gap.pdf`. Final gap: **0.05 D kept (user, 13 December 2026).**

**How to read the result:**
- Both 3 and 4 cells match the model as well as 5 cells do: the limit is below 3 cells, so 0.05 D has a wide margin.
- 4 cells works and 3 cells fails: the limit is the 3 h marker cutoff (expected).
- Both fail at D/h = 100, but 0.03 D works on D/h = 200: the minimum is about 5 cells.

The main study keeps 0.05 D in every case. Moving contacts compress below the nominal gap, and 0.03 D (90 µm at 3 mm) is not meaningfully more realistic. The runs also give the physical dependence of cohesion and of the zero-force angle on the gap.

### 2.6 Run matrix and status (updated 20 December 2026)

**All 24 main runs are done** (three grids × eight angles, plus 40° as history). F − F_model in σ; brackets = not steady, not plotted:

| θ | 30° | 45° | 60° | 70° | 75° | 90° | 105° | 120° |
|---|---|---|---|---|---|---|---|---|
| D/h 100 | +0.70 | +0.69 | +0.32 | +0.08 | +0.01 | −0.12 | −0.21 | −0.32 |
| D/h 150 | (−0.05) | +0.40 | +0.14 | +0.14 | +0.10 | −0.02 | −0.04 | −0.12 |
| D/h 200 | (−0.49) | +0.42 | +0.15 | +0.09 | +0.04 | +0.01 | −0.04 | −0.07 |

- **60°–120°:** within 0.15σ on D/h 150 and 200.
- **45°:** +0.4σ on both fine grids, so refinement does not remove it. The meniscus angle explains about half.
- **30°:** the liquid volume and the force still fall at t = 3 on the fine grids. At D/h = 200 the liquid falls by 4.8 % from t = 0.5 to 3. Very little of it moves outside the bridge box (from the review). Over all cells, the loss of 0.00223 D² is the sum of three corrections: clipping −0.1078, contact-line treatment +0.1263, regional constraint −0.0208. So the loss is numerical, and no single term is identified yet. Next: look at these three terms and the region mask at the moving wetting front, with 45° as control.
- **Still to run:** 82° on two grids (G1), and the two water pairs at 75° (0.0105 and 0.042 D²). 80° is dropped.

The rest of this section is the record of how the runs were organised (11–13 December).

**Runs already done.** Eight S13 pairs (2–4 December) used the step 1 inputs on binary s3w (md5 `db2d207d`), ran to t = 1.5 and were analysed (`analysis/data/S13_new_runs.csv`). On 11 December they were moved to `runs/Phase1/pairs/` and renamed `th<angle>_dh<D/h>`. Their S13 names in `runs/S13_open_points/` are now symlinks, and `runs/Phase1/README.md` maps the old names to the new ones. They count as step 1 data under three conditions:
- **D9:** the p1 fixed pair is bitwise equal to s3w. T4 showed this for p0a (switch off and on). Repeat it on p1 once p1 is frozen.
- **One binary:** the remaining pairs also run on s3w, so that every pair passes the same md5 check.
- **Output:** new runs write every 0.05 t_g (10 samples per 0.5 t_g, the 6 December decision); the done runs keep 0.1. Output does not change the solution (constant dt lands exactly on output times), so the provenance check allows this key. Fixed grains are not written to `grains.dat`, so the force comes only from `Particle_N.h5`.

Steadiness of the done runs: mean force over t = 1.0–1.5 against t = 0.5–1.0 (§2.2 rule, force part only):

| Run | θ | D/h | Drift | Verdict |
|---|---|---|---|---|
| `th075_dh100` (`c075_ctl`) | 75° | 100 | −0.07 % | steady |
| `th090_dh100` (`c090`) | 90° | 100 | −0.01 % | steady |
| `th105_dh100` (`c105`) | 105° | 100 | −0.09 % | steady |
| `th120_dh100` (`c120`) | 120° | 100 | −0.01 % | steady |
| `th070_dh150` (`f070`) | 70° | 150 | 0.00 % | steady |
| `th090_dh150` (`f090_b`) | 90° | 150 | +0.13 % | steady |
| `th075_dh200` (`s075`) | 75° | 200 | +0.16 % | steady |
| `th040_dh100` (`c040_ctl`) | 40° | 100 | −1.71 % | **not steady:** extend by resume (`Resume_15.h5`), or leave out |

The liquid-area part of the rule is checked in the analysis script.

**Main matrix (gap 0.05 D).** ✔ = done, · = optional.

| θ | D/h = 100 | D/h = 150 | D/h = 200 |
|---|---|---|---|
| 30° | ✔ | ✔ | ✔ |
| (40°) | ✔ `th040_dh100`, needs extension | — | — |
| 45° | ✔ `th045_dh100` (batch 1) | ✔ | ✔ |
| 60° | ✔ | ✔ | ✔ |
| 70° | ✔ | ✔ `th070_dh150` | ✔ |
| 75° | ✔ `th075_dh100` | ✔ | ✔ `th075_dh200` |
| 80° | · | · | · |
| 90° | ✔ `th090_dh100` | ✔ `th090_dh150` | ✔ |
| 105° | ✔ `th105_dh100` | ✔ | ✔ |
| 120° | ✔ `th120_dh100` | ✔ | ✔ |
| Done | 8 | 8 | 8 |

- **Remaining (11 December):** 17 runs; `th045_dh100` done in batch 1, the other 16 done between 13 and 15 December. The D/h = 100 runs take about 12 node-hours in all, D/h = 150 about 54 and D/h = 200 about 180. Total ≈ 250 of the 300 node-hours of §2.1.
- **40° is outside the angle set** and is not steady: kept as history, not extended (11 December). Wetting runs (θ ≤ 60°) are given `time_max = 3` from the start.
- **Optional:** 75° at D/h = 150 with Cn fixed at 0.0075 (§2.1).

**Gap matrix (θ = 45°, 75°, 105°, §2.5; user, 11 December: 105° instead of 90°, so that the set includes a clearly non-wetting bridge, −2.3σ at 0.05 D instead of −0.8σ near the zero crossing).** The S8 gaps (s3k) are history only. **Batch 1 submitted 11 December (jobs 581259–581270, `runs/Phase1/submitted.txt`).** Water stays 0.021 D² per half-bridge at every gap; `bridge_contact_tol` = gap + 0.01 D. Smoke test of the touching 105° pair passed (contact found, fluid liquid 0.0419 against 0.042 D²).

| Gap | Cells at D/h = 100 | D/h = 100 | D/h = 150 | D/h = 200 |
|---|---|---|---|---|
| 0 (touching) | 0 | ✔ ×3 | — | — |
| 0.02 D | 2 | ✔ ×3 | — | — |
| 0.03 D | 3 | ✔ ×3 | dropped | dropped |
| 0.04 D | 4 | ✔ ×3 | — | — |
| 0.05 D | 5 | main matrix (all ✔) | | |

Batch 1 = the 12 runs at D/h = 100 (touching and 0.02 D included, user 11 December), about 36 node-hours. The two 0.03 D runs at D/h = 150/200 wait: they are needed only if 0.03 D fails at D/h = 100. In these runs the gap differs from the reference inputs (disk positions and `bridge_contact_tol`; `contact_gap` stays 0.05, unused by fixed disks), so the provenance check allows them for this set only.

**The final gap is decided from batch 1 (user, 11 December): 0.05 D kept (13 December).** If it changes, the main matrix is redone at the new gap (batch 1 already holds its 45°, 75° and 105° runs at D/h = 100), so the rest of the main matrix waits for that decision. The two water pairs at 75° (0.0105 and 0.042 D²) are run at the chosen gap.

**Layout.**
- Runs go in `runs/Phase1/pairs/th<angle>_dh<D/h>` (for example `th030_dh150`) and `runs/Phase1/min_gap/gap<gap in 0.01 D>_th<angle>_dh<D/h>` (for example `gap003_th075_dh100`, or `gap000_th045_dh100` for touching disks).
- The done runs were moved from S13 on 11 December (see above), so the Phase 1 analysis reads one tree. The S13 variants (`*_pe4`, `*_rimoff`) and the failed `f090` stay in S13.
- Generator `tools/Phase1/gen_phase1.py` copies `parties` and its `Boundary.h` into each run.
- Analysis in `analysis/Phase1/`: shared `lib/pairs.py` (force, steadiness rule, model) and `pairs/pair_force.py`, which writes the article figure `pairs/pair_force_vs_theta.pdf` (one panel, steady runs only) and `pairs/pair_force.csv`. First version 11 December with the 7 steady S13 pairs.
- The provenance check allows `time_max` and `output_time_interval` to change.

**Order of submission (each batch on the user's OK):**
1. **Batch 1 (submitted 11 December):** the 12 gap runs and `th045_dh100`, all at D/h = 100.
2. **Batch 2 (submitted 13 December, job IDs in `runs/Phase1/submitted.txt`), steps 2–4 together on the user's OK:** the rest of D/h = 100 (30°, 60°, 70°), D/h = 150 (6 runs) and D/h = 200 (7 runs), all at 0.05 D. D/h 150/200 use the grid keys of `th090_dh150` (PFMG + SMG fallback, `hypre_precond = 0`). Jobs: D/h 100 8 ranks, D/h 150 16 ranks, D/h 200 24 ranks; all on `batch` (QOS limit 58 days, so no restart needed; walls 14 h to 5 days). Measured in the first 15 minutes: D/h 100 ≈ 0.4 s/step, D/h 150 ≈ 0.45, D/h 200 ≈ 0.7 (t = 1.5 in ~25 h, t = 3 in ~50 h). `largemem` node103/104 ran D/h 200 at 3–4.6 s/step, so those runs were requeued on batch; node38 (no /bigscratch) and node105 (unreachable) are excluded. Smoke tests at 30°, D/h 100 and 200, passed first.
3. Still to run: see the top of this section.

### 2.7 Opening bridge (Part I)

**Question.** Once two grains start to separate, does the bridge pull them back, and from how far?

**What the bridge model predicts** (F/σ, 0.021 D² per half-bridge; positive = attraction):

| Gap | 60° | 75° | 90° | 105° |
|---|---|---|---|---|
| 0.05 D | 2.16 | 0.73 | **−0.79** | **−2.29** |
| 0.1 D | 2.65 | 1.61 | +0.49 | **−0.65** |
| 0.15 D | 2.65 | 2.00 | +1.27 | +0.52 |
| 0.2 D | 2.50 | 2.10 | +1.64 | +1.14 |
| 0.3 D | 2.26 | 2.09 | +1.88 | +1.63 |

At 90° and 105° the grains repel at contact but attract once they are further apart (beyond ≈ 0.08 D and ≈ 0.13 D). This could hold an aggregate together above 82°. The simulations have not tested it yet.

**Runs (D/h = 100, 3 mm, air and water, on `p1`).** Held to t = 0.5 at gap 0.05 D, then pulled apart at constant speed, as `o60_*`.

| θ | Speed (√(gD)) | Status | Wall time |
|---|---|---|---|
| 60° | 0.05, 0.2, 0.5 | done on p0a; 0.2 repeated on p1 as a check | 12 h |
| 75°, 90°, 105° | 0.2 | **new** | 3 × ~12 h |

- **Why θ and not speed:** capillarity dominates (Ca ≤ 1.2×10⁻³). Speed adds about 0.6σ per unit of v, so 0.03–0.3σ, to a force of ≈ 2.4σ at 60°.
- **Figure 2:** F/σ against the gap, one colour per θ, with the model curves. The three speeds at 60° go in the text or the appendix.
- **Rupture distance** (0.42 / 0.45 / 0.50 D at 60° for the three speeds) is not presented as physics: it depends on the interface thickness. Curves stop before pinch-off.
- **Work to separate the grains:** integrate F over the gap from 0.05 D to one common distance reached by every θ before pinch-off.
- **Checks on 90° (priority):** D/h = 150, and a slower pull (v = 0.05). They test the distance where the force changes sign: 0.079 D in the model at 90°, 0.124 D at 105°.
- **Background drag:** near zero force, subtract the drag of the same pull without a bridge, or use the slow pull.
- **Use in Part III:** check whether the stacks reach these separations at all before they fold.

### 2.8 Film and contact (Part II)

| Part | Fluid | Runs | Status |
|---|---|---|---|
| Squeeze | water only: the viscous force scales with viscosity, so air gives the same scaled curve, 55 times weaker | `sq_h{100,150,200}` and their references | done on p0a; counts if `sq_h100` is bitwise equal on p1 (~8 h) |
| Impact on the floor | water | release speed 0.1, 0.3, 0.6, 1.0, 1.3 √(gD), model on, D/h = 100 | **rerun on p1** (only 0.6 ran with the dry contact); 4–15 h each |
| Dry reference | air | one drop, restitution 0.9 | rerun on p1 (~3 h) |
| Bounce on a bridge | air, 60° bridge on the floor | `b60`, lubrication on and off | rerun on p1 (2 × ~5 h) |

- **Figure 3:** (a) squeeze force against gap with the 2D theory; (b) rebound speed over impact speed against St, with the dry reference; (c) gap against time for `b60`, lubrication on and off.
- **Known from p0a:** with the model on, the disk released at 0.1 had not reached the contact by the end of the run, and the approach costs about 0.1 √(gD) more speed than without it. It was still 0.0006 D away, so do not report it as a disk that stopped.
- **Comparison with experiments** (Gondret et al. 2002, Joseph et al. 2001) is qualitative: they use spheres, we use disks.
- **Do not claim a critical rebound Stokes number or a rebound height.** The exit speed is converged (0.896 and 0.901 of the contact speed at dt and dt/2), but not what follows: 0.635 and 0.750 at 0.01 t_g after exit, and a gap of 0.269 and 0.334 D at t = 2.
- **Squeeze:** show the resolved force next to the impulse test. At gap 0.0525 D it is 1.41, 1.30 and 1.25 times the leading-order theory on the three grids.

---

## 3. Part III: four-disk stacks, the failure mechanism

### 3.1 What the earlier runs show

Saved contacts of S11 at D/h = 100, t = 2.1–5.6 (release at t = 2):

| Contact | 70° (stands) | 75° (folds) |
|---|---|---|
| Upper horizontal contact: outputs marked sliding | 0 of 36 | 28 of 28 |
| Upper contact: tangential over normal force, t = 2.1 (μ_k = 0.15) | 0.156 | 0.150 |
| Two inclined contacts: rolling moment ratio, t = 2.1 (μ_r = 0.1) | 0.080, 0.082 | 0.100, 0.100 (at the limit) |
| Largest displacement at t = 3 | ~10⁻⁶ D | 0.012 D |

The sliding counts were recounted on 20 December; the ratios come from the review. At 75° the stack still moves at t = 12, so this shows the fold, not a deposit. The first output after release, at 0.1 t_g, is too late to show which contact fails first.

### 3.2 Static bound (done)

Force and torque balance of the six initial contacts, with friction, rolling resistance, weight and the bridge force of each contact (`analysis/Phase0/static_model/`). An equilibrium exists up to 79.4° at 3 mm.

### 3.3 Sliding and rolling criterion (proposed)

- **Observed motion:** the lower disks stay still. Each upper disk rolls over its support at speed v, so the two surfaces of the upper contact slide at 2v.
- **Power balance:** 2 W′ v sin α = 2 μ_k N_top v + μ_r N_incl v. Gravity drives; sliding at the top and rolling at the supports resist.
- **Isolated-pair loads:** N_top ≈ F_cap and N_incl ≈ W′ cos α + F_cap. This gives

  **F_cap/W′ ≈ (sin α − ½ μ_r cos α) / (μ_k + ½ μ_r)**

  where α is the tilt of the supporting contacts from vertical, sin α = shift/(D + gap) = 0.15/1.05, and F_cap is the force of a full bridge.

Predicted critical angle, from `wedge_theory` (recomputed on 20 December):

| Case | F_cap/W′ | Critical angle | Reduced DEM |
|---|---|---|---|
| 3 mm baseline | 0.467 | **70.4°** | 70–71° |
| μ_k = μ_s = 0.8 | 0.110 | **79.5°** | 77.5–80° |
| μ_r = 0.05 | 0.675 | **64.9°** | 62.5–65° |
| 1 mm | 0.467 | **80.9°** | 80–81° (to redo, C5) |
| Water × 0.5 | 0.467 | **79.3°** | to run |
| Water × 2 | 0.467 | **60.2°** | to run |
| Gap 0.1 D, same shift | 0.434 | **82.0°** | to run |

**Limits:**
- The DEM uses the same bridge law and contact laws, so its agreement is a consistency check, not a validation. The validation is a resolved run with a changed parameter.
- **It describes motion once the upper contact slides. It does not say what starts the slip.** Between 70.4° and 79.4° the stack may stand or fold depending on how it is released. §3.4 tests this first.
- It assumes fixed lower disks, equal bridges, no drag and no load transfer. Test it first with measured normal forces, then with the pair forces.

### 3.4 DEM first (minutes, no Slurm matrix)

Folder: `analysis/Phase0/dem_four_disk/release_tests/`.

1. Start contacts sticking, then sliding (C3), and compare the transition.
2. Release suddenly, then with gravity raised slowly; with empty contact springs, then preloaded ones.
3. Correct Re at 1 mm. Add the water and gap 0.1 D cases of the table.

**Why first:** if a gentle release moves the fold from 70° towards 79°, the paper must describe a range where the stack is metastable, not one critical angle. That changes the story and the runs below.

**Results (20 December 2026, 2,432 DEM runs, `release_tests.py`, figure `release_tests.pdf`).** The new script reproduces `dem_four_disk.csv` with the old options.

| Release, 3 mm | Stands up to | Folds from |
|---|---|---|
| Sudden (bridges and gravity together, as S11), contacts start sticking or sliding | 71.0° | 71.5° |
| Bridges first, then sudden gravity | 75.0° | 75.5° |
| Springs already loaded | 77.0° | 77.5° |
| Gravity raised over 5 t_g (over 0.1 to 10 t_g after bridges: same, on a 1° grid) | 79.0° | 79.5° |

| Case | Criterion | Fold, sudden | Fold, gentle | Static bound |
|---|---|---|---|---|
| 3 mm | 70.4° | 71–71.5° | 79–79.5° | 79.4° |
| μ_k = μ_s | 79.5° | 79–79.5° | 79–79.5° | 79.4° |
| μ_r = 0.05 | 64.9° | 69–69.5° | 78–78.5° | 78.4° |
| Water × 0.5 | 79.3° | 80–80.5° | 87–87.5° | 87.5° |
| Water × 2 | 60.2° | 62–62.5° | 71–71.5° | 71.3° |
| Gap 0.1 D | 82.0° | 82.5–83° | 92.5–93° | 93.0° |
| 1 mm (Re = 98.8; same with 513.6) | 80.9° | 80.5–81° | 81.5–82° | 81.9° |

- **The stack is metastable between the criterion and the static bound.** An undisturbed, gentle release stands up to the static bound in every case.
- **That range is fragile.** A random velocity of 0.001 √(gD) on each disk, after a gentle release at 3 mm, folds 0 of 8 stacks at 70°, 5 of 8 at 71° and 8 of 8 from 74°. With 0.01 √(gD): 3 of 8 at 70°, all from 71°.
- **The criterion is the practical fold angle, not a strict lower limit.** With contacts opened by up to 10⁻⁴ D, a sudden release folds all 3 mm stacks at 70° and none at 69°. Up to 10⁻³ D it already folds 5 of 8 at 68°. At μ_r = 0.05, 10⁻⁴ D folds 4 of 8 at 64°.
- **The cause is the drop from μ_s to μ_k.** With μ_k = μ_s the range disappears and the release no longer matters.
- **Contact start (C3):** no effect on any 3 mm outcome, sudden or gentle (0.5° steps).
- **Numerics:** doubling T_c moves the sudden fold by about 1° (72–73°); halving T_c or dt does not move it. The gentle fold does not move.
- **Trap:** grains placed with an overlap beyond `contact_gap` are launched at release. 10⁻⁴ D gives about 1 √(gD); 10⁻⁶ D is harmless. S11 had 5×10⁻⁷ D.
- **Limit:** same contact and bridge laws as the criterion and no fluid, so this is a consistency check. Only resolved runs can validate it.

**Decided by the user, 20 December 2026 (points 1–3); point 4 follows from the trap:**
1. Story: one practical critical angle, the criterion, with a fragile metastable range above it up to the static bound.
2. C3: keep the code's rule (contacts start sliding); `release_tests.py` already uses it. No code change.
3. 68° replaces 70° as the standing side of the stacks: 70° is 0.4° below the criterion, and small disturbances already fold it in the DEM.
4. Column and stack generators must place every contact at or just above `contact_gap`, and check it.

**Decided for the stacks (user, 21 December): open each contact by a small seeded amount, up to 10⁻⁴ D, the same in every run.** The gaps are only added, never an overlap. With a perfect sudden release the DEM folds μ_r = 0.05 only from 69–69.5°, so a run at 68° could stand and look like a failed prediction. With these gaps, 8 of 8 DEM stacks with μ_r = 0.05 fold at 68°, and 8 of 8 baseline stacks stand.

### 3.5 Resolved runs

**Setup:** as S11. Two rows of two disks, gap 0.05 D, upper row shifted by 0.15 D, floor bridges seeded at 0.6 × A_w, box 7 D × 3.5 D. Hold to t = 2, release, run to t = 12. μ_r = 0.1, subgrid lubrication on. Output every step or every few steps around the release, to see the order of the first events.

| Tier | Runs (3 mm, D/h = 100 unless stated) | Expected | Node-days |
|---|---|---|---|
| **A. Mechanism** | 68° and 75° on D/h = 100 and 150; dry | stands / folds on both grids | ~28 |
| | **75° with μ_k = μ_s = 0.8** | **stands** (baseline folds) | ~3 |
| **B. Threshold and tests** | 72.5°, then bisect; one marginal run at dt/2 | — | ~9 |
| | 68° with μ_r = 0.05 (with the seeded gaps of §3.4) | folds (baseline stands) | ~3 |
| | 75° with water × 0.5; 68° with water × 2 | stands; folds | ~6 |
| | angle nearest the transition, subgrid lubrication off | same onset, different motion | ~3 |
| **C. Gap and size** | gap 0.1 D at 80° and 85° | stands; folds (82.0°) | ~6 |
| | 1 mm at 80° and 82°, adjusted after C5 | stands; folds (80.9°) | ~12 |
| **D. Wider sweep and robustness** | 60°, 90°, 105°, 120°; Pe × 4; δ_r = 0.01 R | — | ~18 |

- Every run in tiers A–C has a predicted outcome. A wrong one is as useful as a right one.
- At gap 0.1 D the tilt α also changes (the same shift over a longer centre distance). The prediction includes it. To isolate the bridge force, scale the shift to keep α.
- A 1 mm grain also changes Re and the collision St, not only weight against capillarity. Separate them with We at fixed Re only if the paper needs it.
- A neutral-floor bridge near the transition checks the role of the floor bridges (fixed pair against a wall, ~3 h).

**Definition of the outcomes** (10 t_g after release):
- **Stands:** displacement < 0.02 D and lasting low speed.
- **Folds:** displacement > 0.2 D and loss of the original supports.
- **Creeps:** anything between. Extend the run.

### 3.6 What is measured

1. **Order of the first events:** upper slip, rolling at its limit, loss of compression, separation beyond 0.07 D, rupture.
2. **Per contact:** N, T/N and rolling moment ratio against their limits, written directly by the code (C4). Check the S11 reconstruction against them.
3. **Per grain:** applied fluid force, capillary force, subgrid force (C2).
4. **Bridges:** area, θ_app, separation, connectivity.
5. **Force per bridge:** the S13 pressure integral needs unsteady terms for moving grains. Validate it on a moving pair before using it.
6. **Quality:** liquid budget, pressure-solve residuals, C1-B corrections, through the decisive event.

**Gate G2.** All of these, then the columns:
- 68° stands and 75° folds (or the new bracket) on both grids;
- the marginal run at dt/2 gives the same outcome;
- the order of contact events agrees with the mechanism, or the disagreement is explained in numbers.

If the μ_k = μ_s run folds, stop and look at floor loads, release, bridge force and fluid impulse before adding runs.

---

## 4. Part IV: columns, collective collapse

- **Geometry:** column-20 (square packing, 4 wide × 5 high), gap 0.05 D at every contact. Each row gets a lateral shift ≤ 0.01 D from a fixed seed. Box 16 D × 6 D. Hold to t = 2, then release.
- **Pilot first (4 runs, ~14 node-days):** dry, strongly cohesive (60°), near the transition, weakly cohesive (90°).
- **Then:**
  - locate the column's own transition; do not assume it is the four-disk one;
  - repeat near it with at least three initial perturbations;
  - one fine run through the decisive event;
  - one run with lubrication off.
- **If the paper claims a size effect:** a second column height.
- **Measured:** where the first sliding and rolling happen, how failure spreads, bridge opening and rupture, runout, deposit shape.
- **Arrest:** fixed in advance as a lasting plateau of kinetic energy and width. Without the plateau, report "runout at time t".
- **If the mechanism does not carry over:** show where the force network and the liquid differ. That is also a result.

---

## 5. Order, cost and nodes

**Order of work (20 December 2026).** Each submission, commit and push needs the user's OK.

| Step | Work | Cost |
|---|---|---|
| **1** | **DEM release and contact-start tests (§3.4).** They settle C3 and the shape of the story. **Done 20 December (§3.4).** | ~1.2 h on the login node |
| 2 | Code C1–C4, fix the analysis scripts C5–C8, build `p1`. **Done 20 December.** | no run |
| 3 | Checks before the freeze (§1.1). Freeze, then commit and push Phase 0 as the user. **Done 21 December.** | 11 short runs |
| 4 | Opening 60°, 75°, 90°, 105° and the two checks at 90°; pairs at 82° (two grids); two water pairs | ~10 runs, 3–50 h each |
| 5 | Four disks, tier A, **as soon as `p1` passes**; it overlaps with step 4, the four other impact speeds and `b60` without lubrication | ~31 node-days |
| 6 | Gate G2, then tier B | ~21 node-days |
| 7 | Tier C, then what is still useful of tier D | ~18 (+18) node-days |
| 8 | Column pilot, then the column runs near its transition | ~14, then ~25–35 node-days |

In parallel, with no run: the 30° liquid budget (§2.6), and figures 1–3 as their data arrive.

**Nodes:**
- Fine runs go on `batch`. `largemem` (node103/104) ran D/h = 200 at 4–6 times the batch cost per step (13 December).
- Never node101/111 (no /bigscratch). Use `--bind-to none`.
- Each submission needs the user's OK.

---

## 6. Literature

### 6.1 To compare with

- **Wet-column collapse** (titles checked on Crossref, full texts to read):
  - Artoni et al., *Collapse of quasi-two-dimensional wet granular columns*, Phys. Rev. E 87 (2013), https://doi.org/10.1103/PhysRevE.87.032205
  - Wang, Tang & Cui, *Dynamic mechanisms of the collapse of wet granular columns: insights from experiments and DEM simulations*, Comput. Geotech. 176 (2024), https://doi.org/10.1016/j.compgeo.2024.106722
  - Wu, Sun & Wang, *The combined effect of cohesion and finite size on the collapse of wet granular columns*, Soft Matter 19 (2023), https://doi.org/10.1039/D3SM01259J

- **2D bridge theory between parallel cylinders:**
  - Princen, *Capillary phenomena in assemblies of parallel cylinders*, I–III (J. Colloid Interface Sci. 1969–1970; III: liquid columns between horizontal cylinders). Our `wedge_theory` solves this problem with a gap.
  - Cooray, Huppert & Neufeld (2016) add gravity, giving the largest possible bridge between horizontal cylinders.
- **2D resolved wet granular packing:** Delenne, Richefeu & Radjaï, JFM 762 R5 (2015), lattice Boltzmann, static liquid clusters and capillary pressure.
- **Pair-force benchmark at many contact angles:** Yang et al., AIChE J. (2021), lattice Boltzmann, 3D spheres. Analytical bridge laws fail at high θ.
- **Grain-resolved cohesive collapse with this code family:** Zhu, He, Zhao, Vowinckel & Meiburg, JFM 942 A49 (2022), submerged grains with a cohesive force law, not resolved bridges.
- **Resolved wet collisions:** Huijgen et al. (arXiv 2611.27593, 2026), front tracking plus immersed boundary at 30 cells per diameter. They note that "the rupture of the liquid bridge is numerically governed by the grid resolution".

### 6.2 Near-contact resolution and lubrication

- **Costa, Westerweel, Breugem & Boersma (2015), Phys. Rev. E 92, 053012:**
  - Lubrication correction below a gap of about one grid cell: the analytical force minus its value at the threshold.
  - Held constant below a roughness gap; contact at zero gap.
  - Validated against Gondret et al. and Joseph et al.
- **Biegert, Vowinckel & Meiburg (2017), J. Comput. Phys. 340, 105–127** (the collision model of this code):
  - Lubrication below 2 h, markers with overlapping supports switched off.
  - Force held constant below ζ_min = 3×10⁻³ R_p, tuned to Gondret et al. (2002).
  - Fluid forces switched off during contact for St ≫ 1.
- **Washino group** (volume penalisation, controlled interface thickness):
  - Adv. Powder Technol. 2020: "the model error can be characterised only by the ratio between the gap and the interface thickness";
  - Nguyen, Chan, Tsuji, Tanaka & Washino, Adv. Powder Technol. 32 (2021) 1410–1425: accurate capillary forces through interface-thickness control;
  - Washino et al., Chem. Eng. Sci. 267 (2023): mesh- and thickness-independence criteria.
  - Full texts not read yet (publisher access). To read before writing, for their numerical criterion.
- **Xia & Kamlah (arXiv 2307.09313, 2023):** resolved CFD–DEM with a free surface. Lubrication is left out, with the note that it "is not negligible when the gap … is small".
- **DEM bridge laws** (e.g. Ansys Rocky) hold the bridge forces constant below a minimum separation ratio, described as a numerical device against diverging values near contact.
- **Alternatives not adopted:**
  - Immersed-interface and lubricated immersed-boundary methods that are accurate in sub-cell gaps (single-phase only, a different discretisation);
  - Adaptive refinement near contacts (PARTIES uses a uniform grid);
  - A study showing that analytical lubrication added on top of a resolved IBM can be over-counted (Powder Technol. 2023), which motivates test T1.

**To do before writing:** a proper literature search to confirm that no resolved 2D wet-collapse study with liquid bridges exists, which would be the novelty claim.

### 6.3 Sources

- Princen, *Capillary phenomena in assemblies of parallel cylinders*: https://scilit.net/publications/a583efadb93edd4ea6b64b1ad02adc13
- Cooray, Huppert & Neufeld, *Maximal liquid bridges between horizontal cylinders*: https://arxiv.org/pdf/1606.09498 · https://pmc.ncbi.nlm.nih.gov/articles/PMC5014107/
- Delenne, Richefeu & Radjaï (2015): https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/liquid-clustering-and-capillary-pressure-in-granular-media/F6C2A222D34ED4039CBE7A62558AAA53 · https://hal.archives-ouvertes.fr/hal-01223545
- Yang et al. (2021): https://aiche.onlinelibrary.wiley.com/doi/10.1002/aic.17350 · https://arxiv.org/html/2011.11321v2
- Zhu et al. (2022): https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/grainresolving-simulations-of-submerged-cohesive-granular-collapse/FC23CB2B48D55A5BFB72FBB91B8FD835 · https://par.nsf.gov/servlets/purl/10489376
- Huijgen et al. (2026): https://arxiv.org/pdf/2611.27593
- Costa et al. (2015): https://arxiv.org/abs/1506.01880 · https://journals.aps.org/pre/abstract/10.1103/PhysRevE.92.053012
- Biegert, Vowinckel & Meiburg (2017): https://arxiv.org/abs/1608.03566 · https://fis.tu-dresden.de/portal/en/publications/a-collision-model-for-grainresolving-simulations-of-flows-over-dense-mobile-polydisperse-granular-sediment-beds(7ee7f9bd-e728-432d-a49c-cea591945e0d).html
- Washino group, volume penalisation (2020): https://www.sciencedirect.com/science/article/pii/S0921883120305410
- Nguyen et al. (2021), interface control: https://doi.org/10.1016/j.apt.2021.03.004 · https://www.sciencedirect.com/science/article/abs/pii/S0921883121001254
- Washino et al. (2023), non-spherical three-phase CFD–DEM: https://ir.library.osaka-u.ac.jp/repo/ouka/all/90022 · https://doi.org/10.1016/j.ces.2022.118335
- Xia & Kamlah (2023): https://arxiv.org/pdf/2307.09313
- Ansys Rocky liquid bridge module: https://ansyshelp.ansys.com/public//Views/Secured/corp/v251/en/dem_mod/dem_mod_liquid_bridge.html
- Lubricated immersed boundary method in 2D: https://www.sciencedirect.com/science/article/abs/pii/S0021999117308677
- Immersed interface method near contact: https://arxiv.org/html/2510.25893
- Lubrication over-counting in IBM CFD–DEM (Powder Technol. 2023): https://www.sciencedirect.com/science/article/abs/pii/S003259102300387X
- Phase-field lattice Boltzmann model for liquid bridges (Powder Technol. 2022): https://www.sciencedirect.com/science/article/abs/pii/S0032591022008233

---

## 7. Limitations to state in the paper

- Planar 2D: disks are cylinders, forces are per span, pores are closed, and the bridge force changes sign near 80°, not 90°.
- The gap (0.05 D) is larger than real roughness and is bounded below by the grid (3 cells at 75° and 105° on D/h = 100, §2.5). It shifts contact positions by 0.05 D, and it moves the angle where the pair force changes sign (72° touching, 82° at 0.05 D, 96° at 0.1 D). Transition angles hold for this gap.
- Lubrication below 0.05 D is modelled, not resolved (§1.5), as in standard grain-resolved collision models.
- The speed of a grain after a fast contact in water depends on the time step (§2.8).
- At θ ≤ 60° the bridge force is too strong, also on the fine grids (§2.3).
- The results hold for planar 2D, this gap, a static contact angle and the packings tested.
- Static contact angle with no hysteresis. Diffuse interface (Cn, Pe) with a CH contact line.
- The bulk pressure jump at convex menisci exceeds σκ by 4–13% depending on the grid. The grains feel the band-integrated jump (S13).
- Rupture distance in a diffuse interface depends on the interface thickness. It is not presented as a physical result.

---

## 8. Decisions

| Settled | |
|---|---|
| Story | Failure mechanism as the centre, four parts (§0) |
| Gap | 0.05 D, a stated parameter (§1.4) |
| Contact settings of `p1` | §1.1: dry period limited to T_c, `lub_in_contact` removed, tangential correction off by default |
| G1 | D/h = 100 provisional at 70°, 75°, 90° (§2.3) |
| Grain sizes | 3 mm and 1 mm, 1 mm in the stacks only at first |
| Columns | column-20, pilot first |
| Critical angle | the criterion is the practical critical angle; a fragile metastable range above it reaches the static bound (§3.4) |
| Contact start (C3) | sliding, as in the code |
| Standing side of the stacks | 68°, not 70° (§3.4) |
| Contact gaps of the stacks | seeded, up to 10⁻⁴ D, the same in every run (§3.4) |
| Restarts | small difference accepted; no restart between release and outcome (§1.1) |

| Open | When |
|---|---|
| D9: pairs on s3w count as `p1` data | to confirm; the fixed-pair check passed, bitwise (21 December) |
| Second column height | after the column pilot |

<details><summary>The user's first story notes (20 December), replaced by §0</summary>

1. Liquid bridge model justifying the 0.05 D gap
2. Opening liquid bridge (different velocities and theta?)
3. Squeeze for the lubrication force (air, water, or both?)
4. Impact with bouncing (air? water?)
5. Bouncing with a liquid bridge under the particle and above the wall, like `settling_b60_on_vs_off.mp4`
6. Four grains
7. Full column

</details>
