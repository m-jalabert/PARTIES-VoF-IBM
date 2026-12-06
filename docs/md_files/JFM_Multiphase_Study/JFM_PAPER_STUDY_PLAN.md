# JFM paper: study plan (draft for review, 4 December 2026)

This plan replaces the run matrix of `WET_AGGREGATE_COLLAPSE_STUDY.md` §3.4 for the paper. The roadmap keeps the history (§0, findings 1–31, S1–S13 reports). Nothing here is submitted until the decisions in §8 are taken and this file is committed.

**Question of the paper.** How does the contact angle of the grains (30°–120°) decide whether a wet 2D granular structure holds or collapses, and through which grain-scale mechanism does the liquid bridge provide cohesion?

**Three steps, each one gated by the previous one:**

1. **Pairs:** the code's bridge force against 2D bridge theory over 30°–120°, with grid convergence. This calibrates the cohesion and quotes its error.
2. **Four-disk stacks:** the mechanism. Find the transition angle, test it against a static model, and record how each contact fails.
3. **Columns:** the collective outcome. Measure runout, deposit and failure mode against the contact angle.

---

## 1. Fixed for the whole paper

### 1.1 One code

All paper runs use one frozen binary. The S13 figure could only use 8 of the existing pair runs, because the others ran on four older binaries.

**Paper binary `bin/parties_p1`** is built from three parts, committed as the user:
- commit `c2d2b282`;
- the `[vof] rim_cycle_off_after` switch (the s3w diff, default off);
- the subgrid lubrication across the contact gap of §1.5 (input switch, default off).

**Regression before the freeze:**
- With both switches off, p1 must be bitwise equal to s3w on a fixed pair and a dry drop.
- Fixed pairs never call the collision or lubrication code (they involve mobile grains only), so pair runs are identical on s3w and on p1 with the lubrication switch on. Decision D9 uses this.

**Every analysis script checks provenance before it plots.**
- Each run's binary md5 must equal `parties_p1` (or s3w for the pairs, if D9 is accepted).
- Its `parties.inp` may differ from the reference case only in: the angle, the grid (`NXM`, `NYM`, `zmax`, slab), the time step and `Ndt_coll`, the pressure preconditioner, and `resume`.
- The check is already in `analysis/scripts/S13_pair_force_vs_theta.py`; factor it into a shared module.

**Earlier runs are not reused as paper data.** They are kept as history.

### 1.2 Scaling and physical inputs

L = D, U = √(gD), t_g = √(D/g). Then Re is the Galileo number and We is the Bond number. Fr = 1.

| | D = 3 mm (main) | D = 1 mm (second Bond number, decision D3) |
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
| Surface gap at contact (`contact_gap`, pair placement) | 0.05 D | roughness ~10⁻³ D | Numerical shell, read as an asperity height. Constant in D at every grid. The bridge model uses the same gap. Smallest gap that works ≈ 4–5 h (§1.4, tested in §2.5). |
| Roughness for the lubrication force δ_r | 0.003 R | ~10⁻³ D | Value tuned against wet-impact experiments by Biegert et al. (2017), already the code's `roughness`. Sensitivity in §3.4. |
| Water per half-bridge (`bridge_area_per_wedge`) | 0.021 D² (floor 0.6×) | pendular | Filling angle β ≈ 25–30° at gap 0.05 D. Upper pendular regime; neighbouring bridges stay separate. |
| Interface width Cn | 0.75 h | nm | Regularisation, removed by the convergence study (§2). |
| CH mobility Pe | 0.9/Cn | — | Model parameter. Sensitivity at one angle (§3.4). |
| Contact angle | static θ, no hysteresis | 10–30° hysteresis | Stated limitation. |
| Friction μ_s / μ_k, rolling μ_r | 0.8 / 0.15, 0.1 | DEM range μ_r ≈ 0.05–0.3 | μ_r stands in for grain shape. Sensitivity in §3.4. |
| Restitution (dry, at asperity contact) | 0.9 | — | Wet restitution follows from the dry value plus lubrication, as in Biegert et al. (2017) and Costa et al. (2015). |
| Lubrication | resolved flow above 0.05 D, subgrid model across the gap (§1.5) | — | Replaces the old `lub_range = 2` branch, which never acts once the gap is 0.05 D. |
| C1-B region constraint | liquid only (`region_gas = 0`) | — | As in S6–S13. |
| Particle coupling | `ccf_disk_rim = 1`, `ibm_face_reaction = 1`, `ibm_weight_interior = 1` | — | As in S11–S13. |

### 1.4 Why the 0.05 D gap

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
  - It stays on during contact, held constant at h_f = δ_r (as in Costa et al. and Biegert et al.).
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

## 2. Step 1: fixed pairs, calibration and convergence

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

Total ≈ 300 node-hours, plus extensions (§2.2). The D/h = 200 runs need `largemem` or the GPU nodes (≥ 48 h walls) and a restart at t = 1.0 if needed (rename the last Resume_N.h5 to Resume.h5).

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
- Fix `wedge_theory.beta_for_area`, which fails at θ = 30° with gap 0.05 D. It works at 25° and 35°, so it looks like a root-bracketing problem.

### 2.3 What is reported

For every run:
- **Force:** F/σ and the bridge model at the imposed θ, the error (F − F_model)/F_model, and the error as an angle (θ_F − θ, the angle whose model force equals the code's).
- **Apparent angle:** θ_app (mean over the last five outputs) and the error against the model at θ_app.
- **S13 diagnostics:** bulk and band-integrated pressure jump against σκ, Kψ dipole, |v| in the band, liquid budget.
- **Convergence:** at each angle, the observed order where the three grids are monotonic. Otherwise the spread, quoted as a bias in degrees.

**Paper figures:**
- (a) F/σ against θ with the model curve and the three grids;
- (b) the error in degrees against θ;
- (c) the error against D/h.

This is the extension of `analysis/figures/S13_pair_force_vs_theta.png` to all angles on one binary.

**Gate G1.** Decide whether D/h = 100 is accurate enough for steps 2–3. Proposed criterion: bias ≤ 1.5° at 60°–90°, the band around the transition. At 30°–45°, D/h = 100 will overestimate cohesion (+18% at 40°). That does not move the transition, but absolute cohesion at low θ must then be quoted from the D/h = 150/200 pairs.

### 2.4 Lubrication tests

Tests T1–T4 of §1.5. They run in Phase 0 because they decide the frozen binary.

### 2.5 Minimum resolved gap

This documents the limit of §1.4 for liquid bridges, which the literature states only in general terms.

| Runs | Purpose | Cost |
|---|---|---|
| Gaps 0.03 and 0.04 D at D/h = 100 (3 and 4 cells), θ = 45°, 75°, 90° | Smallest gap that works at the production grid (wetting, near-transition and non-wetting bridges) | 6 × ~3 h |
| Gap 0.03 D at D/h = 150 and 200 (4.5 and 6 cells), θ = 75° | Whether a smaller gap becomes correct once it has enough cells, i.e. whether the limit is a number of cells | ~9 h + ~26 h |

About 55 node-hours. The bridge model is evaluated at each gap.

**How to read the result:**
- Both 3 and 4 cells match the model as well as 5 cells do: the limit is below 3 cells, so 0.05 D has a wide margin.
- 4 cells works and 3 cells fails: the limit is the 3 h marker cutoff (expected).
- Both fail at D/h = 100, but 0.03 D works on D/h = 200: the minimum is about 5 cells.

The main study keeps 0.05 D in every case. Moving contacts compress below the nominal gap, and 0.03 D (90 µm at 3 mm) is not meaningfully more realistic. The runs also give the physical dependence of cohesion and of the zero-force angle on the gap.

---

## 3. Step 2: four-disk stacks, mechanism and transition

### 3.1 Runs

- **Geometry:** as in S9/S11. Two rows of two disks, gap 0.05 D everywhere. The upper row is shifted 0.15 D to the right. Floor contacts are seeded at 0.6 × A_w. Box 7 D × 3.5 D.
- **Protocol:** hold to t = 2 (`STARTUP`, zero velocity), release, run to t = 12. Grain gravity is on, μ_r = 0.1, subgrid lubrication on (§1.5).
- **Main sweep (3 mm, D/h = 100):** 30°, 45°, 60°, 70°, 75°, 90°, 105°, 120°, and dry. 9 runs at ~3 node-days each (S11 four70: ~87 h to t = 12 on a shared node).
- **Fine-grid check (D/h = 150):** 70° and 75° (the S11 bracket), PFMG + SMG fallback. The question is whether the outcome changes. S11's fine four-disk runs aborted in the pressure solve on the older solver settings. Budget ~8–10 node-days each.
- **Second Bond number (D = 1 mm, decision D3):** 70°, 75°, 80°, 85°, 90°, plus dry if needed. The transition should move toward the angle where the pair force changes sign (≈ 82° at gap 0.05 D).

### 3.2 Static model (analysis, no runs; done during step 1)

- **Inputs:** the force and torque balance of the shifted stack, with Coulomb friction (μ_s), rolling resistance (μ_r), weight, and the bridge force at each contact from the pair calibration F_cap(θ_app) (floor contacts with their smaller bridge).
- **Output:** the critical cohesion ratio F_cap/W′ for standing, and hence θ_c for each Bond number.
- **Test:** the simulations test it. If both grain sizes fall on one curve when plotted against F_cap(θ)/W′, that is the paper's central scaling result.

### 3.3 What is measured to understand the cohesion

1. **Kinematics:** grain trajectories, aggregate height and width, kinetic energy, first time each initial contact is lost, final configuration.
2. **Forces per grain and per contact:**
   - capillary load (IBM pressure plus rim contact-line force), contact normal and tangential force, rolling torque, and the subgrid lubrication force;
   - for each contact, the friction mobilisation F_t/(μ_s F_n) and the rolling mobilisation, to identify which contact gives first and whether it slides or rolls.
   - Check first which of these `Particle_*.h5` stores per grain (`Fl_norm` and `Fl_tan` exist under `POST_PROCESS`). Per-contact capillary forces come from the neck integral of S13 on saved fields.
3. **Bridges:** count, rupture and coalescence events, the separation at rupture against θ and the bridge area, and θ_app inside the stack (never measured so far).
4. **Energy:** kinetic, frictional, collisional and viscous dissipation (resolved and subgrid), where the outputs allow.
5. **Quality:** liquid per bridge and in total, pocket areas, small-body count (finding 15), C1-B corrections, pressure-solve misses.

### 3.4 Robustness (one angle, the one nearest the transition at 3 mm, D/h = 100)

| Parameter | Values | Why |
|---|---|---|
| Water per half-bridge | 0.0105, 0.042 D² (×0.5, ×2) | Cohesion depends on β; checks the pendular assumption. |
| Rolling resistance μ_r | 0.05, 0.2 | Without it, 3 mm columns fail by rolling (S7). |
| Friction μ_s | 0.5 | Sliding against rolling. |
| Gap | 0.1 D | Sensitivity to the asperity scale (smaller gaps need finer grids). |
| CH mobility | Pe × 4 | Contact-line motion in moving runs (S13 §6.2). |
| Roughness δ_r | 0.01 R | Sensitivity of the subgrid lubrication. |
| Subgrid lubrication | off | Shows how much the missing lubrication changes the outcome and dynamics. |

8 runs at ~3 node-days each. The bridge model must be re-evaluated at the new area and gap for the comparison.

**Gate G2.** The outcome at 70° and 75° is the same on D/h = 100 and 150, and the transition agrees with the static model, or the disagreement is understood. Then step 3.

---

## 4. Step 3: columns, collective outcome

- **Geometry:** column-20 (square packing, 4 wide × 5 high) with the 0.05 D gap at every contact. Each row gets a lateral shift of ≤ 0.01 D from one fixed seed (bottom row unshifted), the same for every θ. Box 16 D × 6 D.
- **Protocol:** hold to t = 2, then release. Subgrid lubrication on.
  - The first pass runs to t = 12, to compare with S4/S7.
  - Folding cases are extended to arrest (≤ t = 20) for the runout.
- **Main sweep (3 mm, D/h = 100):** 30°, 45°, 60°, 70°, 75°, 90°, 105°, 120°, and dry. ~3.5 node-days each to t = 12 (P-A measured 72–88 h), so ≈ 32 node-days.
- **Fine-grid check:** D/h = 150 at the angle closest to the transition, t = 0–5 (hold plus 3 t_g after release), ~6 node-days.
- **Lubrication check:** the angle closest to the transition with subgrid lubrication off, to quote its effect on runout and deposit.
- **Second Bond number (only if D3 and step 2 support the scaling):** 3 angles around the 1 mm transition.
- **Measured:** height and runout over time, final deposit shape, failure mode (base rolling, row sliding, folding), coordination number, bridge census, liquid quality as in §3.3.

---

## 5. Order, cost and nodes

| Phase | Content | Duration / node-days |
|---|---|---|
| 0 | Design note and code for §1.5, tests T1–T4, freeze `parties_p1`. Fix wedge_theory at 30°, choose the force-output frequency, write the shared provenance check, write the static model. | 1–2 weeks, ~5 node-days |
| 1 | Pairs (24 runs) + minimum-gap runs (8) | ~15 |
| G1 | Accuracy decision for D/h = 100 | — |
| 2 | Four-disk: 9 main + 2 fine + 8 robustness (+ 5 at 1 mm) | ~55 (+15) |
| G2 | Fine-grid outcome and static model | — |
| 3 | Columns: 9 main + 1 fine + 1 lubrication off (+ 3 at 1 mm) | ~42 (+11) |

**Nodes:**
- D/h = 200 and the fine four-disk runs go on `largemem` (node103/104) or the GPU nodes (112, 115–118).
- Never node101/111 (no /bigscratch). Use `--bind-to none`.
- Each submission needs the user's OK.

**Overlaps:**
- Phase 1 pairs do not depend on §1.5 (fixed grains), so with D9 they can run during Phase 0.
- The four-disk main sweep at 3 mm depends on the pairs only through G1. Starting it before G1 is decision D5.

---

## 6. Literature

### 6.1 To compare with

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
- The gap (0.05 D) is larger than real roughness and is bounded below by the grid (≈ 4–5 h, §2.5). It shifts contact positions by 0.05 D.
- Lubrication below 0.05 D is modelled, not resolved (§1.5), as in standard grain-resolved collision models.
- Static contact angle with no hysteresis. Diffuse interface (Cn, Pe) with a CH contact line.
- The bulk pressure jump at convex menisci exceeds σκ by 4–13% depending on the grid. The grains feel the band-integrated jump (S13).
- Rupture distance in a diffuse interface depends on the grid; checked at D/h = 150 only.

---

## 8. Decisions needed before Phase 1

| # | Decision | Proposed |
|---|---|---|
| D1 | Freeze c2d2b282 + the rim switch + §1.5 as `parties_p1` (commit as the user, push to m-jalabert) | Yes, after tests T1–T4 |
| D2 | Gap 0.05 D for the whole paper (pairs and moving grains) | Yes |
| D3 | Grain sizes: 3 mm only, or 3 mm + 1 mm to test the F_cap/W′ scaling | 3 mm + 1 mm (four-disk only at first) |
| D4 | Add 70° (and 80°?) to the 7-angle set in the pairs, four-disk and columns | 70° yes, 80° in pairs only |
| D5 | Start the four-disk main sweep before G1 | No, wait for G1 (~1 week) |
| D6 | Steadiness rule and pair force-output frequency (§2.2) | As written |
| D7 | Columns: column-20 as in S4/S7, or another geometry | Column-20 |
| D8 | Implement the subgrid lubrication across the gap (§1.5) before the freeze | Yes |
| D9 | Run the Phase 1 pairs on s3w while §1.5 is coded, accepted as p1 data after the T4 bitwise regression | Yes (saves 1–2 weeks) |
| D10 | Minimum-gap runs (§2.5) | Yes |
