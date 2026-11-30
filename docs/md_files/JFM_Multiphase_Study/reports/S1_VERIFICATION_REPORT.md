# S1 — Verification before the cavity fix

**Contour analysis update, 17 November 2026.** The historical force measurements below come from particle output. Some apparent angles came from a circle-fit routine that accepted near misses and sampled the solid mask asymmetrically. Low-angle values need rechecking before use as measured contact angles. [Fixed-pair reanalysis](S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#what-the-fixed-disks-establish)


Study plan and roadmap: [`../WET_AGGREGATE_COLLAPSE_STUDY.md`](../WET_AGGREGATE_COLLAPSE_STUDY.md)
Runs and analysis: `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY` (`runs/S0_smoke`, `runs/S1_verification`, `analysis/`)

Started 2026-09-30. Status: **complete** except the V1(a) before-fix pocket baseline (still running, compared in S2); last updated 2026-10-01 12:20.

---

## 1. Infrastructure (stage S0)

| Item | Where | What |
|---|---|---|
| Frozen binaries | `bin/parties_<tag>` + `.info` + `.diff` | `tools/build_parties.sh <tag>` does a clean build of `~/PARTIES` (the Makefile does not track headers, so an incremental build after a struct change is unsafe) and stores git HEAD, the uncommitted source diff and its md5 next to the binary. Every run folder names its tag in `run_info.txt`. |
| Run generator | `tools/wa_setup.py`, `tools/gen_S1_verification.py` | Writes `parties.inp`, `p_mobile.inp`, `p_fixed.inp`, `stop.inp`, `jobscript.sh` and copies the binary. Sets the slab to h. Refuses to overwrite a folder that has run. |
| Readers | `analysis/scripts/wa_fields.py` | Cropped 2D fields, particle files, region labelling (4-connected), `vof_mass.dat` reader. |
| Analytic wedge model | `analysis/scripts/wedge_theory.py` | Equilibrium circular-arc wedge for a pair and for a disk on a 90° wall. Reproduces the plan's §2.2 table to the digit. |
| 1D CH pocket model | `analysis/scripts/model_ch1d_pocket.py` | Plan Appendix A in an equal-area disk (R = 2/√π) for V1(a). Same results as R = 2: the clip loss is local. |

Binaries used in this stage:

| Tag | Change | Used by |
|---|---|---|
| s1a | C2, C5, pocket IC, budget log (fluid-only) | first smoke attempt (failed: missing `stop.inp`, slab ≠ h) |
| s1b | smooth `(d_a+d_b)/2` bridge seed | smoke tests, V4 `drop_air` |
| s1c | fix: restore switch read `params->time` before it was set → MPI deadlock at init | cancelled after 10 min |
| s1d | all-cell liquid budget in `vof_mass.dat` | S1 V1–V4 runs except `drop_air`, V2 resolution/water probes |
| s1e | C6 output: `grain_log`, `output_vof_light`, `resume_every` | smoke `pyramid15_h50_c6log` |
| s1f | `[vof] csf_solid_cutoff` (default 0.05) | V2 CSF-cutoff probes and droplet regression |
| s1g | `init_type = 11` sets C_L too (all-liquid box was empty) | V4 drop in water, V2 gap and wetting-angle resolution probes |
| s2e | C1-B per-region constraint (S2) | S2 smoke tests |
| s2f | C1-B bisection on interface cells only | C1-B timing test, `V2w_water` |
| s3a | `[vof] bridge_area_wall_factor` | S2 square pore, pocket and moving disk; S3 V5 hold |

Superseded attempts are kept under `runs/S1_verification/_superseded/`, each with a `README.txt`.

## 2. Code changes (uncommitted on `VoF-MaximeJalabert`)

| File | Change |
|---|---|
| `src/Include/DataTypes.h`, `src/IO/default.inp` | New `[vof]` inputs: `mass_restore_until` (−1), `vof_mass_log` (0), `pocket_radius` (0.1), `bridge_area_per_wedge` (0.0035), `bridge_contact_tol` (0.02) |
| `src/Eulerian/VOF_DIFFUSE.c` | C5: runtime restoration switch (init evaluates it at t = 0). C6: all-cell liquid budget and `vof_mass.dat` writer; `diffuse_restore_liquid_mass` returns the amount applied. Behaviour with default inputs is unchanged |
| `src/IO/VoF_Init.c` | `VoF_init_planar_gas_pocket_2d` (init 27), `VoF_init_aggregate_pendular_bridges_2d` (init 28, C2) and helpers; grain ID added to the init geometry struct |
| `src/Cart3d.c`, `src/Eulerian/Include/VolumeFraction.h` | dispatch and declarations for init 27 and 28 |
| `src/Include/Boundary.h` | `STARTUP` defined (plan §4.1) |

All additions are gated by new inputs whose defaults keep the article behaviour, so the ECCO branch can take the merge without effect (roadmap §B.1.0 contract).

## 3. Smoke tests (S0)

`runs/S0_smoke/`, 100–200 steps each, binary s1b. All ran without errors.

| Case | Check | Result |
|---|---|---|
| `pocket_r010` | pocket IC | contour area 0.0316 vs π·0.1² = 0.0314 |
| `pair_touch`, `triangle` | bridge seed | 1 and 3 contacts, β ≈ 20°, wedge area 0.0034–0.0035 each |
| `pyramid15_h100` | full aggregate seed | 35 contacts (30 grain–grain, 5 grain–wall), 16 closed pores of 0.041 D², 35 wedge bodies |
| `pyramid15_h50` | D/h = 50 pilot grid | runs, 0.59 s/step on 20 cores |
| `dry_drop` | A_w = 0 | all-gas domain |

Figures: `analysis/figures/S0_smoke/`.

**Cost.** 1.33 s/step at 0.96 M cells on 40 cores (production grid), 0.59 s/step at 0.24 M cells on 20 cores, ~0.2 s/step for the 40–90 k-cell V-test boxes on 8 cores.

## 4. Two representation issues found in S0

### 4.1 Touching grains are separated by a diffuse channel

`C_S = 0.05` at r = R and `C_S = 0.5` at r = R − 4.16 Cn. Between touching grains `C_S` dips to ~0.08 at the contact point, leaving a channel ~6 cells wide at the `C_S = 0.5` level. The seeded liquid fills it, so the two wedges of a contact form one body (`analysis/figures/S0_smoke/pair_triangle_t0_t001.png`). For a dry contact the channel would join a pore to the open air.

### 4.2 The MCL projection exchanges liquid with the solid rim

The projection writes `C_L` in the rim (`C_S ≥ 0.05`), outside the article's mass integral. For a seeded pair, the liquid is split 0.007 D² fluid / 0.019 rim / 0.006 core (`C_S ≥ 0.5`).

First 0.02 t_g of the V2 runs (all-cell budget, D² per span):

| Run | clip | MCL | restoration | fluid `∫C_L` |
|---|---|---|---|---|
| pair θ = 30° | −1.6×10⁻³ | +7.1×10⁻³ | −5.4×10⁻³ | 0.00708 → 0.00708 |
| pair θ = 60° | −1.5×10⁻³ | +3.9×10⁻³ | −2.4×10⁻³ | 0.00708 → 0.00708 |
| pair θ = 90° | −2.6×10⁻³ | −1.3×10⁻³ | +3.7×10⁻³ | 0.00708 → 0.00708 |
| pair θ = 120° | −6.4×10⁻³ | −3.7×10⁻³ | +8.8×10⁻³ | 0.00708 → 0.00708 |

The CH solve itself conserves the all-cell integral to 10⁻¹⁴ and the budget closes to 10⁻¹¹. The long-time rates are the question S1 answers.

### 4.3 Preliminary (V2 at t = 0.2 of 4): the β = 20° wedge is under-resolved at D/h = 100

Figures: `analysis/figures/S1_verification/V2_early_fields_t02.png`, `V2_early_wall_gap_t02.png`.

- **Geometry.** For touching disks, the nominal gap at height y above the contact point is ≈ 2y² (R = 0.5). At the contact-line height of a β = 20° wedge (y = 0.17) it is 0.06 D, 6 cells; at mid-height it is 2 cells. The diffuse solid rim is 3 cells thick (C_S = 0.5 at R − 4.16 Cn), and the liquid–gas interface ~3 cells. The whole wedge therefore fits within about two interface widths.
- **What the fields show.** The C_L = 0.5 contour of the wedge lies inside the C_S = 0.05 contours (inside the nominal radii), in the contact channel. The meniscus is nearly flat.
- **Wall contact.** A ~3-cell liquid film under the disk joins the two wall wedges.
- **Equilibrium meniscus radii for A_w = 0.0035:** 5, 19, 9 and 4 cells at θ = 30°, 60°, 90°, 120°.
- **Forces at t = 0.2 (code units, per slab).** The contact-line force (CCF) has the expected size at θ = 30° (∓0.13, against ≈ ∓0.13 from 2σ·cos). The pressure load that should add to it is almost absent (±0.017 against ≈ 0.49 from the Laplace suction). Liquid pressure relative to gas is ≈ 0 instead of −137, with pressure blobs of 14–220 at the meniscus apex.
- **Symmetry breaking at θ = 120° (wall):** the two wedges are no longer mirror images at t = 0.2. The film lets the non-wetting wedges exchange liquid, and that exchange is unstable. In the sharp 2D topology the two wedges are separate bodies and this cannot happen.
- **CCF split between touching grains.** At θ = 90° the CCF on the two disks is not mirror-symmetric (+0.149 / −0.240), while the pressure part is (−0.171 / +0.171).

- **Shape right, force wrong (t = 0.2–0.3).** A circle fit to the C_L = 0.5 meniscus of pair θ = 30° gives κ = −17.3 (model −18.4), neck height 0.175 (model 0.169) and an apparent contact angle of 32°. Plugging the measured shape into σ(1 − κs) gives 59.9 per span, against 61.2 from the equilibrium wedge. The code's F_IBM + F_CCF is 7.7. The pressure is missing because `VOF_DIFFUSE_compute_f_sigma` puts no CSF on faces with C_S > 0.05, and along this wedge the C_L = 0.5 contour sits at C_S = 0.1–0.6 (only the apex is below 0.05). The momentum equation sees surface tension at the apex only, while CH (which does not depend on it) still relaxes the interface to the equilibrium shape.
- **Probes queued** (`runs/S1_verification/V2r_resolution`, `V2c_csf_cutoff`):
  - D/h = 150 and 200 at θ = 90°, where F′ = −σ per wedge for any wedge size;
  - A_w = 0.014 (β ≈ 30–35°) at D/h = 100;
  - `csf_solid_cutoff = 0.5` (new runtime input, binary s1f, default 0.05 = article) at θ = 30°, 90°, 120°;
  - the article's planar droplet on a static cylinder at cutoff 0.05 and 0.5, as a regression. A cutoff raised to 0.5 could double-count the contact-line force with the CCF, and this case checks it.

These are transient values, so no conclusion yet. If they hold at t = 4, the pendular regime with β = 20° wedges is not resolved at D/h = 100. The options would then be a finer grid, more water per wedge (larger β), or a thinner diffuse solid; §7 of this report will set them out once V2 has finished.

## 5. S1 test matrix

Binary s1d, `largemem` (node101 excluded), submitted 2026-09-30. Job IDs are in `runs/S1_verification/submitted.txt`.

| Test | Cases | Setup |
|---|---|---|
| V1(a) pocket | r = 0.05, 0.10, 0.20 D × Pe = 120, 480 | 2 D × 2 D liquid box, no gravity, no restoration, t = 20 |
| V1(b) pore | θ = 30°, 120° | 3 fixed touching disks, A_w = 0.0035, no gravity, no restoration, t = 20 |
| V2 bridge | pair θ = 30–120°; disk on wall θ = 30–120°; pair at gap 0.05 D, θ = 60° | fixed grains, no gravity, restoration on, t = 4 |
| V4 contact | dry drop in air; drop in water | one mobile disk released 1 D above the wall, t = 8 |

## 6. Results

### 6.1 V2 bridge force, D/h = 100, A_w = 0.0035 (near-final, t ≈ 3.2–3.5 of 4)

Figure: `analysis/figures/S1_verification/V2_force_history_t33.png`. Attraction on the fixed grain per unit span (code units; σ = 1/We = 7.43). The model is 2 × σ(1 − κs) for an equilibrium wedge of area A_w.

| Case | Code (F_IBM + F_CCF) | Model | Code / model | State |
|---|---|---|---|---|
| pair θ = 30° | +10.8 | +61.2 | 0.18 | steady; meniscus shape matches the model |
| pair θ = 60° | +14.9 | +28.4 | 0.52 | steady |
| pair θ = 90° | oscillates −8…+10 | −14.9 | wrong sign | the top wedge drained through the contact channel into the bottom one |
| pair θ = 120° | 0 after t ≈ 2.3 | −56.9 | — | **the wedges dissolved completely** |
| wall θ = 30° | +25.7 | +45.8 | 0.56 | steady |
| wall θ = 60° | +19.8 | +19.5 | 1.01 | steady |
| wall θ = 90° | +0.7 | −14.9 | — | **dissolved** (max C_L = 0.25 at t = 3.2) |
| wall θ = 120° | −11.0 | −48.0 | 0.23 | one wedge survives, off-centre |

**Where the liquid went.** Global restoration (on in V2) held the fluid-side integral at 0.00707. For pair θ = 120°, the per-stage clip removed 1.79 D² over t = 3.5, 250× the liquid present. Restoration put 1.43 back, but after the wedge had vanished its eligible cells were the dissolved background, so the water now sits as C_L ≈ 10⁻³ everywhere in the air. Restoration keeps the article's mass integral exact while the bridge disappears. At θ = 30° the clip (−0.276) and the MCL projection (+0.278) cancel, but each moves ~0.08 D²/t_g, about 11 wedge volumes per t_g, through the rim.

**Reading.** At D/h = 100 with β = 20° wedges, non-wetting bridges do not survive a few t_g, and wetting bridges carry 18–100% of the capillary force. The contact-angle sweep of the plan cannot be run in this configuration. The probes in §4.3 test which remedy works.

Final values at t = 4 are the same within 1% for the steady cases (pair θ = 30°: 10.9, pair 60°: 14.8, wall 30°: 25.7, wall 60°: 19.8). At t = 4 the pair θ = 90° liquid is down to C_L ≥ 0.5 area 0.0012 (from 0.027).

### 6.2 Probes (2026-09-30 evening)

Figures: `analysis/figures/S1_verification/V2_Aw014_probe.png`, `V2_probes_cutoff_resolution_partial.png`.

**More water: A_w = 0.014 (β ≈ 30–35°), D/h = 100, t = 2 (complete).**

| θ | Code | Model | Ratio | State |
|---|---|---|---|---|
| 30° | +20.5 | +33.6 | 0.61 (0.18 at A_w = 0.0035) | steady; liquid area constant within 5% |
| 90° | −8.3 | −14.9 | 0.56 | the liquid left the contact point as two blobs in the gap; area 50% at t = 2 and falling |
| 120° | −14.6 | −41.0 | 0.36 | the bottom wedge emptied into the top one through the contact channel at t ≈ 0.9; area 65% |

**CSF cutoff raised to 0.5 (partial, t ≈ 0.4–0.9 of 2): destructive.**
- θ = 30°: the wedge disperses into a haze (C_L ≥ 0.5 area 0.032 → 0.007 by t = 0.9) and the pressure force turns repulsive (total −11.2 against +61).
- θ = 90° and 120°: the force has the wrong sign. At θ = 90° the shape alone fits the model (κ = +10.4 against +11.5).

Surface tension acting inside the diffuse solid is not a remedy, so this option is dropped.

**Resolution at θ = 90° (D/h = 150 to t = 1.3, D/h = 200 to t = 0.4).** At both resolutions the wedges retract from the contact point and gas enters the corner, as at D/h = 100. D/h = 200 was cancelled; see below.

**Gap 0.05 D, θ = 60° (V2 `gap005_th060`, complete).** The code gives +30.5 against +27.6 from the measured shape and +26.8 from the gapped-bridge model (`wedge_theory.py`, now with a gap): 110–114%. Touching pairs give 18–61%.

### 6.3 Reading: two different problems

1. **Non-wetting liquid leaving the contact is probably physical.** A liquid fills a corner of half-angle α only if θ < 90° − α (Concus–Finn). The contact of two touching disks is a cusp (α → 0), so for θ ≥ 90° gas should occupy the corner. The resulting plug, in a gap that widens outward, is pushed out in 2D because there is no azimuthal curvature to stabilise it. The plan's equilibrium wedge for θ ≥ 90° (§2.2 table) satisfies Young–Laplace, but it is not stable. The retraction at D/h = 100, 150 and 200 alike supports this. The loss of liquid area is a separate, numerical effect (clipping of convex liquid) and is what C1-B removes. **Consequence for the study:** non-wetting grains should be expected to shed their water into drops rather than hold repulsive bridges. θ = 90° and 120° are not usable as force-verification cases.
2. **Wetting wedges at touching contacts carry too little force at D/h = 100.** The force is 18% of the model at β = 20° and 61% at β ≈ 33°, although the meniscus shape is right. Where the grains are 5 cells apart (gap 0.05 D), the force is right within 10–14%. The deficit therefore comes from the diffuse contact region: the liquid in the overlapping solid rims, with no CSF there.

Completed values (t = 2): cutoff 0.5 at θ = 30° gives −10.4 against +61.2, at 90° +6.7 against −14.9, at 120° −4.2 against −56.9. D/h = 150 at θ = 90° gives +1.3 at t = 2, with the wedges detached from the contact.

### 6.4 Queued to settle the remedy (submitted 2026-09-30 19:10; mostly cancelled at 22:35, see 6.6)

- **Resolution at the stable wetting angles:** touching pair, θ = 30° and 60°, D/h = 150 and 200, t = 1.
- **Gap series:** gap 0.02 D at θ = 30°, 60°, 90°, 120° and gap 0.05 D at θ = 30°, 90°, 120°; force against the gapped-bridge model, and stability of the non-wetting bridges.
- **Regression:** the article's droplet on a cylinder at cutoff 0.05 and 0.5 (still queued).

### 6.5 V4 contact

**Dry drop in air (t = 7 of 8, three impacts):**

| Impact | v_in | v_out | e_eff | max overlap |
|---|---|---|---|---|
| 1 | −1.355 | +1.262 | 0.931 | 0.044% R |
| 2 | −1.282 | +1.187 | 0.925 | 0.041% R |
| 3 | −1.208 | +1.122 | 0.928 | 0.038% R |

Complete at t = 8: lateral drift 7.8×10⁻⁴ D over the run. The 2D ACTM + lubrication path runs cleanly. e_eff = 0.93 against the input 0.9: about 3% more elastic than requested (ACTM coefficients are calibrated for the substepped collision time; to keep in mind, not a blocker).

**Drop in water:** the first run (s1d) was a second drop in air. `init_type = 11` (`VoF_init_all_heavy`) only set F, and `VOF_DIFFUSE_compute_C_S` copies C_L (still zero) back into F before C_L is initialised from it. Fixed in s1g (also sets C_L). The rerun now settles in liquid (max speed 0.38 against 1.36 in air at t ≈ 1.1); running.

### 6.6 Decisions A and B (2026-09-30 22:35) and water-content selection

**User decision:**
- A: more water per contact (touching grains).
- B: wetting angles of real sands only, θ = 20°, 40°, 60°, 75° plus dry.

Consequence: column-20 (square packing). Hexagonal pores flood once β > 30°.

The probes that no longer serve were cancelled (`runs/S1_verification/CANCELLED_after_decision_A_B.txt`).

**`V2w_water` (binary s2f, submitted 22:40):**
- touching pairs at θ = 20°, 40°, 60°, 75° × A_w = 0.014, 0.021;
- disk on wall at the same θ × A_w = 0.014;
- pairs at θ = 20°, 60° (A_w = 0.014) with the C1-B region constraint instead of global restoration;
- all at D/h = 100, t = 1.5.

Selection criterion: the force against the equilibrium-wedge model, the stability of the liquid, and how much the accuracy depends on θ (a θ-dependent error biases the sweep).

Model forces per contact (2 × σ(1 − κs), code units per span):

| A_w | θ = 20° | 40° | 60° | 75° | β (pair) | β (wall) |
|---|---|---|---|---|---|---|
| 0.014 | +38.1 | +27.7 | +12.5 | −0.9 | 32–36° | 40–46° |
| 0.021 | +31.6 | +22.4 | +9.0 | −2.7 | 36–42° | > 46° |

### 6.7 Water-content selection: result (runs finished 2026-10-01 02:45)

Figure: `analysis/figures/S1_verification/V2w_water_pairs.png`. Code force against the equilibrium-wedge model, per contact, code units per span; "shape" is σ(1 − κs) evaluated on the code's own meniscus.

| Case | θ = 20° | 40° | 60° | 75° |
|---|---|---|---|---|
| pair, A_w = 0.014 | 26.5 / 38.1 (70%) | 18.6 / 27.7 (67%) | 23.1 / 12.5, not steady: gas enters the contact channel | −1.4 / −0.9, liquid decays |
| pair, A_w = 0.021 | 23.1 / 31.6 (73%) | 19.0 / 22.4 (85%) | 10.9 / 9.0; shape 11.2 (code = own shape within 2%); steady to t ≈ 1.1, then slow decay | −10.9 / −2.7; gas invades, liquid to 60% |
| wall, A_w = 0.014 | 23.0 / 27.5 (84%) | 18.5 / 19.0 (97%) | 10.0 / 6.8 (+3.2) | −0.4 / −3.8 (+3.4) |
| pair, A_w = 0.014, C1-B | 22.9 / 38.1 (60%) | — | 21.5 / 12.5 (as without C1-B) | — |

**Choice: A_w = 0.021 at grain–grain contacts and 0.6 × A_w = 0.0126 at grain–wall contacts** (new input `[vof] bridge_area_wall_factor`, binary s3a).
- **Wall factor.** For the same area a wall wedge reaches a larger filling angle. On a bottom-row grain the side and wall wedges must satisfy β_side + β_wall < 90°; with the factor 0.6 this holds with a ~4° margin at θ = 20°.
- **Why 0.021.** It is the more accurate water content at 40° and 60°, and it keeps θ = 60° steady longer.

**Known systematic error at D/h = 100.** The pair force is 73–85% of the model at θ = 20–40° and ~100% at 60°. It reaches only ~73% at the strongest wetting, so the cohesion contrast between 20° and 60° is under-estimated by roughly 25%. The production resolution check (P-R, D/h = 150) quantifies it.

**θ = 75° is not reproducible** at D/h = 100: gas invades the diffuse contact channel and the bridges decay. It stays in the sweep as the cohesion-loss end point, but a pair test must check it before it is trusted.

### 6.8 Other completed checks

- **V1(c) baseline** (disk sweeping past a pocket, no constraint): the pocket loses 4.8% of its area in 4.8 t_g. Budget: the moving-solid (C_S rebuild) clip −0.016 and MCL +0.014.
- **Article regression** (planar droplet on a static cylinder, default cutoff 0.05, current code): at t = 10, F_IBM + F_CCF = −2.7×10⁻⁵ against forces of 7.8×10⁻³ (0.35%), the article's force balance. The study's code changes do not alter the article case.
- **V4 drop in water:** the disk arrives at v ≈ −0.002 after lubrication damping and does not rebound. Impact Stokes number ≈ 11 (no rebound is expected near St ≈ 10). The run hit its walltime at t = 5.3, at rest since t ≈ 3.7.
- **C1-B cost after the speed-up (s2f):** 0.20 s/step on the pocket box, against 0.18 without the constraint.

## 7. Conclusions of S1 and next steps

S1 answered its question, though not as planned. The diffuse IBM representation of *touching* grains limits the bridge-force accuracy at D/h = 100, and non-wetting bridges are not stable at a contact (probably physically). With the user's decisions (more water, wetting sands), the study proceeds:
- column-20;
- A_w = 0.021 (walls × 0.6);
- θ = 20°, 40°, 60°, 75° plus dry.

The force error is quantified above (73–100%).

**Next (submitted 2026-10-01 12:10):**
- **S2, C1-B verification with the chosen setup:** square pore (column-20's pore), θ = 20° and 60°, with and without the constraint; static pocket after the fix, against the S1 baseline still running; moving disk past a pocket after the fix.
- **S3, V5 hold stage:** column-20 at the production grid, θ = 20° and 60°, grains held with gravity on and C1-B, t ≤ 2. Its final restart file can be continued into the production runs.
