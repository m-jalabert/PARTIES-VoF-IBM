# When does a wet granular stack lose stability?

Independent study review • 20 December 2026 • Proposal for discussion

**Recommendation.** Keep the seven experiments in the research programme. Build the paper around one prediction and its limits. Can wetting control collapse by changing the normal load available for friction and rolling resistance, even while the liquid bridges remain attractive? Use the four disks to identify the mechanism, then ask which parts survive in the 20-disk column. Separate first motion from arrest throughout.

The strongest result to pursue is the separation of three angles for the 3 mm stack. The equilibrium pair force changes sign at 82.22°. Static equilibrium of the initial six contacts is feasible up to about 79.4° in the existing linear programme. The earlier coupled simulations stand at 70° and fold at 75°. The latter result is provisional, with older contact physics and only one completed grid. The difference between these angles is the scientific question.

## 1. Evidence for a particular failure mechanism

I read the saved S11 trajectories and planar collision records. In the initial geometry, disks 0 and 1 are on the floor, disks 2 and 3 form the upper row. Release is at 2 gravitational times. The following are from D/h = 100 on the earlier s3q build.

| Diagnostic | 70° | 75° |
|---|---:|---:|
| Upper contact 2–3 marked sliding, outputs at t = 2.1 to 5.6 when present | 0 of 36 | 28 of 28 |
| Upper tangential force magnitude divided by normal load at t = 2.1 | 0.156 | 0.150 |
| Rolling moment magnitude divided by effective rolling radius times normal load on 0–2 and 1–3 at t = 2.1 | 0.080, 0.082 | 0.100, 0.100 |
| Largest disk displacement at t = 3, in D | about 0.000001 | 0.01194 |
| First time after release that the upper gap exceeds 0.07 D | none through t = 12 | 3.674 gravitational times |

The 70° upper contact can support a ratio above 0.15 while sticking. At 75° the upper contact slides at the kinetic limit and both inclined contacts roll at their caps. The base remains nearly stationary early on. A moving pair can therefore still have a positive bridge force. Distinguish sliding onset, loss of compressive load, measurable separation and rupture. The first saved sample is 0.1 gravitational times after release, far too late to establish the order of the first slip and rolling events. At 75° the fastest grain still moves at about 0.59√(gD) at t = 12. This is evidence of folding only, with the final deposit undetermined.

**Reconstruction.** In runs/S11_four_disk/four{70,75}/Particle_N.h5 read mobile/collision_data, the first two columns counting particle and wall contacts. Decode each 10-value record using ParticleOutput.c lines 889–905. Type 40 denotes sliding. Type 41 indicates absence of sliding and does not establish rolling yield. For equal disks use r = centre distance / 2, rolling radius r/2, n from i to j, t perpendicular to n and relative velocity u = U_i − U_j. From the stored spring displacements and coefficients compute

- N = |k_n max(1.05 − 2r, 0)^(3/2) + d_n u·n| in D = 1 units.
- |T| = |k_t ζ_t·t + d_t [u·t + r(ω_i + ω_j)]|.
- |M|/(r/2) = |k_t ζ_r + d_t (r/2)(ω_i − ω_j)|.

These are snapshot estimates using the contact laws. Verify against forces recorded directly at the same solver stage on the new build. Use grain IDs and count each pair once.

## 2. A testable estimate for the four-disk transition

This is a proposed approximation derived from the observed motion. It assumes fixed lower disks, an intact upper row, identical inclined bridges, negligible fluid drag at incipient motion and slow rolling without slip at both inclined supports. It describes sustained motion once the upper contact slides. It cannot by itself predict whether the release transient initiates slip.

Let α be the inclination of a supporting centre line from vertical, so sin α = 0.15/1.05. Each upper centre moves at speed v perpendicular to its support. Each upper disk rotates at speed v/r, where r is the contact lever arm. The top slip speed is 2v and the rolling radius on each support is r/2. With weight W′ per disk, upper contact normal load Nₜ and mean inclined normal load Nᵢ, the gravitational power and limiting resistance balance when

**2 W′ v sin α ≈ 2 μₖ Nₜ v + μᵣ Nᵢ v.**

First test this with measured normal forces. For a prediction based on isolated pairs, approximate Nₜ ≈ F and Nᵢ ≈ W′ cos α + F, where F is the attractive force of a full bridge per span. This neglects load redistribution, bridge asymmetry and any non-central torques. Then

**F/W′ ≈ (sin α − ½ μᵣ cos α)/(μₖ + ½ μᵣ).**

At μₖ = 0.15 and μᵣ = 0.1 this gives 0.467. The reduced model and this calculation share the bridge law and geometry, so agreement is a consistency check. The discriminating test is a prospective coupled simulation with altered friction or geometry.

| Case | Predicted F/W′ | Angle from the equilibrium bridge law | Existing reduced-model evidence |
|---|---:|---:|---|
| 3 mm baseline | 0.467 | 70.42° | Standing at 70°, folding at 71° in the saved CSV |
| 3 mm, μₖ = μₛ = 0.8 | 0.110 | 79.49° | Stands at 77.5°, folds at 80° |
| 3 mm, μᵣ = 0.05 | 0.675 | 64.95° | Stands at 62.5°, folds at 65° |
| 1 mm baseline | 0.467 | 80.93° | Stands at 80°, folds at 81°. Recheck the size dependence of the DEM |
| 3 mm, gap 0.10 D, shift still 0.15 D | 0.434 | 81.98° | Prospective test |

Values are computed by inverting 2 × wedge_theory.pair_wedge(...)[F_over_sigma] at half-area 0.021 D² and W′/σ = We (2.655 − 0.0012) π/4. Use We = 1.21 or 0.1345 and the actual gap. The extra decimals make the arithmetic reproducible. Quote predictions as approximate angles in the paper. At 0.10 D the support tilt changes as well as the bridge force. Preserve the tilt by scaling the shift if isolating the force law is the goal, and recalculate the prediction. Include the floor bridges in the full balance and check that the base remains fixed.

## 3. Calibration and numerical evidence

I reran the existing binary and allowed-input checks and recalculated the windowed pair forces from the saved histories. The 24 main cases, one historical 40° case and 12 gap cases pass these provenance checks against s3w. Of the 24 main cases, 22 pass the two-window force and liquid test. All 12 extra gap runs pass. This establishes provenance within the current checks. Equivalence to p1 is pending.

Signed error below is the angle giving the measured force under the model minus the imposed angle. I inverted the nonlinear model at the seeded area. This gives a slightly different value from the local slope estimate.

| D/h | 60° | 70° | 75° | 90° |
|---|---:|---:|---:|---:|
| 100 | −3.61° | −0.78° | −0.11° | +1.13° |
| 150 | −1.56° | −1.41° | −1.01° | +0.21° |
| 200 | −1.70° | −0.88° | −0.43° | −0.12° |

**G1.** The original ≤1.5° criterion across 60°–90° fails. Document a restricted use of D/h = 100 at the tested 70°, 75° and 90° points, with a new pair near 82° on two grids to locate the zero. Use an absolute drift tolerance in units of σ near zero. The three-point result does not certify all intermediate angles or any moving configuration. Refinement also changes interface thickness and time step. Report the spread and model discrepancies separately.

At 60° the fine-grid excesses are +0.140σ and +0.153σ. At 45° they are +0.403σ and +0.424σ. Report these as biased comparisons. A more accurate force used in a plot cannot correct the trajectory calculated on a coarse grid. The 0.05 D gap remains a defensible stated model parameter. The 2-to-3-cell improvement is clearest at 75° and 105° on one grid. The wetting-angle data do not establish a universal three-cell rule.

**30° liquid budget.** At D/h = 200 from t = 0.5 to 3 the fluid liquid integral drops from 0.041818 to 0.039820 D² (4.78%). With the solver cutoff C_S < 0.05, liquid outside the centred 0.7 D × 0.8 D bridge box increases by only 0.000056 D². The all-cell integral also drops by 0.002231 D². Its logged increments are approximately −0.107757 from clipping, +0.126347 from the moving contact-line treatment and −0.020821 from the regional correction, with negligible other terms. This points to a net numerical loss in the combined operations. It does not isolate a single defective term. Inspect the region mask and these corrections around the moving wetting front with 45° as control. Keep 30° out of quantitative fits until resolved.

**Squeeze.** The normal correction uses the gap shift, reduced radius, continuous activation and opposite pair forces described in the Phase 0 report. The approach impulse agrees with its implemented expression to about 1.5% in the reported comparisons. At a gap of 0.0525 D the reference-subtracted resolved squeeze force is 1.411, 1.299 and 1.254 times the leading-order theory on the three grids. Show this discrepancy with the impulse test. The force correction is a model for the missing film. Its verification does not establish that the resolved flow in the effective gap is that of physical asperities.

**Impact.** In the p0b water case at release speed 0.6, interpolating both contact crossings gives exit ratios 0.896 and 0.901 for Δt and Δt/2 at equal contact duration. At 0.01 gravitational times after exit the ratios are 0.635 and 0.750. The gaps at t = 2 are 0.269 and 0.334 D. The approach impulse and prescribed dry restitution are useful checks. Quantitative rebound height and a critical Stokes number remain unverified. The 0.1 case on p0a was still approaching at the end with 0.000598 D left to contact. Classify it as no contact observed by the end time.

## 4. Code review and conditions for production

Paths below use the working tree under ~/PARTIES/PARTIES/src and the analysis tree under /bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY. Review covers the relevant source, build differences, selected saved fields and analysis routines. No new solver build or simulation was performed.

1. **Observe the actual applied force.** Collision.c lines 133–152 tests the stored entry St of every current contact, without an age. With DRY_COLLISION enabled, Lagrangian.c lines 600–665 accumulates IBM, contact-line and rigid-body terms before zeroing the grain's force and torque. ParticleOutput.c lines 167–173 writes those pre-switch diagnostics. A nonzero logged capillary force cannot prove that the grain feels it. Record suppression status, applied force and torque, and omitted impulse. Include a fast contact on a grain already supporting a separate bridge. Check the integrated momentum balance during suppression and after recovery.
2. **Limit the switch and preserve its history.** Apply the interval from each fast onset to the earlier of opening or one contact duration. Use physical elapsed time or the equivalent fluid-step counter. Lagrangian.c lines 291–318 takes 15 particle substeps with internal Runge–Kutta stages. Preserve both partners' histories through MPI exchanges and checkpoint I/O (ParticleInput.c lines 628–659 and ParticleOutput.c lines 808–905). Compare uninterrupted and resumed held contacts. In the current tree DRY_COLLISION is undefined, lub_in_contact is present and tangential subgrid lubrication defaults on. Record the final configuration with each result.
3. **Match the DEM contact rule.** Collision.c lines 941 and 1017 initialise new contacts as SLIDING in the relevant build. lin_tan.c lines 97–114 consequently uses μₖ on first evaluation. dem_four_disk.py lines 168–185 starts sticking. Test both initialisations on a single oblique collision and on release, then align the models. The DEM fixes Re = 513.6 at lines 43 and 159 even for 1 mm. Use 98.8 for that physical case or explicitly define a fixed-Re comparison. Check sensitivity to initial coordinate precision and preloading, since the contact histories start empty.
4. **Separate the force channels.** The new lubrication_subgrid routine adds to Fc and Tc without updating the legacy Fl_norm and Fl_tan diagnostics. POST_PROCESS is disabled in the reviewed configuration. Log normal, tangential, rolling, subgrid and applied fluid contributions by contact or grain as appropriate. Verify sums and action–reaction on a moving pair. The S13 static pressure integral needs unsteady momentum flux, acceleration and viscous terms for a moving control volume. Validate its use on a moving pair before assigning forces to individual bridges.
5. **Correct post-processing.** T2_impact.py lines 80–107 and 204–230 use different contact sampling rules. For w06_on_dry the CSV gives 0.35137/0.42307 ≈ 0.831 against 0.896 by interpolation. Use one crossing method and grain_log = 1. Identify release St and entry St separately. Avoid normalising a gravity release by its nearly zero initial speed. T3_opening.py lines 38–81 hard-code 60° and negate Fcoll_x for a left disk pulled left, although the recorded resisting force is positive. The sign affects the separate subgrid quantity and does not change the existing IBM plus contact-line curve. Read θ and positions from inputs. Replace the 75%-of-model rupture detector for sign-changing curves with a liquid-connectivity diagnostic. Use a matched unbridged pull or a slow-speed control near the force zero to quantify background drag.
6. **Tighten provenance.** Check the actual grid, geometry, particle files, water seed, model switches, final time and analysis revision in addition to executable and input differences. pairs.py takes D/h from the folder name and its steady flag does not enforce the planned minimum end time. Keep old binary tags and document equivalence by case family. For the squeeze comparison, match the original tangential setting explicitly for a bitwise check and separately quantify any effect of the new default.

## 5. Recommended order of work

| Priority | Experiment or analysis | Decision it supports |
|---|---|---|
| 1 | Align the contact models, add diagnostics, finish the proposed p1 settings. Reanalyse the initial S11 motion and the 30° budget. | Define the failure mode and numerical observables before production. |
| 2 | Run the planned fixed pair, squeeze, water impact, air drop, bridged landing and held fast contact checks. Add the oblique and multiple-contact checks above, with a restart segment. Repeat the 0.6 impact at half step, doubling Ndt_coll. | Freeze only when regression, actual force recovery, friction and restart tests pass. Require time-step stability of the outcome being claimed. A time-sensitive immersed rebound can remain an appendix limitation if onset in the aggregate is robust. |
| 3 | Finish opening at 60°, 75°, 90°, 105° at speed 0.2. Prioritise 90° at a second grid and a slower speed. Add the near-zero pair, a neutral-floor bridge check near transition and two 75° water levels. | The static model predicts a crossover at 0.079 D for 90° and 0.124 D for 105°. Compare signed force and work to a common separation before pinch-off. Check whether the reversal matters at separations actually reached by the stack. |
| 4 | With the numerical checks passed, start 70° and 75° at D/h = 100 and 150, a dry reference and the 75° μₖ = μₛ test. Run remaining impact speeds and the bridge landing without lubrication alongside these cases. | At 75° the reduced model predicts a reversal from folding to standing when friction no longer drops. This is more informative than a wider angle sweep. Check one marginal stack at half step on the same grid. |
| 5 | Bisect the 3 mm bracket, starting at 72.5° if 70° stands and 75° folds. Re-bracket if necessary. Compare lubrication off, then change μᵣ. Test the gap 0.10 D at two angles straddling the predicted transition, initially 80° and 85° for fixed shift. Recompute geometry and seed tolerance. | Confirm the mechanism with interventions. Distinguish delayed failure from stable arrest. A single changed-gap case can show sensitivity but cannot locate a new threshold. |
| 6 | Test 1 mm with angles around 80°–82°, adjusted after recalculating the DEM. Keep dimensionless geometry and water fixed. If attribution to Bo alone is important, vary We at fixed Re in a separate control. | Assess the predicted threshold in F/W′. Physical grain size also changes Ga, Oh and the collision Stokes number. At 1 mm a small force error divided by the smaller weight is particularly important. |
| 7 | Pilot the 4 × 5 column with dry, strongly cohesive, near-transition and weakly cohesive cases. Locate its own transition, then repeat near it with at least three matched perturbation seeds in total. Check a second height for a size claim. | Compare first sliding and rolling locations, bridge evolution, failure mode, arrest and runout. Use a fine-grid comparison through the event of interest. A short check of early motion only supports onset. |

**G2.** Require agreement on the stable and folding sides on two grids, a fixed-grid time-step check, and a measured sequence of contact events consistent with the proposed mechanism or a quantified explanation of its failure. If the intervention fails, inspect the floor load, release history, wetting force, fluid impulse and contact network before increasing the matrix. Report brackets at the resolution of the evidence.

Use the DEM displacement thresholds as provisional categories for the four disks at ten gravitational times after release. Require both small displacement (<0.02 D) and sustained low velocity for standing. Verify folding (>0.2 D) with loss of the original supporting geometry. Extend creeping cases. Predefine a sustained kinetic-energy and width plateau for final column arrest. Report time-limited runout if the plateau is absent. Check liquid conservation, bridge connectivity and solver residuals through the decisive event.

## 6. Suggested manuscript structure

1. Open with adjacent 70° and 75° sequences and a diagram of the four-disk force balance. State why attractive bridges can coexist with collapse.
2. Explain the planar geometry and effective gap. Figure A shows signed static pair force and gap sensitivity. Figure B tests opening and the work of separation over a common resolved interval. Use a compact Figure C for contact verification, with detailed squeeze, impact and numerical sensitivity in the appendix.
3. Derive the static bound and the sliding and rolling estimate. Compare the predictions with time histories of normal load, tangential force, rolling torque, bridge area and displacement. Show the equal-friction intervention.
4. Test the prediction across gap, water and size. Separate the onset balance from post-failure dissipation and capture.
5. Use the column to test transfer of the mechanism. If that transfer fails, quantify where the force network and liquid redistribution differ. Limit generality to the planar, prescribed-gap, static-wetting system and the tested packings.

The literature already includes [quasi-2D wet-column experiments](https://doi.org/10.1103/PhysRevE.87.032205), [combined experiments and DEM](https://doi.org/10.1016/j.compgeo.2024.106722) and [finite-size effects on wet collapse](https://doi.org/10.1039/D3SM01259J). Position the contribution around a resolved bridge load, a falsifiable contact-level mechanism and its transfer to multiple grains. This targeted comparison does not establish a priority claim.
