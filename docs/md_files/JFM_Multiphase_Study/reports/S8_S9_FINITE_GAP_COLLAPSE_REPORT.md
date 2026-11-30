# S8 pair audit and S9 four-disk collapse tests

**24 November 2026.** The S9 pilot solver double-counted the contact-line force. The isolated baseline drops reproduced the excess rebound at both time steps. Applying both particle-coupling changes gave a rebound ratio of 0.897 at the pilot step. The experimental line force restores attraction at 75° on both fixed-pair grids. The fluid load still changes with resolution. A half-step dry check and fixed-pair pressure comparisons are in progress. Treat the 60°–75° transition below as an observation for that solver and grid. S10 gives the matched replays, pressure and contact-line checks, and measured rebound speeds. [S10 force-balance report](S10_FORCE_BALANCE_REPORT.md)

**23 November 2026.** At a 0.05 D mechanical gap, the 3 mm four-disk stack stood for ten gravitational times after release at 20°, 40° and 60°. It folded at 75°, and the dry control spread farther. Both moving cases still had bouncing disks at the end. [Four-disk measurements](#four-disk-outcomes-on-23-november)

**17 November 2026.** The strongest supported aggregate result is that the three 20-disk columns at 3 mm with touching grains and rolling coefficient 0.1 stood through 9.5 gravitational times after release. S6 captured the onset and part of the fall at zero rolling resistance. Its three folding columns failed during impact. None supplies a final runout. The new four-disk runs test whether a finite mechanical gap permits a controlled comparison through impact and arrest. [S4 production failures](S4_PRODUCTION_INTERIM_REPORT.md) · [S5 and S6 moving grains](S5_C1B_MOVING_GRAINS_REPORT.md) · [Final S7 measurements](S7_ROLLING_RESISTANCE_REPORT.md#43-final-columns-on-17-november)

## What the fixed disks establish

These measurements use the mean horizontal attraction on the left disk over the last 0.5 gravitational times to match the published study tables. The model uses the same surface gap and nominal liquid area of 0.042 D². Forces are per unit span in the 1 mm simulation units. All these cases used D/h = 100. [Original force data](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S8_gap_pairs_summary.csv) · [Reprocessed contours](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S8_gap_pairs_audit_summary.csv)

| Surface gap | 20°, measured / model | 40°, measured / model | 60°, measured / model | 20° to 60° ratio, measured / model |
|---|---:|---:|---:|---:|
| 0 | 17.96 / 31.62 | 18.46 / 22.39 | 14.15 / 9.01 | 1.27 / 3.51 |
| 0.02 D | 17.48 / 34.02 | 18.50 / 25.07 | 14.27 / 11.96 | 1.23 / 2.84 |
| 0.05 D | 42.67 / 36.04 | 32.46 / 28.01 | 18.27 / 16.05 | 2.34 / 2.25 |

At 0.05 D the ordering and the end-to-end force ratio agree with the model to the precision shown. The absolute forces exceed it by 14–18%. S8 measured three angles. The moving-grain study also needs 75°, the 3 mm physical parameters and a resolution check.

Two parts of the earlier explanation required correction.

- The contour routine used the next grid index on both axes to classify contour points by solid fraction. For the fitted angle it accepted points within 0.002 D of the solid surface. The corrected routine bilinearly interpolates the solid fraction and requires a circle intersection on the relevant side of the bridge. With the original contour and solid cutoff, the five-cell gap gives top apparent angles of 35.8° and 58.8° at prescribed 40° and 60°. At 20° neither fitted circle intersects the grain. The earlier 11° has been withdrawn. Exact circular arcs at 20°, 40°, 60° and 75° returned their prescribed angles to within 10⁻⁸ degrees in a regression check. The force measurements come from particle outputs and are independent of that fit. [Contour analysis](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/analyze_V2_bridge.py)
- At the central x-face nearest the disk axis, the saved solid fraction averaged over the two adjacent cells is 0.0317 at gap 0.02 D and 0.00791 at gap 0.05 D. Both pass the 0.05 solid test for surface tension. The phase thresholds and chemical-potential gradient also enter that force. A second change occurs at 3h, where the solver starts deactivating facing immersed-boundary markers as the disks approach. The pair data alone do not isolate the source of the force jump. The fluid-side liquid integral at 20° and gap 0.02 D reaches 0.05531 D² despite a sharp-area target of 0.04267 D². At gap 0.05 D it reaches 0.04213 D². Both measures matter in the moving runs. [Diffuse-interface force](../../../../PARTIES/src/Eulerian/VOF_DIFFUSE.c) · [Marker selection](../../../../PARTIES/src/Lagrangian/Lagrangian.c)

## Changes to free-grain contact

The previous finite-offset option shifted the normal spring onset. Tangential velocity and torque still used bare radii. For two disks with center separation d and tangential force Fₜ, this leaves an internal moment with magnitude |d − R₁ − R₂| |Fₜ|. At the floor, a rolling disk at height R + g satisfied a no-slip condition evaluated at radius R.

The new binary, **s3m**, applies both pair forces at the midpoint between the two nominal surfaces. The lever arms sum to d. A disk at the floor uses its center-to-wall distance. The rolling spring uses the associated effective lever arm. The new input `[particle] contact_gap` sets the mechanical surface separation in simulation length units. Zero selects the historical contact onset for that build. The pilot sets 0.05 D, keeps the lubrication floor at 0.003 R and retains fluid forces during contact. With a 5h mechanical gap and a 2h lubrication range, an approaching pair reaches mechanical contact before the subgrid lubrication branch. The resolved fluid still acts in the gap.

The particle exchange covers the requested midpoint separation. The grain log now counts mechanically compressed contacts and their penetration using the same offset as the solver. Its geometric counts cover mobile neighbours and planar box walls in these cases. The nominal radii still define mass, grain shape and capillary geometry. This models an explicit numerical separation and changes the bridge geometry relative to touching grains. [Contact geometry](../../../../PARTIES/src/Lagrangian/Collision.c) · [Friction law](../../../../PARTIES/src/Lagrangian/collision_models/lin_tan.c) · [Grain log](../../../../PARTIES/src/IO/ParticleOutput.c)

The executable was clean-built against working-tree HEAD `1a5ede75`. Its SHA-256 is `8f9605869db9f4856b565a67e0e989a10630df975ccf3010a2be443b2c673ffd`. The archive includes the full source diff, including the previously untracked region solver. [Build record](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/bin/parties_s3m.info) · [Frozen source changes](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/bin/parties_s3m.diff)

## Completed checks

| Check | Measured result |
|---|---|
| Rigid rotation and tangential loading of an unequal-radius pair, plus rolling on a wall | The compiled routines gave zero tangential slip in rigid motion and balanced the pair's total angular impulse to within 10⁻¹⁴. |
| Two dry disks, 20 time steps, D/h = 50 | With the new input omitted, all logged values matched the old B2 run at printed precision. With the gap on, one and two MPI ranks gave identical grain logs after sorting by time and ID. At the last sample the base disk had two compressed contacts and the upper disk had one. |
| Four freely moving wet disks at 20° and 75°, D/h = 100 | Each started with four grain bridges and two floor bridges. Across six time steps in a reduced box, a hold to t = 0.0001 and release to t = 0.0003 produced finite velocities and capillary forces. Final peak grain speeds were 8.32×10⁻⁴ and 6.33×10⁻⁴ √(gD). Fluid-side liquid was 0.21909 and 0.21905 D² against a nominal 0.2184 D². These runs exercise initialization and release only. |

[Direct contact test](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/tools/check_S9_contact.c) · [Solver startup outputs](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/startup_check)

## Scheduled comparisons

All five S7 follow-ups, jobs 555272–555276, were cancelled while pending. Slurm recorded zero elapsed time for each. They would have extended the touching-disk model whose force contrast is biased. Their inputs and the completed S7 outputs are preserved.

For the four-disk experiment, two rows of two disks bound one pore. The upper row starts 0.15 D to the right of the lower row. Its height is chosen so each slanted pair starts 0.05 D apart at the surfaces. This single prescribed perturbation and the smaller aggregate distinguish the pilot from the old 20-disk column. All four wet cases use exactly the same coordinates, floor, rolling resistance and nominal water amount. The dry control uses those same coordinates. Each starts from fresh fields at 3 mm, Re = 513.6 and We = 1.21. The wet cases use liquid-only region correction, a neutral floor, 0.021 D² per half-bridge and a factor of 0.6 at the floor. All five hold to t = 2 and run to t = 12 with μᵣ = 0.1 and D/h = 100. [Run generator](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/tools/gen_S9_gap_collapse.py)

| Jobs | Test | Role |
|---|---|---|
| 557283–557285 | Dry two-disk regressions to t = 0.04 | Historical trajectory and one-rank/two-rank comparison |
| 557286 | Oblique dry impact of two mobile disks, t = 1.8 | Approach, contact, rebound and the V4 penetration limit of 1% R. Grain output every step resolves the impact. |
| 557287–557290 | Fixed pairs at 20°, 40°, 60° and 75°, t = 1.5 | Measure the force on both disks at the pilot's Re and We. Compare the residual, tail fluctuations and mean pull with the bridge model. |
| 557315–557316 | Fixed pairs at 20° and 75°, D/h = 150 | Hold the physical gap and water fixed. Halve the time step and use Cn = 0.75h. These compare the combined spatial/interface and temporal refinement. |
| 557317–557321 | Four free disks, dry then 20°, 40°, 60°, 75° | Each job waits for the contact regressions and dry impact. Each wet job also waits for its corresponding fixed pair. Its launch script checks that the prerequisites reached their horizons, the impact entered and left contact, and the wet pair has the model’s force sign. |
| 557322 | Comparison tables | After the simulation attempts terminate, write `analysis/data/S9_columns.csv` and `S9_pairs.csv` and mark incomplete runs explicitly. |

As of 15:31 Pacific on 17 November, the scheduler listed the calibration jobs as pending on priority and the four-disk production-resolution pilots as pending on dependencies. The completed short checks above ran separately. The checks on prerequisites establish run completion, contact and finite fields. The pair bias and the mesh dependence still need interpretation before an aggregate result can support the paper. The pilot records loss of an initial link at 0.5h beyond the mechanical gap, whole-aggregate width, height, kinetic energy, liquid target and fluid-side integral. A final deposit requires a sustained plateau in width and height, negligible late translation and spin, clearance from the side walls, and clean flow and liquid histories. An incomplete or still-moving trajectory can establish onset or transient spreading only. The sign or ordering of the angle dependence is an outcome. [Run ledger](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/submitted.txt) · [Postprocessing](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/analyze_S9_collapse.py)

## Measurements on 18 November at 08:45 Pacific

Three 3 mm fixed pairs completed t = 1.5 at D/h = 100. The table averages the two disks’ equal-and-opposite horizontal force components over the last 0.5 gravitational times. The model uses the same nominal bridge area and gap. The 60° calibration was still advancing at t ≈ 0.93 of 1.5. Both D/h = 150 endpoint checks were awaiting resources.

| Grain angle | Measured attraction per span | Bridge model | Relative excess | Apparent angle from the final contour |
|---|---:|---:|---:|---|
| 20° | 4.787 | 4.006 | 19.5% | Neither fitted circle intersects the grain |
| 40° | 3.817 | 3.114 | 22.6% | 35.3° on both menisci |
| 75° | 0.623 | 0.600 | 3.7% | 74.8° on both menisci |

All three pairs have the expected attractive sign. The stronger pull at low angles is reproduced, with the largest relative force error so far at 40°. The 75° fit also recovers the prescribed angle. These are fixed-pair measurements. [20° fields and forces](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/pair20) · [40° fields and forces](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/pair40) · [75° fields and forces](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/pair75)

The three contact-regression jobs completed through t = 0.04. The old and new zero-gap histories matched at printed precision, as did the one- and two-rank finite-gap histories. The oblique dry impact reached t = 1.73 of 1.8 and had already rebounded. At t = 1.1325 the minimum surface gap was 0.049817 D, giving a maximum mechanical penetration of 0.0365% of the radius against the study limit of 1%. The relative normal velocity went from −1.053 just before contact to +0.969 just after separation, in units of √(gD). The impact log had no unstable-timestep warnings at the check. [Impact grain history](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/impact/grains.dat)

All five four-disk pilots were still pending. The dry, 20°, 40° and 75° pilots were waiting only for the impact job to finish. The 60° pilot also needs its fixed pair. Slurm can queue eligible jobs until CPUs become available. No four-disk collapse time or final runout is available from the full pilots.

## Completed calibrations and pilot status on 19 November

All six fixed-pair runs reached t = 1.5. The table shows mean horizontal attraction per span over the final 0.5 gravitational times. Each percentage gives the excess over the equilibrium bridge prediction at the same nominal water area and surface gap.

| Imposed angle | Bridge model | 100 cells per diameter | 150 cells per diameter |
|---|---:|---:|---:|
| 20° | 4.006 | 4.787 (+19.5%) | 4.173 (+4.2%) |
| 40° | 3.114 | 3.817 (+22.6%) | — |
| 60° | 1.784 | 2.061 (+15.5%) | — |
| 75° | 0.600 | 0.623 (+3.7%) | 0.704 (+17.2%) |

Both disks were fixed and gravity was off. The bridge pulled the left disk to the right and the right disk to the left in every case. At each saved sample in the final 0.5 gravitational times, the horizontal imbalance was measured as |Fₓ,left + Fₓ,right| divided by the mean magnitude of the two horizontal pulls. At 100 cells per diameter the maximum sampled imbalance was 0.42% at 20°, 0.61% at 40°, 0.39% at 60° and 1.19% at 75°. At 150 cells per diameter it was below 0.000001% at both tested angles. Including the vertical component, the largest net pair force at fine resolution was 0.40% of the horizontal pull at 20° and below 0.000001% at 75°. These checks measure how closely the loads cancel across the pair. The table above measures the accuracy of their magnitude. [Fixed-pair force table](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S9_pairs.csv)

The 20°/75° force ratio changes from 7.69 to 5.93 under refinement, crossing the model value of 6.67. Both resolutions give stronger attraction at 20°. Its magnitude relative to 75° remains sensitive to the combined change in grid spacing, diffuse-interface width and time step. The final 60° contour gives an apparent angle of 58.5° at 100 cells per diameter. At 75° the fit gives 74.8° and 74.0° on the two grids. At 20° neither grid yields a measurable intersection angle. [60° calibration](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/pair60) · [20° refinement](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/pair20_h150) · [75° refinement](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/pair75_h150)

At 17:06 Eastern on 19 November the dry, 20°, 40° and 75° four-disk grain histories had reached t = 1.63, 1.19, 1.17 and 1.25, respectively. Release is at t = 2 and the requested end is t = 12. All four runs passed their launch checks and had zero unstable-timestep warnings at this snapshot. The dry impact prerequisite completed through t = 1.8. Slurm listed the 60° four-disk pilot as eligible and pending on priority. Collapse onset and final runout require post-release trajectories. [Four-disk runs and job ledger](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse)

### Why the measured attraction exceeds the equilibrium prediction

The equilibrium reference describes a planar bridge between two fixed disks at zero gravity, with surface gap 0.05 D, liquid area 0.042 D² and the prescribed grain angle. Its circular menisci have uniform signed curvature κ. A cut through the midpoint gives the attraction per unit span as 2σ − Δp H, where H is the full liquid height at the cut and Δp = p_liquid − p_gas = σκ. A separate virtual-work calculation holds area and contact angle fixed, solves for each new circular arc, and differentiates the interfacial energy with respect to disk separation. At a gap perturbation of ±0.00001 D it reproduces all four reference forces to a relative difference below 0.00001%. This checks the force calculation for the stated geometry. [Equilibrium force calculation](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/wedge_theory.py) · [Virtual-work and field diagnostics](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/check_S9_pair_forces.py)

| Angle | Cells per D | Prescribed equilibrium bridge | From simulated meniscus curvature and height | From sampled pressure jump and meniscus height | Force recorded on disks |
|---|---:|---:|---:|---:|---:|
| 20° | 100 | 4.006 | 4.329 | 4.510 | 4.787 |
| 40° | 100 | 3.114 | 3.345 | 3.550 | 3.817 |
| 60° | 100 | 1.784 | 1.892 | 1.889 | 2.061 |
| 75° | 100 | 0.600 | 0.614 | 0.497 | 0.623 |
| 20° | 150 | 4.006 | 4.403 | 4.036 | 4.173 |
| 75° | 150 | 0.600 | 0.683 | 0.573 | 0.704 |

Each diagnostic uses the same five saved times as the particle-force mean. The contour estimate sums σ(1 − κs) over the fitted upper and lower menisci, with s their respective heights from the disk centerline. The pressure estimate replaces the curvature-derived pressure jump with the liquid-minus-gas pressure sampled in the two midplane grid columns. The liquid band is within 0.16 D of the disk centerline and the gas bands are 0.45–0.65 D from it. This estimate omits spatial variations of pressure and diffuse interfacial and viscous stresses. At 20° on the refined grid the mean jump changes from −6.29 in the inner half of the liquid band to −4.29 in the outer half, so the choice of pressure probe matters there. [All field and force measurements (CSV)](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S9_pair_force_diagnostics.csv)

At 40° the simulated meniscus is more concave than the prescribed equilibrium shape, and its final apparent angle is 35.3°. Using the fitted shape raises the expected force by 0.231 of the observed 0.703 excess. The sampled liquid pressure lies 4.086 below the gas pressure, compared with 3.645 inferred from the fitted curvature. Inserting the sampled pressure raises the estimated force to 3.550. The remaining 0.267 is a difference from a simplified pressure estimate. Assigning it to a particular solver term would require a complete traction or momentum budget. The temporal standard deviation of the recorded force was 0.015.

At 75° the nominal surface-tension contribution at the midplane is +1.653 and the pressure contribution is −1.052. Their difference is only 0.600, so a change of 0.103 in force amounts to 17.2%. At 20° two differences partially cancel on the refined grid. The shape-based estimate of 4.403 lies above the reference, while the recorded load of 4.173 lies below that shape estimate. Across angles the discrepancies depend on both bridge shape and how the solver transmits the load to the solids. Two resolutions at the endpoints do not establish the limiting force or a common correction factor.

## Four-disk outcomes on 23 November

All five pilots reached t = 12 with finite final fields and zero unstable-timestep warnings. The common width at release was 2.200 D and the height was 2.089 D. The first loss counts an initially neighboring grain pair whose surface separation exceeds 0.055 D. In both moving cases the top row started to tilt before the first loss, and the first pair to separate was the two top disks. [Width histories and disk positions (PDF)](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S9_collapse_pilots.pdf) · [Measured outcomes (CSV)](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S9_columns.csv)

| Case | First initial neighbor lost after release (t_g) | Width at t = 12 (D) | Height at t = 12 (D) | Peak disk speed over last t_g (√gD) | Maximum fluid-side liquid drift since release |
|---|---:|---:|---:|---:|---:|
| Dry | 2.039 | 5.030 | 1.707 | 1.343 | — |
| 20° | None | 2.200 | 2.089 | 0.000098 | 3.88% |
| 40° | None | 2.200 | 2.089 | 0.000097 | 0.95% |
| 60° | None | 2.200 | 2.089 | 0.000081 | 0.023% |
| 75° | 3.476 | 3.039 | 1.959 | 0.901 | 2.77% |

At 20°, 40° and 60° every disk stayed within 0.000001 D of its initial position. At 75° three disks formed a triangular stack and the fourth was still bouncing. Its vertical motion persisted even though the stack height varied by only 0.000043 D over the final gravitational time. The dry run lost all four original pairs and the disks continued moving separately. Minimum clearance to either sidewall was 1.396 D at 75° and 0.316 D in the dry run. The widths describe transient spreading. For this geometry and grid the tested wet cases bracket a change in behavior between 60° and 75° over the observation window. The finite-gap force calibration is resolution-sensitive, and the moving stack has been tested at 100 cells per diameter only. The maximum drift in the summed sharp liquid targets was below 0.8% in all four wet runs. [Fixed-pair calibration](#completed-calibrations-and-pilot-status-on-19-november) · [Grain and liquid histories](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse)

### Dry floor impacts

The originally upper-right dry disk (ID 3) hit the floor three times. Interpolating its vertical velocity as its center crossed the same height, 0.555 D, before and after each impact gave outgoing/incoming speed ratios of 1.0678, 1.0681 and 1.0676. At the first crossing its velocity changed from −1.281 to +1.368 in units of √(gD). The prescribed wall restitution is 0.90. The ratio measures the full coupled disk response across a short interval that includes floor contact. The earlier oblique two-disk test checked rebound and penetration without measuring this floor response. [Dry grain history](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/four_dry/grains.dat) · [Rebound analysis](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/analyze_S9_collapse.py)

Jobs 561353 and 561354 started on 23 November. Both release one dry disk vertically from rest 0.8 D above mechanical contact, with the pilot grid, solver and wall parameters. They log every step through t = 1.5. The second halves the time step and doubles Ndt_coll to preserve the nominal contact duration. This isolates the floor impact and tests sensitivity to time resolution. The cause of the excess rebound and its effect on eventual runout remain open. [Pilot time step](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/wall_drop) · [Half time step](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S9_gap_collapse/wall_drop_half_dt)
