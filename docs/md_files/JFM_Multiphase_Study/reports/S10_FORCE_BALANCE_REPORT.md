# S10 · Fixed-bridge forces and isolated floor rebound

**26 November 2026.** The dry drops with `ibm_weight_interior = 1` fell at 0.952 g instead of 0.999 g, so their rebounds were measured on disks about 5% too light. Binary s3q corrects the gravity split, and its drop is being repeated. The wet force verdict and the four-disk restart are in the [S11 report](S11_FOUR_DISK_CORRECTED_REPORT.md).

**24 November 2026.** The planar solver counted a second storage plane when integrating the contact-line force on a grain. A matched 40° restart confirms that correcting the integration bounds halves that force with identical velocity, pressure and phase fields. At 75° the plane correction alone gives repulsion. A new fixed-disk replay integrating the line force at the nominal radius gives attraction on both grids. The fluid load still varies with resolution. Both dry coupling changes together give a rebound ratio of 0.897 at the pilot step. The S9 four-disk simulations describe the behaviour of the old solver. The physical collapse threshold and final runout remain open. [Four-disk measurements](S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#four-disk-outcomes-on-23-november)

## What the fixed pair measures

Both disks have diameter 3 mm, are fixed in a horizontal row with a surface gap of 0.05 D and have zero applied gravity. The nominal bridge area is 0.042 D², Re = 513.6 and We = 1.21. Positive force denotes attraction. All horizontal forces below are nondimensional per unit span. The equilibrium model gives the same total by a symmetry-plane cut and by differentiating the interfacial energy at fixed area. Its horizontal line load is 2σ sin(θ + β), where β is the filling angle on the disk. The remaining equilibrium load comes from the pressure over the wetted disk. [Bridge model and virtual-work check](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/check_S9_pair_forces.py)

The following means use both disks and the five S9 fields at t = 1.1 through 1.5. The perimeter estimate finds the two crossings of liquid saturation C_L/(1 − C_S) = 0.5 on the nominal circle, then projects surface tension at the prescribed angle. It measures the contact locations and assumes that angle locally. The single-plane column reconstructs the solver's diffuse force density on physical cells. The fluid columns compare the independently reconstructed fluid momentum budget and the recorded immersed-boundary reaction.

| θ | D/h | Equilibrium line | Perimeter line | Single-plane diffuse line | Fluid budget | Recorded fluid reaction |
|---|---:|---:|---:|---:|---:|---:|
| 20° | 100 | 1.296 | 1.351 | 0.751 | 3.421 | 3.285 |
| 40° | 100 | 1.551 | 1.558 | 0.864 | 2.138 | 2.090 |
| 60° | 100 | 1.652 | 1.652 | 0.837 | 0.396 | 0.387 |
| 75° | 100 | 1.614 | 1.613 | 0.816 | −1.028 | −1.009 |
| 20° | 150 | 1.296 | 1.344 | 0.751 | 2.746 | 2.672 |
| 75° | 150 | 1.614 | 1.613 | 0.820 | −0.959 | −0.935 |

At 40°, the old total was 3.817 against 3.114 at nominal equilibrium. Replacing the nominal geometry by the fitted menisci gives 3.345. Substituting the measured pressure jump in the symmetry-plane calculation gives 3.550. The equilibrium pressure contribution on the disk is 1.563, while the solver reports a fluid reaction of 2.090. The measured bridge shape, pressure and numerical force calculation all matter to the comparison. At 75°, the equilibrium pressure contribution is −1.013 and the measured fluid reaction is −1.009. A substantial error in either of two opposing loads can change the sign of their sum. [Paired pressure and geometry measurements](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S9_pair_force_diagnostics.csv) · [Perimeter measurements and threshold sensitivity](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_line_check.csv)

At 40° the fluid budget gives +2.079 from pressure, +0.058 from fluid-side capillarity, +0.001 from advection and less than 0.001 each from viscous stress and acceleration. The residual against the measured fluid reaction is +0.048. The boxes terminate at the pair midplane and extend 0.65 D or 0.80 D around the outer side. The reconstruction uses output-time fields, a finite difference in time and the solver's face-density weighting. Exact closure would require the fluid momentum terms at the Runge–Kutta stages. [Budget data](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_pair_budget.csv) · [Reconstruction](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_pair_budget.py)

Sampling pressure around the disk gives an independent check on the 40° fluid load. Integrating its horizontal projection over the physical circumference gives 1.070 when pressure is sampled at the nominal surface, 2.043 one cell farther out and 2.115 two cells out. The outer samples bracket the recorded reaction of 2.090. At 75° the same three samples give −0.514, −0.954 and −0.995. The surface passes through a steep diffuse pressure transition. The calculation holds the area element fixed while varying sample radius and omits viscous traction. [Pressure quadrature and offsets](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_surface_pressure.csv)

Combining the perimeter line estimate with the existing immersed-boundary reaction gives a diagnostic total of 3.647 at 40°, still 17.1% over nominal equilibrium. At 75° it gives 0.604, within 0.6% on the coarse grid, and 0.678, 12.9% high on the fine grid. The fine 20° result is 4.015 against 4.006. This recombination uses saved fixed-disk fields. It shows why validating the pressure load and testing resolution remain necessary even with a plausible contact-line force.

## Controlled solver replays

The s3m loop included the terminal storage index along the collapsed direction. Each of the two planes received the full slab measure despite NZM = 1. Build s3n integrates over owned physical cells. Build s3o adds two optional diagnostics for planar particle momentum coupling. Both default off. The fixed-pair s3o tests enable the face-reaction option only, summing the actual spread force with the fluid's staggered face density. [Solid force integration](../../../../PARTIES/src/Eulerian/VOF_IBM_wetting.c) · [Reaction calculation](../../../../PARTIES/src/Lagrangian/Lagrangian.c) · [Interior momentum calculation](../../../../PARTIES/src/Lagrangian/Interpolate.c)

The three 40° runs share the same original t = 1.5 checkpoint. Means below cover the four new outputs from 1.5005 through 1.502. The restart output itself is excluded. The 40° u, v, pressure, C_L and C_S arrays at 1.502 matched exactly across all three builds.

| θ | Build | Fluid reaction | Contact-line force | Sum | Nominal equilibrium sum |
|---|---|---:|---:|---:|---:|
| 40° | s3m, original | 2.0661 | 1.7225 | 3.7886 | 3.1137 |
| 40° | s3n, physical cells | 2.0661 | 0.8612 | 2.9273 | 3.1137 |
| 40° | s3o, face reaction | 2.0675 | 0.8612 | 2.9288 | 3.1137 |
| 75° | s3n, physical cells | −1.0083 | 0.8148 | −0.1935 | 0.6004 |
| 75° | s3o, face reaction | −1.0100 | 0.8148 | −0.1951 | 0.6004 |

The additional face-reaction replays finished. At 60° on the coarse grid the total is +1.224. On the fine grid it is +3.400 at 20° and −0.116 at 75°. The sign problem survives refinement at 75°. During the short 40° s3n replay the maximum absolute sum of the opposing disk loads is 0.0101 per span. [All replay components and symmetry residuals](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_replays.csv)

The restart tests isolate the change in load accounting on fixed disks. They cover too little physical time to establish convergence in a freely moving system. [Replay inputs and checkpoints](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S10_force_balance) · [Matched-restart analysis](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_replay_summary.py)

## Why the single-plane contact-line force remains low

A manufactured flat-wall crossing separates the gradient used for the line force from the grid-plane error. Let S be the solid fraction and q the liquid saturation in the available pore space. Set C_L = (1 − S)q, with S increasing from 0 to 1 across the wall and q increasing from 0 to 1 along it. At fixed S the integral of the tangential liquid-fraction gradient is 1 − S. The solver's raw line weight therefore integrates to ∫₀¹ (1 − S) dS = 1/2 per crossing. Using the tangential gradient of q in this manufactured field gives unit weight. Numerical integration gave 0.500000 and 1.000000 to six decimal places at all four angles and all three spacings. The result explains how duplicate integration could mask the normalization error. Curvature, clipping, gradient orientation and overlapping diffuse supports still enter the disk calculation. A replacement needs a curved-disk comparison at both resolutions before use on moving grains. [Manufactured case](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_kernel_check.py) · [Numerical integrals](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_kernel_check.csv)

## Single dry disk

Jobs 561353 and 561354 completed to t = 1.5 with exit code zero. One dry disk fell 0.8 D to mechanical contact with the floor on the pilot grid. The prescribed wall restitution is 0.90. Both runs log every step. Speeds are measured as the disk centre crosses 0.555 D on approach and rebound.

| Δt | Ndt_coll | Incoming speed | Outgoing speed | Outgoing / incoming | Change in vertical kinetic energy, per slab |
|---:|---:|---:|---:|---:|---:|
| 0.000050 | 10 | 1.25912 | 1.34558 | 1.06867 | +0.00235 |
| 0.000025 | 20 | 1.25910 | 1.31410 | 1.04369 | +0.00148 |

Halving the step at fixed nominal contact duration reduces the excess rebound. It persists with a single disk and zero liquid. The logged contact impulses are +0.04936 and +0.04872 per slab, and the immersed-boundary impulses are −0.01453 and −0.01455. After the effective weight is included, the unaccounted impulse is +0.01960 and +0.01959. The grain log omits the interior-fluid momentum correction. In the step-wise work estimate the contact contribution is dissipative in both runs. Attribution of the remaining energy gain requires a separate coupling test. [Impulse and work estimates](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_wall_budget.csv) · [Calculation from every-step outputs](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_wall_budget.py)

## Simulations submitted on 24 November

| Job | Setup | Measurement |
|---|---|---|
| 562155–562157 | 40° original and plane-corrected replays, 75° plane-corrected replay | Isolate duplicate integration |
| 562163, 562164, 562167 | 40°, 75°, 60° fixed, D/h = 100 | Test reaction summed on fluid faces |
| 562171, 562166 | 20° and 75° fixed, D/h = 150 | Repeat the reaction comparison at finer resolution. Job 562171 replaces 562165, which stopped before producing solver output |
| 562168 | Single dry disk, pilot time step, face-weighted fluid reaction | Equal-height rebound |
| 562169 | Same drop, density-weighted interior momentum | Equal-height rebound |
| 562170 | Same drop, both changes | Interaction of the two changes |
| 562172 | Fresh 40° fixed bridge, D/h = 150, Δt = 0.000025, zero gravity, s3o face reaction | Compare pressure, geometry and separated loads with the coarse 40° pair through t = 1.5 |

The next wet comparison is the geometry-based line load and the pressure contribution at 40° on the fine grid, with 75° retained as the force-sign check. The dry comparison uses the three isolated drops against the completed baseline at the same time step. The four-disk 60° and 75° repeats and full columns are deferred until both force and rebound checks support those interpretations.

All eight initial restart comparisons completed, including the replacement 20° fine-grid job.

## Dry coupling results on 24 November

Jobs 562168–562170 and their analysis 562364 completed successfully. The disk crossed the same centre height of 0.555 D on each side of the first impact. The two coupling changes affect the trajectory before contact as well as the rebound. The prescribed dry wall restitution is 0.90.

| Pilot-step coupling | Outgoing / incoming speed | Change in vertical kinetic energy per slab |
|---|---:|---:|
| Original | 1.06867 | +0.002348 |
| Face-weighted reaction only | 1.03117 | +0.001047 |
| Density-weighted interior momentum only | 0.92952 | −0.002142 |
| Both | 0.89735 | −0.003071 |

The density-weighted interior term eliminates the equal-height speed gain at this step. With both changes the measured ratio is 0.00265 below the prescribed value. To test time-step sensitivity, job 562668 repeats the combined drop from rest at Δt = 0.000025 with 20 collision steps, preserving the nominal contact duration. Job 562672 will add that result to the comparison after successful completion. [Dry comparison and half-step result](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_dry_results.md)

The particle checkpoints store the interior momentum used at the last Runge–Kutta stage. Its change from t = 1.2 to 1.4 gives the integrated interior-fluid correction across a window containing the whole impact. In the combined run the vertical momentum change is +0.044677 per slab. Contact contributes +0.048900, the fluid-face reaction −0.015820, effective weight −0.002600 and interior momentum +0.014197. The absolute residual is below 7 × 10⁻¹¹ in each of the five completed runs. This closes the vertical impulse over the checkpoint window. The equal-height energy comparison uses the shorter window bounded by the two height crossings. [Five checkpoint balances](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_dry_checkpoint.csv) · [Calculation](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_dry_checkpoint.py)

## Curved-disk contact-line test

On saved S9 fields the flat-wall saturation-gradient prescription overpredicts the line load at low angles. At 40° and D/h = 100 the result ranges from 1.850 to 1.918 as the denominator floor varies from 0.05 to 0.001. The two perimeter crossings give 1.558. A second quadrature integrates the tangential saturation gradient across a cosine-weighted band centred on the nominal disk circumference. Its radial weight integrates to one and its inward normal follows the known disk geometry. The table uses half-width 2h, a pore-fraction floor of 0.001 for the rim calculation, both disks and the five fields from t = 1.1 to 1.5. All forces are horizontal per unit span, positive in attraction.

| Angle | D/h | Conditional gradient with diffuse solid, floor 0.01 | Nominal-radius band | Perimeter crossings |
|---|---:|---:|---:|---:|
| 20° | 100 | 1.604 | 1.360 | 1.351 |
| 40° | 100 | 1.905 | 1.583 | 1.558 |
| 60° | 100 | 1.712 | 1.661 | 1.652 |
| 75° | 100 | 1.661 | 1.620 | 1.613 |
| 20° | 150 | 1.610 | 1.348 | 1.344 |
| 75° | 150 | 1.692 | 1.620 | 1.613 |

Across these six cases, the nominal-radius calculation agrees with the perimeter projection to within 1.7%. Both methods use the prescribed contact angle. The comparison checks line integration at the observed contact locations. Pressure and total force provide independent checks. [Cell and perimeter quadratures](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_curved_kernel.py) · [Per-disk data with band widths 1.5h, 2h and 3h](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_curved_kernel.csv)

## Nominal-radius solver replays

Experimental build s3p implements the 2h band in the planar particle force calculation, behind the input option `ccf_disk_rim` (default 0). It retains s3o's face-weighted reaction in these tests. Each case restarts a fixed pair from the same t = 1.5 checkpoint as its s3o control. The means use the four new outputs over t = 1.5005–1.502.

| Angle | D/h | Fluid reaction | Line load | Total attraction | Nominal equilibrium total |
|---|---:|---:|---:|---:|---:|
| 40° | 100 | 2.0675 | 1.5842 | 3.6517 | 3.1137 |
| 75° | 100 | −1.0100 | 1.6192 | 0.6093 | 0.6004 |
| 75° | 150 | −0.9355 | 1.6187 | 0.6832 | 0.6004 |

The 75° line loads differ by 0.0006 between grids. The fluid reaction accounts for the change in total attraction from 1.5% above equilibrium on the coarse grid to 13.8% above on the fine grid. At 40° the line load is within 1.7% of the perimeter estimate (1.5580), but the recorded sum remains 17.3% above nominal equilibrium. For all three tests, u, v, pressure, all three phase fractions and the recorded fluid reactions match s3o exactly at all four output times. Job 562669 completed at 40° after restarting on node123. The fine 75° job was 562671. Coarse job 562670 failed at launch and replacement 562673 completed. [Implementation](../../../../PARTIES/src/Eulerian/VOF_IBM_wetting.c) · [Measured loads and field differences](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_rim_replays.csv) · [Replay analysis](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_rim_replays.py)

## Fine 40° bridge in progress

Job 562172 has passed t = 0.5 of 1.5. The first five outputs permit a matched early comparison at t = 0.1–0.5. The coarse case uses s3m and the fine case uses s3o. The pressure probe and shape fit use the same midplane definitions on each grid. A negative pressure jump means lower pressure in the bridge liquid than in the surrounding gas.

| D/h | Measured pressure jump | Jump from fitted curvature | Force from pressure probe | Force from fitted shape | Fluid reaction | Perimeter line |
|---|---:|---:|---:|---:|---:|---:|
| 100 | −4.151 | −3.586 | 3.582 | 3.319 | 2.226 | 1.558 |
| 150 | −3.529 | −3.435 | 3.289 | 3.246 | 1.752 | 1.555 |

Refinement reduces the pressure–curvature mismatch from 0.565 to 0.094 over this early window. Adding the fine fluid reaction to the perimeter line gives 3.307, 6.2% above nominal equilibrium (3.114). The late-time t = 1.1–1.5 comparison will be written by dependent job 562365. Four-disk repeats and the full column remain on hold pending the late pressure comparison and the half-step dry rebound. [Early pressure and geometry](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_early40_diagnostics.csv) · [Early line loads](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_curved_early40.csv) · [Late-time results](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_wet_results.md)

## Interface-width control at 75°

The five late S9 snapshots give a control-volume pressure contribution of −1.053 at D/h = 100 and −0.985 at D/h = 150. The corresponding fluid-side capillary contributions are +0.025 and +0.027. Sampling the pressure two cells outside the nominal circumference gives loads of −0.995 and −0.941. Both independent measurements locate most of the grid difference in the pressure load. The original refinement changed the cell size, interface width (Cn from 0.0075 to 0.0050) and Cahn–Hilliard Péclet number (120 to 180). [Pressure and force budgets](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_pair_budget.csv) · [Perimeter pressure samples](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/data/S10_surface_pressure.csv)

Job 562676 runs a fresh 75° fixed pair at D/h = 150 with Cn = 0.0075, Pe_CH = 180 and Δt = 0.000025. This restores the coarse physical width while holding the fine grid, Péclet number, time step, nominal area and gap fixed. The width enters both the evolved diffuse fields and their initialization. Job 562677 will compare initial and final liquid integrals, pressure, curvature and loads after successful completion. [Run and input](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S10_force_balance/pair75_h150_cn0075) · [Width comparison](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/S10_width75.py)
