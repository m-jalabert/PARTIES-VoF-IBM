# Repaired-Yang P2 refinement — October 6, 2026

**Job 21093999 completed normally to t ≈ 8.3. Settling passes, but deep
transport and full numerical acceptance still fail.** The repaired Yang
operator preserves net melting at both resolutions. Refinement reduces
salinity overshoot, the salt-budget jump and unintended wake ice, without
removing them. The early interface bend also depends appreciably on the
refinement. A new audit of early fields reveals a startup ice-rigidity failure
that the October 5 sampling did not cover.

The next useful work is a short initialization/capacity and phase-transport
diagnostic, followed by a validated repair. The expensive bottom continuation
and larger production remain deferred. No new simulation was submitted in
this analysis; the queue is empty.

The [paired 2D/3D movies and comparison graphs](../media/yang_refinement_24_32/README.md)
show the repaired 24- and 32-cell runs on matched saved particle depths.

## Run, comparison and cost

| Item | Result |
|---|---|
| Refined run | `run_p2_yang_short_21093999`, 32 cells per grain diameter |
| Baseline | `run_p1b_yang_21021157`, repaired 24-cell Yang, continuation 21061279 |
| Matched controls | strip24 Yang 21019101; strip32 Yang 21093997 |
| Control area scaling | 2,304 and 4,096, respectively |
| Refined job | COMPLETED, exit 0:0, 13:40:11 on 640 ranks |
| Finish, Pacific time | October 6, 09:37:38 |
| Charge | **8,748.62 SU**, within the 11,520-SU cap |
| Final profile / grain time | 8.30450635 / 8.30200635 |
| Checkpoint | t = 8.29950635, step 3,350, output 83; Resume/Data/Particle times agree |
| Final refined grain clearance | **3.28377 d = 0.657 mm**, no bottom contact |
| Live allocation balance | **35,570.3 SU**, no outstanding job cap |

The input comparison confirms identical dimensional physics and identical
build_v3 binaries (SHA256
`eb4090d9820474bce53201f76fa442bf020f546ea9d10eaf3e72ff2b8c4adabd`).
The declared changes are grid spacing, Cn and melt-band width reduced by 25%,
Pe_CH adjusted consistently, and timestep cap halved. Restart/endpoint differ
as planned. This is a **combined space/time/interface-width screening test**;
it does not isolate those errors or establish a convergence order.

Each grain run is subtracted from its own control at matching times. The
settling and penetration comparisons use common particle-centre depths
**2–16.216 d**, with bottom clearance at least 3 d. This removes timing shifts
and excludes both the immediate ice vicinity and close bottom approach.

## Settling, penetration and scalar fluxes

Settling changes by **0.3995% of the peak speed**, passing the declared 2%
limit. Terminal averages over the common t > 4, wall-clear segment are
14.3623 mm/s at 24 cells and 14.3420 mm/s at 32 cells.

Penetration is the excess stored tracer volume below a specified depth,
divided by the grain volume π/6. Each difference below is the maximum over
matched particle depths, normalized by the 24-cell peak on that window.
All five baseline peaks exceed the previously used 0.1-grain-volume scoring
floor; the acceptance limit is 5%.

| Tracer below depth | Maximum normalized change | Result |
|---|---:|---|
| 2 d | 0.732% | Pass |
| 4 d | 0.543% | Pass |
| 6 d | 1.279% | Pass |
| 8 d | 3.676% | Pass |
| **12 d** | **15.367%** | **Fail** |

The largest below-12-d difference occurs at particle depth 12.232 d and is
about **0.0326 grain volumes**. Coarsening the refined profile time sampling
by a factor of two changes this diagnostic by only **0.661% of the baseline
peak**, much smaller than the refinement difference. The discrepancy persists
with the same repaired operator on both grids; changing from the default
operator to Yang did not remove the earlier deep-transport sensitivity.

The liquid-weighted velocity/scalar covariance profiles also remain sensitive.
Profiles are interpolated onto the refined vertical grid and compared below
2 d and above y = 3.5, at matched particle depths. Each percentage uses the
larger of the two profile peak magnitudes. These are covariance-profile
differences, not percentages of total salt or meltwater transported.

| Particle depth | Temperature flux change | Salinity flux change | Tracer flux change |
|---|---:|---:|---:|
| 4 d | 2.79% | 4.04% | 3.24% |
| 8 d | 2.18% | **11.13%** | 4.80% |
| 12 d | 2.88% | **55.89%** | **23.19%** |
| 16 d | 4.80% | **71.53%** | **36.24%** |

Deep salinity covariance has a small absolute scale: at particle depth 16 d,
the larger peak is 1.956×10⁻⁴ and the largest absolute difference is
1.399×10⁻⁴ in code units. This weak scale explains why its relative difference
is much larger than that of temperature; it still misses the declared target.
The matched no-grain controls differ by at most about 5.7×10⁻⁶ in mean S or
tracer below 2 d at sampled times 1, 4 and 8. The background is therefore not
showing a comparable deep change, although that alone does not isolate the
error mechanism in the grain wake.

![Refinement, net melt and pressure cost](../results/yang_refinement_24_32/F12_yang_refinement.png)

## Melting and the curved interface

At the common endpoint t = 8.3045, net ice loss is **0.185746 d³** at 24 cells
and **0.187706 d³** at 32 cells, a **1.055%** difference. The controls lose
0.180590 and 0.183283 d³ after area scaling. Both resolutions melt overall;
the refined loss corresponds to about **0.587 µm of mean retreat** across
the 64-d² shelf area.

The video's downward bulge is much larger than that mean retreat. Subcell
interpolation of the central 50%-ice contour, excluding sediment, across all
84 saved frames on each common window gives:

| Resolution | Peak downward protrusion | Time | Protrusion in grid cells |
|---|---:|---:|---:|
| 24 cells/d | **19.387 µm** | t = 2.399, 65.7 ms | 2.326 |
| 32 cells/d | **15.093 µm** | t = 2.600, 71.2 ms | 2.415 |

The dimensional bulge shrinks by **22.2%** while remaining roughly the same
size in grid/interface-width units. This supports substantial numerical
interface-width sensitivity. It does not prove that the bulge vanishes in the
sharp-interface limit, or isolate width from timestep/grid effects. The phase
field is advected and relaxed while bulk ice is damped; this model has no
elastic shelf-bending calculation. The curved contour should be shown as a
model response under evaluation, not a validated physical deformation of ice.

![Interface shape and weighted salt inventory](../results/yang_refinement_24_32/F13_yang_interface_salt.png)

## Conservation, extrema and early rigidity

Full physical-cell slabs were audited at eleven saved times per run,
including early states before t = 0.7. High duplicated planes are excluded.
The 24-cell t ≈ 0.1 selection is its early restart field at t = 0.01527;
actual times are recorded in the JSON. Field extrema and rigidity are sampled,
not certified across every stored field or timestep.

| Check, common early/deep window | 24 cells/d | 32 cells/d |
|---|---:|---:|
| Sampled T/S/tracer/phase/velocity fields | Finite | Finite |
| Maximum relative capacity-weighted salt drift | **1.6935×10⁻⁴** | **1.3993×10⁻⁴** |
| Final capacity-weighted salt change | −0.17409 | −0.14250 |
| Maximum sampled liquid salinity | **1.03935** | **1.02190** |
| Minimum sampled liquid tracer | 3.22×10⁻¹⁵ | 3.22×10⁻¹⁵ |
| Minimum tracer including ice-side cells | −9.69×10⁻⁶ | −9.43×10⁻⁶ |
| Maximum integrated negative tracer magnitude (d³) | 3.17×10⁻⁶ | 2.55×10⁻⁶ |
| Maximum ice volume below depth 0.5 d (d³) | **0.00555** | **0.00212** |
| Maximum sampled bulk-ice/domain speed ratio | **4.82%** | **3.74%** |

Salt is audited using the implemented inventory
`Q = integral((clip(C_L+C_S,0,1)+1e-6)*S)`, including the grain extension.
The 10⁻⁸ target is still missed. Matched control drifts through saved t ≈ 8
are 6.09×10⁻⁸ and 4.83×10⁻⁸: much smaller than the coupled case, but also
above that strict original target. The inherited unweighted salt integral
remains a separate diagnostic, not this conservation test.

Overshoot occurs at the grain surface: the refined sampled maximum has
C_L = 0.96373, C_S = 0.03627, near (4.016, 4.891, 3.984) at t ≈ 8. Wake ice
falls by about 62%, yet is not eliminated. Neither observation closes its
acceptance issue.

**Correction to the earlier rigidity conclusion:** the October 5 audit's
sampled ≤0.806% result covered t ≥ 0.7 and later frames. Newly audited early
states exceed the 1% criterion at both resolutions. At matched t ≈ 0.2, the
ratios are **2.16% and 2.72%**. The refined ratio is still 1.13% at t ≈ 0.5,
then falls to 0.70% at t ≈ 0.7 and roughly 0.013% near the endpoint. Thus
later sampled rigidity passes, but a claim of full-run rigidity acceptance is
unsupported. The separately quoted early maxima occur at different times.

The refined signed tracer/net-melt budget mismatch is **8.84×10⁻⁷ relative**,
and the boundary-flux-corrected heat error is **6.07×10⁻¹⁰** under the B.2
normalization; both pass their declared limits. The signed tracer source also
represents freezing. Its central-slice minimum at the final field lies on the
ice side, y = 20.4531, with C_L ≈ 7.51×10⁻⁴ and local negative superheat.
This differs from a negative concentration in bulk liquid. The sampled bulk
liquid tracer is positive; clipping the signed ice-side values would break the
measured budget. Zero-liquid profile means/covariances can legitimately be NaN;
the compared liquid flux rows are finite.

## Startup salt-capacity diagnosis

Most of the salt-inventory drop is already present in the first saved positive
time. Initial fields have nonzero C_L in cells with C_S ≥ 0.05, while the
actual-ice transport reconstructs C_L = 0 there. The Yang capacity function
uses C_L+C_S directly, so this phase projection changes the capacity used in
the salt inventory. A counterfactual calculation from the initial field gives:

| Resolution | Observed initial Q drop | Predicted ∫support S·C_L drop | Predicted / observed |
|---|---:|---:|---:|
| 24 cells/d, first t = 0.01527 | 0.206431 | 0.205435 | **99.52%** |
| 32 cells/d, first t = 0.09951 | 0.169773 | 0.169905 | **100.08%** |

This is strong evidence for an **initialization/mask/capacity consistency
problem**, rather than interpreting the entire jump as a sustained diffusion
solver leak. It does not establish physical salt loss: the inventory includes
an artificial grain-extension region. The implemented-inventory failure is
nevertheless real and cannot be waived by changing the diagnostic afterward.

Even using the first saved positive-time inventory as an additional reference,
subsequent sampled changes reach **2.63×10⁻⁵ and 2.22×10⁻⁵ relative**. This
supplemental calculation does not replace the original t = 0 criterion.
Fixing the initial jump alone would not establish full salt conservation.
The source, phase transport and moving-mask updates need consistent treatment;
a repair must preserve the no-grain gate and default-operator regression.

## Pressure behavior and next work

The refined run has **42 pressure calls at the 2,000-iteration cap**, confined
to t = 0.00025–0.0302, less than 1 ms of physical time. They do not recur
afterward. Maximum recorded divergence is 1.18×10⁻⁸; no parsed outer
projection advance beyond iteration 0 or job failure occurs. Median pressure
cost after t = 1 is roughly 6.8–8.5 s per timestep. Field-to-field cost is
about **881–993 SU per code-time unit** after startup, including writes;
startup raises the full-run average to about 1,054 SU per code-time unit.

This endpoint precedes the original default P2 slowdown near t = 9.2 and has
3.28 d bottom clearance. It therefore provides **no validation of repaired
Yang near-wall pressure conditioning or contact behavior**.

Prioritize a bounded early diagnostic that records salt inventory immediately
before and after initialization, sediment masking, moving-mask remapping,
phase transport and each salt stage. Check that non-ice capacity agrees with
the actual-ice support convention, and distinguish the initial projection
from later conservation error. Use cheap no-grain and moving-grain gates
before rerunning a long column. Then separate timestep from phase-width/grid
sensitivity of the wake, interface shape and deep tracer transport. Keep the
expensive bottom approach and larger production conditional on those results.

## Reproduction and artifacts

```bash
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 scripts/compare_yang_p2.py \
  --out /anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/analysis_yang_p2_20261006
```

Normal runs reuse the per-frame full-field JSON caches. `--profiles-only`
omits full-field health; do not use it to claim that those gates were audited.
The script reads saved outputs and never submits or modifies simulations.

Compact results are in [yang_refinement_24_32/](../results/yang_refinement_24_32):
summary, sampled inventories, controls, interface histories, matched-depth
transport and flux CSVs, pressure histories, figures, script copy, manifest,
accounting and verification. The complete simulation fields remain in scratch.
The prior 24-cell results and supervisor videos remain available; their study
interpretation should include the new early-rigidity and interface-sensitivity
findings above.
