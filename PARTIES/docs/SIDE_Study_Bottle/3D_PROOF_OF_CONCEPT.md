# Bottle side study: 3D buoyant sphere in a neutral suspension

**Status: proposed setup for review; no simulation submitted.** Prepared 2026-12-09
from the Anvil checkout of `PhaseChange-ECCO`, commit
`8d08d2368d16d139dee80ca3a5b92607a6ef2f03`.

## Objective and scope

Test Eckart's first proposed mechanism: release a relatively large, positively
buoyant rigid sphere near the bottom of a closed container filled with a quiescent
liquid and smaller, neutrally buoyant spheres. Look for upward suspension motion
near the rising sphere and downward return motion near the sidewalls.

This is a **single-fluid, particle-resolved, fully three-dimensional** calculation.
The large sphere is a rigid surrogate for a future bubble. There is no free
surface, gas, drainage, bottle neck, surface tension, melting, heat transfer, or
salt transport. A rectangular closed vessel is the proposed first geometry; the
sketch mentioned in the email was not supplied, so its dimensions and shape have
not been inferred. Recirculation is a hypothesis to measure, not a guarantee that
every neutral particle moves in the same pattern at every instant.

Keep the study on the existing branch for now. It can use the single-fluid IBM
machinery already present in this source tree, with a separate build and run
directory. The JFM phase-change campaign remains on Anvil; the later multiphase
bottle work belongs with the POD effort described by Maxime.

## What the source supports, and the prerequisite it does not yet support

### Different sizes are supported; different mobile densities need input support

Size and density are independent properties. Each row in `p_mobile.inp` supplies
its own radius, so one large sphere and many equally sized small spheres are
already supported. However, the current initialization gives all those mobile
spheres the same `[particle] rho_s`, which is the particle/liquid density ratio.

| Global `rho_s` in the current code | Large sphere | Small spheres |
|---|---|---|
| `1.0` | Neutrally buoyant | Neutrally buoyant |
| `0.9` | Positively buoyant | Positively buoyant |
| Greater than `1.0` | Negatively buoyant | Negatively buoyant |

These describe buoyancy relative to the liquid, not a guarantee of instantaneous
motion in that direction: fluid motion and contacts also affect trajectories.
A larger sphere has both more mass and more displaced-liquid volume. Increasing
its size alone cannot turn a neutrally buoyant material into a positively
buoyant one. In dimensional form:

```text
Weight plus buoyancy = (ρ_particle − ρ_fluid) × particle volume × gravity vector
```

The requested case therefore needs **two sizes and two density ratios**:
one sphere with diameter 1 and density ratio 0.9, and 200 spheres with diameter
0.5 and density ratio 1.0. The solver already stores density on each particle
and uses it in the motion equations. The limitation is that the existing input
and initialization path assigns the same value to every mobile particle; it is
not a fundamental limitation of the particle model. The extension described
below would supply and preserve the two different values.

### Source evidence and required extension

The current source contains 3D spherical particles, particle-fluid feedback,
rotation, lubrication, and particle-particle/particle-wall contact. However, this
exact mixed-density experiment **cannot currently be selected using only the
existing inputs and flags**:

| Source evidence | Consequence |
|---|---|
| [`ParticleInput_inp`](../../src/IO/ParticleInput.c) reads `x y z R` in the ordinary particle mode. | There is no density column in the current ordinary input format. A fifth number would corrupt subsequent reads. |
| [`Particle_calc_derived_data`](../../src/Lagrangian/Particle.c) assigns every particle `rho_s = params->rho_s`, then calculates its mass and inertia. | All mobile spheres currently receive the same density ratio, irrespective of size. |
| [`Lagrangian_evaluate_fluid_forces`](../../src/Lagrangian/Lagrangian.c) uses each particle's `p->rho_s` in the reduced-gravity force. | The force calculation already has the appropriate per-particle quantity, but initialization must populate it correctly. |
| [`ParticleInput_h5`](../../src/IO/ParticleInput.c) calls the same derived-data routine; [`ParticleOutput_h5_data`](../../src/IO/ParticleOutput.c) does not currently write `rho_s`. | Density support must also survive restart, not just the initial input read. |
| [`Boundary.h`](../../src/Include/Boundary.h) currently selects `TWOD_CARTESIAN`, `PERIODIC_Z_NOSLIP_BOX`, VOF/diffuse phase change and scalars; `LAG_PARTICLE_RESOLVED` is OFF. | The current header configuration is unsuitable. Existing executable flags have not been audited; build a dedicated executable. |

**Required preparation before this case can run:** add backward-compatible
per-mobile-particle density input, retain the existing global `rho_s` as the
legacy default, and derive mass and inertia from the selected particle density.
A proposed ordinary-mode format is `x y z R rho_ratio`, parsed by complete lines;
four-column legacy rows must retain their old meaning. Preserve existing swimmer
and release formats explicitly. Persist density in particle HDF5 output/restart
and verify MPI migration/ghost copies preserve it. Reject nonpositive or
nonfinite densities. For older restarts lacking density, use the documented
global fallback. This document does not implement that extension.

`rho_prImp` is for fixed-particle pressure-imposed configurations, not a second
mobile species. Giving all spheres `rho_s < 1`, changing gravity, or prescribing
the large sphere's velocity would not reproduce the requested two-density
experiment. No new physics branch is necessary merely to document the study,
but the input extension and a dedicated build are prerequisites to submission.

## Nondimensional formulation

Equations use plain-text mathematical symbols so they display in a standard
Markdown preview without a LaTeX renderer. In the equations, `u`, `U_i`, `X_i`,
`Ω_i`, forces, torques and `g*` are vectors; `·` is a dot product, `×` is a cross
product, `∇` is the spatial gradient, and `∇²` is the Laplacian. Subscripts use
underscores, and `sqrt(...)` denotes a square root.

Let the dimensional large-sphere diameter be `D`, liquid density `ρ_f`,
kinematic viscosity `ν`, gravitational acceleration magnitude `g`, and
large-sphere density ratio `s_b = ρ_b / ρ_f < 1`. Use

```text
Reference velocity:    U₀ = sqrt((1 − s_b) g D)

Dimensionless position: x* = x / D
Dimensionless time:     t* = t U₀ / D
Dimensionless velocity: u* = u / U₀
Dimensionless pressure: p* = p′ / (ρ_f U₀²)
```

Here `p′` is pressure with the liquid hydrostatic component removed.

| Quantity | Reference scale |
|---|---|
| Force | ρ_f U₀² D² |
| Torque | ρ_f U₀² D³ |
| Mass | ρ_f D³ |
| Moment of inertia | ρ_f D⁵ |
| Angular velocity | U₀ / D |

Drop stars below except on the dimensionless gravity vector `g*`.
Positive `y` is upward, and `e_y` is the upward unit vector:

```text
Re₀ = U₀ D / ν = Ga_b

g* = −e_y / (1 − s_b)
```

`[flow] Re` is `Re₀`, and `[particle] grav` is `g*`.
For the proposal `s_b = 0.9`, `grav = {0,-10,0}`, not `{0,-1,0}`.
The measured instantaneous sphere Reynolds number is
`Re_b(t) = Re₀ |U_b(t)|`; it need not equal the input value.

### Liquid and immersed boundaries

```text
Continuity:    ∇ · u = 0

Momentum:      ∂u/∂t + (u · ∇)u = −∇p + (1/Re₀) ∇²u + f_IBM
```

The liquid has constant density and viscosity. Its uniform gravitational force
is absorbed into hydrostatic pressure; there is no Boussinesq or VOF gravity
source in this setup. The velocity boundary conditions are:

```text
On every vessel wall:    u = 0

On the surface of sphere i:
                        u(x) = U_i + Ω_i × (x − X_i)
```

All six walls are impermeable and no-slip. Pressure uses the solver's compatible
projection boundary treatment and pressure reference, not prescribed pressure
at an inlet or outlet. Initially `u = U_i = Ω_i = 0`.
The buoyant sphere is already present at `t = 0` and released from rest; no
insertion transient or imposed startup velocity is needed.

### Rigid-particle motion

For nondimensional radius `a_i` and density ratio `s_i`, define:

```text
Volume:                 V_i = (4π/3) a_i³
Mass:                   m_i = s_i V_i
Moment of inertia:      I_i = (2/5) m_i a_i²
```

The translational and rotational equations are:

```text
Position:       dX_i/dt = U_i

Translation:    m_i dU_i/dt = F_h,i + (s_i − 1) V_i g* + F_c,i

Rotation:       I_i dΩ_i/dt = T_h,i + T_c,i
```

The subscripts `h` and `c` denote hydrodynamic and short-range interaction terms,
respectively. Let `n` point outward from solid to liquid, `r = x − X_i`, and
`I` denote the identity tensor. The reduced-pressure stress and surface forces
are:

```text
Stress:         σ = −p I + (1/Re₀) [∇u + (∇u)ᵀ]

Fluid force:    F_h = ∫_surface (σ · n) dA

Fluid torque:   T_h = ∫_surface [r × (σ · n)] dA
```

Here `∫_surface` means integration over the particle surface. Equivalently,
IBM evaluates reaction forces with fictitious interior-fluid corrections;
`∫_V_i` denotes integration over the volume occupied by sphere i:

```text
F_h,i = −∫_V_i f_IBM,i dV
        + d/dt [∫_V_i u dV]

T_h,i = −∫_V_i (r × f_IBM,i) dV
        + d/dt [∫_V_i (r × u) dV]
```

These are the continuum counterparts of the IBM reaction and `Int_U` /
`Int_Omega` corrections in `Lagrangian.c`; actual forcing uses discrete markers.
Retain these corrections for light and neutral particles. The inspected update
divides by `m_i` and `I_i`, not by `s_i − 1`; exact `s_i = 1` does not
introduce that algebraic singularity. Numerical stability at `s_b = 0.9` still
requires the short checks below.

For each small sphere, `s_i = 1`, so its reduced-gravity force is exactly zero.
For the large sphere:

```text
Buoyancy plus weight = (0.9 − 1) V_b (−10 e_y) = +V_b e_y
```

The driving force is upward. Neutral particles retain finite inertia, rotation,
hydrodynamic coupling and contacts; they are not passive tracers.

### Short-range interactions

Use the collision framework of Biegert, Vowinckel & Meiburg (2017),
[*A collision model for grain-resolving simulations of flows over dense, mobile,
polydisperse granular sediment beds*](https://doi.org/10.1016/j.jcp.2017.03.035),
JCP **340**, 105–127 ([open manuscript](https://arxiv.org/html/1608.03566)).
It combines normal lubrication, adaptive nonlinear normal contact and tangential
frictional contact. The study parameters below are proposed numerical choices,
not measured material properties for a particular bottle suspension.

For the specific implementation, consult
[`lubrication.c`](../../src/Lagrangian/collision_models/lubrication.c),
[`actm.c`](../../src/Lagrangian/collision_models/actm.c),
[`lin_tan.c`](../../src/Lagrangian/collision_models/lin_tan.c), and
[`Collision.c`](../../src/Lagrangian/Collision.c). In dimensionless form:

```text
Normal lubrication:
    F_lub,n = −[6π a_eff² / (Re₀ max(h_g, ε a_mean))] v_rel,n

Normal contact:
    F_contact,n = −k_n δ^(3/2) n − d_n v_rel,n
    δ = max(−h_g, 0)

Effective radius:       a_eff  = a_i a_j / (a_i + a_j)
Mean radius:            a_mean = (a_i + a_j) / 2
```

Here `h_g` is the surface gap, `n` points toward the partner, `ε` is the
`roughness` parameter, and `v_rel,n` uses the code's particle-minus-partner
convention. For a wall, both radii reduce to `a_i`. Lubrication acts in the
non-contact near-gap region up to `lub_range` times the grid spacing, with the
denominator clamped using `roughness`; contact uses the negative-gap branch.
ACTM chooses `k_n` and `d_n` using effective mass, impact speed, restitution and
collision time, including its low-impact-speed safeguards.

Tangential contact starts from:

```text
F_t,trial = −k_t ξ_t − d_t v_rel,t
```

The history displacement `ξ_t` is rotated into the contact plane and the force
is limited by the static/kinetic Coulomb rule. Tangential contact also
contributes torque. Use `LIN_TAN`; `ATFM` is a different option. Tangential
lubrication is OFF in this baseline. Contact and lubrication are already
included in `F_c` and `T_c`; do not add a separate point-particle drag law.

## Proposed first 3D case: BOTTLE_POC_3D_01

All lengths and times below use the scales above. Values are a reviewable
starting point, not a resolution-converged result.

| Quantity | Proposed value |
|---|---|
| Vessel `L_x × L_y × L_z` | `4 × 8 × 4`, closed rectangular box |
| Large sphere | Diameter 1, density ratio 0.9, initial center `(2,1,2)` |
| Neutral suspension | 200 spheres, diameter 0.5, density ratio exactly 1 |
| Neutral solid volume / vessel volume | `200 × (π/6) × 0.5³ / 128 = 0.10227`, about 10.23% |
| Total solid fraction including large sphere | About 10.64% |
| Gravity and viscosity scale | `grav={0,-10,0}`, `Re=50` |
| Grid | `128 x 256 x 128`, 4,194,304 physical cells, `Δ = 1/32` |
| Diameter resolution | 32 cells across large sphere; 16 across each small sphere |
| Initial conditions | Liquid and all particles at rest; no initial contacts |
| Placement | Reproducible random suspension; seed `20261209`; surface gaps at least `2Δ` to other spheres and all walls |
| Time step | CFL 0.3, initial and maximum `Δt = 0.001`; adaptive reduction permitted |
| End time | `t = 30` initially; assess circulation before the large sphere reaches the lid |
| Output | Full 3D fluid and particle snapshots every 0.1 time unit |

A later grid check can use `192 x 384 x 192` (48/24 cells per diameter) with
identical physical positions. Do not interpret the first 16-cell suspension
calculation as a quantitative convergence study. Do not assume a terminal speed
or lid-arrival time in this confined suspension.

### `parties.inp` proposal

The keys below exist in [`src/IO/default.inp`](../../src/IO/default.inp).
This deck describes the intended case **only after per-particle density support
is added**. Without that extension, `rho_s=1.0` makes the large sphere neutral
too, so the system has no intended buoyant driver.

```ini
[geometry]
xmin = 0
xmax = 4
ymin = 0
ymax = 8
zmin = 0
zmax = 4

[grid]
NXM = 128
NYM = 256
NZM = 128
ImportGridFromFile = 0

[simulation]
time_max = 30
output_time_interval = 0.1
default_dt = 0.001
max_dt = 0.001
constant_dt = 0
cfl = 0.3
ghost_nodes = 3
resume = 0
freeze_velocity = 0

[flow]
Re = 50
dp_dx = 0
vel_init_type = 0
startup_time = 0
startup_velocity = {0,0,0}
startup_init = 0

[particle]
rho_s = 1.0
grav = {0,-10,0}
F_release = -1
e_dry_wall = 0.97
e_dry_particles = 0.97
Ndt_coll = 10
mu_k = 0.15
mu_s = 0.8
PoissonsRatio = 0.22
roughness = 0.003
lub_range = 2.0
N_forcing_loops = 3
N_heating_loops = 0
N_impheating_loops = 0
D50 = 0.5
Co = 0

[lsolve]
P_CG_ETOL = 1e-7
P_CG_MAXIT = 300
CG_ETOL = 1e-9
CG_MAXIT = 120

[output]
output_vfu = 0
output_vfv = 0
output_vfw = 0
output_vfc = 1
```

`SUBSTEP` uses 15 particle substeps per fluid step, distributed 8/2/5 over the
fluid RK stages. The collision routines compensate for that internal step
division: `Ndt_coll=10` means a nominal collision duration of ten fluid time
steps, not ten particle substeps. No `[vof]`, `[phase_change]`, `[eos]` or `[conc]`
block is needed with the corresponding physics flags OFF.

### Particle and stop files

The current valid ordinary format of `p_mobile.inp` is a count followed by
exactly that many `x y z R` rows. The radius, not diameter, is the fourth value.
With zero fixed particles, the first mobile row is particle ID 0. The planned
extended file has 201 rows, ID 0 being the buoyant sphere:

```text
201
2.0 1.0 2.0 0.5 0.9
```

Append 200 generated rows of `x y z 0.25 1.0`. **This is a format illustration,
not a complete file, and the fifth column is not supported by today's reader.**
Do not append it to an existing four-column file before implementing the parser.
Use the following exact construction to define the proposed positions; it
returns in-memory rows and does not write a simulation input:

```python
import math
import random

rng = random.Random(20261209)
box = (4.0, 8.0, 4.0)
gap = 2.0 / 32.0
rows = [(2.0, 1.0, 2.0, 0.5, 0.9)]
for attempt in range(100000):
    if len(rows) == 201:
        break
    radius = 0.25
    xyz = tuple(rng.uniform(radius + gap, L - radius - gap) for L in box)
    if all(math.dist(xyz, p[:3]) >= radius + p[3] + gap for p in rows):
        rows.append((*xyz, radius, 1.0))
assert len(rows) == 201
assert all(min(p[d] - p[3], box[d] - p[d] - p[3]) >= gap
           for p in rows for d in range(3))
assert all(math.dist(p[:3], q[:3]) >= p[3] + q[3] + gap
           for i, p in enumerate(rows) for q in rows[i + 1:])
```

For both `p_fixed.inp` and `stop.inp`, the entire initial file is:

```text
0
```

These are separate files. The first means no fixed particles; the second means
continue running. The vessel walls come from the boundary configuration, not a
fixed-particle shell. After approval, freeze and archive the generated rows and
their checksums; the seed alone is not the final run artifact.

## `Boundary.h`: flags ON for the proposed build

Apply these selections only in a dedicated build copy of this branch. This is
a specification, not an edit to the active JFM header. Set the existing
definitions at their normal locations; appending overrides after the derived
macro checks can leave inconsistent macros behind.

| Explicit flag ON | Purpose |
|---|---|
| `NOSLIP_BOX` | Six stationary, impermeable no-slip walls |
| `GRID_UNIFORM` | Uniform cubic cells for resolved-particle IBM |
| `CG_SOLVE` | Implicit viscous solve; derives `FULLY_IMPLICIT` |
| `USE_HYPRE` | Retain the available CPU pressure-solver backend configuration |
| `LAG_PARTICLE_RESOLVED` | Resolved spherical particles and fluid-particle coupling |
| `SUBSTEP` | Resolve particle contacts with particle substeps |
| `ACTM` | Adaptive nonlinear normal spring-dashpot contact |
| `LIN_TAN` | History-dependent tangential contact with friction |
| `LUBRICATION_NORMAL` | Unresolved normal near-contact lubrication |
| `LAG_MARKER_FLAG` | Disable conflicting particle/wall IBM markers at close approach |

The expected effective physical/numerical flags also include
`LEFT_WALL_VELOCITY_NOSLIP`, `RIGHT_WALL_VELOCITY_NOSLIP`,
`BACK_WALL_VELOCITY_NOSLIP`, `FRONT_WALL_VELOCITY_NOSLIP`,
`BOTTOM_WALL_VELOCITY_NOSLIP`, `TOP_WALL_VELOCITY_NOSLIP`,
`FULLY_IMPLICIT`, and `STORE_COLLISION`, derived by the header. A fully 3D
Cartesian run is selected by disabling both dimensional reductions; there is
no additional `THREED` flag to invent.

Required OFF selections:

| Flags OFF | Reason |
|---|---|
| All boundary presets except `NOSLIP_BOX`; `XPERIODIC`, `YPERIODIC`, `ZPERIODIC` | Closed vessel, no periodic return route or open boundary |
| `TWOD_CARTESIAN`, `AXISYM_RZ`, `AXISYM_NO_SWIRL`; effective `TWOD_MODE` absent | Full 3D suspension |
| `VOF`, `VOF_PLIC`, `VOF_CICSAM`, `VOF_DIFFUSE`, `VOF_IBM`, `VOF_GRAVITY`, `SURFACE_TENSION`, `VOF_WETTING` | Single homogeneous liquid; disabling only parent `VOF` is insufficient because child flags can redefine it |
| `PHASE_CHANGE`, `ICE_PENALIZATION`, `EOS_NONLINEAR`, `CONC_VOF_PHASEWEIGHTED` | No ice, phase change or thermal/solutal buoyancy |
| `CONC`, `BOUSSINESQ`, `IBM_SCALAR`, `VOF_SCALAR`; scalar solver/init extras | No scalar equations |
| All `VOF_DIFFUSE_SEDIMENT_*` options and `VOF_DIFFUSE_SHELL_FRACTION_NONSOLID` | No diffuse sediment/ice coupling |
| `STARTUP`, `PARTICLE_RELEASE`, `SQUIRMER_SWIMMER`, swimming/jet flags | Free motion from rest, no delayed release or active propulsion |
| `ONE_WAY`, `STOKES_DRAG`; compiler `DRY_PARTICLES` absent | Fully coupled wet, resolved-particle dynamics |
| `DRY_COLLISION` | Retain hydrodynamic force and torque during contacts; see the explanation below |
| `DEM`, `ATFM`, `ENABLE_ATFM_ROLLING`, `LUBRICATION_TANGENTIAL`, `ROUGH_COLLISION`, `LAG_MARKER_PRIORITY` | Use the specified contact and marker choices without competing models |
| `COHESION`, `ELECTROSTATIC_REPULSION` | Noncohesive baseline |
| `CONSTANT_MASSFLUX`, `FLUID_OSCILLATION`, `PARTICLE_OSCILLATION`, `TURB_FORCING`, `DOWNWARD_MOVING_WALL` | Buoyancy of the large sphere is the only imposed driver |
| `BICG_SOLVE`, `FULLY_EXPLICIT`, `GPU_PRESSURE_SOLVER` | Use the chosen CPU solver configuration |
| `LES`, `RANS`, `IMMERSED_BOUNDARY` | No turbulence model or separate terrain-boundary machinery |
| `PARTICLE_TRN`, `OUTPUT2D`, `POST_PROCESS` | Baseline uses regular 3D snapshots; avoid per-step particle-file proliferation |

Retain other test/experimental switches OFF. Verify the preprocessed macro list
and startup output from the dedicated build: textual `#define` searches alone
include inactive conditional branches. Header-only preprocessing can check the
selection, but does not establish that the full solver builds or runs.

### Why `DRY_COLLISION` is OFF

The proposed setting is explicitly:

```c
#undef DRY_COLLISION
```

This flag does **not** enable particle collisions and does **not** select
particle density. `ACTM` and `LIN_TAN` select the normal and tangential contact
models; `LUBRICATION_NORMAL` selects normal lubrication. Those remain ON.

In the inspected [`Lagrangian.c`](../../src/Lagrangian/Lagrangian.c), enabling
`DRY_COLLISION` adds a conditional reset of the particle's assembled
hydrodynamic force `F` and torque `T`, including the interior-fluid correction.
The reset occurs when `Collision_above_critical(p)` finds an associated contact
whose stored impact Stokes number exceeds `ST_FLUID_CRIT = 5.0` in
[`Collision.c`](../../src/Lagrangian/Collision.c). Gravity is added afterward;
the separate contact-force and contact-torque accumulators `Fc` and `Tc` are
not zeroed by this flag. This is a high-impact-Stokes-number collision treatment,
not a switch that turns the fluid solver off everywhere.

For this initial suspension proof of concept, leave it OFF to retain
hydrodynamic force and torque through contact. This is an explicit baseline
choice, not a claim that the flag is always inappropriate for immersed
collisions. If a later case targets high-inertia impacts, reconsider this choice
with the collision-model validation.

Two similarly named settings have different meanings:

- `DRY_PARTICLES` selects the separate dry-particle build path, including full
  weight rather than the single-liquid reduced-gravity expression. It is absent
  in this study's build.
- `e_dry_wall` and `e_dry_particles` are material restitution inputs for the
  contact model. They are still needed when `DRY_COLLISION` is OFF: fluid and
  lubrication effects then contribute additional dissipation to immersed
  collisions.

## Evidence to collect and short preflight checks

Before the full 201-particle run, use the dedicated executable for:

1. **Density and restart check:** verify one 0.9-density sphere and 200 exactly
   neutral spheres, their masses/inertias, and unchanged species after restart
   and MPI migration. Check legacy four-column inputs retain their old behavior.
2. **Quiescent neutral control:** all spheres at density ratio 1, initially at
   rest. Confirm no systematic rise, fall or sustained circulation beyond solver
   error. This distinguishes the desired driver from an unintended forcing.
3. **Single rising sphere:** only the large sphere at density ratio 0.9, released
   from rest in the same vessel. Verify upward acceleration and finite, stable
   velocity/force histories. This also checks the sign and scaling of gravity.
4. **Short full-case run:** check finite fields, incompressibility, pressure-solver
   convergence, IBM slip, particle count, wall clearance and contact overlaps.
   Inspect stability at both neutral and light density. Halve the timestep if
   stability or trajectory consistency is questionable; a timestep cap alone
   does not validate light-particle coupling.

Use regular `Data_*.h5` and `Particle_*.h5` snapshots. The existing particle
writer includes positions, radii, velocities, angular velocities and IBM,
interior-fluid and contact force/torque terms. `mobile.dat` returns early for
more than two particles, so it is not the suspension trajectory source. The
planned density extension should add density output for an auditable species
check. Generate XDMF readers with the repository's writer after confirming its
input settings for this single-fluid build.

Deliver a 3D movie with the large sphere and neutral particles distinctly
colored, trajectories colored by initial height, and vertical velocity on the
central planes. Plot the large sphere's height and vertical speed versus time.
For neutral particles, compare mean vertical velocity and displacement in a
central region `r = sqrt((x − 2)² + (z − 2)²) < 1` with a wall region whose center is
less than 0.75 from a sidewall, using a shared interior height band, e.g.
`1.5 < y < 6.5`. Report sample counts and use current position for velocity bins;
use initial position separately when tracking displacement cohorts.

The desired evidence is a sustained interval of upward central motion and
downward near-wall return motion, visible in both liquid and neutral-particle
statistics, before lid contact dominates. An incompressibility check should
use the full cross-sectional volume flux including rigid-particle displacement;
fluid-only flux through a plane intersecting a moving sphere need not be zero.
Do not call the mechanism demonstrated from a sphere trajectory alone.

## Document checks completed

The 49 explicitly listed input keys were checked against `src/IO/default.inp`.
The placement construction was executed in memory and produced all 201 spheres:
minimum particle surface gap 0.064124494 and minimum wall gap 0.063663640, both
above the required 0.0625. All local source links resolve. A temporary header
with the proposed selections passed C preprocessing, including the six derived
no-slip wall flags and absence of the checked 2D, VOF, scalar, periodic and
phase-change flags. The working header was not modified. These are document
consistency checks; the density extension, full compilation and simulation
preflights have not been performed.

## Execution after Maxime's approval

No job, scratch run folder, executable rebuild, source-code change, branch or
commit is created by this document. The existing JFM inputs, executable and
working header must remain available for the active campaign.

After approval, implement and verify the density prerequisite, then stage an
isolated source/build copy and run files under a new study directory such as
`/anvil/scratch/x-mjalabert/SIDE_Study_Bottle/BOTTLE_POC_3D_01/`. Keep the branch
unchanged; record the source revision and any implementation patch. Archive the
exact header, preprocessed flags, executable checksum, inputs, particle seed and
coordinates, compiler/module environment and eventual Slurm script/job ID.

Measure memory, runtime per step and output volume in the short run before
choosing production ranks, walltime and storage. The proposed 4.19-million-cell
grid is a size estimate, not a benchmarked resource request. Use the valid Anvil
allocation and queue established at submission time. Do not use the generic
`make run` target: it copies the VoF_IBM testcase and immediately calls `sbatch`,
which is not this study's staged workflow.

**Review decision:** approve or revise the geometry, density ratio, particle
loading and numerical starting values, with the mixed-density input extension
recognized as required preparation. Submission remains contingent on approval
and successful preflight checks. A deformable bubble and eventual draining
bottle are later stages, outside this first proof of concept.

## Implementation and preflight log (2026-12-09)

**Branch decision.** Maxime chose to commit this study on the current branch
`PhaseChange-ECCO`, next to the JFM campaign, instead of keeping the branch
unchanged as proposed above. That decision supersedes the paragraph above. The
JFM frozen build is not touched; the study builds live in
`/anvil/scratch/x-mjalabert/SIDE_Study_Bottle/builds/` (source revision
`8d08d236` + patch, with `SOURCE_REVISION_and_patch.diff` and `SHA256SUMS`).

**Per-particle density.** Ordinary rows of `p_mobile.inp` take 4 columns
(`x y z R`, density = global `rho_s`) or 5 columns (`x y z R rho_ratio`).
`Particle_calc_derived_data` uses `p->rho_s`; `Particle_N.h5` now writes
`mobile/rho_s`. A restart reads it, or falls back to the global `rho_s` with a
notice when an older file has no such dataset.

**Single-fluid build fixes.** The non-VOF path had not compiled since
`f0ce2057`. `VOF_update_density_viscosity` is now guarded by `#ifdef VOF`, and
the VOF `#endif` in `psolve_cg.c` moved above `Pressure_apply_BCs`, which the
single-fluid projection also uses. `USE_HYPRE` is OFF in the bottle header
(HYPRE is the VOF pressure path only; the non-VOF solve is FFT/cosine). Both
fixes preprocess identically under the JFM header.
`tools/make_bottle_header.py` generates the header.

**Verification.**
- Old 4-column input: unpatched and patched builds are bit-identical
  (all fields and particle arrays). The 5-column input with one density
  everywhere is also bit-identical.
- Mixed-density restart is bit-exact against an uninterrupted run. A restart
  from a file without `rho_s` falls back and stays bit-exact.

**Resolution limit.** Neutral R = 0.25 spheres at dx = 1/16 (8 cells per
diameter) go rotationally unstable within ~20 steps (explicit-IBM); at
dx = 1/32 (16 cells per diameter, this case) they are stable. The 24-cell
grid check is therefore worth running.

**Full-grid preflights** (128 ranks, wholenode):

| Run | Case | Result |
|---|---|---|
| P2 | all 201 neutral, t = 1 | exactly quiescent |
| P3 | light sphere alone, t = 2 | v = 0.54, still accelerating |
| P4 | full case, t = 1 | v_big = 0.32; centre spheres +0.0075, wall spheres −0.0027; min gap 0.064 → 0.040 |

Cost: 0.38 s per step, so t = 30 takes about 3.2 h, about 450 SU. Each
`Data_N.h5` is 171 MB, about 51 GB per run. `POC_3D_01` was submitted as
Slurm job 22635308. Tools: `tools/make_bottle_case.py` stages a case and
`tools/bottle_check.py` (`identical`, `restart`, `series`) analyses it.
