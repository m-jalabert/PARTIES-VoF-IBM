# P1b grain-support diagnosis and repair — October 25, 2026

**A read-only re-analysis of the October 5/6 repaired-Yang runs traces the open
failures to four defects at the resolved grain.** Three are artifacts of how the
grain interior and its rim are treated; the fourth is a model choice for the ice.

1. The deep-transport failure is mostly fictitious tracer that starts inside the
   grain and is counted by the penetration metric.
2. The startup salt drop, the later salt drift and the salinity overshoot come
   from a Yang capacity that reads the grain as part ice.
3. The early ice-rigidity failure is real Darcy creep at τ = 10⁻³.
4. The interface bulge and the wake ice come from advecting the ice phase with
   the flow.

A flag-gated repair is implemented (`VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT`,
build_v4). The diagnosis itself used saved data only. The test jobs dev4a
**21653983** and dev4b **21653656** completed on October 26 for 358 SU.

**Test outcome (§6):**

- **Non-invasive:** with the keys off, the code is bit-identical to build_v3. That
  includes the audit-only arm, the no-grain Yang gate, the default-operator
  check and the Stage-A rebuild.
- **Fixed:** the startup salt drop (1.27×10⁻³ → 6×10⁻⁹ relative), the 0.29 grain
  volumes of interior tracer, the interface bulge (2.2 cells → 0), the advected
  wake ice (30× less) and early ice creep (3.0% → 0.33% with τ = 10⁻⁴).
- **Remaining, smaller:** the support still picks up tracer as cells cross r = R
  (0.05 grain volumes by t = 2), and the sealed salinity plug still exchanges
  slowly. The salt drift left over (1.2–1.8×10⁻⁶ relative by t = 2) is **not** the
  band's intrinsic drift, as first written. 93–95% of it is salt convected across
  the partly liquid ice band by the grain's early flow. That is an inconsistency of
  the Yang operator, not of the grain support (§6, "Strip controls and the E2
  correction").
- **dev5 (32/d) and the repaired 24/d run, October 26 evening (§6):**
  - **Support residuals.** The rim capture and the plug exchange shrink only 15–19%
    at 32/d, below the declared first-order rule, so the rule held repair32.
    The user then chose to run it under a revised rule declared beforehand:
    **21695024**. The capture is the imbalance of a "conveyor" through the
    staircase support (gross flows about ten times the net). A
    capacity-weighted interior treatment is the follow-up.
  - **Repaired transport at 24/d to t = 8.3.** Below 4 d it is 0.91–0.96 grain
    volumes (October: 1.14 fluid, 1.23 all cells). Below 12 d it is 0.023–0.067
    (October: 0.12–0.21). The range is the captured rim tracer, which saturates
    near 0.045 grain volumes and rides with the grain.
  - **Unchanged:** settling (within 0.57%) and salt (−2.2×10⁻⁷ relative).
- **repair32 and the 24/32 screen, October 27 (§6):** the declared screen
  fails at 8 d (fluid 7.2%) and on deep salt and tracer fluxes. The cause is
  the rim capture's resolution dependence alone: the support differs by
  0.020 grain volumes, while wake plus rim agree to about 2%. Settling (0.43%)
  and 2–6 d pass.

## 1. Grain-interior tracer contaminates the transport metric

Conc init 38 is horizontally uniform and `SCALAR_INIT_MASK` is off, so the
sphere starts with the ambient meltwater fraction: **0.288 of its volume**
(0.2876 grain volumes in the dev3 mini box at t = 0). The ice transport keeps
C_L = 0 inside, but the tracer operator only half-seals the grain: its face
diffusivity is ½(C_L,a + C_L,b), which is about 0.5 on rim faces. The grain carries
this plug down and slowly sheds it.

The penetration metric sums `tracer_integral`, which covers all cells. The
liquid-weighted profile columns give the fluid-only inventory. Below the ice band
the difference is the tracer stored in the support (the control's difference is
≤ 2×10⁻⁷ grain volumes).

| Interior tracer at particle depth (grain volumes) | 2 d | 4 d | 8 d | 12 d | 16 d |
|---|---:|---:|---:|---:|---:|
| 24 cells/d | 0.129 | 0.261 | 0.196 | 0.141 | 0.093 |
| 32 cells/d | 0.130 | 0.266 | 0.211 | 0.167 | 0.134 |

At 2 d the grain straddles the level, so only part of it counts.

- **Below 12 d** the interior supplies 0.141 and 0.167 of the all-cell peaks
  (0.212 and 0.229). The 24/32 difference at the 12-d crossing is 0.0326 grain
  volumes; the interior difference alone is about 0.026 (≈80%). The maximum
  difference sits at particle depth 12.23 d, exactly as the grain crosses the level.
- **Fluid-only penetration** still differs, by 7.7, 3.4, 4.7, 8.8 and 21% below
  2, 4, 6, 8 and 12 d, with the maximum at the end of the window. The 24-cell
  grain sheds its plug faster (0.261 → 0.093 between 4 and 16 d, against
  0.266 → 0.134), so the leaked tracer is a resolution-dependent source in the wake.
  Neither metric isolates the physical wake while the plug exists.
- **The headline "≈1.26 grain volumes below 4 d"** includes 0.26 of interior
  tracer, about 21%.

The B.2 closure README already says that support values are extension values,
to be excluded from physical measures. The P1b transport metric did not apply that.

Data: [results/diag_20261025/](../results/diag_20261025/) (`interior_tracer.json`,
matched-depth CSVs for both metrics), from
[split_interior_tracer.py](../scripts/split_interior_tracer.py).

## 2. Yang capacity inside the support

Every mask move and every ice-transport step sets **C_L = 0 and ice = 0 where
C_S ≥ 0.05**. By construction of the tanh shift, C_S = 0.05 exactly at r = R, so
these are the cells whose centres lie inside the sphere. The Yang capacity
C_L + C_S then equals C_S there: about 0.05 at the rim, rising to 1 at the centre.
The salt operator therefore treats the grain as partly ice. This has three
consequences:

- **Startup drop.** At t = 0, C_L = 1 − C_S inside, so the capacity is 1. The first
  mask move removes ∫(1 − C_S) S over the sphere, which is 99.5–100% of the observed
  first drop (0.206 at 24/d, 0.170 at 32/d).
- **Moving-boundary drift.** A cell crossing r = R jumps between capacity ≈1 and
  ≈0.05 while S is unchanged. As the grain falls through the salinity gradient,
  salt is created at the rear and destroyed at the front. This accounts for the
  later 2.2–2.6×10⁻⁵ drift. Advecting S inside a region of varying capacity adds
  another non-conservative term.
- **Overshoot.** At the rim, 1/(F+δ) ≈ 20, so the explicit Crank–Nicolson half
  has dt·λ/2 ≈ 1.5 at 24/d and 1.35 at 32/d. Above 1, the maximum principle is
  lost. The default operator, on the same grid with the same central advection,
  never exceeds S = 1 + 5×10⁻¹⁴. The Yang maximum sits just outside the rim at the
  rear of the grain.

## 3. Early ice motion is real

| t | audit ratio | cell-centred | solver-damped faces |
|---:|---:|---:|---:|
| 0.1 | 3.74% | 3.46% | 3.57% |
| 0.2 | 2.72% | 2.57% | 2.47% |
| 0.4 | 1.49% | 1.43% | 1.45% |
| 0.6 | 0.88% | 0.86% | 0.77% |
| 0.8 | 0.61% | 0.56% | 0.41% |

32 cells/d; [early_ice_motion_32.json](../results/diag_20261025/early_ice_motion_32.json),
from [locate_early_ice_motion.py](../scripts/locate_early_ice_motion.py).

The three measures agree, so the failure is not staggered sampling. The maximum
sits in the first bulk-ice row (y = 20.11; ice 0.92/0.96/0.985 below/at/above)
above the grain axis, moving down at about 0.02. A Darcy balance u ≈ τ|∇p| with
τ = 10⁻³ and the suction behind the accelerating grain (|∇p| ≈ 20–30 code units)
gives that speed. The ratio is larger at 32/d because the thinner band puts
bulk ice closer to the grain. Yang/AFiD impose a hard u = 0 for φ > 0.9, whereas
PARTIES applies the full Darcy term there. Test arm A4 uses τ = 10⁻⁴.

## 4. The ice phase is advected

`diffuse_step_ice` advects the ice variable with the fluid velocity (WENO5)
everywhere outside the support. Faces with ice ≤ 0.9 carry no Darcy damping,
so the lower half of the band follows the grain's suction. That produces the
15–19 µm bulge, about 2.3 cells at both grids, and the wake ice (0.0055 and
0.0021 d³). The Favier (2019) and Yang (2023) phase-field equations have no
advection term because the solid is stationary. A fixed ice shelf should change
only by melting and interface relaxation.

## 5. Repair (flag-gated)

Compile flag `VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT`, which requires the
sediment ice transport. Each part has a `[phase_change]` key, and every default
reproduces build_v3:

| Key | Default | Effect |
|---|---:|---|
| `yang_support_capacity` | 0 | Yang capacity = 1 − ice, with ice = 0 in the support (capacity 1 inside the sphere) |
| `sediment_scalar_seal` | 0 | No diffusive flux of salt or tracer (`kappa_ice_ratio` < 1, or Yang salt) across faces touching the support; temperature still conducts |
| `sediment_tracer_init_zero` | 0 | Meltwater tracer = 0 inside the support at t = 0 |
| `ice_phase_advection` | 1 | 0: the ice phase is not advected |
| `sediment_salt_audit` | 0 | N: log the conserved salt inventory, split into mask / phase / salt-solve / other channels, every N steps |

With any key active, the profiles gain `tracer_fluid_integral`,
`tracer_support_integral`, `salt_inventory` (the solver's conserved
∫(F+δ)S) and `support_volume`. With all keys off, the reduction and output are
unchanged. Builds without the flag abort if a deck sets any of these keys.

| Build | SHA256 |
|---|---|
| build_v4 (P1b scenario header + flag) | `a59c5f0a218acb9f0072607cb87888106d02a637be74fbf416582cd384fade63` |
| build_stagea_v4 (Stage-A header, new source) | `6347c7c3afb323cdf31a6ca2a9676abc21a193dae07aac4feb6d095c582447d5` |
| build_v3 (reference) | `eb4090d9820474bce53201f76fa442bf020f546ea9d10eaf3e72ff2b8c4adabd` |

Changed files: `Conc.c`, `Conc.h`, `VOF_DIFFUSE.c`, `Cart3d.c`, `Temporal_int.c`,
`post_processing.c`, `DataTypes.h`, `default.inp`, `Boundary.h`.

## 6. Tests

Mini box = the dev3 Yang deck (4 × 13 × 4 d, 24 cells/d, grain 0.35 d below
the ice), run to t = 2 with fields every 0.1. Staged by
[make_dev4.py](../scripts/make_dev4.py) and scored by
[compare_dev4.py](../scripts/compare_dev4.py).

| Arm | Build / keys | Purpose |
|---|---|---|
| A0_v3 | build_v3 | reference: reproduces the defects |
| A1_v4_off | build_v4, keys off | bit identity with A0 |
| A2_repair | capacity + seal + tracer init + audit | repair without ice-advection change |
| A3_noadv | A2 + `ice_phase_advection = 0` | bulge and wake ice |
| A4_tau1e-4 | A3 + `darcy_tau = 1e-4` | early rigidity |
| A5_auditonly | keys off + audit | audit is log-only (fields identical to A0) |
| G2_v4_all | all keys, no-grain 1-D Yang gate | identical to dev3 G2r |
| NI_v4_off | default operator, keys off | identical to dev3 NI_v3 |
| SA_v4 | Stage-A header, new source | identical to Stage-A job 20487628 |

Declared criteria (repair arms): startup salt change ≤ 10⁻⁷ relative; drift
≤ 10⁻⁶ through t = 2; liquid S ≤ 1 + 10⁻⁶; support tracer ≤ 10⁻³ grain volumes;
settling within 1% of A0; for A3/A4, interface contour moves ≤ 0.1 cell and wake
ice ≤ 10⁻⁵ d³; for A4, bulk-ice/domain speed ≤ 1% at every output, including
t ≤ 0.7.

### Results (October 26)

Both jobs completed (exit 0, 44 and 40 min on 2 nodes, **358 SU** in total).
Every arm reached t = 2.0 with 21 frames. Scoring:
[compare_dev4.py](../scripts/compare_dev4.py), output in
[results/repair_tests_20261026/](../results/repair_tests_20261026/).

**Regression — all bit-identical** (maximum difference 0 over every dataset of
every saved Data/Particle file, and identical `mobile.dat`):

| Arm | Reference | Files compared |
|---|---|---:|
| A1_v4_off | A0_v3 | 42 |
| A5_auditonly | A0_v3 | 42 |
| G2_v4_all (all keys, no grain) | dev3 G2r (build_v3) | 82 |
| NI_v4_off (default operator) | dev3 NI_v3 | 6 |
| SA_v4 (Stage-A header) | Stage-A job 20487628 | 11 |

The keys-off build, the log-only audit, and the full key set without a grain all
leave the solution unchanged. The B.1.0 Stage-A gate holds.

**Repair arms against the declared criteria:**

| Criterion | A0 (v3) | A2 repair | A3 + no ice advection | A4 + τ = 10⁻⁴ | Verdict |
|---|---:|---:|---:|---:|---|
| E1 startup salt (≤ 10⁻⁷) | 1.27×10⁻³ | 6.1×10⁻⁹ | 1.6×10⁻⁸ | 1.3×10⁻⁸ | **pass** |
| E2 salt drift to t = 2 (≤ 10⁻⁶) | 1.28×10⁻³ | 1.15×10⁻⁶ | 1.84×10⁻⁶ | 1.26×10⁻⁶ | miss (see below) |
| E3 liquid S max (≤ 1 + 10⁻⁶) | 0.99999 | 0.99999 | 0.99999 | 0.99999 | pass, not discriminating |
| E4 support tracer (≤ 10⁻³ gv) | 0.288 | 0.052 | 0.052 | 0.053 | **miss** (5.5× better) |
| E5 bulk-ice/domain speed (≤ 1%) | 3.03% | 3.03% | 3.03% | **0.33%** | **pass** (A4) |
| E6 interface contour (≤ 0.1 cell) | 2.23 | 2.23 | **0** | **0** | **pass** |
| E7 settling vs A0 (≤ 1%) | — | 0.01% | 0.01% | 0.65% | **pass** |
| E8 tracer/melt, heat | 5.5×10⁻⁷, 1.5×10⁻¹⁰ | 3.2×10⁻⁷, 1.5×10⁻¹⁰ | 9.3×10⁻⁷, 1.5×10⁻¹⁰ | 9.4×10⁻⁷, 1.5×10⁻¹⁰ | pass |
| E9 ice below 0.5 d (≤ 10⁻⁵ d³) | 3.4×10⁻³ | 3.4×10⁻³ | 1.1×10⁻⁴ | 1.1×10⁻⁴ | miss (see below) |

The salt audit locates each salt change. In A5 (old behaviour) the mask-move
channel is −0.315 and the salt-solve channel +0.103 by t = 2. In A2 the mask
channel is **1.7×10⁻¹³**, and the phase (+6.6×10⁻³) and salt-solve (−6.8×10⁻³)
channels nearly cancel. The OTHER channel is exactly zero in every run, as expected.

**The three misses:**

- **E2.** *Corrected on October 26 (see "Strip controls and the E2 correction"
  below).* The first reading compared the mini box with the 1-D kernel gate and
  concluded that the drift was the band's intrinsic non-conservation. That gate
  melts about 37 times faster than P1b, so it was the wrong baseline. Against the
  matched no-grain strip, the repaired mini box loses 16–26 times more salt per
  unit area at the same melt. 93–95% of the A3/A4 drift is salt convected across
  the partly liquid ice band by the grain's early flow. The grain support
  contributes nothing measurable.
- **E4.** The interior starts empty but picks up tracer as cells cross r = R. By
  t = 0.057 the grain has moved only 0.014 d, yet the support holds 0.0059
  grain volumes, about all the tracer the front swept (0.0053). That happens
  while the IBM interior fluid still lags the accelerating grain. Afterwards the
  capture is about 7% of the swept tracer, and the support reaches 0.052 by
  t = 2. The captured tracer stays in the outer rim (r ≥ 0.4) and is carried
  with the grain. The support is excluded from the fluid-only metric; whether
  this capture shrinks with resolution is tested in dev5. The sealed salinity
  plug behaves the same way: the support's salt content rises 3.1% by t = 2,
  about 10% of its deficit against the surrounding water.
- **E9.** Without ice advection, the remaining ice below 0.5 d is not in the wake.
  It is the interface's own tanh tail in the first counted row (y = 10.48, 0.52 d
  below the interface), with a maximum cell ice of 5×10⁻⁵. In A0 it is 2.4%
  band material carried down by the grain. The 10⁻⁵ threshold sat just above the
  initial tail (6×10⁻⁶) and allowed no tail dynamics. Physically the remainder
  is 2×10⁻⁴ grain volumes.

Net melt changes by −0.8% (A3) and −1.0% (A4) against A0 at t = 2. Early ice
speed falls by a factor of 9–10 at every early output with τ = 10⁻⁴
(3.03/2.15/1.13% → 0.33/0.21/0.09% at t = 0.1/0.2/0.4), which confirms the Darcy
balance u ≈ τ|∇p|. The liquid tracer stays positive in every arm (minimum
7.7×10⁻⁶). Undershoots occur only inside the support (core mean −0.022 at t = 2),
because the seal also stops diffusion between support cells.

**Configuration carried forward:** A4, that is `yang_support_capacity = 1`,
`sediment_scalar_seal = 1`, `sediment_tracer_init_zero = 1`,
`ice_phase_advection = 0` and `darcy_tau = 1e-4`.

### dev5 — do the residual exchanges converge? (submitted October 26)

dev5a **21682352** (wholenode, 2 nodes, 2.5 h cap = 640 SU) repeats A4 at
32 cells/d (M32_A4: Cn, band width and max_dt scaled as in the production P2) and
adds A6_noseal (A4 with the seal off). Staged by
[make_dev5.py](../scripts/make_dev5.py). A residual that falls at least with the
cell size (3/4) will be treated as discretization error, and the 32/d
production run follows. If the capture does not converge, the interior
treatment is revisited first. The salt-drift readout is split into band
convection and the rest with
[salt_advection_budget.py](../scripts/salt_advection_budget.py). That method
was fixed on October 26, before dev5 started (see below).

The fluid inside the grain exerts no buoyancy force: `Velocity_add_buoyancy_2_RHS`
weights every face by (1 − particle volume fraction). The interior salinity
plug therefore cannot bias settling. It matters only through exchange with
the fluid, which is what dev5 measures.

### Production run at 24/d (submitted October 26)

The repaired 24/d run is needed whatever dev5 shows, so it was submitted now:
**21682447** (wholenode, 5 nodes × 4 h, 2,560-SU cap). Its strip controls are
**21682448** (24/d) and **21682449** (32/d) on shared, ≤ 2 SU each. Decks are
the October 5/6 snapshots with a fresh start to t = 8.3, the A4 keys,
`darcy_tau = 1e-4` and `sediment_salt_audit = 100`, staged by
[make_repair_pair.py](../scripts/make_repair_pair.py) and launched by
[job_repair_pair.sh](../jobs/job_repair_pair.sh). The 32/d run (about 8.7k SU,
11,520 cap) waits for dev5. Anvil's maintenance reservation takes every node
from November 6 23:59 to November 13, so production must finish before then.

### Strip controls and the E2 correction (October 26)

**Strip controls.** 21682448 (24/d, 45 s) and 21682449 (32/d, 103 s) completed
to t = 8.3 for 0.33 SU together. Both reproduce the October strips bit for bit
over their common history ([check_strip_controls.py](../scripts/check_strip_controls.py),
[strip_controls_check.json](../results/repair_tests_20261026/strip_controls_check.json)):
- 32/d: all 337 profile blocks match.
- 24/d: all 170 shared blocks match; the 171st is the final write at t_max.
- Every saved field at t = 0, 2, 4, 6 and 8 matches.

The strip is quiescent (u = 0 exactly), so the A4 keys have nothing to act on.
The repair pair is therefore scored against the same background as in October.
Any change between repair24 and the October 5 run comes from the grain run.

**E2 correction.** The strips supply the matched quiescent baseline that the
dev4 E2 argument lacked. Per unit area at t ≈ 2:

| Run | Net salt change per d² | Melt-driven phase term per d² | Ratio |
|---|---:|---:|---:|
| G2 kernel gate (quiescent) | −2.6×10⁻⁵ | +1.5×10⁻² | 1.7×10⁻³ |
| strip24r (quiescent, matched to P1b) | −7.2×10⁻⁷ | +3.7×10⁻⁴ | 1.9×10⁻³ |
| strip32r (quiescent, matched to P1b) | −4.7×10⁻⁷ | +4.0×10⁻⁴ | 1.2×10⁻³ |
| dev4 A2 | −1.18×10⁻⁵ | +4.15×10⁻⁴ | 2.8×10⁻² |
| dev4 A3 | −1.88×10⁻⁵ | +4.16×10⁻⁴ | 4.5×10⁻² |
| dev4 A4 | −1.29×10⁻⁵ | +4.15×10⁻⁴ | 3.1×10⁻² |

The mini box melts like the strip but loses salt 16–26 times faster.

**Mechanism.** `Conc_set_conv_viscous_central_mixed` convects S with the plain
central ∇·(uS); only the diffusion is capacity-weighted. The convection
therefore changes the audited inventory Q = Σ(F+δ)S dv at the rate

R_adv = −Σ(F+δ) ∇·(uS) dv = Σ over faces of u_f S_f (W₊ − W₋) dA, with W = F + δ.

This term is non-zero only on faces that cross a capacity gradient.
[salt_advection_budget.py](../scripts/salt_advection_budget.py) evaluates it on
every snapshot with the solver's stencil
([salt_advection_budget_dev4.json](../results/repair_tests_20261026/salt_advection_budget_dev4.json)):

| Run | Audit ΔQ | ∫R_adv dt | Share of drift | Support faces |
|---|---:|---:|---:|---:|
| strip24r (to t = 8) | −3.2×10⁻⁸ | 0 exactly | — | 0 |
| strip32r (to t = 8) | −1.4×10⁻⁸ | 0 exactly | — | 0 |
| A2 (to t = 2) | −1.88×10⁻⁴ | −1.11×10⁻⁴ | 59% | +4.7×10⁻⁵ |
| A3 (to t = 2) | −3.00×10⁻⁴ | −2.87×10⁻⁴ | 95% | 2×10⁻⁸ |
| A4 (to t = 2) | −2.06×10⁻⁴ | −1.92×10⁻⁴ | 93% | 2×10⁻⁸ |

In A4 the source sits in the band: 47% of it lies within 0.3 d of the interface
at t = 0.3, 97% by t = 2. It peaks near t = 0.5 and falls fivefold by t = 2 as the
grain moves away. The remainder after subtracting it (−8.6×10⁻⁷ per d²) is the
strip's quiescent drift (−7.2×10⁻⁷), so the A4 budget closes.

The sign is net loss. Upward flow into the band carries saltier water and
downward flow carries fresher water, and the inventory weights both by F < 1.
The net upward salt flux into the band is therefore lost from Q.

In A2 the ice band is advected as well (WENO5, against central differencing for
S). That partly offsets the loss, and it roughens the support rim, which is
where A2's support-face share comes from.

**What it means:**
- **The grain-support repair is clean.** The support faces contribute 2×10⁻⁸ of
  the 2×10⁻⁴ drift.
- **The defect is in the Yang operator.** Its convection is not
  capacity-consistent wherever the flow reaches the undamped part of the band
  (ice ≤ 0.9 under the hard Darcy threshold).
- **Size and timing.** The grain's early flow triggers it, and it decays as the
  grain leaves. In the mini box it is 3% of the melt-driven salt change by t = 2,
  and 1.3×10⁻⁶ of the inventory. In the production box the source is the same
  grain–band event while the melt grows with area and time. It should therefore
  be about 0.2% of the melt-driven change by t = 8.3; repair24 will measure it.
- **Scope.** It does not affect the passive tracer or the fluid-only transport
  metric, and it is not a criterion of the refinement screen. If it mattered
  there, it would show in the flux_vS differences.
- **Fix, if needed.** Capacity-consistent convection, or damping across the
  whole band, would be a separate flag-gated Yang change. It is recorded, not
  scheduled.
- **Stage A is unaffected.** Its convective runs (Yang_production, the salty
  resolution pair, the freshwater ladder) use the default F-masked operator
  (`yang_salt_transport = 0`), which conserves ∫S exactly. The Yang operator ran
  in Stage A only in the quiescent 1-D Le = 100 gate, where u = 0. The term
  matters only in runs that combine `yang_salt_transport = 1` with flow at the
  band, which so far means the B.3 P1b line.

**Declared before dev5 starts.** This fixes only the method; the dev5 salt-drift
readout itself was declared earlier.
- The M32_A4 drift is split with salt_advection_budget.py.
- If ∫R_adv per d² at t = 2 falls to ≤ 9.0×10⁻⁶ (3/4 of 1.20×10⁻⁵ at 24/d), the
  band convection counts as discretization error. Otherwise it is recorded as a
  Yang-operator item for the follow-up.
- A6_noseal is expected to show the same band term as A4 to within 5%, since the
  seal acts only on support faces.
- Neither result gates repair32.

**Scoring.** [compare_dev5.py](../scripts/compare_dev5.py) was written and
smoke-tested on dev4 stand-ins before dev5 ran. compare_dev4.py cannot score
this round: it would compare different grids, and it skips any arm whose name
does not start with "A".
- **Decision rule for repair32.** It goes if the 32/24 ratio at t = 2 is ≤ 3/4
  for both the support tracer (A4 at 24/d: 0.0529 grain volumes) and the plug's
  relative salt change (A4: +3.19%).
- **Plug deficit, now defined explicitly.** The plug mean S is compared with the
  mean S of non-support cells at R < r ≤ 1.5 R. By that measure A4 has made up
  11% of its current deficit by t = 1 and 15% by t = 2; the earlier "about 10%"
  was an estimate. This number is for interpretation, not a criterion.
- **dev4 scorer fix.** compare_dev4.py's audit parser missed the per-step
  SALT_AUDIT lines, which the solver prints with a leading space. It is fixed,
  and dev4_summary.json was regenerated: only its `salt_audit` field changed,
  and every verdict is identical. The audit numbers quoted above came from the
  logs directly.

### dev5 and the repaired 24/d run (October 26, evening)

Both jobs started early and completed with exit code 0:
- dev5a **21682352**: 45 min, **191.4 SU**.
- repair24 **21682447**: 3 h 08 min to t = 8.3, **2,005.9 SU**.

Balance: **33,014.2 SU**.

**dev5 against the declared readouts**
([compare_dev5.py](../scripts/compare_dev5.py),
[dev5_summary.json](../results/repair_tests_20261026/dev5_summary.json)):

| Readout at t = 2 | 24/d (A4) | 32/d (M32_A4) | 32/24 | Declared | Verdict |
|---|---:|---:|---:|---|---|
| Support tracer (grain volumes) | 0.0529 | 0.0452 | 0.85 | ≤ 0.75 | **miss** |
| Plug relative salt change | +3.19% | +2.59% | 0.81 | ≤ 0.75 | **miss** |
| Band convection per d² | −1.20×10⁻⁵ | −5.66×10⁻⁶ | 0.47 | ≤ 9.0×10⁻⁶ | pass |
| Settling, 32 vs 24 at matched depth | | | 0.88% | ≤ 2% | pass |
| A6_noseal band term / A4 | | | 1.000 | within 5% | pass |

- **Support residuals.** Both shrink with refinement, but by less than first
  order (order 0.5–0.7). The startup capture (t = 0.1) barely moves: 0.0092 at
  24/d against 0.0084 at 32/d. By the rule declared before the run, **repair32
  does not go yet; the interior treatment is revisited first.**
- **Band convection.** It falls at about second order (0.47 against
  (3/4)² = 0.56). As declared, it counts as discretization error.
- **Seal.** With the seal off, the plug exchange doubles (2.02×) and the support
  tracer rises 31%; the band term is unchanged. The seal does what it was meant
  to, and it is not what limits the capture.
- **Health at 32/d.** Ice rigidity 0.37%, no interface protrusion, wake ice
  3.6×10⁻⁵ d³ (the band tail is thinner), liquid tracer positive, all fields
  finite.

**How the tracer gets into the support**
([support_tracer_budget.py](../scripts/support_tracer_budget.py),
[support_tracer_budget_dev5.json](../results/repair_tests_20261026/support_tracer_budget_dev5.json)).
With the seal on, only two channels can change the support's content:
convection across support faces, which is not sealed, and cells switching in or
out as the grain moves. In A4 by t = 2:

| Channel | Grain volumes |
|---|---:|
| Inflow through upper-hemisphere faces | +0.66 |
| Outflow through lower-hemisphere faces | −0.72 |
| Net convection | −0.060 |
| Net switching (remainder) | +0.113 |
| **Net content** | **+0.053** |

The support behaves as a conveyor. The faces of the staircase carry the solid
velocity, so wake fluid flows in at the top, interior content is pushed out
ahead of the grain at the bottom, and cells switching in and out recycle both.
The net capture is a 7% imbalance between two gross flows ten times larger. That
explains the weak resolution dependence. The convection/switching split itself
is only sampled every 0.1 time units, so it is uncertain by a few hundredths of
a grain volume; the gross picture is not.

The obvious fixes all break something:
- **Emptying the support each step** keeps conservation but not consistency. A
  uniform field would then be transported from in front of the grain to behind
  it at the swept-volume rate.
- **Extending fluid values into the support** keeps consistency but not
  conservation.
- **Zeroing convection on support faces** creates sources next to the grain.
- **A capacity-weighted (fluid-fraction) form** is the consistent and
  conservative route. It needs the capacity to be transported with the grain,
  and it has the same 1/δ stiffness in the core that the Yang operator had
  before build_v4. It is a multi-day operator change.

**Repaired 24/d run against the unrepaired October 5 run**
([analyze_repair24.py](../scripts/analyze_repair24.py),
[repair24_vs_october.json](../results/repair24_20261026/repair24_vs_october.json)).
Same deck and snapshot; each run minus its own strip control; matched grain
depth.

| Meltwater excess at t = 8.3 (grain volumes) | Repaired, fluid | Repaired, all cells | October, fluid | October, all cells |
|---|---:|---:|---:|---:|
| Below 2 d | 0.357 | 0.401 | 0.603 | 0.693 |
| Below 4 d | 0.914 | 0.957 | 1.139 | 1.229 |
| Below 6 d | 0.564 | 0.607 | 0.759 | 0.848 |
| Below 8 d | 0.217 | 0.261 | 0.379 | 0.469 |
| Below 12 d | **0.023** | **0.067** | 0.122 | 0.212 |

- **Peaks.** The peak below 4 d is 0.936 (fluid) against 1.140 for the October
  fluid-only metric and 1.257 for the October headline.
- **Fluid metrics agree.** The two fluid definitions (tracer_fluid_integral and
  liquid_volume × mean_tracer) agree to 0.003 grain volumes.
- **The October fluid-only numbers were inflated as well.** The October plug
  leaked into the wake, so deep transport falls by 81% below 12 d and by 20–43%
  at 2–8 d once the grain starts empty and sealed.
- **Settling is unchanged:** within 0.57% at matched depth. The grain reaches
  16.2 d at t = 8.3.
- **Net melt** is 0.1837 d³ against 0.1805 for the control (+1.8% from the
  grain); October gave 0.1856.
- **Salt audit:** −2.2×10⁻⁷ relative by t = 7.85. The loss is 0.24% of the
  melt-driven salt change, matching the predicted "about 0.2%".
  - **Band convection** ([salt_advection_budget_repair24.json](../results/repair24_20261026/salt_advection_budget_repair24.json)):
    −1.78×10⁻⁴ of the −2.65×10⁻⁴ drift by t = 8.3. The remainder (−8.7×10⁻⁵) is
    near the strip's quiescent drift scaled to the box (−7.3×10⁻⁵).
  - **Localized, as predicted.** By t = 2 the band term is −1.73×10⁻⁴, close
    to the dev4 box's −1.92×10⁻⁴ in a 4× smaller area. It saturates by t ≈ 4.
  - **Support faces:** 2×10⁻⁸.
- **Support content saturates:** 0.054 at t = 2, 0.049 at t = 4, 0.044 at
  t = 8.3. It travels with the grain.

**Where the residual matters.** At t = 8.3 the captured 0.044 grain volumes sit
at the grain, 16 d deep. That is the whole difference between the fluid and
all-cell columns, and below 12 d it is twice the fluid signal: the 12-d answer
spans 0.023–0.067. For 2–8 d it is a 5–20% band. Its 24/32 difference
(0.008 grain volumes) is 1–4% of the 2–8 d signals.

The refinement screen declared on October 6 scores a depth only when the 24/d
peak is ≥ 0.1 grain volumes. With the repaired values, 12 d (0.023) would no
longer be scored; 2, 4, 6 and 8 d would be.

### repair32 under a revised rule (declared before submission, October 26)

dev5 missed the rule that was to release repair32. On October 26 the user chose
to run repair32 anyway, with the rule revised openly. The revised scoring is
fixed here before any 32/d production data exist. It is what
[compare_repair_p2.py](../scripts/compare_repair_p2.py) already computes, with
controls strip24r 21682448 and strip32r 21682449.

**Scored (pass/fail):**
- **Settling:** ≤ 2% at matched depth.
- **Penetration on fluid cells:** ≤ 5% at each depth where the 24/d peak is
  ≥ 0.1 grain volumes. From repair24 that means 2, 4, 6 and 8 d; 12 d is not
  scored.
- **Liquid-weighted flux profiles:** ≤ 5%.

**Reported, not scored:**
- all-cell penetration at every depth;
- 12 d as the interval [fluid, all cells] at each resolution;
- the support content at both resolutions (dev5 predicts about 0.85× at 32/d);
- the salt audit, and band convection via salt_advection_budget.py (dev5
  predicts about 0.5×).

**What a pass would and would not mean.** A pass means the 2–8 d transport is
resolution-converged under the build_v4 interior treatment. It does not
validate the rim capture, which stays open: a capacity-weighted interior
treatment is the follow-up. If that treatment changes the answer, the 24/32 pair
is rerun (about 10.5k SU).

**Submitted:** repair32 **21695024** (wholenode, 5 nodes × 18 h, 11,520-SU cap,
about 8.7k expected), from `submit_repair_pair_20261026` with build_v4.

### repair32 and the 24/32 screen (October 27)

repair32 **21695024** completed with exit 0: 13 h 53 min on 640 ranks,
**8,887.8 SU**, balance **24,126.4 SU**.
- It reached t = 8.3, with 84 snapshots and no watchdog stop.
- Salt holds to −1.2×10⁻⁷ relative.
- The grain reaches 16.2 d.

Scored with [compare_repair_p2.py](../scripts/compare_repair_p2.py) under the rule
declared before submission
([repair_summary.json](../results/repair_refinement_24_32/repair_summary.json)).

| Scored item | Result | Verdict |
|---|---|---|
| Settling, matched depth 2–16.2 d | 0.43% | pass |
| Fluid penetration below 2 / 4 / 6 d | 3.5% / 2.2% / 3.6% | pass |
| Fluid penetration below 8 d | **7.2%** (0.0156 of 0.217 grain volumes) | **fail** |
| Heat flux at grain depths 4 / 8 / 12 / 16 d | 1.4% / 2.6% / 1.9% / 4.9% | pass |
| Salt flux at 4 / 8 / 12 / 16 d | 1.4% / **5.5%** / **23%** / **40%** | **fail** |
| Tracer flux at 4 / 8 / 12 / 16 d | **6.8%** / **16%** / **101%** / **173%** | **fail** |

**The declared screen fails.** Reported, not scored:
- below 12 d, [fluid, all cells] is [0.023, 0.067] at 24/d and [0.024, 0.057] at
  32/d;
- all-cell penetration is 1.6% / 1.2% / 2.9% / 8.0% at 2 / 4 / 6 / 8 d;
- the support content peaks at 0.057 (24/d) and 0.047 (32/d);
- interface protrusion is 0 at both resolutions, and the maximum wake ice is
  5.2×10⁻⁴ / 1.7×10⁻⁴ d³;
- net melt is 0.1839 / 0.1864 d³, against 0.1807 / 0.1833 for the controls;
- band convection ([salt_advection_budget_repair32.json](../results/repair_refinement_24_32/salt_advection_budget_repair32.json)):
  −1.78×10⁻⁴ (24/d) and −8.1×10⁻⁵ (32/d) by t = 8.3. The ratio is 0.46 at
  t = 2, 4 and 8.3, matching dev5's 0.47, about second order. At 32/d it is 54%
  of the audit drift; the remainder (−6.8×10⁻⁵) is near the strip's quiescent
  drift scaled to the box (−5.9×10⁻⁵). Support faces: 2.4×10⁻⁹;
- field health ([repair_frames_24.json](../results/repair_refinement_24_32/repair_frames_24.json),
  `_32.json`): all fields finite; field-sampled salt drift 2.2×10⁻⁷ / 1.2×10⁻⁷;
  liquid S ≤ 1; early ice speed ratio ≤ 0.33% / 0.37%, decaying to 0 by t = 2;
- **new: negative liquid tracer after t ≈ 4.** It reaches −0.026 (24/d, t = 6)
  and −0.034 (32/d, t = 8), over 6×10⁻⁴ / 1.6×10⁻³ d³, about 10⁻⁵ d³ of tracer.
  Every negative cell lies just outside the grain's upper surface
  (r = 0.50–0.78 d). There the support still holds shallow rim tracer while the
  surrounding water is nearly tracer-free. The face flux at the top of the
  support carries (c_fluid + c_support)/2, so it drains the fluid cell below
  zero. It is negligible for the metrics and is another symptom of the rim
  treatment.

**What fails is the rim capture, not the wake.** Where the grain is below the
scored depth, all-cell minus fluid is exactly the support content. The 32−24
differences then decompose exactly. At the time of the fluid maxima (grain at
12.8 d):

| Below | Fluid Δ | All-cell Δ | Support Δ |
|---|---:|---:|---:|
| 2 d | +0.0135 | −0.0066 | −0.0200 |
| 4 d | +0.0206 | +0.0005 | −0.0200 |
| 8 d | +0.0156 | −0.0045 | −0.0200 |

The two support histories part after t ≈ 3. The 24/d grain holds 0.045–0.055
grain volumes all the way down. The 32/d grain peaks at 0.046 near t = 2 and
then releases about 0.016 into the fluid between 8 and 12 d deep (0.030 by t = 6).
The released tracer raises the 32/d deep fluid metric and the deep tracer flux.
- **Total converges.** The meltwater outside plus inside the grain agrees to
  0.05% (4 d) and about 2% (2 d, 8 d) once the grain is past the level.
- **The all-cell 8.0% at 8 d is a different effect:** a step as the grain,
  carrying different amounts of tracer at the two resolutions, crosses the 8-d
  level.

**Against October** (unrepaired, all cells), the absolute 24/32 differences at
8 d are the same size: 0.0172 grain volumes then, 0.0156 (fluid) and 0.0208
(all) now. The relative number doubled because the true 8-d signal is half the
artifact-inflated one. At 2–4 d the repaired fluid differences are larger
(0.0135–0.0206 against 0.005–0.007), by about the support difference. Heat flux
was converged before and still is. Salt flux improved at every depth (8 d:
11% → 5.5%; 16 d: 72% → 40%). Tracer flux looks worse only because the deep
signal is now 3–6 times smaller while the absolute differences (2–5×10⁻⁴)
barely changed.

**Physical results that stand at both resolutions:**
- **Settling** agrees to 0.43%.
- **Meltwater carried by the grain, wake plus rim (all cells):** peaks of
  0.985 grain volumes below 4 d at both resolutions, and 0.256–0.260 below 8 d.
  The fluid-only share is 0.936–0.956 and 0.217–0.223.
- **Deep transport is small:** 0.02–0.07 grain volumes below 12 d.

The partition between wake fluid and grain-held rim tracer is resolution
dependent and set by the interior treatment. That is the item a
capacity-weighted treatment has to fix before the fluid-only metric and the
deep fluxes can converge.

### Interior treatment: offline prototype and chosen design (October 27)

On the user's instruction to fix the interior treatment, candidate schemes were
first compared offline at no SU cost
([proto_capacity_transport.py](../scripts/proto_capacity_transport.py),
[interior_proto_20261027.json](../results/interior_proto_20261027.json)).

**Setup.** A 2-D disk (R = 0.5) accelerates from rest out of a tracer layer
(Pe = 56.8) on a fixed MAC grid. The velocity comes from a stream function: rigid
inside the disk, no slip at r = R, discretely divergence-free. Fluxes use the
solver's central face average, and time stepping uses the solver's low-storage
RK3. Each scheme is also run with a uniform field (consistency) and without a
body (background).

**S0, the build_v4 treatment, reproduces the solver's failure.** Retention falls
only as resolution^0.5 (0.0172 / 0.0141 / 0.0124 at 16 / 24 / 32 cells/d). The
all-cell total looks converged only because the fluid part rises as the
retained part falls, as repair32 showed.

| Scheme | Retained at t = 3 (24 → 32) | Fluid excess below 2 d / 4 d (24 → 32) | Uniform field | Verdict |
|---|---|---|---|---|
| S0 build_v4 (capacity 1, sealed) | 0.0141 → 0.0124 | 0.0724 → 0.0747 / 0.0293 → 0.0301 | exact | retention, slow convergence |
| S1 smooth capacity, A·u flux | 9×10⁻⁴ | — | ±15–50% | flux form violates the GCL |
| S2 / S3 advective / sharp cut cell | — | — | — | unstable (small cells) |
| S5s smooth indicator at R, sealed | 2.4×10⁻³, order 0.65 | totals 15–20% low | ±0.1% | inner smear retains; drag layer suppressed |
| S5o smooth indicator outside R | ≈ 0 | 0.050 / 0.068 / 0.084 (no convergence) | ±0.05% | suppresses the dragged boundary layer |
| S4 exact cut cells, open-face flux, merging | 2.5×10⁻⁴ → 1.4×10⁻⁴ | 0.0799 → 0.0807 / 0.0281 → 0.0287 | ±34% (CFL 0.25) | time-stepping inconsistency |
| **S6 = S4 with exact per-stage swept blocking** | **2.5×10⁻⁴ → 1.3×10⁻⁴** | **0.0799 → 0.0807 / 0.0282 → 0.0287** | **±0.3%** | **chosen** |

What the prototype established:
- **Geometry must be exact at r = R.** A smooth capacity either gives the inside
  of the solid fluid capacity (retention) or takes capacity from the boundary
  layer the body drags along, which is the main transport path.
- **The flux through a cut face** is F = u_f − (1 − A_f)(U·n): the MAC velocity
  minus the part of the face covered by the body moving at U. Its divergence is
  div(A U) for any divergence-free u, which makes the geometric conservation law
  (GCL) exact in space. Weighting the flux as A·u_f violates the GCL.
- **Cell and face fractions must be exact (closed form).** A 32-point quadrature
  already gave 16% errors in the capacity rate.
- **Small cut cells** (fluid fraction < 0.5) must be merged with their most-fluid
  neighbour after every stage, or the explicit update is unstable. Merging is
  conservative and keeps uniform fields uniform. Closed cells that still hold
  content must join a group.
- **The GCL must also hold in time.** The blocking term is applied per RK stage
  as the exact volume swept through each face, with one open-face mask for the
  whole step, because the low-storage stages reuse the previous right-hand side.
  Without this, a uniform field drifts by about CFL² (±34% at CFL 0.25), which
  is harmless for the passive tracer (its metrics move by < 0.05%) but not for
  salinity.

**Implementation plan (build_v5, behind a new key under the existing flag,
default off):**
1. **Geometry per RK stage** from the particle positions at the stage ends:
   - cell fluid fractions θ, by exact sphere–box volumes (exact rectangle–disk
     areas integrated along one axis, split at their breakpoints);
   - face openings A on x/y/z faces, by exact rectangle–disk areas;
   - swept blocking volumes B = ∫(1 − A) U·n dt along the stage path (Gauss in
     time);
   - one open-face mask per step.
2. **Content form for the meltwater tracer.** Update q = θc in
   `Conc_set_RHS`/`Conc_solve_cg`: θ on the Crank–Nicolson diagonal,
   A-weighted diffusion faces, convection on open faces only, plus the blocking
   increment div(B c_f). Merging runs after each stage's solve, redundantly on
   owned and ghost cells so that no reverse halo exchange is needed.
3. **Salinity.** The Yang capacity becomes (1 − ice)·θ, and the Yang dilution
   source must see only phase change, not sediment motion. This is designed
   after the tracer works.
4. **Diagnostics.** Fluid content = Σθc; content inside r ≤ R should be ≈ 0. A
   solver-side uniform-tracer consistency arm is added.
5. **Tests (dev6, criteria fixed before submission):** keys-off bit identity
   (including the Stage-A gate); the uniform-tracer arm; and the dev4/dev5 mini
   box at 24 and 32/d (retention, fluid transport, rigidity, salt). The 24/32
   production pair is rerun only if dev6 passes (about 10.9k SU; balance 24.1k),
   most likely after the November 6–13 downtime.

**Progress (October 27, night). Step 1, geometry, is done and unit-tested.**
`src/Eulerian/SedimentCutCell.c` provides closed-form rectangle–disk areas,
exact sphere–box volumes, face openings and swept blocking volumes along a
stage path. It compiles only with the flag (flag-off objects contain none of
it). [test_scc.c](../scripts/test_scc.c) (standalone, `-DSCC_STANDALONE`)
checks:
- **Volumes:** cell volumes sum to 4/3 πR³ to 10⁻¹⁰ – 10⁻¹¹.
- **Per-cell rigid-motion identity** (inside-volume change = swept volume
  through the faces): holds to 2×10⁻⁵ of a cell volume with 16 sub-intervals
  of 8 Gauss points along the path, against stage changes of up to 0.34. A
  single 8-point rule gives 2×10⁻³, because openings have kinks along the
  path.

**Progress (October 28). Steps 2–3, the content-form tracer, are implemented
(build_v5).** The new key `[phase_change] sediment_cut_cell` (default 0) sits
under the existing flag and applies to conc 2 (the meltwater tracer).
- **Geometry** (`SedimentCutCellFields.c`, `SCC_update_geometry`), called each
  RK stage after the solid mask and once at start-up:
  - θ at X and at X_old, face openings A at X;
  - swept blocking volumes B along the stage path X_old → X;
  - an open-face mask fixed per step (faces deeper than R − 2h are closed);
  - all over the local array including ghosts, with minimum-image
    periodicity.

  The scalar step runs before the particle advection inside a stage, so the
  path X_old → X is the one the velocity was forced with, and successive
  capacities chain exactly.
- **Transport** (`Conc.c`):
  - convective face fluxes are multiplied by the open mask;
  - diffusion faces are weighted by A, replacing the seal for the tracer, in
    both Crank–Nicolson halves;
  - `SCC_add_rhs` turns c·a_dt into θ_old·c·a_dt and adds a_dt·div(B c_f);
  - `Conc_laplacian` puts θ (floored at 10⁻¹⁰) on the time diagonal;
  - after the CG solve, `SCC_merge` merges cut cells with θ < 0.5 into their
    most-fluid 26-neighbour, conservatively and redundantly over the halos (3
    ghost layers suffice for single-hop groups).
- **Diagnostics.** In cut-cell mode `tracer_fluid_integral` is the content Σθc,
  and `tracer_support_integral` is the content left inside r ≤ R.
- **No initial zeroing:** the grain interior has no capacity.
- **Builds:** build_v5 compiles with no warnings. build_stagea_v5 (the Stage-A
  header) contains none of the new code.

**dev6** ([make_dev6.py](../scripts/make_dev6.py), criteria in `plan.json`,
scorer [compare_dev6.py](../scripts/compare_dev6.py), which reuses the
solver's geometry through ctypes). All arms run in the dev4/dev5 mini box:
- **Regressions, bit-identical:** R0 (key off) against dev4 A4; NI against
  dev3 NI_v3; SA (Stage-A gate, rerun because `Conc.c` changed) against job
  20487628.
- **Passive tracer:** C24 and C32 (key on), and U24, must leave every dataset
  except Conc/2 bit-identical to dev4 A4 / dev5 M32_A4.
- **Consistency (U24):** uniform tracer with the melt source off, max |c − 1|
  ≤ 10⁻² where θ ≥ 0.5, and content conserved to 10⁻⁶.
- **Retention:** content inside r ≤ R at t = 2 ≤ 0.005 grain volumes at 24/d
  (build_v4: 0.0529), and C32 ≤ C24.
- **Transport:** the 24/32 difference below 2 d must be smaller than build_v4's.
- **Health:** liquid tracer ≥ −10⁻³, all fields finite, no CG failure.

A smoke stage (C24 and U24 to t = 0.1) is queued first: **21735719** (shared,
128 cores, 20 min).

**Smoke 1 failed (21735719, October 28).** In both arms the tracer solve
stalled from the second RK stage (217, 653, then 2,314 CG iterations) and then
diverged; by t = 0.05 the tracer was NaN everywhere. Every other dataset and
mobile.dat stayed bit-identical to dev4 A4 at t = 0.1, which confirms that the
tracer is passive and that build_v5 changed nothing else. There were three
causes, all in the solver adaptation of S6:
1. **Covered faces between R − 2h and R stayed open.** The IBM velocity inside
   the grain is not rigid. In dev4 A4 (t = 0.1–2), on covered faces within h/2
   of the surface, |u − U| has an rms of 0.017–0.02, about 1.2% of the grain
   speed (U ≈ 1.5). Deeper inside, the vertical component lags by up to
   0.07–0.09. Those faces fed content into cells of zero capacity, whose values
   then exploded.
2. **The geometry lagged the transport by one RK stage.** At stage k the
   scalars advance over [t_k, t_k + 2β_k dt], but the geometry used the
   previous stage's path X_old → X. Once any face is closed, the per-stage
   volume balance then misses (2β_k − 2β_(k−1))·U·dt, which is 6–12% of a cell
   at the full-run grain CFL (0.19 per step).
3. **Plain CG stalls** on capacities that range from 1 down to 10⁻¹⁰.

Closing every covered face is still not enough. The interior slip on the first
covered layer alone would make a uniform tracer drift by about
|u − U|/(θh) ≈ 1 per time unit next to the grain. The SCC_MERGE count (about
8,400 cells per call) was misleading: it included every interior cell holding
c ≠ 0.

**build_v5b (October 28).** Same key and the same flag-off guarantees, with
these changes:
- **Predicted stage path.** The tracer's grain moves along
  S = X_old + 2β_(k−1) dt_(k−1) U_old → E = X + 2β_k dt U. This path spans the
  transport interval, and S equals the previous stage's E bit for bit.
- **Closed faces.** A face is closed for the step when it is covered at S and at
  the predicted step end X + U dt, with a 0.05h margin; by convexity it is then
  covered throughout. Closed faces carry no convective flux, no diffusion and no
  blocking term, so the interior is inert. Faces the grain uncovers anyway are
  counted (SCC_MASK).
- **Tracer-velocity projection (`SCC_project`).** Each stage, a Neumann
  graph-Laplacian solve on a shell R + 4h around each grain (Jacobi PCG, relative
  residual 10⁻¹⁰) adds grad φ to the tracer face velocity on open faces. The
  correction makes every cell's stage update of a uniform tracer equal
  θ(E) − θ(S) exactly, including the low-storage RK memory term. Its source is
  the interior slip through closed faces, so the correction has the size of that
  slip (about 1% of U), not of the grain velocity.
- **Jacobi-preconditioned CG** for the tracer solve.
- **Two-hop merging.** A small cell merges into its most-fluid neighbour, or
  that cell's most-fluid neighbour. Small cells are cut cells with θ < 0.5, or
  closed cells with an open face. Owned targets gather contributions from small
  cells within two cells, and small cells then read their target's value after a
  halo exchange.

Both builds compile with no warnings. The flag-off code (build_stagea_v5b)
differs from build_stagea_v5 only in two `__LINE__` constants of debug traces in
Temporal_int.o.

**Retention criterion redefined before any scored run.** The support column
(cells with centre inside R) includes the real fluid in the inner half of the
cut cells: about 0.03 grain volumes per unit of tracer at 24/d, which by itself
would fail the old 0.005 limit. The scored criterion is now content held by
closed cells ≤ 10⁻⁴ grain volumes at every output. Fluid content within
R + 0.1 d is reported for C24 and C32 but not scored. Health now also requires
every projection solve to converge and no unmerged cells.

**Smoke 2: 21740327** (C24 and U24 to t = 0.5, outputs every 0.1, shared, 128
cores). The run reaches a grain CFL of about 0.16 and gives five outputs to
compare bit for bit with dev4 A4.

**Smoke 2 passed (October 29; 14 min, 130 steps per arm).** Scores in
`results/dev6_20261028/dev6_smoke2.json`, from compare_dev6.py unchanged.
- **Passive.** In both arms, every saved dataset except Conc/2 (12 files,
  t = 0–0.5) is identical to dev4 A4 (max |diff| = 0). mobile.dat is identical
  over its 131 rows.
- **Uniform tracer (U24).** max |c − 1| = 4.7 × 10⁻⁷ where θ ≥ 0.5 (limit 10⁻²).
  The exact content Σ cap(θ) c over the box is constant to 5 × 10⁻¹³.
- **Closed cells.** They hold at most 2.4 × 10⁻¹¹ grain volumes (limit 10⁻⁴).
  That is the 10⁻¹⁰ capacity floor.
- **Health.**
  - Tracer PCG: at most 4 iterations.
  - Projection: at most 201 iterations, every solve at relative residual
    ≤ 10⁻¹⁰. All 131 printed lines are stage-0 lines, so no stage missed the
    tolerance. The largest source is 0.086, the size of the interior slip.
  - No SCC_MASK or SCC_MERGE line, no NaN. The liquid tracer stays
    ≥ 7.7 × 10⁻⁶.
- **Conservation (C24).** The content rises by 4.3 × 10⁻³ grain volumes
  (1.8 × 10⁻⁴ relative) by t = 0.5. dev4 A4's all-cell content rises by the
  same amount at every output. The difference stays below 8 × 10⁻⁹ grain
  volumes, so the rise is the meltwater source at the ice (which U24 switches
  off), not the scheme.
- **Support column, reported (cells with centre inside R).** C24 holds a flat
  0.008–0.009 grain volumes over t = 0–0.5: the real fluid in the inner halves
  of the cut cells. Over the same interval, build_v4 A4 grew from 0 to 0.027
  (rim capture).
- **Transport, not yet informative.** The fluid excess below 2 d equals A4's to
  0.2% at t = 0.5. It is still the diffusion of the initial profile, because the
  grain reaches 2 d only at the end of the smoke window.
- **Cost.** About 6.4 s per step on 64 ranks, against at most 5.5 s for
  build_v4 A4 (bounded by its whole job), so roughly 15–20% overhead.

**dev6 submitted (October 29), then cancelled before it started (see below).**
Staged from make_dev6.py unchanged at `submit_dev6_20261029`, with the criteria
declared on October 28. Two jobs, each 2 wholenode nodes with a 1:30 limit:
- **21755488** (ARMS a, 220 ranks): C32, NI_v5_off, SA_v5.
- **21755489** (ARMS b, 192 ranks): R0_v5_A4, C24, U24.

Expected cost is about 460 SU; the balance was 24,064 SU.

**Rim diffusion weight: build_v5c (October 29).** While scoping the salt
treatment, I found that the tracer's diffusion through a cut face is weighted
by ½(C_L,a + C_L,b) on top of the exact opening A. C_L is 0 for cells centred
inside R and 1 − C_S in the C_S tail, so the grain was counted twice.
- **Size.** Smoke-2 outputs (t = 0.1, 0.3, 0.5) have about 5,300 partly open
  faces. Their area-weighted mean weight is 0.70, and 70% of them are below
  0.6.
- **Correct weight.** The non-ice fraction (C_L + C_S, set to 1 inside the
  support; this is the Yang capacity field) is exactly 1 on all of them. The
  salt's Yang weight never had this problem.
- **Jobs.** 21755488 and 21755489 were cancelled while still pending; no SU
  were used.
- **build_v5c.** A cut-cell scalar now weights its face diffusivity by the
  non-ice fraction, in both Crank–Nicolson halves and the PCG diagonal. Cut-cell
  mode now requires yang_support_capacity = 1 (startup check).
- **Builds, 0 warnings.** Flag off (build_stagea_v5c): .text identical to
  build_stagea_v5b in every object. Flag on: only Conc.o and
  SedimentCutCellFields.o differ from build_v5b.
- **Stage script.** The criteria are unchanged. make_dev6.py stages every key-on
  arm with build_v5c and adds C24_v5b (build_v5b), reported only as
  W_rim_weight. Group b now runs 256 ranks.
- **Smoke 3: 21755845** (debug partition; C24 and U24 on build_v5c to t = 0.5).

**Smoke 3 passed (October 30; 14 min).** Scores in
`results/dev6_20261028/dev6_smoke3.json`.
- **Passive.** Both arms are bit-identical to dev4 A4 except Conc/2 (12 files,
  mobile.dat 131 rows).
- **Uniform tracer (U24).** max |c − 1| = 1.6 × 10⁻⁶ (build_v5b: 4.7 × 10⁻⁷);
  both are at solver-tolerance level. The content is constant to 2.6 × 10⁻¹².
- **Closed cells and health.** Closed cells hold ≤ 2.4 × 10⁻¹¹ grain volumes.
  Solver statistics are identical to smoke 2 (tracer PCG ≤ 4, projection ≤ 201
  iterations at rel ≤ 10⁻¹⁰). There are no mask or merge warnings and no NaN.
- **Effect of the fix by t = 0.5 (C24, v5c vs v5b on the same flow;
  `smoke3_v5c_vs_v5b.txt`).**
  - The tracer changes only in cut cells, by at most 1.5 × 10⁻³ against a local
    value of about 0.27.
  - The near-grain content changes by −1.3 × 10⁻⁵ grain volumes, growing
    roughly linearly. This is small while the fluid around the grain is nearly
    uniform.
  - C24_v5b measures the effect at t = 2.

**dev6 full round on build_v5c submitted (October 30).** Stage
`submit_dev6_20261030`, criteria as declared, 2 wholenode nodes per job, 1:30
limit:
- **21782733** (ARMS a, 220 ranks): C32, NI_v5_off, SA_v5.
- **21782734** (ARMS b, 256 ranks): R0_v5_A4, C24, U24, C24_v5b.

The balance was 24,033 SU.

**Salinity in cut-cell form: design draft (October 29, no code yet).** In
PARTIES, the Yang operator multiplied by W = F + δ reads
d(WS)/dt = ∇·(Wκ∇S) − W u·∇S. The explicit source −S·melt/W comes only from
`melt_src`, so the salt content W·S changes only through fluxes and real phase
change.
- **Next to the grain the salt scheme is the tracer scheme.** There W = 1 (the
  support override makes the non-ice fraction 1), and the Yang source is zero
  because no ice is near the grain. Salt then reduces exactly to the tracer
  scheme dev6 tests. Away from the grain, θ = A = 1 and the current Yang
  operator is unchanged.
- **Form.** Content cap(θ)·S, with W kept as the operator weight. On the time
  diagonal: θ. On faces: Yang face capacity × A, times 1/W. Old content: θ_old·S
  plus the swept terms. Convection uses the same open mask and projected
  velocity as the tracer (`SCC_project` runs once per stage for both). The Yang
  source is multiplied by cap(θ). The conserved inventory is Σ cap(θ)·W·S.
- **Already in place.**
  - `Conc_laplacian` already combines the Yang weights with θ and A.
  - The PCG inner product is already W-weighted for Yang salt.
- **Still to change.**
  - `SCC_active` for conc 1 (proposed: sediment_cut_cell = 2 means tracer and
    salt; abort unless yang_salt_transport = 1).
  - The Yang face weights and the 1/W factor in `Conc_scc_diagonal`.
  - Merging weights θ·W.
  - The salt inventory and audit weighted by θ.
- **Coupling that the passive tracer never exercised.** Salt drives buoyancy,
  which is applied on v-faces as ½(ρ′ₖ + ρ′ₖ₋₁)(1 − vfv). A closed cell keeps
  the salinity it had when it closed, and that value enters the rim buoyancy at
  half weight times the face fluid fraction. build_v4's sealed plug did the same,
  so this is not a regression. An option is to give closed cells next to open
  ones the value of their merge target before the buoyancy step.
- **Candidate criteria, to be fixed before any run.**
  - **Regression:** sediment_cut_cell = 1 is bit-identical to dev6 C24.
  - **Complementarity:** the tracer is initialised as 1 − S/S_M, with the same
    Péclet number and now the same face weights and cut-cell transport. So
    S/S_M + c − 1 must stay at solver-tolerance level wherever the ice sources
    have not reached (more than 0.5 d below the interface) through t = 2.
  - **Uniform salt:** S uniform near the grain to 10⁻⁶.
  - **Salt audit:** the drift must equal the band-convection term R_adv, with
    no grain contribution.
  - **Health:** as for dev6.

**build_v6: the cut-cell salt (October 30).** It is enabled by
`sediment_cut_cell = 2`, which requires yang_salt_transport = 1 and
yang_support_capacity = 1 (startup check). `SCC_active` now covers conc 1, and
the convection, diffusion openings and `SCC_add_rhs` hooks apply unchanged.
New code:
- the Yang face capacities and 1/(F + δ) in the PCG diagonal;
- merge weights θ·(F + δ);
- θ on the Yang source;
- θ on the salt inventory, both in the audit and in the `salt_inventory`
  profile column.

For sediment_cut_cell = 1 every new factor is exactly 1, so key-1 runs should
reproduce build_v5c bit for bit. Builds have 0 warnings. Flag off
(build_stagea_v6): .text identical to build_stagea_v5c in every object. Flag
on: only Conc.o, post_processing.o and SedimentCutCellFields.o differ.

**dev7** ([make_dev7.py](../scripts/make_dev7.py), scorer
[compare_dev7.py](../scripts/compare_dev7.py)). The criteria were written to
`plan.json` on October 30, before any run.
- **Why a no-ice twin.** In the production box, complementarity cannot be
  scored. The tracer starts as flayer·(1 − S), and flayer departs from 1 by up
  to 3 × 10⁻⁴ at the grain's top, which starts 0.35 d below the ice. The wake
  then carries that departure down. The decisive arm is therefore NT24: the
  A4 deck with the interface above the box and the profiles anchored at the A4
  interface height (y = 11.0). There is no band and no melt source. The tracer
  starts as exactly 1 − S, and S and the tracer obey the same discrete
  equations.
- **Scored criteria.**
  - **Bit identity:** R6_A4 (key 0) vs dev4 A4; R7_C24 (key 1) vs dev6 C24,
    including Conc/2; NI_v6 vs dev3 NI_v3; SA_v6 vs job 20487628.
  - **Equivalence (NT24):** max |S + c − 1| ≤ 10⁻⁴ over cells with θ ≥ 0.5 at
    every output. The expected level is the ~10⁻⁶ of U24. The rim-weight error
    alone was 1.5 × 10⁻³.
  - **Salt in closed cells (CS24, CS32):** ≤ 10⁻⁴ grain volumes.
  - **Health (CS24, CS32, NT24):** as for dev6, plus liquid salinity within
    [−10⁻³, 1 + 10⁻³].
- **Reported, not scored:** CS24/CS32 vs dev6 C24/C32 (settling, tracer and salt
  below 2 d, inventory drift); |S + c − 1| more than 1 d below the interface;
  24/32 salt below 2 d vs build_v4.
- **Jobs.** Smoke **21783002** (debug; CS24 and NT24 to t = 0.5). The full
  round goes as two 2-node jobs: a = CS32, NI_v6, SA_v6 (220 ranks); b = R6_A4,
  R7_C24, CS24, NT24 (256 ranks). R7_C24 needs dev6 C24 as its reference.

**dev7 smoke passed (October 30; 14 min).** Scores in
`results/dev7_20261030/dev7_smoke.json`.
- **Equivalence (NT24).** max |S + c − 1| = 1.2 × 10⁻⁶ over cells with θ ≥ 0.5
  (limit 10⁻⁴). That is U24's noise level. The salt inventory Σθ(F + δ)S is
  conserved to 4 × 10⁻¹¹ while the grain moves.
- **Salt in closed cells (CS24).** At most 6 × 10⁻¹¹ grain volumes.
- **Health.** Salt and tracer PCG ≤ 4 iterations; every projection converged;
  no mask or merge warnings, no NaN. Liquid salinity stays within
  [0.611, 0.99999].
- **Reported (CS24).**
  - The salt deficit below 2 d mirrors the tracer excess to four digits
    (−0.0307429 vs +0.0307429 grain volumes).
  - |S + c − 1| more than 1 d below the interface is 2.1 × 10⁻⁵, the
    transported flayer departure.
  - The salt inventory drifts by 3.8 × 10⁻⁷ (relative), from the band (the
    twin has none).
  - The grain path matches dev6-smoke C24 (old sealed salt) to 7 × 10⁻⁶ d in
    position and 3 × 10⁻⁵ in velocity.

**dev7 full round submitted (October 30).** Stage `submit_dev7_20261030`, 2
wholenode nodes per job, 1:30 limit:
- **21784401** (a): CS32, NI_v6, SA_v6.
- **21784402** (b): R6_A4, R7_C24, CS24, NT24.

Expected cost is about 500 SU.

**dev6 full round (21782733, 21782734; October 30): every criterion passes.**
Scores in `results/dev6_20261028/dev6_full.json`.
- **Regressions.** R0_v5_A4, NI_v5_off and SA_v5 are bit-identical to their
  references.
- **Passive.** C24, U24, C32 and C24_v5b leave every non-tracer dataset
  (42 files) and mobile.dat (431 or 831 rows) identical to dev4 A4 or dev5
  M32_A4.
- **Uniform tracer (U24).** max |c − 1| = 2.8 × 10⁻⁶ through t = 2; content
  constant to 4 × 10⁻¹².
- **Retention.** Closed cells hold ≤ 2.5 × 10⁻¹¹ grain volumes at every output
  (C24 and C32).
- **Transport.** The fluid tracer excess below 2 d at t = 2 is 0.2380 (C24) and
  0.2361 (C32), 0.81% apart. build_v4 had 0.1912 and 0.1962, 2.62% apart.
- **Health.** Tracer PCG ≤ 5 iterations. The projection takes ≤ 224 iterations
  (24/d) and ≤ 269 (32/d), and every solve converged. No mask or merge
  warnings; liquid tracer ≥ 7.7 × 10⁻⁶.
- **Reported.**
  - **Rim weight (C24 vs C24_v5b).** Excess below 2 d: 0.238041 vs 0.238025
    (7 × 10⁻⁵). Near-grain content at t = 2: 0.12466 vs 0.12472.
  - **Support column.** It is 0.0056 grain volumes (24/d) and 0.0042 (32/d):
    real fluid in the inner half-cells, exactly first order in h.
  - **Recovered capture.** The cut-cell excess below 2 d exceeds build_v4's
    fluid-only value by 0.047 (24/d) and 0.040 (32/d). That is about what
    build_v4's support had captured (0.053 and 0.045).

**dev7 full round (21784401, 21784402; October 30): every criterion passes.**
Scores in `results/dev7_20261030/dev7_full.json`.
- **Regressions.** All bit-identical: R6_A4 (key 0) vs dev4 A4; R7_C24 (key 1,
  build_v6) vs dev6 C24 (build_v5c), including Conc/2; NI_v6; SA_v6.
- **Equivalence (NT24).** max |S + c − 1| = 1.2 × 10⁻⁶ through t = 2. The twin
  conserves its salt inventory to 9.5 × 10⁻¹¹.
- **Salt in closed cells.** ≤ 7.3 × 10⁻¹¹ grain volumes.
- **Health.** Salt and tracer PCG ≤ 5 iterations; every projection converged.
  Liquid S stays within [0.611, 0.99999].
- **Reported.**
  - **Settling with the cut-cell salt vs the old sealed salt.** Δy at t = 2 is
    −2.8 × 10⁻⁴ d (24/d) and −2.3 × 10⁻⁴ d (32/d); the velocity changes by
    2 × 10⁻⁴ relative.
  - **24 vs 32 settling.** The final positions are 0.022 d apart (0.8% of the
    2.8 d fall); the velocities 0.19%.
  - **Salt below 2 d.** ΔΣθS = −1.236 grain volumes. That is minus the grain's
    own volume, which now holds no salt, minus the freshwater excess 0.236.
    The identity ΔΣθS + ΔΣθc = ΔΣθ = −1 holds to 1.4 × 10⁻⁴ (CS24) and exactly
    in NT24. build_v4's −0.526 included the grain's 0.71 grain volumes of
    interior salt.
  - **Freshwater excess Σθ(1 − S) below 2 d.** 0.2364 (24/d) vs 0.2353 (32/d),
    0.46% apart.
  - **Salt inventory drift.** 1.27 × 10⁻⁶ (CS24), against 1.265 × 10⁻⁶ with the
    old salt (dev6 C24). The band accounts for all of it; the grain adds
    ≤ 3 × 10⁻⁹.
  - **Deep complementarity.** max |S + c − 1| more than 1 d below the interface
    is 6.8 × 10⁻³ (CS24) and 4.4 × 10⁻³ (CS32). It sits in the wake column
    directly above the grain, just below 1 d: band fluid pulled down by the
    wake. The 99th percentile is 6 × 10⁻⁵.

**Cut-cell 24/32 pair: declared criteria (October 30, before any submission).**
The rule is the one the user chose for the October 26 pair. It is scored by
compare_repair_p2.py, with each grain run subtracted from its own strip at
matching times.
- **Scored.** Settling 2%. Fluid-cell penetration (Σθc) 5% at 2, 4, 6 and 8 d,
  where the 24/d peak is ≥ 0.1 grain volumes. Liquid-weighted flux profiles 5%.
- **Reported.** 12 d as [fluid, all]; the support column (now real cut-cell
  fluid); the freshwater excess below each depth; the salt inventory and band
  convection; cut-cell health (closed content, PCG, projection, merging).
- **Stage.** `make_repair_pair.py --tag cut --build build_v6 --wall-scale 1.25`
  with the A4 keys plus sediment_cut_cell = 2. The decks differ from the
  October 26 decks only by that key. Cases cut24 and cut32 run on 640 ranks
  with 5 h and 22.5 h limits; the strips are strip24c and strip32c.
- **Cost.** About 12.5–13k SU (October pair 10.9k, plus at most ~20% cut-cell
  overhead).

**Cut-cell pair submitted (October 30, user decision: "Submit both now").**
Stage `submit_cut_pair_20261030`; binary build_v6 (sha ea6dd098…, the dev7
binary). Balance before submission: 23,102 SU.
- **21795499** cut24: 5 wholenode nodes, 640 ranks, 5 h limit.
- **21795500** cut32: 5 wholenode nodes, 640 ranks, 22.5 h limit.
- **21795501** strip24c and **21795502** strip32c: shared, 8 ranks, 20 min.

**Strip controls done (October 30, about 1 min each).** Both reach t = 8.3 at
the same output times as the October 26 strips, with no warnings
(`results/cut_pair_20261030/strip_check.txt`).
- **Agreement with the October strips.** Integrated tracer and salt contents
  agree to ≤ 5 × 10⁻¹⁰. The liquid-weighted means agree to ≤ 4 × 10⁻⁶. The
  fluxes are identical (u = 0).
- **Why they differ at all.** The salt and tracer use the Jacobi PCG, and that
  solver-tolerance difference acts through the melt rate. It is negligible
  against the pair's signals.
- **Waiting.** cut24 and cut32 were still pending at 20:36 EDT, with Slurm's
  estimated start Nov 1 23:45.
- **Scoring note.** The scored pair metrics come from the profiles and are
  cut-cell aware. The two post-hoc field samples in `compare_repair_p2.py`
  (salt inventory with capacity 1 in the support, and the support tracer)
  count the grain interior's frozen values in cut-cell mode; they are
  reported only.

**Cut-cell pair results (November 1).** cut24 21795499 ran 3 h 35 m (October
3 h 08 m, +14%). cut32 21795500 ran 16 h 40 m (October 13 h 53 m, +20%). Both
reached t = 8.30 with no NaN, no mask or merge warnings, and every projection
converged (≤ 287 iterations, rel ≤ 10⁻¹⁰; only stage-0 lines). Together they
cost about 12,970 SU; the balance is now 10,136 SU. Scores are in
`results/cut_pair_20261030/` (compare_repair_p2.py, unchanged).

**The declared screen FAILS on the flux criterion.** Settling and penetration
pass.

| Criterion (October 26 rule) | October build_v4 pair | Cut-cell pair |
|---|---|---|
| Settling (2%) | 0.43% pass | 0.43% pass |
| Fluid penetration, 2/4/6/8 d (5%) | 3.5/2.2/3.6/**7.2%** fail | 1.4/0.4/0.8/1.5% pass |
| Flux profiles (5%), worst at grain depth 4/8/12/16 d | 6.8/15.9/101/173% fail | 1.6/**7.9/8.1**/4.7% fail |
| Penetration below 12 d (reported) | 33.5% | 4.7% |
| Content in cells centred inside R (max) | 0.057 / 0.047 grain volumes (captured) | 0.009 / 0.0075 (real cut-cell fluid) |

- **Where the flux fails.** The failure is the salt and tracer fluxes, which are
  identical in magnitude as complementarity requires. Temperature flux agrees
  to 1.4–2.9%. The scorer compares the vertical flux profiles at matched grain
  depth, so the settling offset plays no part. The largest difference always
  sits at y − y_grain ≈ +0.5 d, the level of the grain's top. That is its
  trailing side, where its salt and tracer boundary layer feeds the wake
  (`flux_where.txt`).
- **Native profiles (`flux_native.txt`).** The flux climbs steeply over the
  upper hemisphere (+0.2 to +0.5 d) and peaks just above the top.
  - **Grain depth 8 d.** Most of the pointwise 7.9% comes from that steep flank
    sitting at different sub-cell positions on the two grids. Liquid-weighted
    window averages agree to 2.0% ([0, 1) d), 1.6% ([−0.5, 1.5) d) and 0.6% (the
    wake, [0.5, 3) d).
  - **Grain depth 12 d.** The near-grain peak itself is about 8% higher at 32/d
    (2.75 vs 2.55 × 10⁻⁴). The flux there is eight times weaker than at 8 d. The
    windows agree to 5.2% ([0, 1) d) and 2.6% (the wake).
- **Reading.** Every rim-capture failure mode is gone. What remains is the
  resolution of the salt and tracer boundary layer on the grain's trailing
  side at Pe_S = 56.8, about six cells thick at 24/d. Its 24/32 difference is
  about 8% at the peak; the wake above it converges to 0.6–2.6%.
- **Physics (penetration peaks, fluid cells).**
  - Meltwater carried below 2 d: 0.43 grain volumes; below 4 d: 0.97; below
    6 d: 0.57; below 8 d: 0.21; below 12 d: 0.017.
  - Below 4 d this is about 0.04 above build_v4's fluid value, the captured rim
    tracer now back in the fluid. Below 12 d it is smaller than October's
    0.023: the deep trail was partly the late release of captured rim tracer.
- **Salt.**
  - **Conservation.** The salt inventory drifts by 2.2 × 10⁻⁷ (24/d) and
    1.2 × 10⁻⁷ (32/d), against 6.6 × 10⁻⁸ and 5.3 × 10⁻⁸ in the strips. The
    excess is band convection by the grain-driven flow (R_adv), not the grain.
  - **Field samples.** The post-hoc field salt drift (1.2 × 10⁻⁴) and the
    0.288 support tracer are frozen interior values with θ = 0, not content.
- **Other reported quantities.** Wake ice ≤ 5 × 10⁻⁴; no interface protrusion;
  net melt 0.1839 / 0.1864 (strips 0.1807 / 0.1833); tracer minimum
  −7.7 × 10⁻⁸.

**User decision (November 3): the cut-cell pair is accepted.** Transport and
settling are taken as converged at 24/d vs 32/d. The flux miss is recorded as a
limitation: near-grain salt and tracer fluxes on the trailing side are
resolution-limited by about 8% at 24/d, so near-grain flux profiles quote the
32/d run. Wake fluxes are converged. No re-scoring under a new rule was done.
The study now waits for new allocation; the balance is 10,136 SU.

**Visuals (November 3).** `media/cut_pair_24_32/` holds the 2D and 3D movies of
the pair (matched by grain depth, each run minus its own strip), a pair summary
figure and a dev6/dev7 validation figure. They are made by
`scripts/make_cut_pair_videos.py` and `scripts/make_cut_pair_figures.py`, with
provenance.

## 7. What this changes in the study

- **Re-measured at 24/d (October 26).** With an empty, sealed grain, the
  meltwater carried below 4 d is 0.91–0.96 grain volumes at t = 8.3 (fluid /
  all cells), not 1.26. Below 12 d it is 0.023–0.067, not 0.21. The range is the
  captured rim tracer. These are single-resolution numbers until a 32/d run
  exists.
- **repair32 21695024 completed (October 27, 8,888 SU).** The declared 24/32
  screen fails: fluid penetration at 8 d is 7.2%, and the salt and tracer
  fluxes fail at depth. Settling (0.43%) and fluid penetration at 2–6 d pass.
  Every transport failure traces exactly to the rim capture: the grain holds
  0.020 grain volumes more tracer at 24/d than at 32/d. The total (wake plus
  rim) agrees to about 2%.
- **The capacity-weighted interior treatment is now the gating item** for a
  converged wake/rim split and for the deep fluxes. It needs a rerun of the
  pair (about 10.9k SU at measured costs).
- Separating timestep from width/grid sensitivity remains the next step after that.
- **Cut-cell pair (November 1; tracer and salt both on cut cells).**
  - **Converged at 24/d vs 32/d.** Settling (0.43%) and meltwater penetration
    at 2–8 d (≤ 1.5%). Below 12 d the difference is 4.7%; that depth is
    reported, not scored (peak < 0.1 grain volumes).
  - **Standing numbers.** Peak meltwater below 4 d is 0.97 grain volumes; below
    8 d 0.21; below 12 d 0.017.
  - **Fluxes.** The declared flux criterion still fails (8.1%), only at the
    grain's trailing boundary layer at grain depths 8–12 d. The wake fluxes
    converge to ≤ 2.6%.
  - **Retired.** The rim-capture artifacts and the October deep-trail numbers.
  - **Accepted by the user (November 3)** with the near-grain flux limitation
    (quote 32/d for near-grain flux profiles). Visuals are in
    `media/cut_pair_24_32/`. Next steps wait for new allocation.
