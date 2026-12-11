# JFM campaign plan: a sediment grain released beneath a melting ice-shelf base

**Status: APPROVED v1.0 (2026-12-06). Execution follows §6.3 and §7; the open science decisions (§9) are settled in the sub-step that needs them. Each sub-step generates, submits or deletes
only after the user approves its P1 plan.**

**v0.3 change: execution by steps and sub-steps.** §7 lists the steps,
`README.md` holds their status and §6.3 the protocol: one conversation per sub-step, from
plan approval through simulation and analysis to the report and commit.

**v0.2 change: the storage design.** Raw output goes to the **NCSA Granite tape
archive**: 50 TB exchanged for 50,000 ACCESS credits, submitted 2026-12-06,
awaiting approval. The project space now holds only reduced products. The
cleanup proposals of v0.1 are withdrawn: nothing needs deleting, because the
cut pair moves to Granite. See §0.2 and §6.6–6.8.

Companion record: [YANG_ECCO_B3_P1b_SHELF.md](YANG_ECCO_B3_P1b_SHELF.md) (how
the solver got here; §8.14 is the cut-cell repair). This document only plans
what comes next. Its numbers come from the archived cut pair
(`P1b_shelf/media/cut_pair_24_32/publication_*.csv`) and from `sacct`.

---

## 0. Starting point

### 0.1 What we already have (accepted 2026-11-03, shown to the supervisor)

| Run | Job | Grid | Cost (SU) | Wall | Raw size | Location |
|---|---|---|---|---|---|---|
| `cut24` | 21795499 | 192×528×192 (24/d) | 2,294 | 3 h 35 (5 nodes) | 519 GB | project `…/P1b_shelf/run_cut24_21795499` |
| `cut32` | 21795500 | 256×704×256 (32/d) | 10,670 | 16 h 40 (5 nodes) | 1.2 TB | project `…/P1b_shelf/run_cut32_21795500` |
| `strip24c`, `strip32c` | 21795501/02 | 4×4 strips | ≈ 5 | minutes | 60 MB | project |

Both runs use `build_v6` with `sediment_cut_cell = 2` and run to t* = 8.3
(227 ms). Both stop with the grain centre 16.2 d below the interface, still
at terminal speed (14.36 mm/s, 0.92 × Schiller–Naumann).

**Standing numbers (24/d → 32/d):**

| Quantity | 24/d | 32/d | Difference |
|---|---|---|---|
| Settling speed | — | — | 0.43% |
| Meltwater below 2/4/6/8 d | 0.97 gv below 4 d (peak) | | ≤ 1.5% |
| Excess ice loss at t* = 8.3 (grain − area-scaled control) | 3.207 × 10⁻³ d³ | 3.140 × 10⁻³ d³ | 2.1% |
| The same as a fraction of the control's loss | 1.78% | 1.71% | |
| Late melt-rate enhancement (t ≈ 200 ms) | 2.3% | 2.3% | |
| Near-grain salt/tracer flux peak | | | 8.1% (quote 32/d) |

(gv = grain volume, πd³/6.)

**The supervisor's favourite result is the ice-loss comparison.** It converges
at 2%, an effect of the same order is resolved, and it has an obvious
geophysical meaning. The plan therefore makes **melt enhancement by released
sediment** a co-headline with **meltwater drag-down**.

### 0.2 Resources

| Resource | State (2026-12-06) | Consequence |
|---|---|---|
| Allocation `phy250167`, Anvil CPU | 399,998 SU | Not the limit. Plan ≈ 210k, keep ≥ 100k for the referees |
| Unexchanged ACCESS credits | 398,728 before the Granite exchange; ≈ 348.7k after it | More Anvil SU or storage can be exchanged later. A new exchange can only be requested once the pending one has been processed |
| **NCSA Granite** (tape archive) | **50 TB**, 50,000 credits, exchange approved 2026-12-07; project `bkhy`, set up 2026-12-08 (0d) | **Permanent home for raw output** (§6.6). Globus only; no login, no mount, slow recall |
| Project `/anvil/projects/x-phy250167` | 4.7 / 5.0 TB (268 GB free); NASA-JPL 2.4 TB, of which the cut pair is 1.7 TB; `simulations/2D` 2.0 TB; JCP 0.4 TB | Holds only reduced products (≈ 0.6 TB for the campaign). The cut pair moves to Granite |
| Scratch `/anvil/scratch/x-mjalabert` | 3.6 / 100 TB, 1 M files | Working disk for raw fields. **Purged 30 days after last access** (Anvil documentation, confirmed); not backed up |
| Cost basis (measured) | 24/d: 14.2 SU per M cells per unit t*, i.e. 276 SU/t* for the 8×22×8 box. 32/d: 1,286 SU/t* (4.65× 24/d) | Every estimate below uses these numbers. The first pilot of each group re-measures them |
| Raw output rate | 24/d: 4.57 GB Data + 2.05 GB Resume per output (every 0.1) = 66 GB per t* | A 24/d run to t* = 8.3 makes 545 GB raw |

---

## 1. The paper

### 1.1 Working title

*Meltwater drag-down and melt enhancement by sediment grains settling from a
melting ice–ocean interface.*

### 1.2 Questions

- **Q1 — Drag-down.** How much meltwater does a released grain carry below
  the meltwater sublayer, and what sets it? Candidate controls: the layer
  Richardson number, δ_S/d and the Péclet number.
- **Q2 — Melt enhancement.** By how much does a departing grain raise the
  local and the area-averaged melt rate? How do the footprint and the total
  depend on the standoff distance, the grain size and the thermal driving?
  How long does the enhancement last?
- **Q3 — Settling.** How does the stratified, cold, fresh sublayer change
  settling? (Expected weak: the layer's density jump is only 0.66% of the
  grain's excess density.)
- **Q4 — Upscaling.** How do Q1 and Q2 scale with the areal number density of
  grains? This turns one-grain results into a melt enhancement for
  sediment-laden basal ice.

### 1.3 What the paper can and cannot claim (carried over from P1b)

- The ice–ocean boundary layer is an initial diffusive snapshot built from the
  three-equation model. No turbulence or shear maintains it. Every effect is
  reported as **grain − matched no-grain control**, so the decaying background
  transient cancels. The control's melt rate (≈ 2.5 µm/s) is a transient, not
  the 35 m/yr three-equation rate.
- Sc = 70, not ≈ 1800. Group S (§4.5) measures how the results depend on Sc,
  and that is what justifies extrapolating.
- The 24/32 near-grain flux difference of 8% stays in the paper as a stated
  limitation.
- Release timing is not a result ([b2-escape](YANG_ECCO_B2_CLOSURE_REPORT.md)).

---

## 2. Control parameters

**Fixed:** quartz (ρ_s/ρ = 2.57), 700 dbar, Γ_T and Γ_S from Jenkins et al.
(2010), ice block 2 d thick and isothermal at T_b, Pr = 12.9.

| Group | Physical knob | Nondimensional groups it moves | Reference |
|---|---|---|---|
| H | Initial gap g between grain top and ice | h/d, h/δ_S | g = 0.35 d |
| D | Grain diameter d | Ga, Re_p, δ_S/d, δ_T/d, Pe, Ri_L | 0.2 mm |
| C | Lateral period L (one grain per L²) | n_A d² = (d/L)², φ | L = 8 d |
| F | Water temperature T_M; friction velocity u* | S_b, St, Δρ_L; δ/d at a fixed interface state | 0 °C; 0.5 cm/s |
| S | Schmidt number | Pe_S | 70 |

**Layer Richardson number**, defined here: Ri_L = g′_L δ_S / w_s², where
g′_L = g Δρ_L/ρ₀ and Δρ_L = 10.75 kg/m³ is the interface water's density
deficit. Ri_L compares the buoyancy restoring a dragged parcel of meltwater
with the grain's inertia. **Proposed as the main collapse variable for Q1.**

**Grain-size sweep at u* = 0.5 cm/s** (Schiller–Naumann, ν = 1.8 × 10⁻⁶;
computed with `prepare.py`'s constants):

| d (mm) | Ga | Re_p | w_s (mm/s) | w_s/U_ref | δ_S/d | δ_T/d | Pe_S (Sc 70) | Ri_L | t* to fall 16 d |
|---|---|---|---|---|---|---|---|---|---|
| 0.10 | 2.2 | 0.25 | 4.5 | 0.87 | 6.5 | 25.5 | 20 | 3.3 | ≈ 20 |
| 0.15 | 4.0 | 0.79 | 9.5 | 1.50 | 4.3 | 17.0 | 37 | 0.73 | ≈ 12.5 |
| **0.20** | **6.2** | **1.73** | **15.6** | **2.14** | **3.2** | **12.7** | **57** | **0.27** | **8.3 (measured)** |
| 0.30 | 11.3 | 4.9 | 29.5 | 3.30 | 2.2 | 8.5 | 104 | 0.076 | ≈ 6.5 |
| 0.50 | 24.4 | 16.3 | 58.8 | 5.09 | 1.3 | 5.1 | 224 | 0.019 | ≈ 4.5 |

The grain-size sweep alone spans Ri_L from 0.02 to 3.3. That covers both
regimes: inertia-dominated drag-down, and buoyancy-limited detachment of the
dragged meltwater.

---

## 3. Diagnostics computed for every run

**Rule.** Every quantity is grain run − its matched control, evaluated at
equal time. The control is area-scaled to the grain box (the existing
convention). Runs are compared with each other at **equal grain depth**.
Every diagnostic must be computable from the **reduced product** (§6.5), never
from raw fields.

| Code | Diagnostic | Source |
|---|---|---|
| D1 | Grain depth, speed and w/w_SN against depth; drag coefficient | `mobile.dat` |
| D2 | Excess ice loss ΔV_I(t)/V_g, enhancement % of the control loss, excess melt rate | profiles `ice_volume` |
| D3 | **Ice-loss footprint map** δh_I(x,z,t) (ice thickness, grain − control mean), its radial profile about the release point, and a footprint radius r₅₀ | per-output ice-thickness map (new reduction) |
| D4 | Meltwater excess below planes M_D(t)/V_g for D = 2, 4, 6, 8, 12 d; peak and depth of the peak | profiles `tracer_fluid_integral` |
| D5 | Advective covariance fluxes of S, c and T at grain depths 4/8/12 d, and wake-window integrals | profiles |
| D6 | Mean S and T anomaly profiles (restratification). Optional D6b: background potential energy by sorting, at 4 snapshots | profiles; snapshots |
| D7 | Viscous dissipation integral and its cumulative | profiles |
| D8 | Grain-surface Sherwood and Nusselt numbers (shell flux at r = 0.75 d) | grain-following crop |
| D9 | Health: finite fields, salt drift, tracer ≥ −10⁻⁶, closed-cell content ≤ 10⁻⁹ gv, heat budget, bulk-ice speed ≤ 1% of the maximum, dt history, SU used | profiles, logs |

The existing scripts `compare_repair_p2.py` and
`plot_publication_curves.py` already compute D1, D2, D4, D5, D6, D7 and D9.
They get ported into a shared analysis library (§6.1). D3 and D8 are new.

**End-of-run rule.** Every run stops when the grain centre is 16 d below the
interface (D16, the reference end state, grain bottom 3.5 d above the bottom wall; corrected in 0e). T_END
is set to the predicted fall time + 10%, and the analysis truncates at D16 by
interpolation. Runs H, C and F reuse the reference control. Runs D, F and S
change the background, so each needs its own strip control (minutes each).

---

## 4. Simulation groups

The cost is at 24/d unless stated. "New" excludes the existing cut pair.

### 4.0 Group R: reference and credibility

**Goal.** Make the reference case unimpeachable for a JFM referee, and take
the mechanism apart.

| ID | Run | What it isolates | SU |
|---|---|---|---|
| R0 | cut24, cut32 (existing) | Reference and grid refinement | 0 |
| R1 | cut24 continued from `Resume_83` (t* = 8.3) to t* = 30 | Landing, restratification, **does the melt enhancement persist or decay?** | 6.0k |
| R2 | 24/d with half the timestep (`max_dt` 0.0025, CFL 0.15) | Timestep error, separately from grid | 4.6k |
| R3 | 32/d with the 24/d band width Cn | Grid refinement without changing the band | 10.7k |
| R4 | Melting off (`stefan = 0`) twin + strip | How much of the drag-down and of the "ice loss" needs active melting? | 2.3k |
| R5 | Passive-scalar twin (no scalar buoyancy; the grain still settles) + strip | What stratification does to drag-down and settling | 2.3k |
| R6 | Taller box H = 30 d | Influence of the bottom wall on the last few d | 3.1k |
| | **Total** | | **29.0k** |

Anticipated plots:
- **R-a:** D2 over 0 ≤ t* ≤ 30 (R1): excess ice loss and enhancement %, with
  the grain's depth on a twin axis. The curve shows whether enhancement
  saturates, decays or keeps growing after the grain lands.
- **R-b:** Mechanism panel. D2 and D4 for R0, R4 and R5 on shared axes.
- **R-c:** Credibility panel (appendix). D1, D2 and D4 for R0 24, R0 32, R2,
  R3 and R6; the table of relative differences against the declared screens.
- **R-d:** Long-time restratification (R1). D6 profiles at t* = 8, 15, 30 and
  the cumulative dissipation D7.

### 4.1 Group H: standoff distance (grain–ice gap)

**Goal.** Ask how the ice-loss footprint and the drag-down depend on where
the grain starts. Starting inside the sublayer and starting below it (gap >
δ_S = 3.2 d) are physically different.

| ID | Gap g/d | g/δ_S | Note | SU |
|---|---|---|---|---|
| H025 | 0.25 | 0.08 | Ice fraction ≈ 4 × 10⁻³ at the grain top (estimate). Gate: initial-overlap check 1 − F ≤ 5 × 10⁻³ | 2.3k |
| H035 | 0.35 | 0.11 | = R0 | 0 |
| H075 | 0.75 | 0.23 | | 2.3k |
| H150 | 1.5 | 0.47 | | 2.1k |
| H300 | 3.0 | 0.93 | Edge of the salt layer | 1.8k |
| ~~H600~~ → H200 | 2.0 (was 6.0) | 0.62 | **Changed after 2a (user, 2026-12-10):** at g = 3 d the enhancement is already 4 % of R0's, so g = 6 d would measure zero; g ≈ 2 d (or 2.25) resolves the collapse between 1.5 and 3 d. H300 is the "passing grain" end | ≈ 2.3k (builder; +0.6k over H600) |
| ~~H025_n32~~ | 0.25 at 32/d | | The gap is only 6 cells at 24/d. **Skipped after 2b (user, 2026-12-11)** | ~~10.7k~~ 0 |
| | **Total** | | Strip control shared with R0 | **≈ 21k** |

Anticipated plots:
- **H-a:** D2 time series for every gap. Excess ice loss / V_g against t*.
- **H-b:** Final excess ice loss against g/d (log–log) with a fitted power
  law, plus a second axis in g/δ_S. We expect a steep decay. The exponent is a
  headline number.
- **H-c:** **Footprint maps** δh_I(x, z) at t* = 2 and at D16 for g = 0.25,
  0.75 and 3 d. Shared colour scale; ring at the grain radius. These extend
  the supervisor's favourite figure into space.
- **H-d:** Footprint radial profiles and r₅₀ against g/d.
- **H-e:** Drag-down M₄(peak)/V_g and M₈(peak)/V_g against g/δ_S. We expect a
  sharp drop once the grain starts below the layer.
- **H-f:** Early-time suction. Peak upward velocity at the ice plane above the
  grain against t*, for every gap. This is the mechanism behind H-b.

### 4.2 Group D: grain size (Galileo number)

**Goal.** Vary d, which is the physically meaningful sweep. Ri_L, Ga and δ/d
then change together; we interpret with Ri_L. The fixed Sc makes Pe_S rise as
d^1.5 (20 to 224), so the largest grains need finer grids.

| ID | d (mm) | Box | Grid | SU |
|---|---|---|---|---|
| D010 | 0.10 | 8×36×8 (holds δ_T/d = 25), 31.8 M cells | 24/d | 9.0k |
| D015 | 0.15 | 8×28×8, 24.8 M cells | 24/d | 4.5k |
| D020 | 0.20 | = R0 | | 0 |
| D030 | 0.30 | 8×22×8; dt CFL-limited (×1.3) | 24/d | 2.3k |
| D030_n32 | 0.30 | | 32/d (Pe_S = 104) | 10.7k |
| D050_n32 *(optional)* | 0.50 | dt ×2 (CFL); Re_p = 16, so the wake is longer | 32/d (Pe_S = 224, BL ≈ 5 cells) | 12k |
| | **Total** | each with its own strip control | | **26.5k** (+12k optional) |

Anticipated plots:
- **D-a:** w_p/w_SN against depth/δ_S for every d. Stratification drag
  appears, if any, only at the small sizes.
- **D-b:** **Q1 collapse.** M_D(peak)/V_g against Ri_L, using points from
  groups D, F and S together. Fits for the inertial and buoyancy-limited
  branches. Compare with drift-volume ideas (Darwin; Eames) and with
  stratified-sphere entrainment (Srdić-Mitrović et al. 1999; Abaid et al.
  2004; Camassa et al. 2009).
- **D-c:** Excess ice loss / V_g and footprint r₅₀/d against Re_p (or Ga).
- **D-d:** Montage. A tracer iso-surface (c = 0.05) and the mid-plane
  vorticity of the wake for d = 0.1, 0.2 and 0.3 mm, at grain depth 8 d.
- **D-e:** Grain-surface Sherwood number against Pe_S^{1/3} (D8), for groups D
  and S together.

### 4.3 Group C: lateral period (grain concentration)

**Goal.** Ask whether drag-down per grain and melt enhancement per unit area
scale linearly with the number of grains (dilute limit) or saturate. The old
`conc4` (build_v3) suggested sub-linear transport; it is re-measured here
with cut cells. L = 16 also serves as the isolated-grain and box-size test.

| ID | L/d | n_A d² | Cells (× ref) | SU |
|---|---|---|---|---|
| C04 | 4 | 0.0625 | 0.25 | 0.6k |
| C06 | 6 | 0.028 | 0.56 | 1.3k |
| C08 | 8 | 0.0156 | 1 | = R0 |
| C12 | 12 | 0.0069 | 2.25 | 5.2k |
| C16 | 16 | 0.0039 | 4 | 9.2k |
| | **Total** | | Strip control shared | **16.3k** |

Anticipated plots:
- **C-a:** Hindered settling. w_terminal / w(C16) against φ, with
  Richardson–Zaki overlaid.
- **C-b:** Drag-down per grain M₄/V_g against n_A d².
- **C-c:** **Area-averaged melt enhancement** E = ΔV_I/V_I,ctrl against n_A d²,
  with the dilute-limit slope from C16. **This feeds the upscaling figure
  (§5, Fig. 12).**
- **C-d:** Footprint maps for C04 and C16 side by side. Do footprints from
  neighbouring grains overlap?

### 4.4 Group F: ocean forcing

**Goal.** Move the thermal driving and the layer thickness independently.
- **T_M** changes S_b, Δρ_L, the melt rate and St. Each new value needs a
  three-equation solve, an EOS refit and a liquidus fit (`prepare.py`), plus a
  **1-D strip gate** against the exact Stefan solution (≈ 10 SU on the debug
  partition), as P1b required.
- **u\*** changes only δ_T, δ_S and the melt rate. It leaves S_b unchanged, so
  it is a clean δ_S/d knob.

| ID | Change | Effect | SU |
|---|---|---|---|
| FT-1 | T_M = −1 °C (cold cavity) | Weaker driving, smaller Δρ_L | 2.3k |
| FT+1 | T_M = +1 °C | | 2.3k |
| FT+2 | T_M = +2 °C (CDW-like) | | 2.3k |
| FU025 | u* = 0.25 cm/s | δ_S/d = 6.5, δ_T/d = 25.5; box 8×36×8 | 3.7k |
| FU100 | u* = 1.0 cm/s | δ_S/d = 1.6, δ_T/d = 6.4 | 2.3k |
| | **Total** | each with its own strip control and 1-D gate | **12.9k** |

Anticipated plots:
- **F-a:** Enhancement % and absolute excess melt rate against the thermal
  driving T_M − T_f.
- **F-b:** The group F points added to the Q1 collapse (D-b).
- **F-c:** Footprint r₅₀/δ_T against δ_S/d. Does the thermal or the saline
  layer set the footprint?

### 4.5 Group S: Schmidt number

**Goal.** Show that the integrated results (drag-down, ice loss) stop
depending on Sc, so that extrapolating towards Sc ≈ 1800 is defensible. Show
that the local fluxes follow boundary-layer scaling.

| ID | Sc | Pe_S | Grid | SU |
|---|---|---|---|---|
| S035 | 35 | 28 | 24/d | 2.3k |
| S070 | 70 | 57 | = R0 (24 and 32) | 0 |
| S140 | 140 | 114 | 24/d | 2.3k |
| S140_n32 | 140 | 114 | 32/d | 10.7k |
| S280_n32 *(optional)* | 280 | 227 | 32/d | 10.7k |
| | **Total** | | | **15.3k** (+10.7k optional) |

Anticipated plots:
- **S-a:** M₄, M₈ and excess ice loss against Sc. We expect a plateau.
- **S-b:** Sherwood number against Pe_S^{1/3}, together with D-e.
- **S-c:** Width and peak of the wake salt-flux profile against Pe_S.

### 4.6 Group M: several grains (stretch goal)

**Goal.** Test the periodic single-grain picture before upscaling with it.
The particle–particle collision model must be checked in a smoke run first.

| ID | Set-up | SU |
|---|---|---|
| M2V2, M2V4 | Two grains in tandem, vertical separation 2 d and 4 d, L = 8 | 4.6k |
| M4R | 4 grains at random (x, z) in L = 16 at the reference gap (same n_A as R0) | 9.2k |
| M4S | 4 grains in L = 16 at staggered gaps of 0.35 to 3 d (a debris sheet) | 9.2k |
| | **Total** | **23.0k** |

Anticipated plots:
- **M-a:** M4R against C08: per-grain enhancement and drag-down (is the
  periodic single grain representative?).
- **M-b:** Tandem drafting in the stratified layer: separation against time,
  and the footprint of the pair compared with two single grains.

### 4.7 32/d confirmations at the ends of each sweep (step 7)

| ID | Why | SU |
|---|---|---|
| C04_n32 | Densest packing | 2.6k |
| FU100_n32 | Thinnest layer (δ_S/d = 1.6) | 10.7k |
| FT+2_n32 | Strongest melting | 10.7k |
| | **Total** | **24.0k** |

(The 32/d confirmations H025_n32, D030_n32 and S140_n32 are already counted in
their groups.)

---

## 5. Paper figure map (target: JFM, about 12 figures + appendix)

| Fig. | Content | Groups |
|---|---|---|
| 1 | Schematic, initial T/S/ρ profiles, parameter space (Ri_L against h/δ_S, every run marked) | case.json of every run |
| 2 | Reference flow: 3-D render (tracer iso-surface, wake) + footprint map | R0 |
| 3 | Settling against depth, size sweep, passive twin | R5, D |
| 4 | Drag-down M_D(t), with an inset showing 24/32 credibility | R0, R2, R3 |
| 5 | **Q1 collapse:** drag-down against Ri_L | D, F, S |
| 6 | **Excess ice loss time series and mechanism** (melting off, passive twin, long run) | R1, R4, R5 |
| 7 | **Footprint maps against standoff** | H |
| 8 | Enhancement against h/d (power law) and r₅₀ | H |
| 9 | Concentration: hindered settling, per-grain drag-down, E against n_A | C, M |
| 10 | Wake fluxes, restratification and dissipation | R1, D5–D7 |
| 11 | Sc dependence and Sh–Pe scaling | S, D |
| 12 | **Upscaling:** melt enhancement against debris areal concentration and thermal driving, converted to m/yr | C, F |
| App. A | Cut-cell validation (dev6/dev7, uniform field, S + c = 1) | existing |
| App. B | Grid, timestep, band width and box size | R0, R2, R3, R6, C16 |

---

## 6. Workflow

**Principle.** Three tiers:
- **scratch** for running and reducing (temporary, 30-day purge);
- **project** for the reduced products every analysis reads (fast, permanent
  for the allocation's lifetime);
- **Granite** for the raw output as checksum-verified tar files (cold,
  permanent).

Every number in the paper is reproducible from the reduced products plus
scripts tracked in git. Any figure can be recomputed from raw output recalled
from Granite.

### 6.1 Layout: one address per run, the same on every tier

**Rule.** Everything is organised by step and then sub-step (nested since
2026-12-07, e.g. `steps/1_reference/1a_persistence/`; a step folder may hold a
`README.md` for work shared by its sub-steps, such as a joint submission
batch), and a run keeps the same relative path on every storage tier:

```
<tier root>/JFM_campaign/steps/<N>_<step>/<id>_<slug>/<kind>/<case>_<jobid>/
```

A run's folder name never changes; it only appears on different tiers as its
life goes on. Cleaning up a sub-step means removing one folder per tier. Runs
reused by later sub-steps stay where they were produced:
`tools/registry.py --find <case>` (or `find()` in Python) returns every
tier's path, and analysis scripts never hard-code a path.

**Home (git): the place to look up progress**
```
~/PARTIES/PARTIES/JFM_campaign/
├── README.md               front page: purpose, STATUS table, links
├── PLAN.md                 this plan
├── tools/                  everything shared (written in step 0)
│   ├── jfm_case.py  jfm_submit.py  jfm_health.py  jfm_reduce.py  jfm_archive.py
│   ├── registry.py  ledger.py       merged views of runs.csv / ledger.json; run lookup
│   ├── jfm_lib/                     readers, diagnostics D1–D9, jfm.mplstyle, jfmfig.py
│   ├── base_cut24/                  frozen reference decks
│   ├── job_template.sh
│   └── templates/                   SUBSTEP_README.md, REPORT.md
├── steps/<N>_<step>/<id>_<slug>/      one folder per sub-step, e.g. steps/2_standoff/2a_standoff_pilots/
│   ├── README.md           the sub-step plan as approved + a live "State" section
│   ├── REPORT.md           results report (template §6.3)
│   ├── runs.csv            the registry rows of this sub-step
│   ├── ledger.json         the numbers this sub-step contributes to the paper
│   ├── inputs/<case>/      decks as submitted
│   ├── scripts/            this sub-step's checks, analysis and plotting
│   ├── results/            JSON scores and check outputs
│   ├── figdata/            the exact data behind every figure (npz/csv)
│   └── figures/            rendered figures, PDF (vector) + PNG preview
└── article/                the paper (local LaTeX): main.tex, sections/, refs.bib,
                            figures/ (final assembled figures, step 9c)
```

**Scratch (temporary; purged 30 days after last access)**
```
/anvil/scratch/x-mjalabert/JFM_campaign/steps/<N>_<step>/<id>_<slug>/
├── stage/<case>_<UTC stamp>/   decks + binary as staged
├── runs/<case>_<jobid>/        raw output; deleted only with REDUCED_OK + ARCHIVED_OK + the user's OK
├── logs/<case>_<jobid>.out|.err
└── work/                       temporary: small.tar before transfer, recall checks, analysis scratch
```

**Project (permanent; read by every analysis)**
```
/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/
├── builds/build_jfm_v6/        frozen binary + source tarball + SHA256SUMS
└── steps/<N>_<step>/<id>_<slug>/reduced/<case>_<jobid>/   reduced product + REDUCED_OK + manifest
```

**Granite (permanent, cold; Globus collection "NCSA Granite" `a6444820-30dd-4cf0-bb6b-4b2acc0bf62d`)**
```
/nsf/access/bkhy/mjalabert/JFM_campaign/steps/<N>_<step>/<id>_<slug>/raw/<case>_<jobid>/
    <every file ≥ 100 MB, as it is>  small.tar  SHA256SUMS  MANIFEST.json
```
(Hybrid layout, approved in 0d on 2026-12-08: files ≥ 100 MB go as they are,
so one file can be recalled alone; files < 100 MB and symlinks go into one
`small.tar`. The runs average ~500 files per TB, far below the limit.)

The cut pair (cut24, cut32 and their strips) stays in its archived P1b folder
on project. Sub-step 0b writes its reduced products under
`steps/0_infrastructure/0b_reduction/reduced/` and registers them, which makes them ordinary
campaign members.

**Case naming:** `<group><value>_n<res>`, for example `H075_n24`,
`D030_n32`, `FT+1_n24`, `C16_n24`; controls take the suffix `_ctrl`. The
directory adds the job id, so a rerun never overwrites an earlier run (the
`ecco-scratch-jobscripts` rule: **no `rm -rf` in job scripts**).

**Registry columns** (`runs.csv`):
- case, group, jobid, status (staged / queued / running / done / reduced /
  archived / raw-deleted / failed);
- build sha, the parameters as JSON, the key nondimensional groups;
- T_END, SU estimated, SU used, wall time;
- scratch path, project path, sha256 of the reduced manifest;
- Granite path, the Globus task id, number of Granite objects (column `tar_parts`), archived bytes, the
  date of verification;
- the date of the health check, notes.

### 6.2 Shared tools (written in step 0, §7)

1. **`jfm_case.py`.** A parametrised case builder that merges `prepare.py` and
   `make_repair_pair.py`. Flags: `--d --gap --L --H --n-per-d --sc --ct-m
   --ustar --t-end --ngrains/--layout`. It writes `parties.inp`,
   `p_mobile.inp`, `case.json` (every nondimensional group from §2), the job
   script and the strip-control deck.
   **Regression test:** with default arguments it reproduces cut24's
   `parties.inp` key for key (apart from fields listed as allowed to
   differ).
2. **`jfm_submit.py`.** Stages a run, submits it with `sbatch`, writes the
   registry row, and refuses to resubmit a case whose earlier run has not
   reached `reduced`.
3. **`jfm_health.py`.** D9 on a running or finished run, from
   `ecco_profiles.csv` and `mobile.dat` only. Prints PASS/WARN/FAIL.
4. **`jfm_reduce.py`.** Writes the reduced product (§6.5) and verifies it.
   **Acceptance:** run on the archived cut24 and cut32, it must reproduce the
   published Figure 01, 02 and 05 numbers exactly. Those two runs become the
   first campaign members.
5. **`jfm_archive.py`.** Archives a finished run to Granite:
   (as built in 0d, hybrid layout: see §6.1 and the 0d REPORT)
   - `plan`: inventory, sha256 of every file (or the existing reference),
     `small.tar` (files < 100 MB + symlinks), `MANIFEST.json`, `SHA256SUMS`;
   - `submit`: one Globus task "ACCESS Anvil" → "NCSA Granite" per run, every
     object with `--external-checksum` (SHA256) and `--verify-checksum`;
     no `--sync-level` (with one, Granite records SHA1);
   - `verify`: destination SHA256 of every object = manifest, Granite listing
     = manifest, chosen objects recalled and re-hashed, source unchanged →
     `ARCHIVED_OK` in the reduced folder and the registry row `archived`.

   It never deletes run data. **Acceptance (0d):** the cut pair archived and
   recalled bit for bit.
6. **`jfm_lib/` + `analyze_<group>.py`.** Shared readers and diagnostics D1–D9
   (ported from `compare_repair_p2.py` and `plot_publication_curves.py`), and
   one script per group that draws the plots of §4 from reduced products
   only.

### 6.3 The sub-step protocol (one conversation per sub-step)

The user opens a conversation with, for example, *"let's move with sub-step
2a of PhaseChange-ECCO"*. Claude then follows these steps in order.

| Step | Action | Gate |
|---|---|---|
| P0 Boot | Read the memory card → the status table in `README.md` → the sub-step's entry in §7 → the REPORT.md of every sub-step listed as input. Check the queue, the allocation and storage (`mybalance`, `myquota`) | — |
| P1 Sub-step plan | Write `steps/<N>_<step>/<id>_<slug>/README.md` and present it: runs and their deck differences from the reference, SU and storage estimates, **declared criteria** (written before any result), the figures to produce (IDs from §4/§5), the ledger entries expected | **The user approves, or we adjust slightly** |
| P2 Generate | `jfm_case.py` decks and controls. For new physics, a 1-D gate and/or a smoke run on the debug partition | Gate/smoke pass |
| P3 Submit | `jfm_submit.py`; rows in `runs.csv`; status `running` in `README.md`. **Commit** the README and the inputs (a record of what was submitted) | **The user reviews the staged changes** (rule below) |
| P4 Monitor | `jfm_health.py` while the runs go. Stop and report on any FAIL | Health PASS |
| P5 Reduce + archive | `jfm_reduce.py` → project (≤ 7 days after a job ends); `jfm_archive.py` → Granite (≤ 14 days) | `REDUCED_OK`, `ARCHIVED_OK` |
| P6 Analyse | Scripts in `steps/<N>_<step>/<id>_<slug>/scripts/`, reading reduced products only. Write `figdata/` first, then render `figures/` with the JFM style. Write `ledger.json` | Declared criteria scored |
| P7 Report | `REPORT.md` from the template (below) | **The user reviews**; iterate |
| P8 Close | Status row → `done`. **Commit + push** (below). Propose deleting scratch for runs carrying both markers | **The user reviews the staged changes** before the commit and the push; **the user confirms the deletion** |

**Waiting for the queue.** A sub-step can last days. The README's **State**
section always says what has been submitted, which job ids, what remains,
and the next action. So the same conversation (or a new one: *"resume
sub-step 2a"*) can pick up from P0 + State.

**REPORT.md template.** Every report has these sections, in this order:
1. Goal and questions (from §4).
2. Runs (table: case, job, grid, SU used, health).
3. Method: the diagnostics used, with any deviation from §3.
4. Declared criteria and their scores.
5. Results: a table of numbers; each number carries its ledger key.
6. Figures: each with a draft JFM-style caption, the path of its figdata
   file and the script that made it.
7. Limits and caveats.
8. Decision and the consequences for later sub-steps.

**Figures.**
- Every figure is publication-ready on its own: vector PDF, the shared
  `jfm.mplstyle`, and lower-case panel labels "(a)", "(b)".
- Panels may be single figures or subplots, following JFM's author
  guidelines. Sub-step 0c checks the current guidelines (column width,
  minimum font size, line widths, colour, formats) and fixes the style.
- Multi-panel paper figures that combine sub-steps (for example Fig. 5) are
  re-rendered in step 9 from the `figdata/` files. No analysis is rerun.

**Numbers ledger.**
- Each sub-step writes `ledger.json` entries of the form `key: {value,
  uncertainty, unit, definition, figdata/script source, sub-step}`.
- The article quotes numbers only from the merged ledger. Step 10d checks
  every number in the `.tex` against it.

**Git.**
- Repository `~/PARTIES`, branch `PhaseChange-ECCO`, push to `public`
  (pushing to `origin` is disabled).
- Commit at P3 (plan + inputs) and P8 (scripts, REPORT.md, runs.csv,
  ledger.json, figdata, figures).
- **Review before every commit and push (user, 2026-12-09).** Right before
  any commit, Claude stages the paths and shows the user `git status`,
  `git diff --cached --stat` and a short note of what changed in each file
  (the full diff of any file on request), then waits for the user's OK. It
  does the same before every push (the commits to be pushed:
  `git log public/PhaseChange-ECCO..HEAD`). No commit or push without
  that OK, at P3, at P8 or anywhere else.
- Stage the sub-step's own paths explicitly. **Never** `git add -A`: the
  tree holds unrelated uncommitted work and local-only settings. Use
  `git add -f` for paths in `.git/info/exclude`.
- Size limits: figdata ≤ 20 MB and each figure file ≤ 5 MB. Anything larger
  stays on project, with a pointer file committed instead.
- Commit message `JFM <id>: <title>`, with no Claude attribution line (user, 2026-12-07).

**Parallel conversations** are allowed when they work on different
sub-steps. Each one writes only its own `steps/<N>_<step>/<id>_<slug>/` folder and its own
status row in `README.md`. The shared tools in `tools/` change only in step 0, or in
a sub-step whose approved plan says so.

### 6.4 Build and numerics rules

- **The build is frozen** for the whole campaign: `build_v6`, keys A4 +
  `sediment_cut_cell = 2`, `darcy_tau = 1e-4`, the Yang salt operator.
  - Any source change gets a new build tag.
  - Before production, it must pass a regression: a cut24 smoke to t* = 0.5,
    **bit-identical** to the archived cut24 when the new key is off.
  - A new key must also pass its own dev-style test.
- No `liquid_referenced_salinity` with a resolved grain (the Poisson stall).
- New thermodynamics (group F) always gets a 1-D Stefan gate.
- Profiles are written every 10 steps (unchanged). 3-D output every 0.1 at
  24/d while the grain falls. Long continuations (R1) use 0.25.

### 6.5 The reduced product (target ≈ 6–8 GB per 24/d run, 15–18 GB per 32/d run)

| Item | Content | Size (24/d) |
|---|---|---|
| Provenance | deck, `p_mobile.inp`, `case.json`, `plan.json`, job script, build sha, logs, `run.sha256` | < 10 MB |
| Time series | `ecco_profiles.csv`, `mobile.dat`, `dthistory.dat`, `timesteps.dat` | ≈ 35 MB |
| Ice-thickness maps | h_I(x, z) = Σ_y φ_i Δy at every 3-D output (float32) | ≈ 12 MB |
| Near-ice planes | S, T, c, v on the plane 0.25 d below the interface, at every output | ≈ 50 MB |
| Mid-planes | x = x_p and z = z_p planes, all fields, every 0.1 (for movies) | ≈ 0.6 GB |
| Grain-following crop | 4 × 10 × 4 d box (3 d below to 7 d above the grain), T, S, c, u, v, w, C_S, every 0.2 | ≈ 2.6 GB |
| 3-D snapshots | Full box, float32, at t = 0 and at grain depths 4, 8 and 16 d | ≈ 2.5 GB |
| Final `Resume.h5` | Only for runs we might extend. Every Resume file is also on Granite | 2 GB |

The solver writes no slices in-situ (`SLICE_OUTPUT` is not compiled into
build_v6), so the reduction extracts them from the 3-D files. A manifest JSON
lists every file with its sha256 and the raw files it came from.

### 6.6 Storage policy

**Volumes:**

| Item | Size |
|---|---|
| Raw output of the whole campaign | ≈ 35 TB |
| Cut pair, already archived on project | 1.7 TB |
| Granite allocation | **50 TB**: ≈ 13 TB margin for referee reruns and optional runs |
| Peak concurrent scratch use (runs waiting for P5) | ≈ 6–10 TB |
| Reduced products on project | ≈ 0.6 TB |

**User rule (2026-12-08): project space is no longer used for the JFM study.** From step 1
on, reduced products are written to scratch, `steps/<N>_<step>/<id>_<slug>/reduced/<case>_<jobid>/`,
next to the raw run, and go to Granite with it. Analysis finds them with `registry.find()` (`paths['reduced']`).
What step 0 already put on project (the frozen build, the 0b cut pair) stays where it is.

**User rule (2026-12-07):** once Granite is accessible, every run's raw
output is **copied** there in full, and its reduced product goes to project.
Raw data is deleted, on any tier, **only with the user's explicit approval**.
Until then, raw output stays on scratch (30-day purge). The cut pair is the
exception: it is already on project, moved into `steps/0_infrastructure/0b_reduction/raw/`.

**Rules:**
- **Every run's raw output goes to Granite in full.** That includes every
  Data, Particle and numbered Resume file. No thinning and no "golden"
  selection, because the archive is cheap: 1 credit per GB.
- A run leaves scratch only when it carries both `REDUCED_OK` (project) and
  `ARCHIVED_OK` (Granite, checksum-verified), and only with the user's
  confirmation (P8).
- Strip controls are archived as well. They are tiny.
- The cut pair goes first, from its project-space copy. This is the
  `jfm_archive.py` acceptance test. After it is verified, the user decides
  whether to remove the raw cut-pair files from project; that frees ≈ 1.7 TB.
  `analysis/`, `build_v6/` and the reduced products stay.
- The v0.1 proposals to thin the cut pair or delete its Resume files are
  withdrawn. Other projects' data (`simulations/2D`, JCP) is not touched.
- At publication, consider exchanging credits for OSN (S3 that can be made
  public, 3,000 credits/TB) to host the reduced products for the
  data-availability statement.

### 6.7 Granite: facts and constraints

| Topic | What applies |
|---|---|
| Access | Globus only: collection **"NCSA Granite"** (`a6444820-30dd-4cf0-bb6b-4b2acc0bf62d`), allocation path `/nsf/access/bkhy/mjalabert/`. No login node, no shell, no mount, no SSH key. S3 is available on request and behaves like AWS Deep Glacier |
| Identity | An **NCSA account** (Kerberos), separate from ACCESS, plus **NCSA Duo** |
| Transfer from Anvil | Globus CLI `/usr/local/bin/globus` (3.41) on the Anvil login nodes, source collection "ACCESS Anvil". The user runs `globus login --no-local-server` once (and any `globus session consent` it asks for); Claude never handles the tokens |
| File count | Enforced limit of 10,000 files per TB according to NCSA's quota page (another page says 25,000). Raw runs are ~500 files per TB; with `small.tar` ~300 objects per TB |
| File size | Average ≥ 100 MB required. Bundle **before** the transfer: nothing can be bundled on Granite |
| Recall | From tape: slow, with no published delay. Not for routine analysis |
| Jobs | Not reachable from inside a Slurm job. Archiving runs on a login node or in a background session |
| Durability | Two tape copies, encrypted, never purged; NCSA calls it "not backed up" |

### 6.8 Granite set-up status (one-time, done by the user)

| Step | Status |
|---|---|
| 1. Exchange 50 TB (50,000 credits) | Done (approved 2026-12-07) |
| 2. NCSA account. Wait for the approval email first: the account may be created from the allocation. Otherwise use the Granite join link https://identity.ncsa.illinois.edu/join/ETGX7ICQAX or write to help@ncsa.illinois.edu | Done 2026-12-08 (project `bkhy`) |
| 3. Password at identity.ncsa.illinois.edu; NCSA Duo via "Manage DUO" (the Duo Mobile app) | Done 2026-12-08 |
| 4. Globus web: link the NCSA identity; open "NCSA Granite" and "ACCESS Anvil" once | Done 2026-12-08 |
| 5. On Anvil: `globus login --no-local-server` + `globus session consent` (data_access, both collections) | Done 2026-12-08 |
| 6. Claude: `jfm_archive.py` + the cut-pair acceptance test | Sub-step 0d |

### 6.9 Approval points (summary)

The user decides on:
1. this plan;
2. each sub-step plan before anything is generated or submitted (P1), and its report (P7);
3. each scratch-deletion batch (P8; runs must carry `REDUCED_OK` +
   `ARCHIVED_OK`);
4. the order of the sub-steps, and any reprioritisation after a decision point;
5. removing the raw cut-pair files from project after their Granite copy is
   verified.

Claude does the rest and records it.

---

## 7. Steps and sub-steps

Each sub-step is **one conversation** (§6.3). The run IDs, plots and SU
refer to §4. The criteria are only sketched here; each sub-step declares them
in full at P1. The figure IDs are the plots of §4 (e.g. H-b) and the paper
figures of §5 (e.g. Fig. 7).

### Step 0: infrastructure (≈ 50 SU)

| Sub-step | Content | Inputs | Deliverables | Acceptance |
|---|---|---|---|---|
| **0a** Case builder and the frozen build | Freeze `build_v6` → `build_jfm_v6` (sha256). Write `jfm_case.py`, `jfm_submit.py`, `jfm_health.py`, `registry.py` and the job template (job-id-unique directory, no `rm -rf`). One debug smoke run | cut24 deck | `tools/`; the smoke run's report | The default arguments reproduce cut24's `parties.inp`; the smoke run is bit-identical to cut24 at t* = 0.5 |
| **0b** Reduction | `jfm_reduce.py` (§6.5); reduced products of cut24, cut32 and the strips → project | 0a | Reduced products; a REPORT comparing them with the publication numbers | Figure 01/02/05 numbers reproduced exactly |
| **0c** Analysis library, JFM style, ledger | `jfm_lib` (D1–D9, porting `compare_repair_p2.py` and `plot_publication_curves.py`), D3 footprint, D8 shell flux. Read JFM's author guidelines and write `jfm.mplstyle`, `jfmfig.py`, `ledger.py` and the templates. Render the reference figures | 0b | First ledger (reference numbers). Candidate figures: R0 drag-down with the 24/32 inset (Fig. 4), excess ice loss (Fig. 6 panel), first footprint map (Fig. 2 panel) | The reference numbers match §0.1; the style follows the guidelines |
| **0d** Granite archive | `jfm_archive.py`; archive the cut pair; recall one part and verify it. Then the user decides whether to remove the raw cut-pair files from project | 0b; Granite set-up §6.8 steps 1–5 | Archive report | Checksums verified end to end. **Must be done before the first run's scratch files are ≥ 14 days old** |
| **0e** Article skeleton and Methods | `article/` with JFM's LaTeX class, `main.tex`, section files, `refs.bib`. Draft §2 (formulation), §3 (numerical method: IBM, phase field, Yang salt, **cut cells**), Appendix A (cut-cell validation, dev6/dev7) and the set-up table, from the P1b record and the presentation | 0c (style) | `.tex` that compiles; Methods and Appendix A drafts | Compiles; every number comes from the ledger |

### Step 1: reference and mechanism (group R, ≈ 29k SU)

| Sub-step | Runs | SU | Deliverables | Questions / criteria sketch |
|---|---|---|---|---|
| **1a** Persistence | R1: cut24 continued to t* = 30 | 6.0k | R-a, R-d; Fig. 6 (long panel), Fig. 10 (part) | Does the excess ice loss saturate, decay or keep growing after the grain lands? Restratification timescale |
| **1b** Mechanism twins | R4 (melting off) + R5 (passive scalars), with their strips | 4.6k | R-b; Fig. 6 (mechanism panel), Fig. 3 (passive twin) | What share of drag-down and of the extra ice loss needs active melting, and what needs buoyancy? |
| **1c** Credibility | R2 (half dt), R3 (32/d with the 24/d Cn), R6 (H = 30 d) | 18.4k | R-c; Appendix B table | Timestep, grid, band-width and bottom-wall errors stay below the declared screens |

**Decision point after 1b:** re-weigh Q1 against Q2 (§1.2) and the group
priorities (§9).

### Step 2: standoff distance (group H, ≈ 21k SU)

| Sub-step | Runs | SU | Deliverables | Questions / criteria sketch |
|---|---|---|---|---|
| **2a** Pilots | H025 (with the initial-overlap gate), H300 | 4.1k (used 6.1k) | First H-a, H-c | Is the gap effect strong enough to justify the full sweep? (**go/no-go** for 2b) — **done 2026-12-10: GO**; H025/R0 ice loss 1.10, H300/R0 0.04–0.06, M₄ ×0.27 |
| **2b** Sweep | H075, H150, H200 (H600 dropped after 2a) | ≈ 7.1k (builder, D16 rule; used 10.8k) | H-a … H-f; Figs. 7, 8 | Shape of the collapse of excess ice loss and drag-down against g/δ_S (2a: not one power law; slope ≈ −0.3 near the ice, ≈ −1.5 on average to 3 d); core and ring, not r₅₀ (ill-conditioned when the extra loss is small) — **done 2026-12-11:** monotonic, E_H ≈ 1.6 exp(−g/0.83 d), g₅₀ = 0.99 d (0.31 δ_S), power law rejected |
| **2c** Fine-grid check | H025_n32 | 10.7k | Credibility inset for Fig. 8 | Score the ratio H025/R0 at 32/d against the same ratio at 24/d (32/d decks run at dt/2, so a direct 24/32 comparison mixes dt and grid errors). 2a found H025/R0 ≈ 1.10, about the size of those errors — **skipped (user, 2026-12-11):** 2b shows the near-ice end flattening and ℓ, g₅₀ are set by the 0.75–3 d points; grid error covered by 1c R3 |

### Step 3: concentration (group C, ≈ 16k SU)

| Sub-step | Runs | SU | Deliverables | Questions / criteria sketch |
|---|---|---|---|---|
| **3a** Dense | C04, C06 | 1.9k | First C-a, C-b | Hindered settling; is drag-down per grain sub-linear? |
| **3b** Dilute | C12, C16 | 14.4k | C-a … C-d; Fig. 9; box-size row of Appendix B | Dilute-limit slope of E against n_A; C16 against C08 (box size) |

### Step 4: grain size (group D, ≈ 26.5k SU, +12k optional)

| Sub-step | Runs | SU | Deliverables | Questions / criteria sketch |
|---|---|---|---|---|
| **4a** Medium sizes | D015, D030, with their strips | 6.8k | D-a, D-c (partial) | Drag-down and ice loss against Ri_L across 0.15–0.3 mm |
| **4b** Small grain | D010 (box 36 d tall), with its strip | 9.0k | D-a … D-d | The buoyancy-limited branch (Ri_L = 3.3) |
| **4c** Large-grain resolution | D030_n32 (+ D050_n32 if approved) | 10.7k (+12k) | D-e; credibility at high Pe_S | Do 24/d and 32/d agree at Pe_S = 104? |

### Step 5: ocean forcing (group F, ≈ 13k SU)

| Sub-step | Runs | SU | Deliverables | Questions / criteria sketch |
|---|---|---|---|---|
| **5a** Layer thickness | FU025 (box 36 d tall), FU100, with their strips | 6.0k | F-c; points for the Q1 collapse | Does δ_T or δ_S set the footprint? |
| **5b** Thermal driving | 1-D Stefan gates, then FT-1, FT+1, FT+2, with their strips | 6.9k | F-a; points for the Q1 collapse | Excess melt rate against the thermal driving |

### Step 6: Schmidt number (group S, ≈ 15k SU, +10.7k optional)

| Sub-step | Runs | SU | Deliverables | Questions / criteria sketch |
|---|---|---|---|---|
| **6a** Sc at 24/d | S035, S140 | 4.6k | S-a, S-c | Is there a plateau in drag-down and ice loss? |
| **6b** Sc at 32/d | S140_n32 (+ S280_n32 if approved) | 10.7k (+10.7k) | S-b with D-e; Fig. 11 | Sh ∝ Pe_S^{1/3}; is extrapolation to Sc ≈ 1800 justified? |

### Step 7: 32/d confirmations at the ends of the sweeps (≈ 24k SU)

| Sub-step | Runs | SU | Deliverables |
|---|---|---|---|
| **7a** | C04_n32 | 2.6k | Appendix B rows |
| **7b** | FU100_n32, FT+2_n32 | 21.4k | Appendix B rows; error bars for the Fig. 5 and Fig. 12 points |

### Step 8: several grains (group M, stretch, ≈ 23k SU)

| Sub-step | Runs | SU | Deliverables |
|---|---|---|---|
| **8a** Tandem | M2V2, M2V4 (collision-model smoke run first) | 4.6k | M-b |
| **8b** Random sheet | M4R, M4S | 18.4k | M-a; Fig. 9 panel |

### Step 9: synthesis (no simulations)

| Sub-step | Content | Deliverables |
|---|---|---|
| **9a** Q1 collapse | Drag-down against Ri_L from groups D, F, S (+ H); fits for both branches; comparison with the literature | Fig. 5; ledger of the fit constants |
| **9b** Melt enhancement and upscaling | Standoff law + concentration slope + forcing → melt enhancement against debris concentration, in m/yr | Figs. 8 (final), 12 |
| **9c** Paper figure assembly | Re-render every paper figure (Figs. 1–12, Appendix) from `figdata/` into `article/figures/`; freeze the ledger | The final figure set; `ledger_final.json` |

### Step 10: article

| Sub-step | Content |
|---|---|
| **10a** | Introduction and literature review (`refs.bib`: ice–ocean boundary layers, the three-equation model, particles in stratified fluids, drift volume, sediment-laden ice) |
| **10b** | Results sections, from the reports of steps 1–9 |
| **10c** | Discussion, geophysical implications, limits (§1.3), conclusions, abstract |
| **10d** | Consistency check: every number in the `.tex` against the ledger, every figure against its figdata. Data-availability statement (OSN if public hosting is chosen), cover letter, submission package |

### Budget

| Steps | SU | Cumulative |
|---|---|---|
| 0 | ≈ 0.05k | 0.05k |
| 1 | 29.0k | 29k |
| 2–6 | 92.0k | 121k |
| 7–8 | 47.0k | 168k |
| Contingency, 25% | ≈ 42k | **≈ 210k** |
| Optional (D050_n32, S280_n32, continuing cut32 to t* = 30) | ≈ 51k | ≈ 260k |
| **Reserve for referee requests** | ≥ 100k | |

**Order and dependencies:**
- Step 0 comes first. 0d can run in parallel once Granite is ready, but must
  finish before the first scratch deletion. 0e can run in parallel with step 1.
- Steps 2–6 can run in any order after 1b. The proposed order is R > H > C >
  D > S > F > M.
- Step 9 needs the groups it combines; step 10 needs 9c, except for 10a,
  which can start any time.

---

## 8. Status

The status table lives in [`README.md`](README.md), the campaign's front
page. Each sub-step edits only its own row there.

---

## 9. Open decisions for the review

1. **Headline.** Drag-down (Q1) and melt enhancement (Q2) as co-equal
   headlines, or Q2 first?
2. **Group priority** if we trim: proposed order R > H > C > D > S > F > M.
3. **The grain-size range.** Is 0.1–0.3 mm (+0.5 mm optional at 32/d) right?
   0.1 mm needs a 36 d tall box (≈ 9k SU).
4. **Thermal driving values** for FT: −1, +1, +2 °C?
5. **End-of-run rule** D16 for everything, with only R1 going long. Or should
   every group get a short "after passage" tail to measure the persistence of
   melt enhancement?
6. **Storage: settled (v0.2).** Granite, 50 TB, exchange submitted
   2026-12-06. Anvil's 30-day scratch purge is confirmed, and the
   reduce/archive deadlines (7 and 14 days) are set by it. Still open: remove
   the raw cut-pair files from project once their Granite copy is verified?
7. **Group M** (several grains): in this paper, or a follow-up?

---

## 10. Memory card

Saved as the memory `jfm-campaign-workflow` (updated 2026-12-07). Its
content mirrors §6.1 and §6.3. Keep the two in step when either changes.
