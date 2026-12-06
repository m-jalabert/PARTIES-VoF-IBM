# B.3 P1b — released fine-sand grain beneath an Antarctic ice-shelf base

**Study status (2026-10-26):** dev4 (358 SU) validates the repair (§8.14).
- **Non-invasive:** with the keys off it is bit-identical to build_v3 and the
  Stage-A gate.
- **Fixed:** startup salt drop, interior tracer plug, bulge, advected wake ice and
  early creep (A4: capacity + seal + tracer zero + no ice advection +
  τ = 10⁻⁴).
- **Remaining:** about 0.05 grain volumes of rim tracer captured as cells cross
  r = R, and a slow salinity-plug exchange.
- **Salt drift (corrected the same afternoon):** the leftover drift is Yang
  convection across the undamped ice band, driven by the grain's early flow
  (93–95% by an exact discrete budget). It is not intrinsic band drift, and the
  support contributes nothing (§8.14).
- **Strip controls 21682448/21682449 completed:** bit-identical to the October
  strips (the strip is quiescent, so the repair keys are inert).
- **dev5 21682352 (evening):** the rim capture and plug exchange shrink only
  to 0.85× and 0.81× at 32/d, against the declared ≤ 0.75×. **repair32 is held**
  and the interior treatment is revisited. Band convection (0.47×) and settling
  (0.88%) pass.
- **Repaired 24/d run 21682447 to t = 8.3:** meltwater below 4 d is 0.91–0.96
  grain volumes (October: 1.14 fluid / 1.23 all cells). Below 12 d it is
  0.023–0.067 (October: 0.12 / 0.21). The range is the rim tracer riding with
  the grain. Settling is unchanged.
- **repair32 21695024 completed 2026-10-27 (8,888 SU). The declared 24/32 screen
  fails** at 8 d (fluid 7.2%) and on deep salt and tracer fluxes. The cause is
  exactly the rim capture's resolution dependence: the support differs by
  0.020 grain volumes, while wake plus rim agree to about 2%. Settling (0.43%)
  and 2–6 d pass.
- **Fix in progress (2026-10-27).** An offline prototype chose S6: exact cut
  cells at r = R, the open-face flux F = u_f − (1 − A)U·n, small-cell merging,
  and the blocking applied per stage as exact swept volumes. Retention drops
  50–100× and fluid transport converges at first order. build_v5 failed its
  smoke run (2026-10-28): the tracer CG diverged while every other field
  stayed bit-identical. build_v5b adds:
  - a predicted stage path;
  - faces closed for the whole step;
  - a per-stage tracer-velocity projection that absorbs the non-rigid IBM
    interior flow (about 1% of U);
  - Jacobi PCG and two-hop merging.

  Smoke 2 (21740327) passed every declared check on 2026-10-29. The tracer is
  passive bit for bit, a uniform tracer stays uniform to 5 × 10⁻⁷, closed
  cells hold nothing, and content is conserved. The full round was cancelled
  before it started, because the tracer's cut-face diffusion also carried the
  C_L weight (the grain counted twice; mean weight 0.70). build_v5c fixes it.
  Smoke 3 (21755845) passed on 2026-10-30, and the full round is queued as
  21782733 and 21782734 (§8.14). build_v6 extends the cut cells to the Yang salt.
  Its dev7 smoke (21783002) passed: in a no-ice twin S + c stays 1 to
  1.2 × 10⁻⁶.
- **dev6 and dev7 full rounds (2026-10-30) pass every declared criterion.**
  - **Tracer.** It is passive bit for bit and retains ≤ 2.5 × 10⁻¹¹ grain
    volumes. 24/32 transport below 2 d agrees to 0.81% (build_v4: 2.62%).
  - **Salt.** In the twin S + c = 1 holds to 1.2 × 10⁻⁶ through t = 2. The
    regressions are bit-identical, and settling is unchanged to 2 × 10⁻⁴.

  The cut-cell 24/32 pair was submitted on 2026-10-30 (user decision): cut24
  21795499, cut32 21795500, strips 21795501 and 21795502 (§8.14).
- **Cut-cell pair result (2026-11-01).** The declared screen fails on fluxes
  only.
  - **Passes.** Settling 0.43%; meltwater penetration at 2–8 d ≤ 1.5% (October
    up to 7.2%).
  - **Fails.** Fluxes 8.1% (October 173%). The miss is confined to the salt and
    tracer boundary layer on the grain's trailing side, at grain depths 8–12 d.
    The wake fluxes converge to ≤ 2.6%.
  - **Standing numbers.** Peak meltwater below 4/8/12 d is 0.97/0.21/0.017
    grain volumes. The October transport numbers stay retired.
  - **Accepted by the user (2026-11-03).** The near-grain flux limitation is
    recorded: quote 32/d for near-grain flux profiles. Movies and figures are
    in `P1b_shelf/media/cut_pair_24_32/`. The study waits for new allocation
    (10,136 SU left).

**Study status (2026-10-25, historical):** a read-only re-analysis traces the open failures
to the resolved grain (§8.14). The interior starts with 0.29 grain volumes of
ambient tracer, and the all-cell penetration metric counts it. That is 21% of the
"1.26 grain volumes below 4 d" and about 80% of the failed 12-d refinement
difference. The Yang capacity reads the grain as part ice (startup drop, rim
drift, overshoot). Early ice creep is real at τ = 10⁻³, and the advected ice band
follows the grain (bulge, wake ice). The flag-gated repair build_v4 and the
dev4a/dev4b tests (**21653983/21653656**) are submitted. Transport numbers below
are superseded until the repaired pair is rerun. Report:
[RESULTS_DIAG_20261025.md](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_DIAG_20261025.md).

**Study status (2026-10-06, historical):** repaired-Yang P2 **21093999 completed** to
t = 8.3 for **8,748.62 SU**. Same-operator settling refinement passes (0.40%);
deep tracer penetration still fails (15.37% below 12 d versus a 5% target).
Deep tracer/salinity fluxes, salt drift/overshoot and wake ice remain open.
New early samples also fail the 1% ice-rigidity criterion in both runs.
The interface bulge shrinks from 19.4 to 15.1 µm under combined refinement.
Initial sediment masking predicts almost all of the startup salt-capacity jump;
later drift still needs investigation. Queue empty; balance **35,570.3 SU**,
no outstanding cap. Larger production and bottom continuation remain deferred.
See §8.13 and the
[Yang P2 report](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_YANG_P2_20261006.md).

**Study status (2026-10-05, historical):** repaired-Yang continuation **21061279 completed**
and analyzed (§8.12,
[Yang report](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_YANG_20261005.md)).
Net melting is now positive (+0.458 d³), but weighted salt drift (0.0169%),
local salinity overshoot (3.93%) and wake ice remain open. Bounded repaired-Yang
P2 **21093999** (t = 8.3) is pending on Priority; its matched strip control
**21093997 completed**. Outstanding cap **11,520 SU**. Balance
**44,319.0 SU**, **32,799.0 SU** after that cap.
The earlier default P2 deep-transport screen still fails; larger production is conditional.

**Study status (2026-10-04, historical):** twins and P2 analyzed (§8.11,
[follow-up report](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_FOLLOWUP_20261004.md)).
Settling screening passes (0.40%), deep tracer transport fails the 5% target
(15% penetration; 23–37% deep scalar-flux differences). P2 stopped at t = 9.777,
before its t = 12 target. Repaired-Yang continuation **21061279** is the only
queued job; it resumes the existing checkpoint, capped at **4,800 SU**.
Balance: **48,591.7 SU**, or **43,791.7 SU** after reserving that cap.

**Status (2026-10-01):** **production segment complete and analysed (§8.7,
[RESULTS_20977443.md](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_20977443.md)).**

**Status (2026-09-30, 21:50):** all three production jobs are running and healthy. The grain is at
terminal settling and carries about one grain volume of meltwater down (§8.6).

**Status (2026-09-30, 16:50):** all three production jobs are running and healthy (§8.5).
The earlier status follows.

**Status (2026-09-30, 11:30):**
- The first P1b (**20973340**, Yang operator) **failed at t = 0.738**: the Yang salt field
  blew up at the moving grain (§8.4).
- P1b was resubmitted with the **default operator** as **20977443**, with a matched control
  **20977444**.
- The Yang control **20973341** keeps running as an operator-comparison reference.

This file is the controlling
record for P1b. The roadmap
[§B.3](YANG_ECCO_IMPLEMENTATION_ROADMAP.md#b3-full-ecco-production-inputs--scenario-design-and-two-precursors)
summarizes it and links here.

Inputs, generator and analysis scripts:
[`StageB3_scenarios/P1b_shelf/`](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/).
Output: `/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/`.

---

## 1. Why P1 was redesigned

The first P1 ([P1a, job 20906327](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1a_feasibility/RESULTS_20906327.md))
waited for a locked 1 mm grain to melt out under 0 °C water at p = 0. It showed
slight net freezing, no release and a failed relative rigidity check. The
2026-09-28 investigation found three separate problems.

1. **The freezing was a diffuse-interface artifact, not the physics of those
   inputs.** The exact binary-Stefan solution for P1a's inputs *melts*
   (λ = 0.0112, interface θ = 0.046, s = 0.954). A 1-D enthalpy model of the finite
   column, cold top included, keeps melting (0.37 d lost by t = 2×10⁴). P1a ran with
   `liquid_referenced_salinity = 0`: the liquidus then reads the volume-averaged
   salinity `F·s`, about half the liquid value at mid-band. The resulting temperature
   error is roughly 0.5 × `liquidus_slope`. That is 0.007 for Yang and B.2
   (slope 0.014) but 0.5 for P1a (slope 1.01). The band pinned at θ ≈ 0.44 instead
   of 0.05, above the θ = 0.2 threshold beyond which the thin cold ice removes more
   heat than the water supplies. The `F∇s` operator also drove `s/F` up to 3.2 on the
   ice side of the band. The negative tracer came from the resulting spurious freezing.
2. **Waiting for melt-out is unaffordable for any realistic polar forcing.** A front
   rise of 0.709 d is needed for the shell trigger. At d = 1 mm this takes
   3–6×10⁴ code units (0.5–1 h physical), about 0.5–1×10⁶ SU at P1a's timestep.
   The explicit Cahn–Hilliard term caps the timestep near 0.021 on this grid
   (Yang production ran at 96% of the same limit), which gives only a 10× saving.
   The grain then falls through the box in about 0.8 code units.
3. **Release timing is not a deliverable anyway.** B.2 showed escape timing is
   ill-conditioned and does not converge in dt.

The rigidity "failure" was a ratio of two negligible speeds in a still box
(domain maximum 2 µm/s).

**Consequence.** Release becomes the **initial condition**, as B.3.1 already
allowed (`F_release = -1`). P1b studies what happens after the grain leaves the ice:
- settling through the meltwater sublayer;
- meltwater carried down by the grain;
- wake mixing;
- the interplay with continued melting (melting stays ON, by user decision).

## 2. Physical case (user decisions 2026-09-28)

**Antarctic ice-shelf base, fine sand, melting ON.**

| Quantity | Value | Source / note |
|---|---|---|
| Sea pressure | 700 dbar | warm-cavity shelf base; fixed-pressure EOS |
| Mixed layer beneath the ice | CT = 0.0 °C, SA = 34.85 g/kg | deep water diluted by meltwater, 2.4 K above freezing |
| Friction velocity u* | 0.5 cm/s | currents ≈ 0.1 m/s; sets sublayer thickness and melt rate |
| Transfer coefficients | Γ_T = 0.011, Γ_S = 3.1×10⁻⁴ | Jenkins, Nicholls & Corr (2010) |
| Grain | quartz, d = 0.2 mm, 2650 kg/m³ | fine sand, the dominant released fraction |
| Ice | fresh glacial ice, isothermal at the interface temperature, flat | basal gradient ≈ 0.06 K/mm, so 0.02 K across the block |

**Three-equation interface state:**

| Quantity | Value |
|---|---|
| Interface salinity / temperature | S_b = 21.30 g/kg, T_b = −1.670 °C |
| Meltwater fraction at the ice | 39% |
| Melt rate | 35.0 m/yr (Pine Island main shelf observes 10–30 m/yr) |
| δ_T = κ/(u*Γ_T) | 2.55 mm = 12.7 d |
| δ_S = D/(u*Γ_S) | 0.645 mm = 3.2 d |

The interface salinity depends only on the water temperature and the Γ ratio; u*
sets the thicknesses and the melt rate. Keitzl et al. (2016) argue the
three-equation form overestimates interface salinity by up to 40%, so a fresher
variant is a natural follow-up.

**Initial profile below the ice** (z = distance below the interface; ρ relative
to the mixed layer at 700 dbar):

| z | CT (°C) | SA (g/kg) | meltwater fraction | ρ − ρ_M (kg/m³) |
|---|---|---|---|---|
| 0 | −1.670 | 21.30 | 0.389 | −10.750 |
| 0.5 d | −1.605 | 23.39 | 0.329 | −9.079 |
| 1 d | −1.539 | 25.40 | 0.271 | −7.471 |
| 2 d | −1.409 | 28.93 | 0.170 | −4.649 |
| 4 d | −1.158 | 33.22 | 0.047 | −1.225 |
| 6 d | −0.926 | 34.58 | 0.008 | −0.150 |
| 10 d | −0.542 | 34.85 | 0 | +0.037 |
| 20 d | −0.082 | 34.85 | 0 | +0.006 |

Salt controls the density: the layer is light down to about 7 d. Below it sits a
thin cold, salty zone slightly heavier than ambient (+0.04 kg/m³ near 9 d),
because the heat sublayer is 4× thicker than the salt one. This is a real
double-diffusive feature; it evolves over about 40 s, against a 0.82 s window.
The interface water lies near its density maximum at 700 dbar, so the thermal
expansion coefficient varies about 100× across the layer. A linear EOS cannot
represent that.

**Grain physics:**

| Quantity | Value |
|---|---|
| Ga / Re_p (Schiller–Naumann) | 6.17 / 1.73 |
| Settling speed w_s | 15.6 mm/s |
| Froude number w_s/(N d) at the steepest gradient | 6.2 |
| Layer density jump vs grain excess density | 0.66% |
| Crossing the light layer | ≈ 3 code units |

Expect a modest effect of the layer on the grain. The main signal is the reverse:
meltwater carried down by the grain, and its wake.

## 3. Model setup

**Scaling** (B.3.2 haline form, length = d):

| Quantity | Value |
|---|---|
| θ | (T − T_b)/(T_M − T_b), ΔT = 1.670 K |
| s | SA/34.85 |
| U_ref / t_ref | 7.30 mm/s / 27.4 ms |
| Re / Pe_T / Pe_S (Sc = 70) | 0.812 / 10.43 / 56.81 |
| St | 0.01999 |
| G* | 36.78 |
| ρ_s | 2.5699 |

**EOS:** `EOS_NONLINEAR` q = 2, refitted at 700 dbar over SA 10–36, CT −2.2…+0.4:
- density-maximum locus pinned to GSW, curvature fitted to dρ/dCT, then haline
  slope and constant;
- liquid-state errors: density ≤ 0.044 kg/m³ (0.16% of the haline scale),
  dρ/dCT ≤ 0.0021 kg m⁻³ K⁻¹;
- coefficients: `eos_betaT = 7.0319e-4`, `eos_Tmd0 = 2.54472`,
  `eos_Tmd_slope = −4.75943`, `eos_betaS = 1`;
- `richardson = {0,0,0}`.

**Liquidus:** secant through (S_b, T_b) and (S_M, T_f(S_M)) at 700 dbar:
- `T_melt = 0.727676`, `liquidus_slope = 1.190446`;
- θ_L(s_b) = 0 exactly;
- error ≤ 0.028 K over 10–35 g/kg.

**Diffuse band — melting ON:**
- **Yang finite-interface salt operator** (`yang_salt_transport = 1`,
  `liquid_referenced_salinity = 0`), decided 2026-09-30 after two gate rounds (§8.2).
- The salt field is the liquid salinity S. It evolves with the flux (F+δ)∇S plus the
  meltwater-dilution term −S·ṁ/(F+δ), and its conserved quantity is ∫(F+δ)S.
- Init 37 writes S unmasked, also inside the ice, so the band starts in equilibrium:
  S = s_i at θ = 0 on the liquidus.
- The tracer keeps the volume-averaged convention.

**Numerics:**
- band: Cn = 0.03125, `melt_band_eps` = 0.0625, Pe_CH = 28.8, `darcy_tau` = 1e-3
  with the hard threshold (B.2-validated);
- timestep: `max_dt` = 0.005, CFL 0.3, `default_dt` = 5e-4. Limits:

  | Limit | Value |
  |---|---|
  | Cahn–Hilliard explicit | 0.021 |
  | Melt relaxation time | 0.082 |
  | CFL at w_s | ≈ 0.0058 |

**Ice block:**
- VOF init 28, interface at y = 20, ice from y = 20 to 22 (2 d);
- θ = 0 (interface temperature) throughout;
- salinity and tracer zero inside the ice;
- top boundary insulated for all scalars.

**Meltwater layer** (new Conc init types, ζ = max(y_int − y, 0)):

```
T (36):      θ = erf(ζ/ℓ_T)                              ℓ_T = 2δ_T/√π = 14.361 d
S (37):      s = F·[s_i + (1 − s_i)·erf(ζ/ℓ_S)]           ℓ_S = 2δ_S/√π = 3.640 d, s_i = 0.611264
tracer (38): c = F·(1 − s_i)·[1 − erf(ζ/ℓ_S)]             meltwater fraction w.r.t. the mixed layer
```

- ℓ = 2δ/√π makes the wall gradient equal to the three-equation flux.
- Salt and tracer share a diffusivity, so c = 1 − s holds in the liquid for all time,
  and the melt source adds meltwater with c = 1, s = 0.
- δ_S uses the physical salt diffusivity; Sc = 70 broadens the layer by only about
  5% over the window.

**Grain:**
- centre (4, 19.15, 4), radius 0.5, starting at rest;
- top 0.35 d below the ice interface, clear of the tanh band (1 − F = 4×10⁻⁴ there);
- `F_release = -1`;
- starts in water that is about 30% meltwater.

**Box:**
- 8 × 22 × 8 d at 24 cells/d, giving 192 × 528 × 192 = 19.46 M cells;
- periodic in x and z;
- no-slip, insulated bottom;
- the lateral period corresponds to one grain per 8 × 8 d, about 0.8% by volume for a
  one-grain-thick debris sheet (dispersed basal debris ice is 1–10% by mass).

**Duration and output:**
- T_END = 30 (0.82 s physical): the grain lands around t ≈ 9, and the displaced
  layer then restratifies (buoyancy period ≈ 18 code units);
- fields every 0.1 (301 frames, about 6.7 GB each, about 2 TB total); profiles every
  10 steps.

**Ice-only control:** the same deck without the grain, fields every 0.5.
P1b − control isolates the grain's effect (roadmap B.3.5: attribution needs a
matched background).

## 4. Code change (additive, no solver change)

`src/IO/Initial_Conditions.c` gains `Conc_init_ice_sublayer()`. `Cart3d.c`
dispatches Conc init types **36/37/38** to it.

New `[conc]` keys `sublayer_ell_T`, `sublayer_ell_S` and `sublayer_s_interface`
are registered in `default.inp` with inert defaults, and appended to `Parameters`.
The new init types reject a non-positive ℓ or a non-positive `cbd5`. Existing init
types and decks are untouched, per the B.1.0 contract (additive init cases,
appended fields).

The build is isolated at `P1b_shelf/build/`, made by `build_validation.py
--configuration sediment` with the header identical to
`B2_closure/Boundary.validation.h`.

## 5. Pre-flight: 1-D kernel gate and smoke test

**Gate.** It tests the band's melt/liquidus/salt kernel in P1b's regime
(liquidus slope 1.19, Le = 5.44, St = 0.02), which no earlier gate reached.

Setup:
- a quiescent strip, 4 × 20 d × 4 cells;
- ice above y = 10 at θ = 0, s = 0; water θ = 1, s = 1;
- buoyancy off, same band and timestep as P1b.

Exact binary-Stefan reference: **λ = 0.019382**, interface s = 0.92215 and
θ = −0.37010.

Four variants:
- `G1_sliq1_n24`: the P1b setting;
- `G0_sliq0_n24`: P1a's default band;
- `G1_sliq1_n24_halfdt`;
- `G1_sliq1_n32`: P2 resolution.

Criteria (declared in `analyze_gate.py` before any result):

| Criterion | Requirement |
|---|---|
| C1 | \|λ_fit/λ − 1\| ≤ 5% |
| C2 | no net freezing at any profile time |
| C3 | interface θ and s/F within 0.05 of exact |
| C4 | enthalpy ≤ 10⁻³ of the latent heat spent; salt ≤ 10⁻⁸; tracer − melt ≤ 10⁻³ |
| C5 | n32 within 3% and half-dt within 1% of n24 |

**P1b is submitted only if a band variant passes C1–C4.**

**Smoke test.** The full production deck to t = 0.2 checks:
- the initial profiles against the formulas;
- ice and grain geometry;
- first-step melt direction;
- grain acceleration toward w_s;
- measured cost per step.

## 6. What P1b measures, and its acceptance

**Measures:**
- grain velocity against height through and below the sublayer;
- meltwater tracer carried below the initial layer, relative to the control;
- wake tracer filament and its decay;
- layer restratification and dissipation;
- the melt rate with a falling grain present.

**Health criteria:**

| Check | Requirement |
|---|---|
| Salt drift | ∫(F+δ)S drift reported. The 1-D gate shows 1.8×10⁻⁵ over t = 80 with no grain; the Yang form is not exactly conservative (§8.2) |
| Tracer vs net melt | ≤ 10⁻³ once melt is significant |
| Heat budget | B.2 normalization ≤ 10⁻⁴ (insulated box) |
| Fields | finite |
| Liquid tracer | ≥ −10⁻⁶ |
| Net ice change | not negative, and no new ice below the band |
| Bulk-ice speed | ≤ 1% of the domain maximum; meaningful now that the grain moves |

**Interpretation limits:**
- the box is still water (slack current);
- the sublayer is a snapshot and is not maintained by turbulence;
- periodic neighbours hinder settling more at Re ≈ 2 than in B.2;
- no terminal-velocity or ocean flux-law claim;
- attribution of mixing to the grain uses the control.

## 7. Cost and next steps

| Run | Cells | Nominal steps | SU (P1a throughput) | With 30% |
|---|---|---|---|---|
| P1b | 19.46 M | 6,000 | 1,918 | 2,493 |
| Ice-only control | 19.46 M | 6,000 | ≈ 1,900 | ≈ 2,500 |
| P2 (32/d, later) | 46.1 M | ≈ 8,000 | ≈ 6,000 | ≈ 7,800 |

Allocation before submission: 71,516.5 SU. P2 waits for the P1b/control analysis.

## 8. Run record

### 8.1 Pre-flight round 1 — debug job 20950025 (2026-09-28): gate FAILS, smoke FAILS

About 44 SU (256 cores × 10.4 min). Output:
`P1_Attempts/P1b_shelf/gate_smoke_20950025/`; verdict in `gate/gate_result.json`.

**Gate:**

| Variant | λ_fit (exact 0.019382) | Error | Interface θ (exact −0.370) | Interface s/F (exact 0.922) | max s/F, ice side |
|---|---|---|---|---|---|
| `G1_sliq1_n24` (P1b setting) | 0.03758 | **+93.9%** | −1.051 | 1.262 | 2.7 |
| `G1_sliq1_n24_halfdt` | 0.03758 | +93.9% | −1.051 | 1.262 | 2.7 |
| `G1_sliq1_n32` | 0.03558 | +83.6% | −0.932 | 1.261 | 2.3 |
| `G0_sliq0_n24` (P1a default) | 0.01760 | **−9.2%** | −0.224 | 1.641 | **140** |

- **What passes:** all variants conserve exactly (enthalpy ≤ 1.5×10⁻⁷ of the latent heat
  spent, salt ≤ 1.5×10⁻¹⁴, tracer − melt ≤ 3×10⁻⁵), and none shows net freezing
  (C2, C4 pass).
- **What fails:** C1 and C3 fail everywhere.
- **It is not a numerical-resolution problem:** halving dt changes nothing, and 32/d moves
  λ by only −5%. It is the model form.
- **Mechanism:** the default salt operator ∇·(F∇s) acts on volume-averaged salt, whose
  equilibrium is s = constant. It therefore drives salt into the partly frozen band. The
  interface's liquid salinity reaches 1.26–1.64× the far field, where the exact interface
  is diluted to 0.92.
  - With liquid referencing, the enrichment lowers the liquidus on the ice side and doubles
    the melt rate.
  - Without it, the band reads volume-averaged salinity: λ is 9% slow with the wrong
    interface state.
  - At Yang's liquidus slope (0.014) both errors were invisible. At 1.19 they are not.
- **Decision:** per the pre-declared rule, P1b is not submitted with either default-operator
  variant. The code's Yang finite-interface operator (`yang_salt_transport = 1`, flux
  (F+δ)∇S on the liquid salinity, plus the meltwater dilution term) is the physically
  consistent alternative. It becomes gate round 2, with the same criteria written into
  `analyze_gate.py` before any round-2 result.
- **Supporting code change (additive):** init 37 writes the liquid salinity unmasked when
  the Yang operator is on.

**Smoke** (full size, 224 ranks):
- the first RK stage needed two pressure passes (divergence 1.0×10⁻³ → 4×10⁻⁷);
- in the second stage, the grain's first motion, the divergence stalled at **2.82×10⁻⁴**,
  so the run aborted "Poisson solver did not converge" (loop cap 10 passes, tolerance
  10⁻⁶);
- B.2's moving-grain run always converged in one pass (≤ 2.4×10⁻⁷ over 25,215 steps);
- the uneven rank split is not the cause: `NX = NXM+1` makes every PARTIES split uneven,
  P1a included;
- the projection is a standard constant-density update, and the boundary routine does not
  overwrite interior velocity.

Seven one-factor diagnostics on a small 4 × 13 × 4 d box localize it, using a diagnostic
binary that prints the divergence location (`build_diag`, never used for production):
grain distance from the ice, no grain, no buoyancy, Re × 100, Yang operator, melting off.

### 8.2 Pre-flight round 2 — debug job 20971700 (2026-09-29): cause found, Yang operator adopted

Run on 1 node (128 ranks) for 8.2 min, about 17.5 SU. It replaced the never-started 2-node
job 20970943: in the debug queue, 1-node jobs start while 2-node requests wait on
resources. Output: `P1_Attempts/P1b_shelf/preflight2_20971700/`.

**Poisson stall — root cause found.** Diagnostics used a 4 × 13 × 4 d box, the first ~17
steps, and a build that prints the divergence location.

| Run | Change | Result | Divergence after projection |
|---|---|---|---|
| D1 | none (liquid-referenced band) | **stalls** | 8.56×10⁻⁵ at (42, 233, 42), inside the grain |
| D2 | grain 3 d below the ice | **stalls** | 1.82×10⁻⁴ at (53, 177, 37), inside the grain |
| D5 | Re × 100 | **stalls** | — |
| D7 | melting off | **stalls** | — |
| D3 | no grain | runs | — |
| D4 | buoyancy off | runs | ~10⁻¹¹ |
| D6 | Yang operator (liquid referencing off) | runs | ~10⁻¹¹; salt CG ≤ 18 iterations; grain accelerates normally |

**Cause.** `liquid_referenced_salinity = 1` makes the EOS divide the salt by the liquid
fraction C_L. Inside a resolved grain C_L → 0 (the sediment occupies the cell).
- At t = 0, s/(C_L+δ) reaches **1,564** in the grain cells; physical values are ≤ 1.
- The immersed boundary forces those cells while a buoyancy about 10³× too large acts
  on them.
- The pressure solve then works on enormous magnitudes. The stalled divergences are
  quantized at 2⁻²⁷, which is round-off from velocities of order 10⁶.
- It is **not** the uneven rank split, low Re, the ice, or melting.

**Rule:** do not use `liquid_referenced_salinity = 1` together with resolved grains.

**Gate round 2 (Yang operator).** Reference λ = 0.019382, interface s = 0.92215 and
θ = −0.37010.

| Variant | λ_fit | Error | θ error | s error | Enthalpy / latent | Salt ∫F·S drift | Tracer − melt |
|---|---|---|---|---|---|---|---|
| `G2_yang_n24` | 0.019413 | **+0.16%** | +0.017 | +0.001 | 2.4×10⁻⁷ | **1.8×10⁻⁵** | 1.4×10⁻⁵ |
| `G2_yang_n32` | 0.019405 | +0.12% | +0.013 | +0.0008 | 8.7×10⁻⁸ | 1.5×10⁻⁵ | 1.6×10⁻⁵ |

C1, C2, C3 and C5 pass. The ice side of the band stays at S ≤ 1, so there is no salt
pile-up. **C4 fails on salt only:** 1.8×10⁻⁵ against the pre-declared 10⁻⁸. Strictly,
`analyze_gate.py` therefore still reports "STOP".

**Decision (2026-09-30, recorded as a deviation from the pre-declared rule).** P1b uses
the Yang operator.
- **Why the bound was mis-specified:** it came from the default operator, which conserves
  ∫s exactly. The Yang form evolves the liquid salinity non-conservatively. ∫(F+δ)S is
  preserved only as far as the liquid fraction changes through the melt term; the
  Cahn–Hilliard relaxation and the clip/restore also reshape it. Stage A measured the
  same order for this operator.
- **Size:** 1.8×10⁻⁵ of total salt is about 0.05% of P1b's meltwater salt deficit
  (about 4% of the box's salt).
- **Accuracy:** it is the only variant that reproduces the exact solution: 0.2% on λ,
  against −9% and +94% for the default operator.
- **The only alternative band setting is already ruled out:** liquid referencing breaks
  the pressure solve with a resolved grain.
- **Still unmeasured:** the salt budget with a **moving** grain under this operator is new.
  P1b's own profiles measure ∫F·S every 10 steps.

### 8.3 Production submission — 2026-09-30

| Job | Case | Resources | Status |
|---|---|---|---|
| **20973340** | P1b (grain) | 1 node, 128 ranks, `shared`, 24 h | **running** since 2026-09-30 01:06 |
| **20973341** | ice-only control | same | **running** since 2026-09-30 01:06 |

- Binary: `build_v2`, SHA-256 `27c2cdcf…d761f`.
- Staged from `P1_Attempts/P1b_shelf/submit_P1b_20260930/`; runs write to
  `run_prod_<job>` and `run_ctrl_<job>`.
- Balance before submission: 71,454.5 SU.
- Hard cap: 2 × 3,072 SU. Nominal: about 1.9k SU each.
- Checks to run on the first frames: `check_smoke.py` against Data_0, the Poisson loop
  converging in one pass, and the ∫F·S drift from the profiles.

**Early health check (P1b at t = 0.13–0.23; control at t = 0.19–0.31; both at 20–30 min):**
- **Initial state:** `check_smoke.py` on P1b's Data_0 matches θ, S (unmasked, Yang), the
  tracer and the ice tanh to ≤ 2.2×10⁻¹⁶. The tracer minimum is 0.
- **Grain:** its support spans y = 18.69–19.65. It is moving, y 19.150 → 19.081 by
  t = 0.129, at v = −0.845 (0.40 w_s) and still accelerating. That is plausible at
  Re ≈ 2, 0.35 d from the ice ceiling, where wall drag slows it.
- **Pressure:** always **one pass**. Maximum divergence after projection is 8.6×10⁻¹¹
  (P1b) and 3.7×10⁻¹³ (control); there are no NaNs or errors.
- **Budgets:**

  | Budget | P1b | Control |
  |---|---|---|
  | Tracer − melt | ~10⁻⁹ | ~10⁻⁹ |
  | Liquid salt ∫F·S drift | −8.8×10⁻⁷ after 0.07 d of grain travel | +7.8×10⁻¹⁰ |

  The P1b drift is the new moving-grain term (the profiles exclude C_S ≥ 0.05 cells,
  whose membership moves with the grain). Its growth over the transit will be reported,
  not extrapolated.
- **Melting:** −1.5×10⁻³ d³ of ice in 0.1 code units, about 41 m/yr. The initial profile
  was built to give the three-equation 35 m/yr.

**Throughput is below plan.** P1b takes about 24.7 s per step (that sample included one
frame write), and the control about 20 s, against the ~9 s implied by P1a's throughput.

| Solve (per call) | P1b | P1a |
|---|---|---|
| HYPRE pressure | 5.7 s, 57 iterations | 0.17 s, 34 iterations |
| Velocity CG | 14–16 iterations | ≈ 4 iterations |
| Yang salt | 8.5 iterations | 1.3 iterations (default operator) |

The pressure solve dominates. It has 8.8× more cells per rank, and Re ≈ 0.8 stiffens the
viscous solves.

**Consequences for this segment:**
- the 24 h wall limit's checkpoint-stop (23.5 h) should leave P1b near t ≈ 18 and the
  control near t ≈ 21;
- each costs its 3,072 SU hard cap;
- the grain should land around t ≈ 9–11, so the segment covers the transit and about
  8 code units of wake/restratification;
- finishing to T_END = 30 would cost roughly 2.0k SU (P1b) plus 1.3k SU (control) by
  restart;
- that is **not automatic**: it will be decided after the segment is analyzed.

### 8.4 P1b-Yang failure (job 20973340) and the switch to the default operator

**What happened.**
- 20973340 started 01:06 and failed at 02:15 (1 h 09 min, 147 SU) at step 178, t = 0.738,
  with "Poisson solver did not converge". The residual stuck at 1.07×10⁻⁶ against the 10⁻⁶
  tolerance.
- The grain had reached v = −1.49 (0.70 w_s) at y = 18.33. It then decelerated, and in the
  last step v jumped from −1.39 to −0.98 while its lateral velocity grew 20–40×.
- The saved frames show why: **the Yang salt field diverged**.

  | t | S in fluid cells | Buoyancy minimum | Ice below y = 19 |
  |---|---|---|---|
  | 0.2 | [0.611, 1.000] | — | 1×10⁻¹¹ |
  | 0.5 | [−2.75, 4.00] | −2.9 | 1.4×10⁻⁷ |
  | 0.6 | [−27, 59] | −39 | 7×10⁻⁵ |
  | 0.7 | [−427, 237] | −3,331 | 5×10⁻³ |

  The spurious ice comes from the wild salinity shifting the local liquidus.
- The first out-of-range cells, at t = 0.3–0.4 (S = 0.49, then 0.13), sit on the grain's
  **trailing (top) surface**: sediment-support cells with C_S = 0.05–0.10 and C_L = 0.

**Cause.**
- The Yang operator scales each cell's diffusion by 1/(F+δ) and uses face capacity
  δ + ½(F₁+F₂).
- A support cell (F = 0) beside water (F ≈ 0.95) therefore gets a coefficient of about
  0.47/δ ≈ 5×10⁵.
- The Crank–Nicolson split does not damp such stiff modes, and the moving grain changes
  those coefficients every step.
- The 1-D gate (a smooth tanh band, no jump) and the no-grain control contain no such jump,
  so both stay stable. The Yang control **20973341** was healthy at t = 6.9 after 10 h.
- The volume-averaged **tracer**, which uses the *default* operator in the same run, stayed
  bounded ([−6×10⁻²⁰, 0.35]) throughout. That is direct evidence the default operator is
  stable with this moving grain.

**Decision (2026-09-30).**
- P1b and its matched control run with the **default operator, no liquid referencing**:
  - it is B.2-validated for moving grains and conserves ∫s exactly;
  - the known cost is band-local (gate round 1, G0): λ −9% and a wrong interface salinity;
  - the t = 0 band is not in equilibrium under the mixture liquidus. Expect a brief freezing
    transient that pins the interface near θ ≈ 0.36 (about 0.6 K too warm), with small
    negative tracer confined to the band.
  - these artifacts stay within about 0.26 d of the ice, which the grain leaves by t ≈ 0.2.
- The Yang control (20973341) continues. Comparing it with the default control (20977444)
  **measures directly how much the band-kernel choice changes the meltwater sublayer** over
  the window. That decides whether P1b-default needs a Yang rerun later.
- **Fixing the Yang operator at resolved sediment** is a development item (for example,
  capacity max(F, C_S)+δ in support cells). It needs a moving-grain test before use.

| Job | Case | Operator | Status |
|---|---|---|---|
| 20973340 | P1b | Yang | **failed** t = 0.738, 147 SU |
| 20973341 | control | Yang | running (reference) |
| **20977443** | P1b | default | submitted 2026-09-30 |
| **20977444** | control | default | submitted 2026-09-30 |

### 8.5 Mid-run health check — 2026-09-30, 16:50

| Job | Case | Runtime | Reached | Rate | Projected at the 23.5 h stop |
|---|---|---|---|---|---|
| **20977443** | P1b, default operator | 4.2 h | t = 3.18 | 0.76 t.u./h | t ≈ 17.7 |
| **20977444** | control, default operator | 5.0 h | t = 4.22 | 0.84 t.u./h | t ≈ 19.8 |
| 20973341 | control, Yang operator | 15.8 h | t = 10.5 | 0.67 t.u./h | t ≈ 15.6 |

No run has had a pressure-loop failure.

**P1b-default is numerically healthy past the Yang failure point (t = 0.738).**
- **Grain:** falling steadily with lateral drift of ~10⁻⁶. At t = 3.18 it is at y = 13.80,
  6.2 d below the interface, with v = −1.941.

  | t | v / w_s |
  |---|---|
  | 0.5 | 0.64 |
  | 1.0 | 0.78 |
  | 2.0 | 0.88 |
  | 3.2 | 0.91 |

  Extrapolating the fall suggests a landing around t ≈ 10.
- **Budgets:**
  - salt ∫s drift ≤ 3.3×10⁻¹⁵ (exact);
  - tracer − melt ≤ 1.9×10⁻⁷;
  - heat drift 1.7×10⁻⁶, against 18 units of latent heat.
- **Health:**
  - liquid (F > 0.95) tracer stays ≥ 0;
  - liquid salinity stays ≤ 1;
  - bulk-ice speed is 0.41% (t = 1), 0.10% and 0.02% of the domain maximum, inside the
    1% criterion.

**Expected default-kernel artifacts, now measured.**
1. **Net freezing, independent of the grain.** P1b and the default control both lost
   −0.353 d³ by t = 3; the rate is slowing (−0.19 at t = 0.65, −0.28 at 1.5). The Yang
   control **melts**, +0.063 d³. The three-equation rate would give about +0.03 d³. The
   volume-averaged liquidus starts the band undercooled, so the **default kernel gets the
   sign of melting wrong here**, not just the rate.
2. **Wake ice, P1b only.** 13,196 cells below y = 19.5 hold more than 10⁻³ ice, up to 2.4%,
   at y = 18.5–19.5 and within 0.84 d of the grain's path (median 0.44). The default control
   has none. Probable mechanism: the wake pulls the band's diffuse tail down, and the
   undercooled volume-averaged liquidus then freezes it (compare the B.2 "ice tongue" note).
3. **Sublayer contamination is confined near the ice.** Comparing the two controls (no
   grain) at t = 3, default minus Yang:

   | z below ice | liquid S diff | θ diff |
   |---|---|---|
   | 0.10 d | −0.094 | +0.199 |
   | 0.19 d | −0.104 | +0.179 |
   | 0.48 d | −0.032 | +0.118 |
   | 0.73 d | −0.007 | +0.075 |
   | 0.98 d | −0.001 | +0.044 |
   | 1.48 d | 0.000 | +0.011 |
   | ≥ 1.98 d | 0.000 | ≤ 0.002 |

   The tracer profiles agree everywhere. The thermal difference spreads as √t: θ is
   0.24 (0.4 K) too warm at the interface.

**Interpretation for P1b's science.**
- Below about 2 d from the ice the default and Yang states are identical at t = 3; the grain
  was already 2.1 d below the interface at t = 1. The settling through the lower sublayer
  and the mixed layer, the wake below about 2 d, and the grain-carried tracer are therefore
  not affected by the kernel choice at this level.
- Flagged as model-contaminated:
  - the top ~1.5–2 d, growing as √t;
  - the net melt sign;
  - the wake ice near the ice.
- Melt-rate claims need the Yang operator repaired at resolved sediment.

**Cost outlook.**
- All three production runs will reach their 3,072-SU caps, about 9.2k SU.
- The campaign total is about 9.4k SU with the failed Yang P1b (147) and the pre-flights (62).
- That leaves roughly 62k of the 71.5k SU available at the start.

### 8.6 Progress check — 2026-09-30, 21:50

| Job | Case | Reached | Runtime | Rate | Notes |
|---|---|---|---|---|---|
| 20977443 | P1b, default operator | t = 7.26 | 9.2 h | 0.79 t.u./h | 73 frames, 451 GB; projected stop at t ≈ 18.6, ~12:10 Oct 1 |
| 20977444 | control, default operator | t = 8.09 | 10.0 h | — | — |
| 20973341 | control, Yang operator | t = 13.7 | 20.8 h | — | stop ~00:40 Oct 1, t ≈ 15.6 |

There are no pressure-loop failures.

**Grain:**
- terminal settling at v = −1.969 = 0.922 w_s (Schiller–Naumann), constant since t ≈ 4;
- about 8% below the unbounded estimate, consistent with the hindrance from 8 d periodic
  neighbours;
- the path is exactly on axis (x = z = 4.0000);
- at t = 7.26 it is 5.3 d above the bottom wall, so expect contact around t ≈ 10.

**Grain-carried meltwater (first result).** Tracer integral below depth z, P1b minus the
default control, at t = 7.0:

| Deeper than (below ice) | P1b | Control | Excess (d³) | Grain volumes |
|---|---|---|---|---|
| 4 d | 4.195 | 3.601 | +0.593 | 1.13 |
| 6 d | 0.870 | 0.493 | +0.377 | 0.72 |
| 8 d | 0.216 | 0.041 | +0.175 | 0.33 |
| 12 d | 0.0398 | 6×10⁻⁵ | +0.0398 | 0.076 |

The grain carries about one grain volume of pure-meltwater equivalent out of the sublayer.
Its wake leaves a meltwater trail many diameters below the ~2 d zone affected by the band
kernel (§8.5).

**Health and budgets at t = 7.25:**
- salt ∫s ≤ 1.2×10⁻¹⁴;
- tracer − melt 1.4×10⁻⁷;
- heat drift 9.4×10⁻⁷;
- liquid salinity ≤ 1 and liquid tracer ≥ 0;
- net freezing continues slowly: −0.353 at t = 3, −0.422 d³ at t = 7.25 (default-kernel artifact);
- total wake ice 2.6×10⁻³ d³, about 0.5% of a grain volume.

### 8.7 Production segment complete — 2026-10-01

All three runs ended normally at the 23.5 h checkpoint-stop:

| Run | Reached | Cost |
|---|---|---|
| P1b (20977443) | t = 20.50 | 3,009 SU |
| Default control (20977444) | t = 18.32 | 3,010 SU |
| Yang control (20973341) | t = 15.43 | 3,009 SU |

The balance is now 62,279 SU. The full analysis is in
**[RESULTS_20977443.md](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_20977443.md)**,
with figures F1–F5.

**Results:**
- **Settling:** terminal speed 14.35 mm/s (0.920 × Schiller–Naumann, hindered by the 8 d
  periodic neighbours), reaching 90% of it 2.65 d below the ice. Contact at t = 10.35
  (0.283 s), with no rebound.
- **Meltwater transport:** the grain carries about **one grain volume** of meltwater
  equivalent below 4 d (peak 1.26, 0.99 at t = 18.3).
  - The shallow part rebounds; the deep trail persists (0.47 below 8 d, 0.22 below 12 d).
  - The excess is centred 9.4 d below the ice.
- **Per-grain change to the mean stratification:** |ΔS| ≤ 0.003, |Δθ| ≤ 0.002.
- **Budgets:** roundoff-level salt (10⁻¹⁴), tracer 10⁻⁶, heat 10⁻⁹. Rigidity ≤ 0.65%
  throughout.

**Measured limitations:**
- the default band kernel gives net freezing (−0.34 d³) where the Yang reference melts
  (+0.34 d³);
- the near-ice bias reaches 3.4 d in θ by t = 15;
- the wake ice is ≤ 0.8% of a grain volume.

**Suggested next steps:**
1. repair the Yang operator at resolved sediment;
2. run a no-ice twin to separate ceiling hindrance from stratification drag;
3. run P2 at 32/d (about 9.4k SU at the measured 7.4k cell-steps per core-second);
4. run a concentration study.

### 8.8 Follow-up campaign — submitted 2026-10-01 (user: "proceed")

| Item | Job | Build | Purpose |
|---|---|---|---|
| Concentration variant `conc4` | **21006061** | v2 | Lateral period 4 d (one grain per 4 × 4 d), same physics; compared per area with the 8 d results |
| Thin-strip controls `strip24_def`, `strip32_def` | **21006078 / 21006079** | v2 | No-grain controls on a 4 × 4-cell strip |
| **P2**, 32 cells/d | **21006081** | v2 | Refined precursor paired with P1b (default operator) |
| dev3 (debug) | **21006068** | v2 / v3 | Repaired-Yang test and v2/v3 bit-identity check |
| No-ice twins `twin_lid_strat`, `twin_lid_uniform` | after dev3 | v3 | Separate ceiling hindrance from stratification drag |
| `p1b_yang` with control `strip24_yang` | after dev3 passes | v3 | Accurate near-ice and melt quantities |

Notes on each item:
- **Thin-strip controls:**
  - the no-grain control is horizontally uniform (its dissipation is 10⁻¹⁴), so a strip
    reproduces its horizontal mean at about 10⁻³ of the cost;
  - `strip24_def` is validated against the full control 20977444 before `strip32_def` is
    used as P2's control.
- **P2:**
  - timestep cap halved per B.3.5 (0.0025), run to t = 12 (settling, landing and trail);
  - run on 4 nodes, 512 ranks, `wholenode`: one node would need about 4 days of restart
    segments;
  - about 8.7k SU expected, 12.3k cap.
- **dev3:**
  - `Y_orig` (v2) is expected to diverge; `Y_fix` (v3) must keep liquid S within
    [s_i − 0.02, 1];
  - G2r (1-D Yang gate, no grain) must match round 2 to 10⁻⁶;
  - default-operator output must be bit-identical between v2 and v3;
  - criteria declared in `check_dev3.py`.
- **No-ice twins:** a no-slip lid at the same distance; one with the P1b sublayer, one with
  uniform T/S plus the same passive tracer.

**Code (build_v3, additive):**
- **Yang repair:** under `VOF_IBM` the Yang capacity is C_L + C_S, i.e. 1 − ice
  (`Conc_yang_capacity_field`, used in the implicit operator, the explicit diffusion, the
  inner product and the dilution source).
  - Rationale: sediment is not ice, so the support cells no longer get a 1/δ ≈ 10⁶
    coefficient.
  - It is identical to C_L when there is no grain.
- **New key `[conc] sublayer_y0`:** an optional anchor for the init 36–38 sublayer profiles,
  default inert.

**Update 2026-10-01, 16:55.**
- **First strip attempt failed:** 21006078/79 stalled in HYPRE (residual ~0.75 on a 4-cell
  strip with buoyancy on).
- **Resubmission:** 21006850/51, with buoyancy **off**. The full no-grain control is
  quiescent, so its buoyancy is pure hydrostatics.
- **`strip24_def` validated** against the full control 20977444 at t = 1, 3, 7, 12 and 18:
  per-area tracer, ice, salt and T integrals, plus mean T/S, agree to **≤ 1.6×10⁻¹⁰**
  (mean T ≤ 8×10⁻¹⁰), relative 10⁻¹⁰–10⁻⁸.
- **`strip32_def`** (P2's control) finished to t = 12 in 2 minutes.
- Lesson: a no-grain control in this configuration costs minutes, not a 3k-SU full box.
- Still queued: dev3 (debug) and P2. `conc4` is running (t = 0.49 at 17 min, one pressure
  pass).

### 8.9 Follow-up results so far — 2026-10-02

**dev3 (21006068) passes all three pre-declared criteria:**
- **R1:** the repaired Yang operator (build_v3) keeps liquid S within [0.6276, 1.0000] to
  t = 1.2 with no pressure failure. On v2 the same deck diverged (S ±11 at t = 0.6) and
  failed at t = 0.734, reproducing P1b-Yang.
- **R2:** the 1-D Yang gate without a grain gives λ = 0.019412720023085504, identical to
  round 2.
- **R3:** default-operator output is bit-identical between v2 and v3.

So the Yang operator is usable with moving grains in build_v3.

**conc4 (21006061, 982 SU):** per-grain meltwater transport falls by about 40% when the grain
spacing goes from 8 d to 4 d, and terminal speed by 18%. Transport is sub-linear in
concentration ([RESULTS](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_20977443.md)
§2b, F6).

**Submitted 2026-10-02 on build_v3:**
- no-ice twins **21019097** (lid with stratification) and **21019098** (lid with uniform
  water);
- **P1b-Yang (repaired) 21019100** with strip control **21019101**.

**Still queued:** P2 (21006081, 4 nodes).

### 8.10 Submission audit and duplicate removal — 2026-10-02

User request: leave the simulations correctly submitted, avoid repeating the
same simulation with different resources, and check available SUs.

| Simulation | Job | Resources | Wall limit | State at 13:24 PDT |
|---|---|---|---|---|
| P2, default operator, 32 cells/d | **21006081** | 4 wholenode nodes, 512 ranks | 24 h | Pending, Priority |
| P1b, repaired Yang, continuation | **21021949** | 5 wholenode nodes, 640 ranks | 7 h 30 min, minimum 5 h | Pending, eligible |

- Retained P2's original submission and queue age. Checked its staged inputs,
  build_v2 binary, and scheduler acceptance; no P2 run directory exists yet.
- **21021157** was the same Yang production deck on 128 ranks, rather than a
  separate physical case. Requested a normal checkpoint-stop through `stop.inp`;
  it completed with exit code 0 after 6 min 54 s.
- Verified the final checkpoint at **t = 0.015269501953756393**, step 20:
  `Resume.h5`, `Data_1.h5`, and `Particle_1.h5` agree in time. The run binary's
  SHA-256 matches build_v3.
- Canceled the held, never-started fresh-start Yang job **21021156** before
  releasing replacement **21021949**. The replacement's `afterok:21021157`
  dependency is satisfied. Exactly one eligible job remains for each simulation.
- Yang continues in `run_p1b_yang_21021157/` with `resume = 1`, preserving the
  earlier segment. Its script validates checkpoint consistency, takes an exclusive
  directory lock, and requests a normal checkpoint-stop 20 min before its actual
  scheduler wall limit. There is no automatic further submission.
- Staged continuation script and submission record:
  `/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/submit_resume_20261002/`.
  Shell and embedded Python syntax checks and Slurm `--test-only` passed.

`mybalance` after the short job completed reports **60,757 SU** on `phy250167`.
The queued wall-limit charges are at most **12,288 SU** for P2 and **4,800 SU**
for Yang: **17,088 SU** combined, leaving **43,669 SU** if both use their full
requested allocations. These are segment caps, not guarantees of reaching the
simulation end time. Jobs remain queued after disconnecting; start estimates
can change. No additional simulation or control was submitted.

### 8.11 Follow-up study and allocation-aware continuation — 2026-10-04

Full analysis, figures F7–F10 and CSV/JSON data:
**[RESULTS_FOLLOWUP_20261004.md](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_FOLLOWUP_20261004.md)**.
Saved under scratch `analysis_twins/`, `analysis_p2/` and
`analysis_followup_20261004/`; compact copies are in the testcase's
`results_20977443/` directory.

**Twins complete:** 21019097/98 cost 227.6/212.3 SU. Matched stratified/uniform
speed differences are below 0.8%; at grain depth 8 d the transport below 4 d is
1.1215 grain volumes (P1b), 1.1475 (uniform lid) and 1.1061 (stratified lid).
The validated no-grain diffusion reference avoids additional simulation jobs.
Comparisons now interpolate to equal grain depth rather than the first profile
after a crossing. The uniform speed deficit includes acceleration and wall
geometry; P1b-versus-lid changes kernel and geometry together.

**P2 segment complete:** 21006081 exited normally with a checkpoint at
t = 9.777 (12,164.4 SU), not the planned t = 12. It has not contacted the bottom.
The grid/interface widths decrease by 25%, and the timestep cap halves.
Settling differs by 0.398% of peak on the clear window, passing the 2% screen.
Transport screening fails: matched-depth changes below 2/4/6/8/12 d are
0.69/0.54/1.28/3.64/**14.99%**; deep S/tracer covariance-flux differences
reach **23–37%**. The 12 d discrepancy precedes the bottom slowdown and is
much larger than the 0.66% change caused by coarsening profile sampling.
Salt/tracer/heat budgets and sampled rigidity pass, but default-kernel net
freezing and unintended wake ice remain. This does not qualify a larger
production run or establish a converged scalar DNS.

**Cost correction:** near the bottom, median pressure solve cost rises from
about 9 to 198 s/step with repeated 2,000-iteration calls. The last interval
costs 11,928 SU per code-time unit. Finishing P2 to t = 12 at that rate would
cost 26.5k SU (34.5k with 30% margin), not the 2.8k inferred from the full-run
average. It is an extrapolation, not a bound. No P2 continuation was submitted.

**Yang remains outstanding:** 21021949 failed before `srun` because its
provenance copy incorrectly used `SLURM_SUBMIT_DIR`, which was home despite
the batch `--chdir`. The corrected 21060999 was canceled before starting.
On the user's October 4 instruction to proceed within the allocation, a single
corrected continuation **21061279** was submitted: 5 nodes / 640 ranks,
7.5 h maximum, 5 h minimum, **4,800 SU cap**. It copies the spooled script
from `$0`, resumes t = 0.015269501953756393 in the existing directory, takes
a directory lock and has automatic requeue disabled. Checkpoint/data/particle
times and the build_v3 binary were verified. The completed strip control
21019101 will supply the matched background.

`mybalance`: **48,591.7 SU**; **43,791.7 SU** after the one queued cap.
No duplicated simulation or additional resolution/concentration arm was
submitted. Next: analyze the repaired-Yang result when available, then isolate
deep scalar sensitivity and near-wall pressure conditioning with costed short
tests. Additional allocation is expected to be requested by the user this week;
larger production and long contact segments remain conditional.

### 8.12 Repaired-Yang result and bounded matched P2 — 2026-10-05

Continuation **21061279 COMPLETED**, exit 0, 6:40:33 on 640 ranks,
**4,272.53 SU**. It reached the intended t = 20.5: profiles end at 20.5090;
the version-2 checkpoint/Data/Particle state matches at 20.4990, step 4,130.
There is no pressure failure or parsed 2,000-iteration pressure call.

**Melting now has the correct sign:** +0.4581 d³ near t = 20.5 versus −0.3372
with the default operator; the matched Yang strip control gives +0.4466 d³.
Settling speed is 14.362 mm/s, and the peak tracer excess below 4 d is 1.2574
grain volumes. Operator changes on the clear matched-depth window are small:
0.0631% maximum speed change and ≤0.287% penetration change normalized by each
default penetration peak. These are same-resolution operator comparisons,
not Yang refinement acceptance.

**Remaining issues:** sampled capacity-weighted salt drift reaches 1.69×10⁻⁴,
with a maximum absolute loss of 0.2081. The inventory is
∫(clip(C_L+C_S,0,1)+δ)S, including the sediment extension. The inherited
profile script's 0.384% unweighted S change is not this budget. The no-grain
control's weighted drift is only 1.74×10⁻⁷. Liquid salinity reaches 1.03935
near the grain surface at t ≈ 8, beyond the bound retained in the short dev3
gate. Wake ice reaches 0.00555 d³. Finite sampled fields, positive tracer,
heat/tracer budgets and sampled rigidity (0.806% ≤ 1%) pass, but do not override
these failures. The repair establishes longer operability and positive net
melting, not full numerical validation.

On the user's October 5 instruction "Job is done, proceed", submitted:

| Case | Job | Bound |
|---|---|---|
| Matched no-grain Yang strip at 32/d | **21093997** | t = 8.3; 8 ranks × 15 min; **2 SU** |
| Repaired-Yang P2 at 32/d, build_v3 | **21093999** | t = 8.3; 640 ranks × 18 h; **11,520 SU** |

P2 starts after successful control completion. It uses the same dimensional
case as repaired P1b, dx/Cn/band width reduced by 25%, max_dt halved, and fields
every 0.1. The window covers the earlier deep-tracer discrepancy and centre
depth 16 d while avoiding the old slowdown after t ≈ 9.2. This diagnostic will
reassess settling/transport and measure sensitivity of salt drift, overshoot
and wake ice. It does not automatically qualify production. Old P2 and new
Yang P2 use different operators; compare the latter to repaired-Yang P1b.

Live balance **44,319.2 SU**; after both caps **32,797.2 SU**. No automatic
requeue or continuation; outputs are unique and earlier runs are preserved.
At submission the control is pending on Priority, P2 on Dependency.
The control subsequently completed to t = 8.3045 in 84 s (0.187 SU), releasing
P2's dependency; P2 now waits on Priority. Live balance is **44,319.0 SU**,
or **32,799.0 SU** after reserving only P2's outstanding 11,520-SU cap.
Measured pre-wall P2 cost implies 8,066 SU to t = 8.3, 10,485 with 30% margin;
this is an estimate, with a binding cap and about 0.9 TB planned output.

Full findings, methods, F11 and reproducibility:
[RESULTS_YANG_20261005.md](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_YANG_20261005.md).
Scratch staging: `submit_yang_p2_20261005/`; analysis: `analysis_yang_20261005/`.

### 8.13 Repaired-Yang P2 comparison — 2026-10-06

**21093999 COMPLETED**, exit 0:0, 13:40:11 on 640 ranks, **8,748.62 SU**.
Profiles end at 8.304506; checkpoint/Data/Particle match at 8.299506,
step 3,350. Bottom clearance is 3.28377 d; no contact or near-wall continuation
was attempted. The strip control 21093997 supplied the matched background.
Both grids use the same verified build_v3 executable and dimensional physics.

On matched centre depths 2–16.216 d, settling changes by **0.3995%**, passing
2%. Tracer penetration changes by 0.73%, 0.54%, 1.28%, 3.68% and **15.37%**
below depths 2, 4, 6, 8 and 12 d. The deep penetration screen therefore still
fails. Its profile-sampling sensitivity is only 0.66% of the baseline peak.
Deep tracer covariance flux differences reach **23.19–36.24%**; salinity
covariance differs by 55.89–71.53% on a weak absolute scale. Temperature
covariance stays within 4.80%. This is combined grid/time/interface-width
refinement, not a proof of convergence or an isolated width test.

Net melting at the common endpoint changes by **1.055%**:
0.185746 → 0.187706 d³. The maximum downward central 50%-ice protrusion
changes from **19.387 → 15.093 µm**, about **22.2%** smaller, while remaining
about 2.3–2.4 grid cells. The video's interface bend is sensitive to the
numerical representation; it is not validated elastic ice deformation.

Capacity-weighted salt drift remains **1.69×10⁻⁴ → 1.40×10⁻⁴**, sampled
liquid S overshoot **3.93% → 2.19%**, and wake ice **0.00555 → 0.00212 d³**.
Heat/tracer balances and finite sampled fields pass. The minimum sampled
bulk-liquid tracer remains positive; negative signed tracer occurs in the
ice-side tail and should not be clipped to manufacture a budget pass.

**Early-rigidity correction:** the October 5 sampled ≤0.806% result omitted
early startup fields. Added samples exceed the 1% criterion in both runs;
at t ≈ 0.2 the bulk-ice/domain speed ratios are **2.16% and 2.72%**. P2
falls below 1% by the sampled t ≈ 0.7 state. Full-run rigidity acceptance is
therefore open. The earlier statement remains only a statement about its
recorded sample set.

**Startup capacity lead:** initial C_L is nonzero in sediment-support cells,
but phase transport subsequently sets it to zero there. With Yang capacity
C_L+C_S this changes the implemented salt inventory. The initial-field
projection predicts **99.52% and 100.08%** of the first observed Q drops at
24 and 32 cells. This strongly points to initialization/mask/capacity
consistency; it does not identify all later drift or demonstrate physical salt
loss in the artificial extension. Post-first-field changes still reach
2.63×10⁻⁵ and 2.22×10⁻⁵ relative, and do not waive the original t=0 target.

P2 has 42 pressure calls at the 2,000-iteration cap, all at t ≤ 0.0302,
followed by regular convergence. Median pressure cost after t=1 is 6.8–8.5
s/step; field-to-field cost is about 881–993 SU/code-time after startup.
The old slowdown near t=9.2 remains outside this observation window.

No additional simulation was submitted. Queue empty; `mybalance`
**35,570.3 SU**, no outstanding cap. Next: a short instrumented initialization,
mask/phase and salt-stage diagnostic, then validated repairs and separate
timestep/width sensitivity. Bottom continuation and larger production remain
deferred. Full methods, F12/F13, CSVs and reproducibility:
[RESULTS_YANG_P2_20261006.md](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_YANG_P2_20261006.md).

The [paired 2D/3D movies and comparison graphs](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/media/yang_refinement_24_32/README.md)
use the repaired 24- and 32-cell runs, synchronized by saved particle depth.

### 8.14 Grain-support diagnosis and flag-gated repair — 2026-10-25

User instruction: "move forward and update the roadmap on the way". No job had
run since October 6 (balance 35,570.3 SU). The diagnosis used saved data only.

**Interior tracer.** Conc init 38 is horizontally uniform and `SCALAR_INIT_MASK`
is off, so the sphere starts with tracer equal to 0.288 of its volume. The tracer
operator only half-seals it (face κ = ½(C_L,a+C_L,b)). The penetration metric
uses all-cell `tracer_integral`; liquid-weighted columns give the fluid-only
part, and the difference is the support content. At particle depths 4/8/12/16 d
the plug holds 0.261/0.196/0.141/0.093 grain volumes (24/d) and
0.266/0.211/0.167/0.134 (32/d). Below 12 d it supplies 0.141/0.167 of the
0.212/0.229 peaks and about 0.026 of the 0.0326 difference at the crossing.
Fluid-only penetration differs by 3.4–21%, because the plug leaks at a
resolution-dependent rate. The October 1–6 transport numbers therefore mix
physical wake with fictitious interior tracer.

**Yang capacity.** The ice transport sets C_L = ice = 0 for C_S ≥ 0.05, which is
exactly r ≤ R. The capacity C_L+C_S = C_S then reads the grain as part ice.
This causes the startup drop (∫(1−C_S)S, 99.5–100% of it), salt creation and
destruction as cells cross r = R (later drift), and a rim with dt·λ/2 ≈ 1.4 that
breaks the Crank–Nicolson maximum principle. The overshoot sits at the rear
surface: y = 4.85–4.89 with the centre at 4.38 at t = 8.

**Rigidity and ice advection.** The early bulk-ice motion is real: audit,
cell-centred and damped-face measures agree, 3.7% at t = 0.1 at 32/d. It sits in
the first bulk-ice row above the grain and matches u ≈ τ|∇p| for τ = 10⁻³. The
ice phase is advected with the fluid, and the band below the 0.9 Darcy threshold
is undamped. It follows the grain's suction, which gives the bulge (≈2.3 cells)
and the wake ice.

**Repair.** Compile flag `VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT` with
`[phase_change]` keys `yang_support_capacity`, `sediment_scalar_seal`,
`sediment_tracer_init_zero`, `ice_phase_advection` and `sediment_salt_audit`.
Defaults reproduce build_v3. build_v4 SHA256 `a59c5f0a…`; Stage-A rebuild
`6347c7c3…`.

**Tests submitted:** dev4a **21653983** (wholenode, 2 nodes, 2 h, A0–A3; moved from debug job 21653654, which was not due to start for a day) and dev4b
**21653656** (wholenode, 2 nodes, 1 h 45, A4, A5 and the G2/NI/Stage-A
regressions). The mini box is the dev3 Yang deck run to t = 2. Criteria are in
the report §6 and the stage `plan.json`. Stage:
`submit_dev4_20261025/`; outputs `dev4a_21653983/`, `dev4b_21653656/`.

**dev4 results (2026-10-26).** Both jobs completed for 358 SU; balance
**35,211.9 SU**.
- **Bit identity:** the keys-off v4, the audit-only arm, the full key set without
  a grain (1-D Yang gate), the default operator and the Stage-A rebuild match their
  references exactly.
- **Repair arms (A2–A4) pass:** startup salt 6×10⁻⁹ (was 1.27×10⁻³); settling
  within 0.65%; tracer/melt ≤ 9.4×10⁻⁷ and heat 1.5×10⁻¹⁰.
- **No ice advection (A3, A4):** interface contour moves 0 cells (was 2.23).
- **τ = 10⁻⁴ (A4):** early bulk-ice/domain speed 0.33% (was 3.03%), scaling
  exactly with τ.
- **Declared numbers missed:**
  - Salt drift is 1.2–1.8×10⁻⁶ by t = 2 against 10⁻⁶; the mask channel is
    1.7×10⁻¹³. (The first attribution to the gate's intrinsic band drift is
    withdrawn; see the October 26 update below.)
  - Support tracer is 0.052 grain volumes against 10⁻³ (was 0.288). Cells
    crossing r = R carry fluid tracer in, and it stays in the rim.
  - Ice below 0.5 d is 1.1×10⁻⁴ against 10⁻⁵ (was 3.4×10⁻³). It is the
    interface's own tanh tail at 0.52 d.
- The sealed salinity plug exchanges about 10% of its deficit per 2 time units.
- Carried forward: A4. dev5a **21682352** (A4 at 32/d plus a seal-off arm,
  640-SU cap) decides whether these residuals are discretization error before
  the 32/d production run. The repaired 24/d production run **21682447**
  (5 nodes, 4 h, 2,560-SU cap) and its strip controls **21682448/21682449** are
  submitted from `submit_repair_pair_20261026/`. Details:
  [RESULTS_DIAG_20261025.md §6](../../../PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/reports/RESULTS_DIAG_20261025.md).

**Update 2026-10-26, afternoon: strip controls and the salt-drift correction.**
- **Strips.** 21682448 (24/d) and 21682449 (32/d) completed to t = 8.3 for
  0.33 SU. They are bit-identical to the October strips 21019101 and 21093997 in
  every shared profile block and every saved field (`check_strip_controls.py`).
  The strip is quiescent, so the repair keys are inert, and the pair is scored
  against the October background.
- **Salt drift.** The dev4 gate G2 melts about 37× faster than P1b, so matching
  it per unit area proved nothing. The matched strip drifts −7.2×10⁻⁷ per d² by
  t ≈ 2, against −1.2 to −1.9×10⁻⁵ in the repaired mini box at the same melt.
- **Mechanism.** The salt step convects S with central ∇·(uS) that is not
  capacity-weighted, so it changes Σ(F+δ)S by Σ u_f S_f ΔW on faces crossing the
  band. `salt_advection_budget.py` evaluates this exactly on every snapshot:
  - 93% (A4) and 95% (A3) of the audit drift;
  - 0 in the strips;
  - 2×10⁻⁸ on support faces;
  - 97% of the A4 source within 0.3 d of the interface by t = 2. It peaks at
    t ≈ 0.5 and decays as the grain leaves.
  The remainder equals the strip drift, so the budget closes.
- **Consequence.** The support repair is clean. The residual is a Yang-operator
  item: the hard Darcy threshold leaves ice ≤ 0.9 undamped, and the convection
  ignores the capacity there. Its expected size in production is about 0.2% of
  the melt-driven salt change.
- **dev5 readout.** The split was declared before dev5 starts: band convection at
  32/d ≤ 9.0×10⁻⁶ per d² by t = 2 counts as discretization error. It does not
  gate repair32.
- Full tables: report §6, "Strip controls and the E2 correction".

**Update 2026-10-26, evening: dev5 and the repaired 24/d run.**
- **dev5a 21682352** (45 min, 191.4 SU), scored by `compare_dev5.py`
  (written before the run). The two decisive readouts miss:
  - support tracer at t = 2 is 0.0529 (24/d) and 0.0452 (32/d), ratio 0.85;
  - plug salt change is +3.19% and +2.59%, ratio 0.81;
  - both against ≤ 0.75.

  Band convection (0.47×), settling (0.88%) and the seal-off band check (1.000×)
  pass. Seal off doubles the plug exchange. Per the declared rule repair32 is
  held.
- **Mechanism** (`support_tracer_budget.py`). Staircase faces carry the solid
  velocity, so the support acts as a conveyor: by t = 2, +0.66 grain volumes flow
  in at the top and −0.72 out at the bottom. Switching recycles both, leaving a
  net +0.05. A capacity-weighted (fluid-fraction) transport is the consistent fix
  and a multi-day operator change. Emptying, extension and face-zeroing each break
  conservation or consistency.
- **repair24 21682447** (3 h 08 min, 2,005.9 SU; balance **33,014.2 SU**), from
  `analyze_repair24.py`, against the October 5 24/d run at matched depth, each
  minus its own strip:

  | Meltwater at t = 8.3 (grain volumes) | Repaired fluid | Repaired all | October fluid |
  |---|---:|---:|---:|
  | Below 2 d | 0.357 | 0.401 | 0.603 |
  | Below 4 d | 0.914 | 0.957 | 1.139 |
  | Below 12 d | 0.023 | 0.067 | 0.122 |

  Settling is within 0.57% (16.2 d at t = 8.3). Net melt is +1.8% over the
  control. The salt audit gives −2.2×10⁻⁷. Band convection accounts for 67% of
  that drift and the quiescent strip drift for the rest. The band term
  saturates near −2×10⁻⁴, the same absolute size as in the 4× smaller dev4 box,
  which confirms it is a local grain–band event. The support content saturates near
  0.045 grain volumes and travels with the grain, so it is the whole fluid/all
  difference.
- **Open decision (user).** Either develop the interior treatment first
  (production probably after the November 6–13 downtime), or revise the rule and
  run repair32 now. Running now would score 2–8 d on both metrics, where the
  capture's 24/32 difference is 1–4% of the signal; 12 d falls below the 0.1
  scoring floor and would be reported as 0.02–0.07.
- **Decision (user, same evening):** run repair32 now. The revised rule is fixed
  in report §6 before submission. **repair32 21695024** (5 nodes, 18 h,
  11,520-SU cap) is queued.

**Update 2026-10-27: repair32 and the 24/32 screen.**
- **Run.** 21695024 (13 h 53 min, 8,887.8 SU; balance 24,126.4 SU) reached
  t = 8.3 cleanly.
- **Screen** (`compare_repair_p2.py`, rule declared before submission):
  - settling 0.43%, pass;
  - fluid penetration 3.5 / 2.2 / 3.6 / **7.2%** at 2 / 4 / 6 / 8 d;
  - heat flux ≤ 4.9%;
  - salt flux **5.5–40%** at 8–16 d;
  - tracer flux **6.8–173%**.
  **Fail.**
- **Exact attribution.** All-cell minus fluid is the support content below the
  grain level, so the 32−24 differences split into a support part (−0.020
  grain volumes at the fluid maxima) and a wake-plus-rim part (−0.007 to
  +0.0005). The 32/d grain releases about 0.016 grain volumes of rim tracer at
  8–12 d; the 24/d grain holds 0.045–0.055.
- **Against October:** the absolute 8-d difference is unchanged (0.017). Salt
  flux improved everywhere.
- **Health.** Liquid-tracer undershoots (−0.03 after t ≈ 4) sit at the grain's
  upper surface: the central face flux drains cells next to the support's
  retained tracer.
- **Standing results** at both resolutions:
  - settling;
  - meltwater carried below 4 d: 0.985 grain volumes (wake plus rim; fluid
    0.94–0.96);
  - below 8 d: 0.26 (fluid 0.22);
  - below 12 d: 0.02–0.07.
- **Next.** A capacity-weighted interior treatment is required before the
  fluid-only metric and the deep fluxes can converge; then rerun the pair
  (about 10.9k SU).

**Update 2026-10-27, night: interior-treatment prototype.**
- **Method.** `proto_capacity_transport.py` models a 2-D disk accelerating out
  of a tracer layer, with a stream-function flow, central fluxes and the
  solver's RK3.
- **S0 reproduces the failure.** The build_v4 treatment's retention converges
  as resolution^0.5.
- **S6 is chosen.** It uses exact cut-cell fractions and openings, the
  open-face flux, merging of cells with θ < 0.5, and the per-stage exact
  swept blocking with a per-step open mask.
  - Retention drops 50–100×.
  - Fluid transport moves +1.0% / +2.0% at 2 / 4 d from 24 to 32/d, at first
    order.
  - Uniform fields hold to ±0.3%; conservation is exact.
- **What failed:**
  - smooth capacities (inside the solid they retain; outside it they suppress
    the dragged layer);
  - the A·u flux form (violates the GCL);
  - sharp cut cells without merging (unstable);
  - per-stage open masks (inconsistent with the low-storage RK3).
- **Plan:** build_v5 (geometry, content-form tracer, then salinity) and dev6;
  details in report §6.
- **Solver adaptation (2026-10-28, build_v5b).** The first build failed its
  smoke run in three ways:
  - open covered faces fed the non-rigid IBM interior flow into cells of zero
    capacity;
  - the tracer saw the grain one RK stage late;
  - plain CG stalled on capacities down to 10⁻¹⁰.

  The prototype had none of these issues: its interior was exactly rigid, and
  its geometry was known in advance. build_v5b:
  - predicts each stage's grain path over the transport interval;
  - closes every face covered for the whole step;
  - projects the tracer face velocity on a shell around the grain, so that the
    cut-cell volume balance holds exactly at every stage;
  - solves with Jacobi PCG;
  - merges in up to two hops.

  The retention criterion became content held by closed cells, because the
  support column includes real fluid inside the inner half of the cut cells.
- **Smoke 2 passed (2026-10-29, 21740327, t = 0.5).**
  - Every non-tracer field and the grain path are bit-identical to dev4 A4.
  - A uniform tracer stays uniform to 4.7 × 10⁻⁷.
  - Closed cells hold at most 2.4 × 10⁻¹¹ grain volumes.
  - The content change matches the meltwater source to 8 × 10⁻⁹ grain volumes.
  - The cells centred inside R hold a flat 0.008–0.009 grain volumes, the real
    fluid of the cut cells, where build_v4's capture had grown to 0.027.

  The full dev6 round decides retention and transport at t = 2 and both
  resolutions.
- **Rim diffusion weight (2026-10-29, build_v5c).** The tracer's cut-face
  diffusion was weighted by the liquid fraction C_L on top of the exact opening.
  C_L is 0 inside r ≤ R and 1 − C_S in the tail, so the grain counted twice: the
  area-weighted mean weight on cut faces was 0.70. build_v5c uses the non-ice
  fraction, which is 1 next to the grain. The first full-round submission
  (21755488/89) was cancelled before it started. Smoke 3 (21755845) passed:
  the fix moves the tracer only in cut cells (≤ 1.5 × 10⁻³ by t = 0.5). The
  full round on build_v5c is 21782733 and 21782734.
- **Cut-cell salt (2026-10-30, build_v6, `sediment_cut_cell = 2`).** In PARTIES
  the Yang operator is d(WS)/dt = ∇·(Wκ∇S) − W u·∇S with W = F + δ. Next to a
  grain W = 1 + δ and the melt source is zero, so the salt scheme there is
  exactly the tracer scheme. The salt keeps W as its operator weight, and θ
  multiplies its content, source and inventory.
  - **Equivalence test.** The production box cannot test salt–tracer
    complementarity: the tracer's volume-averaged initial condition
    (flayer·(1 − S)) departs from 1 − S near the ice. dev7 therefore uses a
    no-ice twin, in which S + c must stay 1 to solver precision.
  - **Buoyancy.** Closed cells keep the salinity they had when they closed. That
    value enters the rim buoyancy, as the build_v4 plug did.
  - **Smoke (21783002, t = 0.5).** The twin keeps S + c = 1 to 1.2 × 10⁻⁶ and
    conserves salt to 4 × 10⁻¹¹. In the production box, closed cells hold
    6 × 10⁻¹¹ grain volumes of salt, and the grain path is unchanged
    (7 × 10⁻⁶ d). Full round: 21784401, 21784402.
- **Full rounds (2026-10-30).** dev6 and dev7 pass every criterion.
  - **Tracer transport.** 24/32 below 2 d agree to 0.81%. The cut-cell excess
    exceeds build_v4's fluid value by about what build_v4's support had
    captured.
  - **Salt.** The twin holds S + c = 1 to 1.2 × 10⁻⁶ through t = 2. The salt
    change below 2 d is minus the grain volume (no salt inside) minus the
    freshwater excess. The freshwater excess agrees to 0.46% (24/32). The
    inventory drift comes entirely from the band.
  - **Next.** The cut-cell 24/32 pair (cut24/cut32 plus strips) runs under the
    October 26 rule. Submitted 2026-10-30: 21795499 (cut24), 21795500 (cut32),
    21795501 and 21795502 (strips).
- **Cut-cell pair (2026-11-01, t = 8.3).**
  - **What converged.** Settling (0.43%) and penetration at 2–8 d (≤ 1.5%).
  - **What did not.** The declared flux criterion fails at 8.1%. The largest
    difference always sits at the grain-top level (y − y_grain ≈ +0.5 d),
    where the trailing boundary layer feeds the wake.
    - At grain depth 8 d, most of it is a steep flank sampled at different
      sub-cell positions on the two grids: grain-scale window averages agree to
      ≤ 2%.
    - At 12 d the peak itself differs by about 8%, in a flux eight times weaker
      than at 8 d.
    - At Pe_S = 56.8 the salt boundary layer is about six cells thick at 24/d.
      The temperature flux (Pe_T = 10.4) agrees to ≤ 2.9%.
  - **Retired.** The rim-capture artifacts are gone: the cells centred inside R
    hold only real cut-cell fluid. Penetration below 12 d is smaller than in
    October (0.017 vs 0.023 grain volumes), because the late release of
    captured rim tracer no longer happens.
  - **User decision (2026-11-03).** Accepted, with the near-grain flux
    limitation. Visuals are in `media/cut_pair_24_32/`; the study waits for new
    allocation.

## 9. Reproduce

The source folder is organized into `inputs/`, `scripts/`, `jobs/`, `reports/`,
`results/` and `media/`. Large simulation fields remain in scratch. Run the
analysis and movie commands from the source study root:

```bash
cd PARTIES/testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 scripts/compare_yang_p2.py --out /path/to/new/scratch/analysis
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 scripts/make_refinement_videos.py 2d --out /path/to/new/scratch/videos
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 scripts/make_refinement_videos.py 3d --out /path/to/new/scratch/videos
```

Use `scripts/prepare.py --out /path/to/new/scratch/generated_inputs` to regenerate
physical templates, and `scripts/stage_case.py --out /path/to/new/scratch/stage`
to copy existing inputs/scripts/jobs into the flat layout expected by generic
launchers. The historical bounded/resume launchers keep their recorded stage
and run guards. Exact completed Yang decks are retained under
`inputs/completed_runs/`; the original checkpoints remain in scratch.

## References

- A. Jenkins, K. W. Nicholls, H. F. J. Corr (2010), [Observation and parameterization of ablation at the base of Ronne Ice Shelf](https://journals.ametsoc.org/view/journals/phoc/40/10/2010jpo4317.1.xml), *JPO* 40.
- T. Keitzl, J. P. Mellado, D. Notz (2016), [Reconciling estimates of the ratio of heat and salt fluxes at the ice–ocean interface](https://arxiv.org/abs/1606.03004).
- D. Shean et al. (2019), [Pine Island ice-shelf basal melt rates](https://tc.copernicus.org/articles/13/2633/2019/tc-13-2633-2019.html).
- E. Pierce, I. Overeem, B. Hasholt (2025), [Sediment transport by Greenland's icebergs](https://pmc.ncbi.nlm.nih.gov/articles/PMC12859035/).
- Srdić-Mitrović, Mohamed & Fernando (1999) and Abaid et al. (2004): particles crossing density interfaces.
- [TEOS-10 GSW density](https://teos-10.github.io/GSW-Python/density.html).
