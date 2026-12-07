# Equation → source traceability (sub-step 0e, criterion C5)

Every numbered equation of article §2–3 against the frozen build `build_jfm_v6`
(`/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/builds/build_jfm_v6/src_build_v6.tar.gz`,
sha256 `ee479fe4…`; binary sha256 = ledger `infra.build_jfm_v6.sha256`), the R0 decks and the set-up
script. Checked 2026-12-07 by reading the source; the compile flags are those of
`Boundary.scenario.h` (identical to `src/Include/Boundary.h`, checked).

| Eq. | Content | Source (file : function / line) | Deck keys | Verified |
|---|---|---|---|---|
| (2.1)–(2.2) | three-equation interface state | P1b `scripts/prepare.py : three_equation()` (gsw `CT_freezing`, brentq); c_p' = 3974 literal | — (set-up only) | salt balance `wb = u*Γ_S(S_M−S_b)/(ρ_i/ρ_w S_b)` and heat balance as written |
| (2.3) | initial θ, s, c | `IO/Initial_Conditions.c : Conc_init_ice_sublayer()` (kinds 36/37/38) | `conc_init_type {36,37,38}`, `sublayer_ell_T/S`, `sublayer_s_interface`, `theta_ice`, `cbd0`, `cbd5` | s unmasked when `yang_salt_transport = 1`; c = F_layer(1 − s_liq/cbd5); F_layer = ½[1 − tanh((y − y_I)/(2√2 Cn))] |
| (2.7) | continuity / projection | `Eulerian/Pressure.c : Pressure_set_RHS, Pressure_project_velocity`; HYPRE PCG+PFMG (run log) | `P_CG_ETOL` | run log: "PCG+PFMG converged to 9.8e-11" |
| (2.8) | momentum: buoyancy | `Eulerian/Velocity.c` lines 2236–2335 (`EOS_NONLINEAR` block) and 2353–2454 (`rhs_v += 2 c_term_v richardson_0 unit_gravity_y`; `richardson_0 = 1` under EOS) | `richardson {0,0,0}` (unused under EOS) | sign: b > 0 heavier, force −b e_y |
| (2.8) | momentum: Darcy term | `Eulerian/lsolver/msolve_cg.c` lines 121–138, 329–383 (`2 φ/darcy_tau` on the diagonal; hard threshold) ; `Eulerian/Include/VOF_DIFFUSE.h : DIFFUSE_ICE_PENAL_THRESHOLD_VAL 0.9` | `darcy_tau` | implicit, face mask χ = [φ_face > 0.9] |
| (2.8) | IBM force | `Lagrangian/Lagrangian.c : Lagrangian_force (multidirect loops), Lagrangian_force_individual` | `N_forcing_loops = 1` (run log "Extra forcing loop iterations: 1"); no marker retraction | — |
| (2.9) | EOS b(θ, s) | `Eulerian/Velocity.c` line 2297: `conc_total = −betaT·(θ − Tmd0 − slope·s)² + betaS·s` | `eos_q`, `eos_betaT`, `eos_betaS`, `eos_Tmd0`, `eos_Tmd_slope` | `liquid_referenced_salinity = 0`, so s is not divided by F |
| (2.10) | Newton–Euler | `Lagrangian/Lagrangian.c : Lagrangian_integrate_particle_motion`; `Lagrangian/Particle.c` line 683: I_p = ρ_s (8/15) π R⁵ = m d²/10 | `rho_s`, `grav`, `F_release = −1` | release ramp inactive for F_release ≤ 0 (`Particle_release_by_interface` returns; `Lagrangian.c` 1131–1142) — the draft's ramp sentence was removed |
| (2.11) | Cahn–Hilliard of the ice | `Eulerian/VOF_DIFFUSE.c : diffuse_step_ice()` (no advection when `ice_phase_advection = 0`, lines 2252–2263; implicit biharmonic `VOF_DIFFUSE_solve_implicit_biharmonic`); potential `c³ − 1.5c² + 0.5c − Cn²∇²c` (lines 1188, 1209, 1230) | `Cn`, `Pe_CH`, `ice_phase_advection = 0`, `ch_tol` | melt enters ice with the opposite sign (comment above `diffuse_step_ice`) |
| (2.12) | melt rate, liquidus | `Eulerian/VOF_DIFFUSE.c : VOF_DIFFUSE_compute_melt_rate()` (coeff = St/(Pe_T ε), w = f(1−f)/(√2 Cn); sediment variant w = f·max(0, 1−C_S−f)/(1−C_S); m = 0 where C_S ≥ cutoff) | `stefan`, `Pe[0]`, `melt_band_eps`, `T_melt`, `liquidus_slope` | — |
| (2.13) | heat with latent sink | `Eulerian/Conc.c : Conc_add_latent_heat_RHS()` (`rhs −= (1/St)(γ m + ζ m_old)`) | `kappa_ice_ratio {1,…}`, `conductivity_s`, `vol_heat_cap_s` = 1 | ratios 1: same κ and heat capacity in ice, water, grain |
| (2.14) | Yang salt | `Eulerian/Conc.c : Conc_compute_yang_salt_source()` (src = −S m/(F + δ)), `Conc_add_yang_salt_RHS()`; δ default `IO/Input.c` line 132 (1e-6) | `yang_salt_transport = 1`, `Pe[1]` | diffusion implicit (`CONC_FULLY_IMPLICIT`), weight W (`CONC_VOF_PHASEWEIGHTED`) |
| (2.15) | meltwater tracer | `Eulerian/Conc.c : Conc_add_meltwater_RHS()` (`rhs += γ m + ζ m_old`) | `meltwater_tracer = 1`, `Pe[2]` | same m as (2.11)–(2.14) |
| (3.1) | α, A_f | `Eulerian/SedimentCutCell.c : scc_box_sphere_volume, scc_face_open, scc_rect_disk_area`; `SedimentCutCellFields.c : SCC_update_geometry` | `sediment_cut_cell = 2` | exact sphere–box and sphere–rectangle intersections |
| (3.2) | open-face flux, swept blocking | `SedimentCutCell.c : scc_swept_blocking` (GL8 × `SCC_NSUB 16`); `SedimentCutCellFields.c : scc_face_covered, scc_stage_path, SCC_update_geometry` (faces closed for the step, `SCC_MASK_MARGIN`) | — | — |
| (3.3) | volume balance / projection | `SedimentCutCellFields.c : SCC_project` (`SCC_PROJ_PAD 4`, `SCC_PROJ_TOL 1e-10`) | — | dev6 health: residual ≤ 9.999e-11 |
| (3.4) | cut-cell scalar update, merging, PCG | `SedimentCutCellFields.c : SCC_add_rhs, SCC_merge, scc_merge_weight (`SCC_THETA_MERGE 0.5`; αW for salt)`; `Conc.c : Conc_scc_diagonal, Conc_solve_pcg_scc` (Jacobi PCG); floor `Include/SedimentCutCellFields.h : SCC_THETA_FLOOR 1e-10` | `sediment_cut_cell = 2` | salt content α s, diffusion weight A_f W_f / W_i, source −α s m / W, inventory α W s (presentation §5.3) |

Statements in the text that are modelling choices, not code (no row needed): the three-equation
model is used only for the set-up (§2.2); the grain − control convention (§2.5).

**Corrections made while tracing (draft → text):**
1. The release ramp does not act when `F_release = −1`: "held at rest for the first 50 steps" was
   removed; "the grain is free from the first timestep".
2. The Breugem inner-fluid (rigid-body) treatment could not be confirmed in the source in the time
   available; the text cites Breugem (2012) for the multidirect forcing only.
3. The salt step is advanced for s (not in content form ∂(Ws)/∂t).
4. Cut-cell salt content is α s (inventory and merging α W s), not α W s.
5. The τ_D comparison with the viscous cell time was wrong (factor ≈ 14, not two orders); the
   sentence now compares τ_D with the timestep only.
