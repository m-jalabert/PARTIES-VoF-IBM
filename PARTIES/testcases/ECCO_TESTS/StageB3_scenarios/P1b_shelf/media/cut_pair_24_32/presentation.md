# From a grain trapped in ice to meltwater transport by a released grain

Presentation notes for the **P1b cut-cell pair: `cut24` and `cut32`**. Prepared 16 November 2026 from the implementation roadmap, the P1b shelf record, the completed input decks, and the archived `build_v6` source.

**Main message:** a released 0.2 mm quartz grain carries meltwater downward from an idealized Antarctic ice-shelf sublayer. The principal numerical advance in this pair is a conservative moving cut-cell treatment of **salt and meltwater tracer around the grain**. Settling and integrated meltwater transport agree between 24 and 32 cells per diameter; the local trailing-side salt/tracer flux retains an approximately 8% resolution dependence.

The cut-cell method is an advance **within this project**. These runs alone do not establish that cut cells are a new numerical method in the wider literature. Momentum still uses a resolved immersed-boundary method (IBM), and the ice–water interface still uses a diffuse phase field.

## 1. Bridge from the supervisor's last update

The previous tests concerned a particle trapped in ice: holding it, melting the surrounding ice, triggering release, and checking the coupling between phase change and particle motion. They established useful numerical machinery, but also exposed limits to studying release itself.

| Earlier question | What was learned | Consequence for this pair |
|---|---|---|
| Can the code hold and release a resolved grain? | The B.2 campaign repaired phase accounting, moving-mask transport, periodic geometry and the release ramp. | Retain the validated flow/particle framework. |
| Is the absolute escape time reliable? | During escape, the IBM reaction almost cancels the buoyant weight; release timing did not converge under timestep refinement. | Do not use absolute release time as a physical result. |
| Can realistic melting release the grain within an affordable calculation? | The first physical P1a case had an incorrect diffuse-band freezing response. Even the correct melting solution required a much longer melt-out interval than the subsequent fall. | Set release as an initial condition. |
| What happens after release? | This is the P1b question: settling, meltwater transport and wake mixing while melting continues. | Start a free grain below the ice in a prescribed meltwater sublayer. |

**Suggested spoken transition:** “The trapped-particle tests established the coupling, but absolute release timing was not robust. I therefore moved to a controlled post-release problem. The new challenge was to distinguish real meltwater carried by the surrounding fluid from scalar numerically carried inside the moving grain.”

The pair ends before bottom contact. It is neither a melt-out simulation nor a simulation of the entire deposition and restratification sequence. Sources: [roadmap][roadmap], B.2 closure summary and B.3 redesign; [shelf study][shelf], §§1 and 8.14.

## 2. Which simulations are being presented?

| Run | Job | Purpose |
|---|---|---|
| `cut24` | 21795499 | Grain run, 24 cells per diameter, `build_v6` |
| `cut32` | 21795500 | Same physical problem, 32 cells per diameter, `build_v6` |
| `strip24c` | 21795501 | Grain-free background at the 24/d vertical resolution |
| `strip32c` | 21795502 | Grain-free background at the 32/d vertical resolution |

All start fresh and run to nondimensional time **8.3**, equivalent to **0.2273 s**. The pair was completed by 1 November and accepted on 3 November with the local flux limitation explicitly retained. The original 5% flux screen was not retrospectively changed into a pass.

The strip controls have only four cells in each periodic horizontal direction and the same vertical column and physical profiles as their corresponding grain run. Their horizontal integrals are scaled to the grain-box area before subtraction. They isolate the extra transport and melting caused by the grain from the evolution of the initial sublayer.

**Source precedence:** the completed decks and archived solver describe these runs. Early setup text in the roadmap/shelf document contains historical settings: `darcy_tau = 1e-3`, duration 30, and a masked salinity formula do **not** describe the final cut-cell pair. The archived `case.json` is useful for physical scaling but also contains old numerical settings. Sources: [submission plan][plan], [cut24 input][input24], [cut32 input][input32], [diagnostic report][diag].

## 3. Physical problem, scales and notation

The box represents a short, initially quiescent segment below a flat Antarctic ice-shelf base. A single free sphere settles from rest through a cold, fresh sublayer into saltier water. Melting remains active. There is no imposed horizontal current or pressure-gradient forcing.

### 3.1 Dimensional quantities and why they were chosen

| Quantity | Value used | Rationale and scope |
|---|---|---|
| Sea pressure | 700 dbar | A selected shelf-cavity case; used to construct the density fit and liquidus. It is a fixed thermodynamic reference pressure, not a simulated 700 dbar pressure drop across the millimetre box. |
| Mixed-layer Conservative Temperature | 0 °C | Provides warm water relative to the pressure-dependent freezing point. It defines the far-water profile, not a maintained warm bottom-wall condition. |
| Mixed-layer Absolute Salinity | 34.85 g/kg | Saline ambient-water reference and salinity scale. |
| Friction velocity used in profile design | 0.005 m/s | Sets the initial diffusive-layer thicknesses through a three-equation interface calculation. No corresponding shear is imposed during the DNS; this is a slack-current initial-value model. |
| Transfer coefficients | Γ_T = 0.011; Γ_S = 3.1 × 10⁻⁴ | The project's Jenkins et al. (2010) parameterization supplies the initial interface state. They are setup coefficients, not fitted to the grain-transport results. |
| Grain | Diameter d = 0.0002 m; density 2650 kg/m³ | Idealized quartz fine sand. The small size produces a low-Reynolds-number settling problem that can be resolved with the available grid. This is one representative size, not a sediment-size distribution. |
| Reference water density | 1031.1641 kg/m³ | Density at the selected mixed-layer state; used consistently in particle density ratio and buoyancy scaling. |
| Kinematic viscosity ν | 1.8 × 10⁻⁶ m²/s | Prescribed constant cold-water property. |
| Thermal diffusivity κ_T | 1.4 × 10⁻⁷ m²/s | Prescribed constant thermal property. |
| Physical salt diffusivity used to design the initial layer | 1.0 × 10⁻⁹ m²/s | Used in the three-equation salt-layer thickness. The evolved salt field uses a larger diffusivity, explained below. |
| Heat capacity; latent heat | 3991.868 J/(kg K); 333500 J/kg | Set the solver's Stefan number using Conservative Temperature. |

These are scenario and model choices, not a site-specific reconstruction. The physical state, fitting errors and derivation are recorded in [case.json][case] and [prepare.py][prepare].

### 3.2 How the interface state and initial layer were constructed

The setup script solves the following dimensional three-equation balance for interface salinity S_b, interface temperature T_b and ice melt speed w_b:

$$
T_b=T_f(S_b,p_0),
$$

$$
\rho_i w_b S_b=\rho_0 u_*\Gamma_S(S_M-S_b),
$$

$$
\rho_0 c_{p,\mathrm{setup}}u_*\Gamma_T(T_M-T_b)
=\rho_i w_b\left[L+c_i(T_b-T_{i,\infty})\right].
$$

The setup calculation uses ρ_i = 917 kg/m³, c_i = 2009 J/(kg K), T_i,∞ = −20 °C and c_p,setup = 3974 J/(kg K). The last value is the coefficient in `prepare.py`; the DNS Stefan number uses the heat capacity in the table above.

This gives:

| Derived setup quantity | Value |
|---|---|
| S_b | 21.30253 g/kg |
| T_b | −1.670132 °C |
| Interface freshwater fraction 1 − S_b/S_M | 0.3887365 |
| Three-equation melt speed | 1.10845 × 10⁻⁶ m/s ≈ 34.98 m/year |
| δ_T = κ_T/(u_*Γ_T) | 2.54545 mm = 12.7273 d |
| δ_S = D_S,physical/(u_*Γ_S) | 0.645161 mm = 3.22581 d |

**Interpretation:** these balances prepare the initial state. The DNS subsequently computes its own melt source. The 35 m/year value is not imposed as a constant melt rate. Also, −20 °C belongs only to this setup balance: the simulated 2d-thick ice block starts uniformly at T_b and has an insulated top.

### 3.3 Nondimensionalization

Use d as length scale, S_M = 34.85 g/kg as salinity scale, and ΔT = T_M − T_b = 1.670132 K:

$$
\theta=\frac{T-T_b}{\Delta T},\qquad s=\frac{S_A}{S_M},\qquad
U_0=\sqrt{g\beta S_M d},\qquad t_0=\frac{d}{U_0}.
$$

Here β = 7.8023923 × 10⁻⁴ (g/kg)⁻¹ is obtained from the fitted haline density slope. Thus U_0 = **7.30407 mm/s** and t_0 = **27.3820 ms**. Coordinates and time below are nondimensional unless units are shown; y points upward.

| Symbol | Meaning |
|---|---|
| **u** = (u,v,w), p | Fluid velocity and pressure; v is vertical velocity |
| θ, s, c | Temperature, liquid salinity, passive meltwater tracer |
| C_L, C_S, φ_i | Diffuse liquid, sediment and actual ice fractions; outside the sediment support, φ_i = 1 − C_L − C_S |
| f | Non-ice fraction used by scalar operators: C_L + C_S outside support and 1 inside sediment support |
| W = f + δ | Yang salt capacity, with δ = 10⁻⁶ |
| α | Exact volume fraction of a Cartesian cell outside the geometric sphere |
| A_f | Exact fraction of a Cartesian face open outside the sphere |
| m | Local melt source per unit nondimensional time; positive for melting |
| **X**_p, **U**_p, **Ω**_p | Grain centre, translational velocity and angular velocity |

The code calls the cut-cell fraction `scc_theta`; this document uses **α** so it cannot be confused with temperature θ. The geometrical α and diffuse C_L are different quantities. In particular, f = 1 inside a grain does **not** give it liquid volume: α = 0 there excludes scalar content.

## 4. Governing equations of the actual model

These equations separate the continuum model from the moving cut-cell discretization. The cut-cell equations in §5 are essential to describing the numerical simulations; copying the roadmap's older Stage-A salt equation would omit the main change.

### 4.1 Incompressible flow, buoyancy and ice rigidity

In the fluid, the nondimensional Boussinesq equations are

$$
\nabla\cdot\mathbf u=0,
$$

$$
\frac{\partial\mathbf u}{\partial t}
+\nabla\cdot(\mathbf u\mathbf u)
=-\nabla p+\frac{1}{Re}\nabla^2\mathbf u
-b(\theta,s)\,\widehat{\mathbf y}
-\frac{\chi_i}{\tau_D}\mathbf u
+\mathbf f_{\mathrm{IBM}}.
$$

The grain's no-slip motion is enforced by IBM. The implementation masks/interpolates scalar buoyancy on the staggered fluid faces near the grain. The ice penalty is implicit, with τ_D = **10⁻⁴**. Its hard face mask χ_i is 1 for ice fraction above **0.9**, and 0 otherwise, with sediment-support/halo exclusions so that the rock is not treated as ice. The linear-system diagonal contains `2*χ_i/darcy_tau` in the solver's RK/CN assembly.

Both phase density coefficients and both phase viscosity coefficients are 1 (`rho1 = rho2 = mu1 = mu2 = 1`). Consequently, there is no artificial high ice viscosity in this pair. Boussinesq thermal/haline density differences act through b, while ice rigidity comes from penalization. Surface-tension forcing is not a mechanism of this study.

The fitted nonlinear equation of state is

$$
b(\theta,s)
=-\beta_T\left|\theta-T_{md,0}-a_{md}s\right|^q+\beta_Ss,
$$

with q = 2, β_T = 0.0007031911, β_S = 1, T_md,0 = 2.54472194 and a_md = −4.75943176. A spatially constant density offset is absorbed into pressure. With this haline scaling, no additional G* multiplies b; G* appears in the particle gravity input. The tracer does not enter the EOS.

**Why nonlinear?** The initial sublayer approaches a salinity-dependent density maximum at 700 dbar. The project's quadratic fit represents this curvature; its recorded maximum density error over the fitted liquid states is 0.0437 kg/m³. `richardson = {0,0,0}` does not switch buoyancy off: the compiled `EOS_NONLINEAR` path supplies it. Sources: [case.json][case], [Velocity.c][velocity], [momentum solver][momentum].

### 4.2 Resolved particle motion

A physical statement of the coupled rigid-sphere equations, using dimensional quantities in this block, is

$$
\frac{d\mathbf X_p}{dt}=\mathbf U_p,\qquad
m_p\frac{d\mathbf U_p}{dt}
=\mathbf F_h+(\rho_p-\rho_0)V_p\mathbf g+\mathbf F_c,
$$

$$
I_p\frac{d\boldsymbol\Omega_p}{dt}=\mathbf T_h+\mathbf T_c,
\qquad V_p=\frac{\pi d^3}{6},\qquad I_p=\frac{m_pd^2}{10}.
$$

Here F_h is the hydrodynamic force with the reference hydrostatic contribution separated, and T_h is the hydrodynamic torque. IBM supplies the fluid–particle interaction; its numerical force evaluation includes the treatment of fluid represented inside the immersed solid. Contact forces/torques are part of the particle framework but do not define the pre-contact results reported here.

The surface condition is

$$
\mathbf u=\mathbf U_p+\boldsymbol\Omega_p\times(\mathbf x-\mathbf X_p)
\quad\text{on the sphere}.
$$

The nondimensional inputs are ρ_p/ρ_0 = **2.56991116** and **grav** = (0, −36.7764188, 0). The grain is released from the beginning (`F_release = -1`). A settling correlation is used only as a scale estimate in the setup; it is **not** the drag law advancing this resolved sphere.

### 4.3 Stationary ice phase field and phase change

The actual-ice transport formulation evolves φ_i, excluding sediment from the meltable phase. Since `ice_phase_advection = 0`, its schematic continuum form outside the sediment is

$$
\frac{\partial\phi_i}{\partial t}
=\frac{1}{Pe_{CH}}\nabla^2\mu_i-m,
\qquad
\mu_i=\phi_i^3-\frac32\phi_i^2+\frac12\phi_i-Cn^2\nabla^2\phi_i.
$$

The discrete CH operator uses no-flux treatment at the sediment support and conservative boundedness corrections. **There is no u·∇φ_i term in these runs.** The shelf can melt and the diffuse interface can relax, but fluid motion does not advect ice into a wake.

The liquidus and superheat melt law are

$$
\theta_L(s)=T_{melt}-\Lambda s,
$$

$$
m=\frac{St}{Pe_T\,\varepsilon}
\big[\theta-\theta_L(s)\big]\,w_\Gamma,
\qquad
w_\Gamma=\frac{C_L(1-C_L)}{\sqrt2\,Cn}
\quad\text{away from sediment}.
$$

Here T_melt = 0.7276761985, Λ = 1.190446005 and ε = `melt_band_eps`. The sediment-aware implementation uses

$$
w_\Gamma=\frac{C_L\max(0,1-C_S-C_L)}{(1-C_S)\sqrt2\,Cn}
$$

outside support, with a denominator safeguard, and sets m = 0 in sediment-support cells. The grain cannot melt. Positive superheat produces melting; negative superheat permits freezing.

The linear liquidus is fitted through the interface state and the mixed-layer freezing state at 700 dbar, so θ_L(S_b/S_M) = 0. Its recorded maximum fitting error over 10–35 g/kg is 0.0281 K. Sources: [VOF_DIFFUSE.c][phase], [case.json][case].

### 4.4 Temperature and latent heat

$$
\frac{\partial\theta}{\partial t}+\nabla\cdot(\mathbf u\theta)
=\frac{1}{Pe_T}\nabla\cdot(k_r\nabla\theta)-\frac{m}{St}.
$$

The thermal diffusivity ratio is **1 in ice and water** in this pair (`kappa_ice_ratio[0] = 1`). The sediment conductivity and volumetric heat-capacity ratios are also set to 1, and particle heating iterations are disabled. This is an idealized thermal treatment, not a resolved conjugate heat-transfer model using quartz and glacier-ice properties. Temperature does **not** use the new moving cut-cell scalar scheme.

The same discrete m is used for phase change, latent heat and tracer generation. The latent term is **negative** when ice melts. The plus sign printed in roadmap §G.4 is inconsistent with its description as a sink; `Conc_add_latent_heat_RHS` confirms the minus sign used here. Source: [Conc.c][conc].

### 4.5 Salinity in the ice–water band

Away from the grain, the implemented Yang finite-interface operator is

$$
\frac{\partial s}{\partial t}+\nabla\cdot(\mathbf u s)
=\frac{1}{Pe_S W}\nabla\cdot(W\nabla s)-\frac{s\,m}{W},
\qquad W=f+10^{-6}.
$$

This transports **liquid salinity**, diffuses it with a capacity-weighted operator, and dilutes it when fresh ice melts. `liquid_referenced_salinity = 0` is correct here because s already is liquid salinity; dividing it by C_L again would be wrong. The small δ regularizes the ice-side operator.

The monitored salt inventory with the moving grain is Σ αWs ΔV. It is not exactly conserved by the entire ice-band algorithm: convection acts on s, whereas inventory carries W. For α = 1, multiplying the equation above by W gives

$$
\partial_t(Ws)+\nabla\cdot(W\mathbf u s)
=Pe_S^{-1}\nabla\cdot(W\nabla s)
+s(\partial_tW-m)+s\,\mathbf u\cdot\nabla W.
$$

The last terms explain why strict global salt conservation cannot be claimed for a changing diffuse band. The campaign budget identifies band convection as the main excess drift; the cut-cell repair removes the moving-grain contribution. Source: [Conc.c][conc], [diagnostic report][diag].

### 4.6 Passive meltwater tracer

Away from the grain, the tracer follows

$$
\frac{\partial c}{\partial t}+\nabla\cdot(\mathbf u c)
=\frac{1}{Pe_C}\nabla\cdot(f\nabla c)+m,
\qquad Pe_C=Pe_S.
$$

New meltwater supplies tracer through +m; the initial sublayer already contains tracer. The field is passive: freshening drives buoyancy through s, so adding buoyancy from c would count it twice. Near the grain, the transported quantity is αc and the open-face scheme below replaces whole-cell transport.

The identity s + c = 1 is a strong **no-ice twin test** when the two fields start complementary. It is not an exact global identity for this production case, because c is initially masked by the ice-layer fraction and salt/tracer have different ice-band equations.

## 5. Main numerical advance: moving cut cells for salt and tracer

### 5.1 Why the previous scalar treatment was inadequate

The earlier scheme used a diffuse/staircase sediment support. Initially, approximately 0.29 grain volumes of tracer could be represented inside the grain. Emptying and sealing that support fixed the initial plug but did not fix moving-cell transport: as the grain crossed cells, approximately 0.05 grain volumes of tracer were captured in its rim. That tracer could remain attached or be released at different depths on the two grids.

This contaminated the physical question. A meltwater signal below a chosen depth could come from the surrounding fluid or from artificial scalar storage in the solid. Refinement of that scheme failed the 8d penetration criterion and produced salt/tracer flux mismatches as large as 173% in the weak deep signal.

### 5.2 Geometric volume and face openings

For cell i and face f,

$$
\alpha_i(t)=\frac{|V_i\setminus V_p(t)|}{|V_i|},\qquad
A_f(t)=\frac{|\mathcal A_f\setminus V_p(t)|}{|\mathcal A_f|}.
$$

The sphere–cell/face intersections supply the actual available fluid volume and open area. “Exact geometry” here distinguishes these intersections from diffuse or staircase masks; path integration and linear solves still have finite tolerances.

The scalar inventories are

$$
Q_c=\sum_i\alpha_i c_i\Delta V_i,\qquad
Q_s=\sum_i\alpha_iW_i s_i\Delta V_i.
$$

A closed cell has no physical scalar inventory even if its stored field value is nonzero. Conversely, a cell whose centre lies inside the sphere may contain genuine fluid in its outside corner. Its nonzero αc must not be labelled artificial retention.

### 5.3 Fluxes consistent with a moving impermeable sphere

Let O_f be the mask that closes faces covered for the entire timestep, and let ũ_f be the face-normal scalar-transport velocity after a local consistency projection. An instantaneous interpretation of the open volumetric flux per full face area is

$$
J_f=O_f\left[\widetilde u_f-(1-A_f)\,\mathbf U_p\cdot\mathbf n_f\right].
$$

The implementation integrates the blocking term along the predicted grain path at every RK stage:

$$
B_f=\int_{\mathrm{stage}}(1-A_f(t))\,\mathbf U_p(t)\cdot\mathbf n_f\,dt.
$$

The tracer balance can therefore be read schematically as

$$
\frac{d(\alpha_i c_i)}{dt}
=-D_i(J_fc_f)
+\frac{1}{Pe_C}D_i(A_f f_f G_fc)+m_i.
$$

Here D_i is the finite-volume face divergence and G_f the face gradient. Scalar face values use central interpolation. This is a balance-level description; the code assembles the swept B_f contribution with its low-storage RK coefficients rather than replacing it by an endpoint estimate.

For salt, the corresponding operator has content α_i s_i on the time diagonal, diffusive term

$$
\frac{1}{Pe_S W_i}D_i(A_fW_fG_fs),
$$

and source −α_i s_i m_i/W_i. Salt inventories and cell merging use αW. Near the sphere, f ≈ 1, W ≈ 1 + δ and m = 0, so salt and tracer obey the same moving-boundary transport scheme. Away from the sphere, α = A = 1 and the existing ice-band operators remain.

**Why not simply multiply velocity by A?** The IBM velocity represents flow on the full Cartesian face, including its solid-covered part. Subtracting the swept solid flux, using a consistent stage geometry and projecting the transport velocity enforces the volume balance

$$
\frac{\alpha_i^{new}-\alpha_i^{old}}{\Delta t_{stage}}
+D_i(J_f)=0
$$

in its actual stage-weighted discrete form. A uniform scalar then remains uniform as the sphere moves. The naive A_f u_f substitution did not satisfy this consistency requirement in the campaign prototype.

### 5.4 What makes the scheme work in the coupled solver

| Component | Purpose |
|---|---|
| Predicted grain path at each RK stage | Align scalar transport with the moving geometry; successive capacities match. |
| Faces closed for the whole timestep | Prevent non-rigid IBM interior velocities from feeding zero-volume cells; retain consistency with reused RK convection terms. |
| Local scalar-velocity projection | Enforce the moving-volume balance in a shell around the grain. This corrects transport velocities, not the momentum solution. |
| Diffusion weighted by A_f and the **non-ice** fraction | Exclude the solid once. Multiplying by diffuse C_L as well would count sediment twice and reduce rim diffusion. |
| Conservative merging for α < 0.5 | Avoid the small-cell explicit-advection instability; merge toward a more-fluid neighbour in at most two hops. |
| Jacobi-preconditioned conjugate gradient | Solve the diffusion system despite the large range of cut-cell capacities. |
| Capacity floor 10⁻¹⁰ | Numerical regularization of closed-cell diagonals; not physical fluid inside the sphere. |

For a merge group, the shared value preserves Σ αc for tracer and Σ αWs for salt. The implementation uses a four-cell projection shell, relative projection tolerance 10⁻¹⁰, and 16 path subintervals with eight Gauss points each for swept blocking. These are numerical controls, not environmental parameters.

**Defensible novelty statement:** “We coupled conservative moving cut-cell salt and tracer transport to the existing IBM particle and melting phase-field solver. The treatment removes artificial scalar storage in the moving grain and substantially improves the refinement agreement of meltwater transport.” Sources: [cut-cell implementation][scc], [geometry routines][geometry], [diagnostic report][diag], §6.

## 6. Inputs actually used, with justification

### 6.1 Physical dimensionless inputs shared by both runs

| Input/group | Value | Definition or reason |
|---|---|---|
| `Re` | 0.811563066 | U_0d/ν; set by the haline velocity scale, not by terminal settling speed. |
| `Pe[0]` | 10.43438227 | Pe_T = U_0d/κ_T; Pr = ν/κ_T = 12.8571. |
| `Pe[1]`, `Pe[2]` | 56.80941459 | Salt and tracer share Pe = Re × 70 to compare their transport consistently. |
| `stefan` | 0.01999083834 | St = c_pΔT/L; latent heat dominates sensible heat. This convention is the reciprocal of a latent/sensible Stefan definition. |
| `rho_s`, `rho_prImp` | 2.569911156 | Quartz/reference-water density ratio. |
| `grav` | {0, −36.77641879, 0} | G* = gd/U_0² = 1/(βS_M); gravity points downward. |
| `T_melt`, `liquidus_slope` | 0.7276761985; 1.190446005 | Pressure-specific liquidus fit, described in §4.3. |
| `eos_q`, `eos_betaT`, `eos_betaS` | 2; 0.0007031911; 1 | Quadratic EOS fitted to this pressure and T/S range. |
| `eos_Tmd0`, `eos_Tmd_slope` | 2.54472194; −4.75943176 | Salinity-dependent density maximum. |
| `kappa_ice_ratio` | {1, 0, 0} | Equal thermal diffusivity in ice/water; zero ice diffusivity for the ordinary tracer operator. Yang salt separately retains δ regularization. |
| `richardson`, `V_s0` | {0, 0, 0}; {0, 0, 0} | EOS supplies buoyancy; no independently imposed scalar settling. |

The derived Galileo number is **Ga = Re√[(ρ_s − 1)G*] = 6.1666**. The setup's Schiller–Naumann estimate gives Re_p ≈ 1.73 and settling speed ≈ 15.6 mm/s. These provide scale checks. They must not be confused with the input Re = 0.812 or presented as measured terminal-speed validation.

**Reduced salt diffusivity model.** Sc_sim = 70 implies

$$
D_{S,sim}=\nu/70=2.5714\times10^{-8}\ \mathrm{m^2/s},
$$

which is **25.7 times** the physical salt diffusivity used to design the initial profile. Heat still diffuses faster than salt: Le = Pe_S/Pe_T = **5.4444**. The reduced Sc makes the grain's scalar boundary layer computationally accessible and is identical in both runs. It is a deliberate compromise, not a physical molecular-diffusivity match. The pair tests refinement at this Sc; it does not establish convergence toward physical oceanic Sc or an oceanic flux law.

Using physical D_S for the initial δ_S but enhanced D_S for evolution also means the initialized salt profile is not a steady flux-matched solution of the evolved model. The short simulation window and matched strip controls make its transient evolution measurable; they do not remove this modelling assumption.

### 6.2 Geometry and initial/boundary conditions

| Input | Actual setting | Reason |
|---|---|---|
| Box | 0 ≤ x,z ≤ 8; 0 ≤ y ≤ 22 | 1.6 × 4.4 × 1.6 mm physically; resolves the short post-release descent. |
| Ice | Initial interface y = 20; ice to y = 22 | 4 mm water column and 0.4 mm ice layer. |
| Sphere | Centre (4, 19.15, 4), radius 0.5 | Top is 0.35d = 70 μm below the initial interface, clear of the main diffuse band; grain begins within the fresh sublayer. |
| Initial velocities | Fluid and grain at rest | Controlled response to gravity and the initial stratification. |
| Horizontal boundaries | Periodic x and z | One grain per 8d × 8d periodic area. Periodic-image/confinement effects are part of the model; no box-size convergence is established by this pair. |
| Vertical velocity boundaries | No slip at top and bottom | Finite column with stationary boundaries. |
| Vertical scalar boundaries | Zero normal gradient for θ, s and c | No externally maintained heat or salt flux during the run; evolution starts from the prescribed profiles. |
| Grain release | `F_release = -1` | Free from t = 0; stored shell/ramp parameters do not define a melt-out event here. |

With ζ = max(20 − y, 0), the actual initialization is

$$
f_{layer}(y)=\frac12\left[1-\tanh\left(\frac{y-20}{2\sqrt2\,Cn}\right)\right],
$$

$$
\theta_0=\operatorname{erf}(\zeta/\ell_T),\qquad
s_0=s_b+(1-s_b)\operatorname{erf}(\zeta/\ell_S),
$$

$$
c_0=f_{layer}(1-s_b)\left[1-\operatorname{erf}(\zeta/\ell_S)\right],
$$

where ℓ_T = **14.3611894**, ℓ_S = **3.63993280**, s_b = **0.611263506** and ℓ = 2δ/(√π d). This choice reproduces the initial three-equation wall gradients when paired with the physical diffusivities.

Salt is **unmasked** in the Yang initialization, including its artificial extension into ice. This extension is not physical salty ice; its inventory is weighted by W. Tracer retains the layer mask. Inside the geometric grain, zero α removes both scalar inventories without requiring stored values to be zero. Source: [Initial_Conditions.c][initial].

### 6.3 What changes between 24/d and 32/d?

| Numerical input | `cut24` | `cut32` | Reason |
|---|---:|---:|---|
| Cells per d | 24 | 32 | Resolve the same sphere more finely. |
| Grid NXM × NYM × NZM | 192 × 528 × 192 | 256 × 704 × 256 | Same physical domain. |
| Total cells | 19,464,192 | 46,137,344 | Cost rises by 64/27 before timestep/solver effects. |
| h/d | 1/24 | 1/32 | Physical spacing 8.333 / 6.25 μm. |
| `Cn` | 0.03125 | 0.0234375 | Cn/h = 0.75 on both grids; the physical diffuse band narrows with refinement. |
| `melt_band_eps` | 0.0625 | 0.046875 | ε = 2Cn = 1.5h on both grids. |
| `Pe_CH` | 28.8 | 38.4 | Same campaign scaling: Pe_CH × Cn = 0.9. |
| `default_dt` | 0.0005 | 0.00025 | Smaller starting step on the fine grid. |
| `max_dt` | 0.005 | 0.0025 | Halved timestep cap for refinement; 0.1369 / 0.06846 ms physically. |
| `cfl` | 0.3 | 0.3 | Adaptive timestepping (`constant_dt = 0`). |
| `time_max` | 8.3 | 8.3 | Common pre-contact interval, 227.27 ms. |
| Field interval | 0.1 | 0.1 | 2.7382 ms; 84 saved times including t = 0. |
| MPI ranks | 640 | 640 | Execution setting, not a physical parameter. |

The comparison is a **combined grid, timestep and interface-width refinement screen**. It does not independently measure spatial order, timestep error or a sharp-interface limit. The choices preserve band resolution in grid cells while reducing h, ε and the timestep cap. Two levels support the reported agreement, not a general asymptotic convergence proof.

### 6.4 Repair and cut-cell switches shared by both runs

```ini
[phase_change]
yang_salt_transport = 1
liquid_referenced_salinity = 0
meltwater_tracer = 1
yang_support_capacity = 1
sediment_scalar_seal = 1
sediment_tracer_init_zero = 1
ice_phase_advection = 0
sediment_salt_audit = 100
sediment_cut_cell = 2

[vof]
darcy_tau = 0.0001
```

| Choice | Justification |
|---|---|
| Yang salt operator | The campaign's 1-D binary-Stefan gate reproduced the front coefficient to about 0.2%; earlier default variants had substantial band errors. |
| `yang_support_capacity = 1` | Prevents sediment from being interpreted as partial ice in the Yang capacity; also required by cut-cell mode. |
| `sediment_cut_cell = 2` | Applies moving cut cells to both salt and tracer. Mode 1 applies only to tracer. |
| `sediment_scalar_seal = 1` | Retained repair setting; geometric openings replace the older seal for the cut-cell fields. |
| `sediment_tracer_init_zero = 1` | Retained in the deck, but initial zeroing is bypassed in cut-cell mode: zero capacity excludes the solid inventory. |
| `ice_phase_advection = 0` | Models a stationary shelf and removes unphysical advection of the diffuse ice tail into the grain wake. |
| τ_D = 10⁻⁴ | In the dev4 mini-box, reduced early bulk-ice/domain speed from about 3.03% to 0.33%; a numerical rigidity control, not a measured ice permeability. |
| `sediment_salt_audit = 100` | Budget diagnostics every 100 steps; does not change the physical model. |

The build enables `VOF_DIFFUSE_SEDIMENT_SCALAR_SUPPORT` alongside the resolved-particle, phase-change, actual-ice-transport and nonlinear-EOS features. Scalar advection is central; time integration uses RK3 with Crank–Nicolson diffusion. Pressure tolerance is 10⁻¹⁰, scalar/velocity CG tolerance 10⁻⁷, and CH tolerance 10⁻¹¹; iteration caps are 2500, 2500 and 3000 respectively. Three ghost layers support the cut-cell neighbourhood operations. Source: [archived Boundary.h][boundary] and the completed input decks.

## 7. Measurements, validation and results to show

### 7.1 What “meltwater carried below a depth” means

For depth D below the initial interface, the reported excess tracer volume is

$$
\mathcal M_D(t)=\frac{1}{V_g}
\left[\sum_{20-y_i>D}\alpha_i c_i\Delta V_i
-r_A\sum_{20-y_i>D}c_{i,control}\Delta V_{i,control}\right],
\qquad V_g=\pi/6,
$$

where r_A is the grain-box/control horizontal-area ratio. The control is evaluated at the same physical time as its grain run. The two resolutions are then compared at matched **grain depth**, avoiding an artificial difference from slightly different settling times.

This is excess meltwater **present below a plane**, not a cumulative one-way crossing count. Peaks at different planes may occur at different times; their reported maxima need not decrease monotonically with depth. The initial grain already lies 0.85d below the interface and displaces tracer, so the excess also accounts for the grain's excluded volume.

The plotted fluxes are liquid-weighted horizontal **advective covariance** profiles,

$$
\mathcal F_q(y)=\langle vq\rangle_L-\langle v\rangle_L\langle q\rangle_L,
\qquad q\in\{\theta,s,c\}.
$$

They are not total advective-plus-diffusive interface fluxes. The existing diagnostic uses C_L weights outside the sediment support for these profiles, whereas the penetration inventory uses exact αc. These distinct measurement conventions are retained by the declared scorer. Sources: [comparison script][compare], [profile implementation][profiles].

### 7.2 Evidence that the cut-cell machinery works

| Test | Reported result | What it establishes |
|---|---|---|
| Uniform tracer, dev6 | Maximum departure 2.8 × 10⁻⁶ | Moving-volume consistency at solver accuracy. |
| No-ice salt/tracer twin, dev7 | max\|s + c − 1\| ≈ 1.2 × 10⁻⁶ | Salt and tracer share the intended transport next to the grain. |
| Closed-cell tracer content | ≤ 2.5 × 10⁻¹¹ grain volumes | Interior storage artifact removed. |
| Mini-box transport below 2d at t = 2 | 24/32 difference 0.81%, versus 2.62% for build_v4 | Improved transport agreement before the full pair. |
| Regression/passivity tests | Required regressions bit-identical; tracer-only change leaves other fields identical | Numerical change is localized as intended. Salt itself remains dynamically active through buoyancy. |

Use [Cut_cells_validation.png](Cut_cells_validation.png) or its [PDF](Cut_cells_validation.pdf).

### 7.3 Full-pair agreement and physical signal

| Quantity | 24/32 difference | Interpretation |
|---|---:|---|
| Settling speed | 0.43% | Passes the declared 2% screen. |
| Meltwater penetration below 2/4/6/8d | 1.4 / 0.4 / 0.8 / 1.5% | Passes the declared 5% screen where signal exceeds 0.1 grain volumes. |
| Worst scalar flux-profile mismatch | 8.1% | Fails the original 5% flux screen; localized near the grain's trailing top at depths 8–12d. |
| Temperature covariance flux | 1.4–2.9% | Passes the screen. |
| Salt/tracer wake window averages | 0.6–2.6% | Better agreement away from the local grain-top peak. |
| Penetration below 12d | 4.7% | Reported, but below the 0.1-grain-volume scoring floor. |

The difference measures are normalized maxima over the comparison window/profile, as defined in the scorer; 8.1% is a refinement discrepancy, not a rigorous error bound relative to an exact solution.

Reported peak excess meltwater volumes are approximately **0.43, 0.97, 0.57, 0.21 and 0.017 grain volumes below 2, 4, 6, 8 and 12d**, respectively. The main physical result is that a grain transports roughly one grain volume of meltwater below 4d, with a much smaller deep signal.

At the grain's trailing side the salt/tracer boundary layer is only about six cells thick at 24/d. At grain depth 12d, the near-grain flux peak is about 8% higher at 32/d. Quote the **32/d profile** for this local quantity and retain its unresolved refinement uncertainty. This does not invalidate the better agreement of integrated transport or settling.

Salt-inventory drift is approximately 2.2 × 10⁻⁷ at 24/d and 1.2 × 10⁻⁷ at 32/d; matched strips drift 6.6 × 10⁻⁸ and 5.3 × 10⁻⁸. The excess is attributed to the ice-band convection mechanism, not retained salt inside the grain. The full-pair tracer minimum is about −7.7 × 10⁻⁸.

**Result to defend:** “The cut-cell scheme removes artificial rim capture. At the adopted reduced Schmidt number, settling and integrated meltwater transport are consistent between the two resolutions. The remaining discrepancy is local scalar-flux resolution on the trailing side.” Source: [diagnostic report][diag], November 1 results and November 3 acceptance.

## 8. Suggested presentation sequence and existing visuals

| Slide | Main point | Material |
|---|---|---|
| 1 | From trapped-grain tests to a post-release question | §1; state why release time is no longer a deliverable. |
| 2 | Physical setup and forcing | §§2–3 and 6.2; [2D still](Cut_cells_2D_still.png). |
| 3 | Governing physics | Flow/IBM, stationary ice phase field, latent heat, Yang salt and passive tracer equations in §4. |
| 4 | Parameter choices and compromises | §6; distinguish physical inputs, derived scales and numerical controls; explicitly mention Sc = 70. |
| 5 | Why cut cells were necessary | §5.1; scalar stored inside the old moving support contaminated transport. |
| 6 | How the moving cut-cell scheme works | α, A_f, swept blocking, volume consistency and merging in §5. |
| 7 | Numerical validation | [Validation figure](Cut_cells_validation.png). |
| 8 | Meltwater transported by the settling grain | [2D movie](Cut_cells_24_vs_32_2D.mp4), [3D movie](Cut_cells_24_vs_32_3D.mp4). |
| 9 | Refinement results and remaining limitation | [Pair summary](Cut_cells_pair_summary.png), also available as [PDF](Cut_cells_pair_summary.pdf). |

The movies show each run minus its own background, paired by nearest saved grain depth. They cover 0–227 ms of simulation time but play for about 40 s. The panels are not necessarily at identical physical times. The [media README](README.md) documents colour scales, isosurfaces and pairing.

For the discussion, keep three limits visible: **no prediction of absolute release time; reduced-Sc idealized physics rather than a site-specific ocean flux law; and no claim that every local flux is converged to 5%.** A separate physical-Sc/box-size study and independent timestep/interface-width tests would answer questions this pair was not designed to settle.

## 9. Sources and reproducibility pointers

The requested starting documents are [YANG_ECCO_IMPLEMENTATION_ROADMAP.md][roadmap] and [YANG_ECCO_B3_P1b_SHELF.md][shelf]. Their later dated updates control over the older design paragraphs. The equations and final inputs above were cross-checked against the archived build and completed jobs; no new simulations were run for these notes.

- [Cut24 completed input][input24] and [cut32 completed input][input32]: exact run parameters.
- [Cut-pair submission plan][plan]: build, switches and case identities.
- [Physical case record][case] and [setup script][prepare]: parameter derivation; historical numerical fields are superseded by the completed decks.
- [Diagnostic and cut-pair result report][diag]: defect attribution, method development, validation and the accepted limitation.
- [Cut-pair comparison script][compare]: definitions of the scored measurements.
- [Archived phase solver][phase], [scalar solver][conc], [cut-cell transport][scc], [geometry][geometry], [initialization][initial], [velocity/EOS][velocity], [momentum solve][momentum] and [profile diagnostics][profiles]: implemented equations and conventions.

The source-code and completed-run links below point to the checksum-verified Anvil project archive, copied from the original scratch runs on 29 November 2026. If presenting away from this filesystem, carry this document together with the figures and retain the run/job identifiers as provenance.

[roadmap]: /home/x-mjalabert/PARTIES/docs/md_files/NASA-JPL/YANG_ECCO_IMPLEMENTATION_ROADMAP.md
[shelf]: /home/x-mjalabert/PARTIES/docs/md_files/NASA-JPL/YANG_ECCO_B3_P1b_SHELF.md
[case]: ../../inputs/case.json
[prepare]: ../../scripts/prepare.py
[diag]: ../../reports/RESULTS_DIAG_20261025.md
[compare]: ../../scripts/compare_repair_p2.py
[plan]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/submit_cut_pair_20261030/plan.json
[input24]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/run_cut24_21795499/parties.inp
[input32]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/run_cut32_21795500/parties.inp
[boundary]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Include/Boundary.h
[phase]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Eulerian/VOF_DIFFUSE.c
[conc]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Eulerian/Conc.c
[scc]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Eulerian/SedimentCutCellFields.c
[geometry]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Eulerian/SedimentCutCell.c
[initial]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/IO/Initial_Conditions.c
[velocity]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Eulerian/Velocity.c
[momentum]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Eulerian/lsolver/msolve_cg.c
[profiles]: /anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/build_v6/src/Eulerian/post_processing.c
