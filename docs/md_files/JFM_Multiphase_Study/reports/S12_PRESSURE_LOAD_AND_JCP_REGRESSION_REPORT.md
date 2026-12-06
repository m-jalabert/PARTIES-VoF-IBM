# S12 · Pressure-load test, solver fixes and JCP regression

> **Update, 2 December 2026 (S13):** the +11% 75° jump bias below is a bulk-to-bulk pressure difference that does not reach the grains. The disks feel the pressure integrated through the meniscus, which matches σκ within 5% at 70–75°. The 40° "+12%" was a curvature-fit artefact. See the [S13 report](S13_PRESSURE_LOAD_REANALYSIS_REPORT.md).

**2 December 2026.** The code is ready for the columns. Commit `c2d2b282` reproduces both JCP moving-contact-line runs. The axisymmetric half-sphere is bit-identical to t = 0.2. The planar half-cylinder agrees to round-off up to t = 3.1 and within 3×10⁻⁶ in position to t = 5, with no pressure-solver abort. With the study settings, it gives the same results as `s3s` unless both pressure solvers miss tolerance in the same solve, which has not happened on any D/h = 100 run. [R2](#r2-check-of-the-fixes)

**1 December 2026.** The pressure-load test failed. Making the CSF and Cahn–Hilliard potentials consistent leaves the 75° jump bias at +11%. Adding the wall term to the surface-tension force overcorrects the 75° load (+60%) and worsens 40°. The 75° bias is therefore kept as a stated limitation. A regression on the JCP sinking cylinder then found three problems in the post-JCP code:
- the SMG fallback discarded a better PFMG solution and aborted runs;
- without `ccf_disk_rim`, every 2D run had half the CCF;
- `ibm_weight_interior` halves the mass of a body cut by a symmetry plane.

All three are fixed in `c2d2b282`. [S12](#s12-wall-term-in-the-csf-potential) · [R1](#r1-jcp-sinking-cylinder-with-the-post-jcp-code)

Runs: `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/{S12_psi_wall,R1_jcp_sinking,R2_fix_check}` (README in each).
Paper runs used as references, **read only**:
- `2D_TESTS/JCP_Article_Sim_2026/Cartesian_HALF_cylinder_sinking_Test1_190_05272026`;
- `2D_TESTS/JCP_Article_Sim_2026/Axisym_half_sphere_sinking_Test1_06012026`.

## Code states

| Name | Commit | Content | Status |
|---|---|---|---|
| s3r | uncommitted | s3q plus a convergence-first projection loop and a PFMG-Galerkin, then SMG, fallback | Superseded by s3s |
| s3s | `43e49618` | Galerkin retry dropped, SMG fallback, `[lsolve]` preconditioner options, HYPRE error code logged | Pushed 2026-11-30 |
| S12 test | uncommitted, `bin/parties_s3t` | s3s plus `[vof] psi_wall` | Discarded and reverted |
| **s3u** | **`c2d2b282`** | s3s plus the three fixes below | **Pushed 2026-12-01.** Not yet frozen in `bin/` |

The commit message of `c2d2b282` says "s3t", but `bin/parties_s3t` is the discarded S12 build. The study binary of `c2d2b282` will therefore be frozen as **s3u**.

## Solver clean-up (s3s)

These diagnostics come from the fine four-disk 60° stack (`four60_h150`), run from t = 0 on 12 ranks. They show that the PCG misses on the fine grid are breakdowns caused by the singular pure-Neumann null space. Pinning one cell removes every breakdown.

| Preconditioner | Solves | Above tolerance | Worst residual | Most passes per stage | Seconds per solve |
|---|---:|---:|---:|---:|---:|
| PFMG, red-black Gauss–Seidel, non-Galerkin (s3q default) | 862 | 74.6% | 0.797 | 5 | 0.166 |
| PFMG, weighted Jacobi, Galerkin | 703 | 37.4% | 0.111 | 4 | 0.183 |
| PFMG with one pinned cell | 849 | 0% | 10⁻⁷ | 2 | 0.208 |
| SMG | 604 | 0.3% | 3.1×10⁻⁵ | 2 | 0.157 |

- **s3s changes no result at its defaults.** It reproduced s3r bitwise over 1086 solves, including the 375 SMG fallbacks of the fine 60° run.
- **Coarse restarts of a moving, contacting stack are not bitwise.** The s3q control restart differs in the same way, so s3s is not the cause.
- **Pinning is not a production fix.** The constant-mode error lands as divergence at the pinned cell.
- **SMG is the better preconditioner on D/h = 150, but it is not crash-proof** (`p75_f_w2` below).

Table: `analysis/data/S11_solver_tests.md`.

## S12: wall term in the CSF potential

**Question.** The measured 75° pressure jump stays about 11% above the jump implied by the meniscus curvature, on both grids (S11 report). The Cahn–Hilliard potential contains the wall term −C_L C_S C_G, but the CSF force did not. Is that mismatch the source of the bias?

**Runs.** Nine fixed pairs from the S9 inputs, t = 0–1.5, measured over t = 1.1–1.5:
- `psi_wall = 0`: as before;
- `psi_wall = 1`: the wall term is also in the CSF potential;
- `psi_wall = 2`: the wall term is in neither.

| Run (D/h = 100) | Jump bias | Load error | Spurious speed u_max | Liquid lost |
|---|---:|---:|---:|---:|
| 75°, `psi_wall = 0` | +11.2% | +1.9% | 0.417 | 1.8% |
| 75°, `psi_wall = 1` | −3.3% | **+60.2%** | 0.302 | 1.5% |
| 75°, `psi_wall = 2` | +10.9% | +0.7% | 0.414 | 1.7% |
| 40°, `psi_wall = 0` | +12.1% | +17.9% | 0.746 | 0.0% |
| 40°, `psi_wall = 1` | **+22.6%** | **+28.2%** | 0.655 | −0.9% |

- **The `psi_wall = 0` runs reproduce the S9 pairs exactly.**
- **Consistency alone changes nothing.** With the wall term removed from both potentials (`psi_wall = 2`), the bias is unchanged, so the mismatch is not the cause.
- **`psi_wall = 1` acts as an extra wetting force.** The meniscus becomes more wetting: the curvature-implied jump falls from 2.17 to 1.66. The 75° load is then 60% high, and 40° gets worse on both measures.
- **The fine runs were cancelled at t ≈ 0.4–0.5** once the coarse result had settled the question.
  - `p75_f_w2` aborted at t = 0.31. SMG broke down on all 11 passes of one step.
  - This case has not been rerun with s3u.
- **Verdict.** The ~11% 75° jump excess appears unchanged from D/h = 100 to 150, a modelling error at the contact line, not a resolution or IBM-transfer error. It is reported as an uncertainty on the 70°–75° transition. From 20° to 60° the D/h = 150 excess is 0.3–6.4%.
- **Code.** The `psi_wall` code was reverted and is not in s3s or s3u.
- **Untested candidate.** The clip/MCL mass cycle: liquid is removed from the solid rim and refilled on every step.

Table: `analysis/data/S12_psi_wall.{md,csv}`; script `analysis/scripts/S12_psi_wall.py`.

## R1: JCP sinking cylinder with the post-JCP code

**Setup.** The planar half-cylinder of the JCP paper (Liu 2017 §6.3, Test 1, U₀ = 0.190), with the paper's inputs copied unchanged.
- Each binary was built from a `git archive` export with the paper's May 2026 `Boundary.h`: left free-slip wall, `STARTUP` on, `SUBSTEP`, `LAG_MARKER_FLAG`, `LUBRICATION_NORMAL` and `LIN_TAN` off.
- The `jcp2026-v2` control matched the paper bitwise.

| Arm (43e49618 unless noted) | Reached | Δy_c at t = 1.5 | at 3.0 | at end | max \|Δv\| / \|v\|max |
|---|---:|---:|---:|---:|---:|
| Paper inputs (CCF halved) | **abort 3.33** | −0.0626 | −0.2761 | −0.3471 | 51% |
| + `ccf_disk_rim = 1` | **abort 1.57** | +0.0019 | — | +0.0020 | 0.5% |
| + rim, PFMG only (`hypre_fallback = 0`) | 5.00 | +0.0019 | +0.0051 | +0.0163 | 2.9% |
| + rim + C1-B (`region_constraint`, `region_gas = 0`), PFMG only | 5.00 | +0.0019 | +0.0051 | +0.0165 | 3.0% |
| + rim + `ibm_weight_interior = 1`, PFMG only | 5.00 | −0.1829 | −0.5957 | −1.7088 | 174% |
| **s3u, paper inputs, fallback on (R2)** | **5.00** | −3×10⁻¹¹ | −5×10⁻¹¹ | +2×10⁻⁶ | 0.002% |

Figure: `analysis/data/R1_jcp_sinking.png` (centre, velocity, CCF force, contact-line angle β; × marks an abort).

1. **The SMG fallback caused the aborts.** When PFMG missed (e.g. at 2.5×10⁻⁴) and the SMG redo broke down (residual 1), s3s kept the SMG result. The 11 projection passes then stalled.
   - The paper binary had no fallback. It hit 19 residual-1 PFMG solves and went on.
   - The same fallback path can explain the S12 `p75_f_w2` abort, which was not rerun.
2. **Without `ccf_disk_rim`, the CCF was halved in both 2D modes.**
   - The diffuse kernel carries an inherent ½ line weight, ∫(1 − C_S) dC_S = ½.
   - `jcp2026-v2` summed the force over the z storage plane as well, counting every cell twice, and the two errors cancelled. That is why the paper results are right.
   - s3n's `Ke` clamp removed the double count and exposed the ½.
   - The rim kernel (planar only) carries the full force, so the study runs, which all use `ccf_disk_rim = 1` since S10, were not affected.
3. **`ibm_weight_interior` sums the interior mass over in-domain faces only.** A body cut by the left symmetry plane gets half its mass, so the cylinder sinks too fast. Full disks are unaffected; the s3q drop fell at 0.999 g.
4. **C1-B on liquid leaves the trajectory unchanged** (+0.0165 against +0.0163 at t = 5). It also improves conservation:

   | Fluid ∫ change at t = 5 | Rim only | Rim + C1-B | Paper |
   |---|---:|---:|---:|
   | Liquid ∫C_L | +0.0065% | −0.0012% | +0.0069% |
   | Gas ∫C_G | −0.029% | −0.0015% | −0.028% |

## Fixes in c2d2b282

| File | Change |
|---|---|
| `lsolver/psolve_hypre.c` | Keeps the lowest-residual attempt when the last fallback also misses. The residual is a global norm, so every rank takes the same branch. |
| `VOF_IBM_wetting.c` | Line weight 2 on the diffuse CCF kernel in both 2D modes, 1 with `ccf_disk_rim`. The `ccf_disk_rim` default stays 0. |
| `Lagrangian/Interpolate.c` | One collective check at start-up: abort if `ibm_weight_interior = 1` and a body is cut by the left free-slip plane. `Display_throw_error` is collective, so the first, per-rank version hung. |

**Effect on the study settings.** With `ccf_disk_rim = 1` the line weight is 1, as in s3s. The solver change acts only when both PFMG and SMG miss in the same solve, and no D/h = 100 run of S11 or S12 has had a PFMG miss (0 in 7.2×10⁵ solves per four-disk run). The S9–S11 results and the s3s settings for the columns therefore stand.

## R2: check of the fixes

| Run | Case | Result |
|---|---|---|
| `p_guard` | planar paper inputs + `ibm_weight_interior = 1` | Aborts at initialisation with the message |
| `ax_tag` | `jcp2026-v2`, axisym half-sphere, t = 0.2 | `mobile.dat` bitwise identical to the paper over 4002 steps |
| `ax_head` | 43e49618, same | F_CCF halved: 0.0351 against 0.0703 at t = 0.2 |
| `ax_fix` | s3u, same | Bitwise identical to the paper. Only F_CCF_cum differs, at 10⁻¹⁵ relative (summation order) |
| `p_fix` | s3u, planar paper inputs, no options, fallback on | t = 5 in 5.1 h, no abort; table below |

`p_fix` against the paper, from `sinking_cylinder.py` and `mobile.dat`:

| Quantity | Largest difference over t = 0–5 |
|---|---|
| Centre y | ≤ 5.5×10⁻¹¹ to t = 3.0. First exceeds 10⁻¹⁰ at t = 3.115, then max 3.0×10⁻⁶ |
| Velocity | 2.0×10⁻⁵ of the peak |
| Contact-line angle β | 9×10⁻⁴ ° |
| F_CCF / H | 0.34% (0.5555 against 0.5541 at t = 5) |
| Liquid / gas / solid ∫ | +0.006882% / −0.02796% against +0.006884% / −0.02797%; solid within 10⁻¹⁴ |

- **The new branch fired 627 times:** SMG missed and the PFMG result was kept. SMG kept its own better result 666 times.
- **The paper binary used PCG + PFMG only.** The small departure after t = 3.1 therefore comes from fallback solves that replace missed PFMG solves.
- **Output-only change.** The `f_ccf_x/y` fields now hold the full force density on the physical plane and 0 on the storage plane, where the paper's per-plane values were half. Scripts that read those fields see 2× values. Particle forces are unchanged.

## Open items

- **Freeze s3u in `bin/`.** Build `c2d2b282` with the study `Boundary.h` (`tools/build_parties.sh s3u`) before the columns.
- **Rim + C1-B on s3u.** The study options were exercised only on 43e49618 with PFMG only (R1). A rim + C1-B sinking-cylinder run on s3u with the fallback on would close that gap. It takes about 5 h on largemem and can run alongside the columns.
- **Fine-grid solver.** `p75_f_w2` (SMG primary) has not been rerun on s3u. A D/h = 150 campaign would need that check first.
- **75° pressure-jump bias (~11%).** Kept as a limitation. The clip/MCL mass cycle is the remaining untested cause.
