# S11 · Four-disk stacks with the corrected particle coupling

**27 November 2026.** The s3q dry drop passed both checks: free fall 0.9984 g (original solver 0.9985) and equal-height rebound 0.8974 (prescribed 0.90). The 70° fixed pair, the first full run with all corrections, gives 1.070 against 1.007 at equilibrium (+6.2%), with apparent angles of 69.5°. On D/h = 100, 20° and 40° are at rest 3.4 gravitational times after release and the dry stack follows the S9 spreading, with less kinetic energy after its floor impacts. Three runs on node112 lost a day because all four jobs there were pinned to the same cores. A fine-grid 60° fixed pair has been added. [Status on 27 November](#status-on-27-november)

**26 November 2026.** The line force is correct at every tested angle on both grids. The remaining difference from the equilibrium bridge is in the pressure load. At 20° and 40° it shrinks with resolution. At 75° it has not been shown to. A fourth coding error was found in the S10 dry fix: with the density-weighted interior momentum, every disk fell at 0.952 g in air. Binary s3q corrects it. The four-disk study restarts on s3q with all three corrections on, at D/h = 100 for six cases and D/h = 150 for the two angles that bracket the S9 transition. A gate job cancels the free-disk runs before release if the s3q dry drop fails. [S10 force balance](S10_FORCE_BALANCE_REPORT.md) · [S9 pilots](S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#four-disk-outcomes-on-23-november)

## Decision on the two-disk forces

S10 found and corrected three accounting errors. None of them changes the fluid fields.

| Error | Effect on fixed pairs | Correction |
|---|---|---|
| Line force integrated over the storage plane as well (s3m) | Line load doubled | s3n: physical cells only |
| Flat-wall line weight integrates to 1/2 per crossing | Line load halved | s3p: `[vof] ccf_disk_rim = 1`, band at the nominal radius |
| Particle momentum coupling in planar 2D | Dry rebound 1.069 against 0.90 prescribed | s3o: `[particle] ibm_face_reaction = 1`, `ibm_weight_interior = 1` |

The first two errors cancel to within 1–5% at D/h = 100. The S9 pilot forces (s3m) were 4.787, 3.817, 2.061 and 0.623 at 20°, 40°, 60° and 75°. The corrected coarse totals are 4.645, 3.652, 2.048 and 0.609. The S9 static outcomes therefore did not rest on a wrong pull. The coupling error affected the moving cases (75°, dry).

The corrected totals are the recorded fluid reaction plus the nominal-radius line load, in force per span. The buoyant weight of one disk in air is W′ = (2.655 − 0.0012) π/4 = 2.084 on the same scale.

| Angle | Equilibrium | D/h = 100 | D/h = 150 | Excess at D/h = 150, in W′ |
|---|---:|---:|---:|---:|
| 20° | 4.006 | 4.645 (+16%) | 4.020 (+0.3%) | +0.007 |
| 40° | 3.114 | 3.652 (+17%) | 3.297 (+5.9%) | +0.088 |
| 60° | 1.784 | 2.048 (+15%) | — | — |
| 75° | 0.600 | 0.609 (+1.5%) | 0.683 (+14%) | +0.040 |

Further code changes are not the next step, for three reasons.

- **On the fine grid the solver transmits the load of the bridge it actually has.** At 40° the recorded reaction plus line gives 3.297. The fitted menisci give 3.290. The residual excess over nominal is in the bridge shape and pressure jump, not in the transfer to the disks.
- **That shape error shrinks with resolution at wetting angles.** The 40° pressure–curvature mismatch falls from 0.565 to 0.094 between grids, and the excess from 17% to 6%. At 20° the fine total is within 0.3%.
- **At 75° the error is in a small difference of two loads, and it is not shown to converge.** Refinement raised the excess from 1.5% to 14%. Restoring the coarse interface width on the fine grid moves the total from 0.685 to 0.649. Grid spacing and width each move it by about 0.04, through the pressure load. The fine excess is 0.04 W′. Between 60° and 75° the equilibrium pull falls by 0.079 per degree, so this is about 1° of contact angle. On the coarse grid the 60° excess is worth about 3°. The measured pressure jump exceeds the one implied by the meniscus curvature by 10–14% in all three 75° runs (2.41 against 2.17, 2.25 against 2.03, 2.43 against 2.13). At 40° the same mismatch falls from 12% to 4.6% with refinement. The source of the 75° mismatch is not identified.

These errors are reported as an uncertainty on the transition angle. They do not yet justify a new force model. 60° has not been run on the fine grid. The code question reopens if the four-disk outcome at 60° or 75° changes between D/h = 100 and 150.

## Weight error in the interior-momentum option

The S10 dry drops were compared by their rebound at equal height. Their fall had not been checked. Fitting dv/dt over t = 0.2–0.6 before the impact:

| Build and options | dv/dt (g) |
|---|---:|
| Physical, cylinder in air with added mass | −0.99910 |
| s3m original | −0.99854 |
| s3o face reaction only | −0.99850 |
| s3o interior weighting only | −0.95168 |
| s3o both, either time step | −0.95260 |
| **s3q both** (t = 0.002–0.0155, first check) | **−0.99891** |

The mixture density inside a disk is ρ = C_L + C_S + ρ_g C_G, so it falls below 1 across the diffuse rim. With `ibm_weight_interior`, the interior momentum is weighted by that density. The gravity split still subtracted the fictitious mass M/ρ_s, the full volume at liquid density. In the drop_both field at t = 0.1 the mean density over the disk's volume fraction is 0.878. The momentum term therefore lost 12% of the fictitious interior mass, but the weight term did not. The split predicts a fall of (2.655 − 1 + 0.878)/2.655 = 0.954 g, against 0.9526 measured. For a wet stack this makes every grain about 5% lighter, enough to bias a stand/fail comparison.

s3q accumulates the same density-weighted mass, Σ vf ρ_face dV on the v faces, and uses it in the gravity split when the option is on. With the option off the code path is unchanged. [Interior integral](../../../../PARTIES/src/Lagrangian/Interpolate.c) · [Gravity split](../../../../PARTIES/src/Lagrangian/Lagrangian.c) · [Build record](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/bin/parties_s3q.info)

Job 564020 repeats the combined dry drop with s3q to t = 1.5. Its equal-height rebound decides whether the 0.897 of S10 survives a correct weight.

## Runs submitted on 26 November

All runs use s3q with `ccf_disk_rim = 1`, `ibm_face_reaction = 1` and `ibm_weight_interior = 1`. The disks, water, floor, μᵣ = 0.1, 0.05 D gap, hold to t = 2 and end at t = 12 are those of S9. 70° is new. It splits the 60°–75° interval, where the equilibrium pull falls from 0.86 to 0.29 W′ per contact. [Generator](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/tools/gen_S11_four_disk.py) · [Run ledger](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S11_four_disk/submitted.txt)

| Job | Run | Grid | Ranks |
|---|---|---|---:|
| 564021 | four_dry | D/h = 100, dt 5×10⁻⁵ | 8 |
| 564022–564026 | four20, four40, four60, four70, four75 | D/h = 100, dt 5×10⁻⁵ | 8 |
| 564027, 564028 | four60_h150, four75_h150 | D/h = 150, Cn = 0.75 h, dt 2.5×10⁻⁵, Ndt_coll 20 | 12 |
| 564029 | pair70 | Fixed pair, D/h = 100, t = 1.5 | 8 |
| 564030 | gate | After 564020 | 1 |

The hold prescribes the grain motion, so it does not depend on the coupling. The gate job runs [check_S11_drop.py](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/scripts/check_S11_drop.py) on the s3q drop. It requires a fall of 0.997–1.001 g and an equal-height rebound of 0.85–0.92. On failure it cancels every free-disk S11 run. The 70° pair does not depend on the gate. S9 took 2.5 days per D/h = 100 run on 8 ranks. The D/h = 150 runs cost about 4.5 times as much per rank-step.

## What the set decides

- **Corrected against S9 at D/h = 100.** The pull is nearly the same, so a change in outcome comes from the coupling and the weight.
- **Transition bracket.** The 60°, 70° and 75° outcomes give the stand/fail angle on the coarse grid, with an uncertainty of about 3° from the pull bias.
- **Resolution.** If 60° and 75° give the same outcome on both grids, the bracket is resolution-independent and the full columns can follow on the coarse grid. If not, the pressure-load convergence becomes the limiting question, and the next step is a D/h = 200 fixed pair at 60° and 75°.

## Status on 27 November

**Gate.** Gate job 564030 did not run. When the drop finished, the 60° fine run took the freed slot under the `gpu` limit of 8 running jobs per user, so the free-disk runs released at t = 2 without the gate. The same check was then run by hand on the completed drop and passed. The gate job was cancelled. [Gate result](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S11_four_disk/gate.json)

| Drop, s3q, both corrections | Value | Required |
|---|---:|---|
| Free fall over t = 0.2–0.6 | −0.99839 g | −1.001 to −0.997 |
| Equal-height rebound | 0.89736 (v_in −1.2589, v_out 1.1297) | 0.85–0.92 |

The rebound is unchanged from s3p (0.89735), so the S10 rebound result holds with the correct weight. The impact time is back to the original t = 1.262.

**70° fixed pair (job 564032, D/h = 100, all corrections).** Mean attraction over the last 0.5 gravitational times: 1.0695 ± 0.0002, against 1.0070 at equilibrium (+6.2%). The pair residual is below 0.4% of σ. The apparent angles are 69.55° on both menisci. On the coarse grid the corrected excess is therefore +15% at 60°, +6.2% at 70° and +1.5% at 75°.

**Four-disk progress at 12:25 Pacific.** No run has a warning in its log.

| Run | t | Since release |
|---|---:|---|
| four_dry | 6.97 | All four initial links lost, width 3.51 D |
| four20 | 5.42 | At rest: largest displacement 3.8×10⁻⁷ D, all links held |
| four40 | 5.51 | At rest: 3.7×10⁻⁷ D, all links held |
| four60_h150 | 1.08 | Hold |
| four60, four70, four75, four75_h150 | 0.003–0.10 | Hold, after the binding fix below |

The dry stack matches the S9 width and height to 0.01 D through t = 6.9. Its kinetic energy at t = 6.9 is 0.143 against 0.222 in S9, consistent with impacts that no longer gain energy.

**Core binding on shared nodes.** node112 does not confine jobs to their allocated cores, and each `mpirun` bound its ranks from core 0. The 60°, 70°, 75° and 75° fine runs shared cores 0–11 for 23.5 h. 75° ranks got 2% of a core, and 75° reached only t = 0.003. On 27 November every rank on node112 was rebound in place with `taskset` to a separate allocated core. Progress was kept, and all 36 ranks now run at full speed. The other nodes showed no overlap with other users' processes. The S11 job scripts and generator now launch with `mpirun --bind-to none`, so restarts cannot repeat this.

| Run | Steps/s after the fix | Time left |
|---|---:|---|
| four20, four40 | 1.29 | ~28 h |
| four60, four70 (node112) | 0.98 | ~2.8 days |
| four75 (node112) | 0.86 | ~3.2 days |
| four60_h150 | 0.55 | ~9.2 days, past its 10-day walltime |
| four75_h150 (node112) | 0.49 | ~11.3 days, past its 10-day walltime |

**Fine runs moved to `batch`.** Both D/h = 150 runs were moved to `batch` on 20 ranks with a 20-day walltime. The copies were submitted first, and the originals were cancelled only after the copies were measured faster over 8 minutes.

| Run | Job | Start | Steps/s, copy against original | Expected end |
|---|---|---|---:|---|
| four75_h150_b | 564475 | Fresh from t = 0; the original had reached t = 0.05 and had no later checkpoint | 0.71 against 0.46 | ~5 December |
| four60_h150_b | 564477 | Resume_10 (t = 1.0, still in the hold); the original had reached t = 1.12 | 0.75 against 0.58 | ~4 December |

A restart needs `[simulation] resume = 1`, and the last `Resume_N.h5` must be renamed to `Resume.h5`. A first copy (job 564476) had only a symlink and `resume = 0`. It started from t = 0 and was cancelled after 5 minutes. The corrected copy continued at t = 1.00098, step 40040. Cancelling the 75° original also freed 12 cores on node112 for the three D/h = 100 runs there.

**Fine 60° fixed pair.** Job 564474 (`batch`, 8 ranks, D/h = 150, Cn = 0.75 h, dt 2.5×10⁻⁵, t = 1.5) gives the lower angle of the bracket a fine-grid calibration. [Generator, `--pair60-fine`](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/tools/gen_S11_four_disk.py)

## Status on 28 November

**Fine 60° fixed pair (job 564474, D/h = 150, all corrections).** Mean attraction 1.8993 ± 0.0017 against 1.7843 at equilibrium (+6.4%; +15% on D/h = 100). The pair residual is below 10⁻⁹ σ, and the apparent angles are 59.19° on both menisci. On the fine grid the excess is +0.3%, +5.9%, +6.4% and +14% at 20°, 40°, 60° and 75°. The error therefore shrinks with refinement at 60° as at 20° and 40°. Only 75° does not.

**Completed four-disk runs (t = 12, D/h = 100, no CFL warnings).**

| Case | First initial link lost | Width at t = 12 (D) | Height at t = 12 (D) | Peak speed over last t_g (√gD) | Fluid-side liquid drift | S9, same case |
|---|---:|---:|---:|---:|---:|---|
| Dry | t = 2.031 | 4.953 | 1.423 | 0.756 | — | 5.030 D, 1.707 D, 1.343 |
| 20° | None | 2.200 | 2.089 | 1.4×10⁻⁵ | 3.86% | Stood, 3.88% |
| 40° | None | 2.200 | 2.089 | 9.2×10⁻⁶ | 0.96% | Stood, 0.95% |

At 20° and 40° the result is the S9 result: no disk moved more than 4×10⁻⁷ D after release. The dry stack ends lower and slower than in S9 (peak speed 0.76 against 1.34 √gD). That is consistent with floor impacts that no longer gain energy. Its minimum surface gap was 0.04996 D and its largest mechanical overlap 1.3×10⁻⁴.

**Running at 19:50 Pacific.**

| Run | t | State | Expected end |
|---|---:|---|---|
| four60 | 5.92 | At rest, all links held (largest displacement 3.4×10⁻⁷ D) | ~30 November |
| four70 | 5.92 | At rest, all links held (9.4×10⁻⁷ D) | ~30 November |
| four75 | 6.69 | Folding: two of four links lost, width 2.71 D | ~30 November |
| four60_h150_b | 2.69 | At rest 0.7 t_g after release | ~6 December (0.61 steps/s) |
| four75_h150_b | 2.08 | Just released, speeds 1.5×10⁻³ √gD | ~5 December (0.74 steps/s) |

On D/h = 100 the 75° stack folds as in S9, but slightly earlier: its first link was lost at t = 5.29 against 5.48. At t = 6.5 its width is 2.66 D against 2.62 D in S9. 70° stands so far. On the coarse grid the transition therefore lies between 70° and 75°, where the corrected pull falls from 1.07 to 0.61 (0.51 to 0.29 W′).

## Status on 29 November

**Fine 75° run: pressure-solver breakdown at t = 2.88, restarted.** Job 564475 stopped at step 115182, 0.88 t_g after release. In that step the HYPRE PCG solve for pressure returned after 2 iterations with a relative residual of 0.98. The same solve had converged normally in the stage before (7–9 iterations, residual ~10⁻⁷). The velocity divergence jumped from 3×10⁻⁸ to 0.47. The divergence loop brought it down to 3.8×10⁻⁷ but stopped at its iteration limit, so the run aborted. Nothing physical changed at that step:
- the gaps were all at the 0.05 D mechanical value;
- the grain forces were steady;
- the liquid and gas regions kept the same topology and areas;
- the top row was rolling steadily at 0.018 √gD.

This is a linear-solver breakdown of the same kind as the S2 square-pore failure. Restarts here are bitwise reproducible, so the run was continued from Resume_25 (t = 2.5) on 40 ranks instead of 20. That changes the domain partition and its round-off. [Restart folder](/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S11_four_disk/four75_h150_c)

**Fine 60° run moved to a whole node.** The 20-rank copy averaged 0.61 steps/s on a shared node. It was continued from Resume_35 (t = 3.5) on 40 ranks on node36. Both 40-rank runs reach 1.42 steps/s, and the 20-rank copy was cancelled at t = 3.80. Restart helper: `gen_S11_four_disk.py --restart <src> <dst> <n> <ranks> <note>`.

**Early motion after release.** The largest grain speed in √gD:

| Run | t = 2.2 | 2.4 | 2.6 | 2.8 |
|---|---:|---:|---:|---:|
| 75°, D/h = 100 | 4.4×10⁻³ | 9.8×10⁻³ | 1.4×10⁻² | 1.9×10⁻² |
| 75°, D/h = 150 | 3.9×10⁻³ | 7.9×10⁻³ | 1.2×10⁻² | 1.7×10⁻² |
| 70°, D/h = 100 | 1.3×10⁻⁶ | 5.5×10⁻⁷ | 7.5×10⁻⁷ | 8.0×10⁻⁷ |
| 60°, D/h = 100 | 4.6×10⁻⁷ | 3.7×10⁻⁷ | 5.3×10⁻⁷ | 6.9×10⁻⁷ |
| 60°, D/h = 150 | 3.2×10⁻⁷ | 4.4×10⁻⁷ | 4.2×10⁻⁷ | 4.6×10⁻⁷ |

On the fine grid the 75° stack departs the same way as on the coarse grid, about 15% more slowly, consistent with its 12% larger pull. Whether it folds on the fine grid is decided only once it loses a link. On the coarse grid the 75° fold lost its first link at t = 5.29.

**Coarse runs at 11:30 Pacific.** 60° (t = 8.83) and 70° (t = 8.82) are still at rest, with all links held and largest displacements of 3.4×10⁻⁷ D and 9.4×10⁻⁷ D. 75° (t = 9.99) has folded into a stack 3.05 D wide. The three should finish on 30 November. The fine 60° and 75° runs should reach t = 12 around 2 December.

**Update at 14:40 Pacific.** The restarted fine 75° run passed t = 2.88 cleanly (now t = 2.89, no solver warnings); the top row continues smoothly at 0.0188 √gD. Fine 60° is at t = 3.89, at rest. Coarse 60° and 70° are at t = 9.40, still at rest. In the coarse 75° fold the top-right grain fell off the stack: floor impact at t = 8.87 at 0.99 √gD, rebound ratio 0.905, then 0.894 at the second impact (prescribed 0.90), so the bouncing loses energy as it should. Its sideways jump at t = 9.70 is a contact with grain 1 (logged contact force, grain 1 recoils at −0.05 √gD), not a spurious kick. Checkpoints are written every 0.5 t_g (resume_every = 5), so a repeat failure would lose at most ~4 h.

## Status on 30 November

**D/h = 100 set complete (t = 12, no CFL warnings).** 60° and 70° stood, with largest displacements of 4.3×10⁻⁷ D and 9.5×10⁻⁷ D. 75° folded: first contact lost at t = 5.29, final width 3.10 D. Its top-right disk fell to the floor and rebounded at 0.905 and then 0.894 of its impact speed (prescribed 0.90). The transition on the coarse grid lies between 70° and 75°, as in S9.

**Both D/h = 150 runs stopped on the pressure solver.** 75° stopped at t = 3.50 and 60° at t = 5.68.

| Runs | Pressure solves above tolerance | Most projection passes in one stage |
|---|---:|---:|
| JCP half-cylinder, 30° and 60° | 36%, 33% | 8, 7 |
| S11 60° and 75°, D/h = 100 | 0%, 0% | 1, 2 |
| S11 60° and 75°, D/h = 150 | 44%, 54% | 11, 11 |

The divergence loop aborts after 11 passes, and it tested that limit before testing convergence. In two of the three fine-grid crashes (t = 2.88 and t = 3.50) the 11th pass had met the 10⁻⁶ divergence, at 3.8×10⁻⁷ and 8.9×10⁻⁸. The pressure accumulates over the passes, so every completed step is correct. A run that needs extra passes is slower, not wrong. The minimum mixture density in the fine-grid fields is ρ_g = 0.0012, with none negative.

**Binary s3r** (s3q plus two changes in `Temporal_int.c` and `lsolver/psolve_hypre.c`):
- the loop tests convergence before the pass limit;
- a PCG + PFMG solve that stops above tolerance is redone with a Galerkin PFMG, then with SMG.

The Galerkin PFMG stopped at the identical residual every time, so the non-Galerkin coarse operators are not the cause, and that step should be removed. SMG met the tolerance in 3–4 iterations on all 384 fallbacks in the two restarted fine runs, and no step needed a second pass. Runs that never miss the tolerance, such as all D/h = 100 runs, are unchanged by construction. A bit-for-bit rerun check is still to do.

**Fine runs cancelled.**
- 75° on node117: one pressure solve took 11 s, against 0.08 s for the same solve on node115.
- 60° on node115 (from t = 5.5): cancelled at t = 5.51 at the user's request.
- The fine 75° stack had followed the coarse path to t = 3.50, 11% slower. Its fold is not confirmed on D/h = 150.

**Results package:** `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/analysis/figures/S11_results/` (README, five figures, CSV tables). Script: `analysis/scripts/analyze_S11_results.py`.

## Closed on 1 December

S11 is closed. The D/h = 100 set stands as reported on 30 November. None of its runs had a PFMG miss, so neither the s3s solver clean-up nor the fallback fix of `c2d2b282` touches it.
- **s3r became s3s** (commit `43e49618`) without the Galerkin step. It is bitwise identical to s3r over the fine 60° fallback window.
- **The 75° pressure-jump bias of ~11% was tested in S12** (CH wall term in the CSF potential) and kept as a limitation.
- **A JCP regression** then found and fixed an abort in the s3s fallback, which had kept a broken SMG result over a better PFMG one.

Details: [S12 report](S12_PRESSURE_LOAD_AND_JCP_REGRESSION_REPORT.md).
