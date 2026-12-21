# Wet Granular Aggregate on a Wall: Simulation Plan

Working title: **Capillary cohesion and collapse of a 2D wet granular aggregate: effect of the contact angle**

Last updated: 2026-12-20

Method: diffuse-interface (Cahn–Hilliard) immersed-boundary method with continuum capillary forcing, as described in
`ARTICLE_JCP_2026/article_V2_07212026/mainV2.tex` (Jalabert & Meiburg, JCP 2026).

Code state assessed: `PARTIES/PARTIES/src` at commit `999c5c5e` (the article code, tag `jcp2026-v2`), plus commit `dc49c334` (2D contact model, which implements C4). This study is developed on branch `VoF-MaximeJalabert`. **Current code: commit `7f3014f0` (2026-12-06) = `c2d2b282` + the `[vof] rim_cycle_off_after` switch (`a21afe7e`, binary s3w).** Since 6 December the paper follows [JFM_PAPER_STUDY_PLAN.md](JFM_PAPER_STUDY_PLAN.md); Phase 0 tests run on `bin/parties_p0a` (uncommitted subgrid lubrication, [P0 report](reports/P0_SUBGRID_LUBRICATION_REPORT.md)). It reproduces both JCP moving-contact-line runs ([S12 report](reports/S12_PRESSURE_LOAD_AND_JCP_REGRESSION_REPORT.md)). The phase-change project lives on branch `PhaseChange-ECCO` and is not part of this code state.

Past article inputs used as templates: `/bigscratch/mjalabert314/2D_TESTS/JCP_Article_Sim_2026`.

Runs, analysis scripts and figures: `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY` (layout in its `README.md`). Stage reports: `reports/` next to this file.

---

## 0. Status and progress log

**21 December 2026. `p1` frozen; Phase 0 committed. 10 of 11 checks pass** ([plan §1.1](JFM_PAPER_STUDY_PLAN.md)). The restart check differs by up to 0.3% in the fluid force, because the liquid targets of the region constraint are not in the checkpoint. With the constraint off, the restart is bitwise equal. The user accepted this, with no restart allowed between a stack's release and its outcome. Stack runs will start from seeded contact gaps up to 10⁻⁴ D (user). Runs: `runs/Phase0/T5_p1_checks/`.

**20 December 2026, evening. DEM release tests done (plan §5 step 1): the stack is metastable between the sliding and rolling criterion and the static bound.** At 3 mm a sudden release folds at 71–71.5° and an undisturbed gentle one at 79–79.5° (criterion 70.4°, static bound 79.4°). The same holds for μ_r, water, gap and 1 mm. With μ_k = μ_s the range vanishes.
- The range is fragile: random velocities of 0.001 √(gD) fold every stack from 74°, and 0.01 √(gD) every stack from 71°. The criterion is therefore the practical fold angle, though larger disturbances fold up to about 2° below it.
- The contact start (C3) and the 1 mm Re (C5) do not move the transition.
- Grains overlapping by 10⁻⁴ D at release are launched at about 1 √(gD): generators must avoid it.
- Scripts, CSV and figure: `analysis/Phase0/dem_four_disk/release_tests/`. Tables and proposed decisions: [plan §3.4, §8](JFM_PAPER_STUDY_PLAN.md).
- **Decided (user):** the criterion is the practical critical angle, with the metastable range above it; contacts start sliding; 68° replaces 70° as the standing side.
- **Next:** code C1, C2, C4 and the script fixes, and build `p1`.

**20 December 2026, later. Plan rebuilt around a failure mechanism, after an independent review** ([review](reports/STUDY_REVIEW_2026-12-20.md), [plan §0](JFM_PAPER_STUDY_PLAN.md)). It replaces the story of the entry below; the seven experiments stay.
- **Question:** why does the stack fold (70–75°) while its bridges still attract (up to 82.2°) and an equilibrium still exists (up to 79.4°)?
- **Proposed criterion:** F_cap/W′ ≈ (sin α − ½ μ_r cos α)/(μ_k + ½ μ_r), for a sliding upper contact and two rolling supports. It gives 70.4° at 3 mm. It describes sustained motion, not what starts the slip.
- **Support from S11:** the upper contact slides in 28 of 28 outputs at 75° and 0 of 36 at 70°.
- **Checked against code and data:** the capillary force is logged before `DRY_COLLISION` removes it; contacts start sliding in the code but sticking in the DEM; the 1 mm DEM uses the wrong Re; the opening script has a sign error on its separate subgrid force. Only 2 of about 46,000 saved pair contacts in S4–S11 had St > 5.
- **G1:** D/h = 100 provisional at 70°, 75° and 90°; fails at 60° (−3.6°).
- **Next:** DEM release and contact-start tests, then code and check `p1` (plan §5).

**20 December 2026. Article story fixed (user); plan rewritten around it.** Order: static bridge, opening bridge, squeeze in water, impact in water, bounce on a bridge in air, four grains, column. The 0.05 D gap is a stated parameter, because it moves the angle where the pair force changes sign (model: 72° touching, 82° at 0.05 D, 96° at 0.1 D). The opening test is about θ (60°, 75°, 90°, 105° at v = 0.2): the model predicts repulsion at contact but attraction beyond ≈ 0.08 D at 90° and ≈ 0.13 D at 105°. D/h = 100 passes the proposed G1 criterion at 70°–90° but not at 60° (≈ 3.5°). Next: freeze `p1`. Plan [top, §1.4, §2.7, §2.8, §5](JFM_PAPER_STUDY_PLAN.md).

**16 December 2026. Phase 1 batch 2 done: from 60° to 120° the pair force converges to the bridge model; 45° keeps an excess of +0.4σ; 30° is not steady on the fine grids.** All 16 runs reached t_max with a clean exit. `analysis/Phase1/pairs/pair_force.py` now covers 25 runs (CSV and the one-panel figure `pair_force_vs_theta.pdf` updated). Error F − F_model in units of σ at D/h 100 / 150 / 200:

| θ | 30° | 45° | 60° | 70° | 75° | 90° | 105° | 120° |
|---|---|---|---|---|---|---|---|---|
| D/h 100 | +0.70 | +0.69 | +0.32 | +0.08 | +0.01 | −0.12 | −0.21 | −0.32 |
| D/h 150 | (−0.05) | +0.40 | +0.14 | +0.14 | +0.10 | −0.02 | −0.04 | −0.12 |
| D/h 200 | (−0.49) | +0.42 | +0.15 | +0.09 | +0.04 | +0.01 | −0.04 | −0.07 |

- From 90° to 120°, D/h 150–200 is within 0.12σ; the coarse grid overshoots in magnitude.
- At 45° and 60° the excess is the same at D/h 150 and 200 (+0.4σ and +0.15σ), so it is grid-converged: it does not come from the resolution. At 45°, D/h 200 measures θ_app = 42.2°; the model at θ_app gives 3.61σ against the measured 3.83σ, so +0.22σ remains after the angle correction.
- 30°: D/h 100 is steady. At D/h 150 and 200 the liquid integral falls by 2.7 % and 4.8 % between t = 0.5 and 3, and the force falls with it (still −1 % and −2 % per 0.5 t_g at t = 3), so neither passes the steadiness rule and neither is plotted. The bridge still holds its seed (held fraction 1.01–1.02). θ_app is 20–21° on all three grids, about 10° below the imposed angle. Where the liquid goes is not identified yet.

**13 December 2026. Gap 0.05 D kept (user); Phase 1 batch 2 submitted.** The rest of the main matrix (plan §2.6), 16 runs on s3w at gap 0.05 D: `pairs/th{030,060,070}_dh100`, `th{030,045,060,075,105,120}_dh150`, `th{030,045,060,070,090,105,120}_dh200` (job IDs in `runs/Phase1/submitted.txt`). D/h 150/200 take the grid keys of `th090_dh150` (PFMG + SMG fallback); θ ≤ 60° run to t = 3. Smoke tests at 30° (D/h 100 and 200) passed: bridge seeded at 0.042 D², all pressure solves converged. All 16 run on batch at ≈ 0.4/0.45/0.7 s/step (D/h 100/150/200; longest run ~50 h). Six jobs were requeued in the first 15 minutes: node38 has no /bigscratch, node105 is unreachable, and largemem node103/104 ran D/h 200 4–6× slower than batch. Not yet run: the two water pairs at 75° (§3.4) and the optional 80°.

**12 December 2026. Minimum-gap batch done (plan §2.5): the gap must be at least 3 cells; final gap to decide.** All 13 runs (D/h 100, s3w) reached t_max, are steady (force and liquid drift < 0.5 %) and hold their water (0.98–1.02 of the seed). Force F/σ, simulation against the 2D model at the same gap and water (`analysis/Phase1/min_gap/`, figure `min_gap_force_vs_gap.pdf`):

| Gap (cells) | 45° | 75° | 105° |
|---|---|---|---|
| 0 (touching) | 2.77 / 2.61 (+0.17) | 0.27 / −0.36 (+0.63) | −2.16 / −3.60 (+1.44) |
| 0.02 D (2) | 3.14 / 2.98 (+0.17) | 0.54 / 0.06 (+0.48) | −2.13 / −3.16 (+1.03) |
| 0.03 D (3) | 3.59 / 3.14 (+0.44) | 0.33 / 0.28 (+0.05) | −3.15 / −2.90 (−0.26) |
| 0.04 D (4) | 3.88 / 3.29 (+0.59) | 0.53 / 0.51 (+0.03) | −2.85 / −2.61 (−0.25) |
| 0.05 D (5) | 4.10 / 3.41 (+0.69) | 0.74 / 0.73 (+0.01) | −2.50 / −2.29 (−0.21) |

- **At 75° and 105° the limit is between 2 and 3 cells.** From 3 cells up the error is the same as at 5 cells (≤ 0.05σ at 75°, −0.21 to −0.26σ at 105°, the known convex excess). At 2 cells and touching the force is wrong by 0.5–1.4σ, always toward attraction: the touching 75° pair attracts where the model repels, and 105° loses 30–40 % of its repulsion. This is the unforced contact channel of §1.4 (markers off within 3 h).
- **At 45° the error grows with the gap** (+0.17σ at ≤ 2 cells, +0.44, +0.59, +0.69σ at 3–5 cells). The apparent angle falls from 44.3° to 41.3° over the same range, which accounts for about 0.27σ at 0.05 D. This is the known coarse-grid excess at wetting angles (S13); the D/h 150/200 runs at 45° will show whether it converges. Small gaps look better at 45° only because the two errors partly cancel: the 45°–75° contrast is 2.51σ touching against 2.97σ in the model.
- `pairs/th045_dh100` (t = 3) is steady (drift 0.00 % over t = 2–3); the 0.05 D force figure now includes it.
- **Decided 13 December (user): keep 0.05 D.** Proposed: keep 0.05 D (2 cells of margin above the limit at D/h 100 for moving contacts; all four-disk, Phase 0 and pair results are at 0.05 D). The 0.03 D runs at D/h 150/200 are no longer needed (0.03 D works at D/h 100).

**11 December 2026. Phase 1 (fixed pairs) started: run matrix, clean tree, first figure, gap batch submitted.** Plan [§2.6](JFM_PAPER_STUDY_PLAN.md) holds the matrix and status.
- **Run matrix** (8 angles × D/h 100/150/200, gap 0.05 D) written into the plan. 7 of its 24 runs were already done on s3w in S13 and are steady (force drift ≤ 0.16 % over the last 0.5 t_g). 40° (`c040_ctl`) drifts −1.7 % and is kept as history only.
- **Clean tree.** The 8 standard S13 pairs moved to `runs/Phase1/pairs/th<angle>_dh<D/h>`; their S13 names are symlinks, so the S13 scripts and report still work. Configuration, run status and the S13 name map: `runs/Phase1/README.md`. Generator `tools/Phase1/gen_phase1.py`.
- **Analysis** in `analysis/Phase1/`: `lib/pairs.py` (force, steadiness rule, model) and `pairs/pair_force.py`, which writes the one-panel article figure `pair_force_vs_theta.pdf` (F/σ against θ with the 2D bridge model, steady runs only). The login-node matplotlib font cache was stale (DejaVu fallback); rebuilt, figures now embed Nimbus Roman.
- **Water content reviewed, kept at 0.021 D² per half-bridge.** It was chosen in S1 for touching disks; with the gap it stays pendular (β = 25–31° over 30–120°) and fills ~26 % of a square-packing pore. In 2D it matters physically: from ×1/3 to ×4/3 water the model's zero-force angle moves from 95° to 79°. It is a stated parameter of the paper, varied in the four-disk robustness runs (plan §3.4).
- **Minimum-gap batch submitted** (D/h 100, s3w, jobs 581258–581270): gaps 0, 0.02, 0.03, 0.04 D at 45°, 75° and 105° (105° instead of 90°, user), plus the 45° reference at 0.05 D. Same water at every gap; `bridge_contact_tol` = gap + 0.01; output every 0.05 t_g; 45° to t = 3. Smoke test of the touching 105° pair passed. The user will choose the final gap from these runs; the rest of the main matrix waits for that decision.
- `wedge_theory` at 30° was already fixed on 6 December (post-processing only); the plan no longer lists it as open.

**9 December 2026. Phase 0 tests analysed; contact in liquid needs `DRY_COLLISION`.** Details and figures in the [P0 report](reports/P0_SUBGRID_LUBRICATION_REPORT.md) §6.
- **Subgrid lubrication model verified.**
  - T4: off is bitwise equal to s3w.
  - T2: the impulse matches the closed form within 1.5 %; the approach is grid independent.
  - T1: the resolved squeeze force is 25–41 % above the 2D theory at gap 0.0525 D on D/h 100–200. The excess shrinks with the grid and is gone at 0.2 D; α = 1 is kept (< 3 % of the impulse).
  - T3: the opening resistance comes from the bridge, at 3–20 × film theory. The pinch-off gap is 0.42 / 0.45 / 0.50 D at v = 0.05 / 0.2 / 0.5.
  - In liquid the disk keeps only 0.59 of the model impulse, because of its added mass.
- **The bounce in liquid was wrong in the base code, independent of the model.** It left the contact at 0.45–0.51 v_c instead of e_d = 0.9, rising to 0.74 / 0.82 with 20 / 40 fluid steps per contact. The cause is the fluid force acting on the particle during the stretched contact. Biegert et al. (2017, JCP 340, 105) switch it off above St = 5: `DRY_COLLISION`, which is #undef in our builds.
- **`bin/parties_p0b` = p0a + `#define DRY_COLLISION`.** The disk leaves at 0.896 / 0.901 v_c at dt / dt/2. A dt-dependent kick remains when the fluid force returns after the contact (speed 0.64 vs 0.75 v_c just after). The user judged a dt/4 check unnecessary.
- **Caveats of `DRY_COLLISION`.**
  - St is fixed at contact onset, so a contact that starts above St = 5 and never separates keeps all fluid and capillary forces off for its whole life.
  - One such contact switches them off for all contacts of that grain.
  - `b60_on_dry` (577555, settling through a bridge on p0b) passed on 10 December: landing, settling and rest are as on p0a, the resting contact stays wet, and the bridge force is unchanged. A safeguard (off only for the first Ndt_coll steps) is to be decided at the freeze.
- **New rule: every run folder keeps the `Boundary.h` of its binary.** `tools/build_parties.sh` writes `bin/parties_<tag>.Boundary.h`, and generators copy it. `tools/backfill_boundary_h.py` rebuilt it for all 34 recorded builds and 346 run folders; 12 R1/R2 JCP-check runs have no build record.
- **Next: the freeze decision** (p1 = p0b ± safeguard, dt), then Phase 1 on the user's go.

**6 December 2026. Phase 0 of the paper plan started.** The S12/S13 work and the paper plan are committed and pushed: `a21afe7e` (the s3w switch `[vof] rim_cycle_off_after`, default off) and `7f3014f0` (docs).
- **Code.** The subgrid lubrication across the contact gap (plan §1.5) is coded as `[particle] lub_subgrid` and frozen as `bin/parties_p0a` (uncommitted).
  - The rough-grain 2D squeeze force at film max(s, 0) + δ_r, minus α times the force at the real gap, zero at s_act = 0.1 D.
  - It replaces the `lub_range` branch, which never acts at gap 0.05 D. It is off during contact by default.
  - `[flow] startup_hold` holds a prescribed disk at rest first, so a bridge can relax before a pull.
- **Dry DEM of the four-disk stack (no CFD).** It reproduces the S11 fold: 70–70.5° at 3 mm, against 79.4° for the static bound. The 9° difference is the code's friction drop from μ_s = 0.8 to μ_k = 0.15 once a contact slips; with μ_k = μ_s the DEM folds at the static bound. G2 can be designed with this DEM. Details in the [P0 report](reports/P0_SUBGRID_LUBRICATION_REPORT.md) §5.
- **Figures follow JFM rules** (`jfm_style.py`): printed width, 8–9 pt, panels (a), (b) plus one file per panel.
- **Expected effect** (closed form, release at 0.25 D):
  - The grid alone resolves about 10% of the rough-grain lubrication impulse; the model recovers 96%.
  - Floor restitution at St = 91: 0.27 with the model against 0.83 without. No rebound at St ≤ 45.
- **Tests T1–T4: 34 jobs running** (`runs/Phase0/`).
  - T1: resolved squeeze at D/h 100/150/200, which sets α.
  - T2: impacts on the floor and against a fixed disk at St 15–197, model on/off, D/h 150 check, settling through a wall bridge.
  - T3: opening of a bridged 60° pair at three speeds.
  - T4: regressions against s3w.
- **Other Phase 0 items.**
  - `wedge_theory.beta_for_area` at 30° is fixed (flat-meniscus case).
  - Fixed pairs will use `output_time_interval = 0.05`.
  - The provenance check is factored into `analysis/Phase0/lib/provenance.py`.
  - The first static four-disk model (LP lower bound with friction and rolling limits) gives θ_c = 79.4° at 3 mm, F_cap/W′ ≥ 0.11, failing by rolling. The S11 stack folds at 75° with F_cap/W′ = 0.29, so the static bound is 4–9° too permissive. A four-disk DEM with the code's contact laws and the pair-calibrated capillary force is the proposed next check before G2.
  - T4 fixed pairs: bitwise equal to s3w with the switch off and on.

[P0 report](reports/P0_SUBGRID_LUBRICATION_REPORT.md)

**4 December 2026.** Paper plan `JFM_PAPER_STUDY_PLAN.md` drafted: pairs (calibration and grid convergence), four-disk stacks (mechanism and transition) and columns, all on one frozen binary with subgrid lubrication across the 0.05 D gap. The same-code force figure `analysis/figures/S13_pair_force_vs_theta.png` plots only the 8 s3w pairs. The gap is 0.05 D on every grid, and the old lubrication branch was inactive in all moving runs (range 2 h < gap).

**3–4 December 2026.** The 12 new S13 fixed pairs on s3w are done ([S13 §6](reports/S13_PRESSURE_LOAD_REANALYSIS_REPORT.md#6-new-fixed-pairs-23-december)).
- **75°, D/h 100/150/200:** the bulk pressure excess converges (+12.7%, +8.3%, +4.1%), and the force equals the model at θ_app on every grid.
- **70° on D/h 150:** +4% at θ_app, so the fine grid does not reduce the 70° excess. The equivalent angle offset is ≤ 1.5°, and the 70–75° bracket stands.
- **90° on D/h 150:** the error halves (0.5°).
- **Convex bridges at 90–120°:** the bulk jump is 5–11% above σκ, with no suction lobe.
- **Pe × 4** leaves the 75° ψ dipole unchanged.
- **Clip and MCL projection off:** inconclusive. The angle drifts without the projection.

**2 December 2026, evening.** S13 re-analysed the fixed-pair pressure load from the saved fields (no new runs). The "wrong pressure load" is not a load error. A control volume around each disk closes on the recorded reaction within 1–4%, and the load at 40–75° is pressure. Through the diffuse meniscus the pressure has a suction lobe on the gas side. The disks feel the band-integrated jump, which matches σκ within 5% at 70–75°, while the bulk-to-bulk jump is 8–13% high. The lobe and the bulk offset come from a ψ dipole across the band: each meniscus sits in a steady circulation that crosses the interface. What sustains it is not identified. The pair force follows the bridge model at the measured apparent angle on D/h = 150. The coarse-grid excess at 40–60° (+8% at θ_app) is the lobe left uncompensated. The 40° "+12%" jump was a curvature-fit artefact. Near the transition the bias is ≤ 1° of contact angle, so the 70–75° bracket stands (finding 31). [S13](reports/S13_PRESSURE_LOAD_REANALYSIS_REPORT.md)

**2 December 2026.** Commit `c2d2b282` reproduces both JCP runs. The axisymmetric half-sphere is bit-identical to t = 0.2. The planar half-cylinder, with the paper inputs and the solver fallback on, reaches t = 5 with no abort. It agrees to round-off up to t = 3.1 and within 3×10⁻⁶ D in position and 2×10⁻⁵ in velocity to t = 5; F_CCF is within 0.34% and the phase integrals match. With the study settings (`ccf_disk_rim = 1`) the fixes leave every S9–S11 result unchanged. Next: freeze s3u and start the D/h = 100 columns on the user's go. [R2](reports/S12_PRESSURE_LOAD_AND_JCP_REGRESSION_REPORT.md#r2-check-of-the-fixes)

**1 December 2026.** S12 rejected the wall-term fix for the 75° pressure bias. With the wall term removed from both potentials, the bias stays at +11%. With it added to the CSF force, the 75° load is 60% high and 40° gets worse. The bias is kept as a stated limitation (finding 29). A regression of the JCP sinking cylinder on the s3s code (`43e49618`) found three problems:
- the SMG fallback kept a broken result and aborted the run (t = 3.33, and t = 1.57 with the rim);
- without `ccf_disk_rim` the CCF is halved in both 2D modes;
- `ibm_weight_interior` halves the mass of a body cut by a symmetry plane.

The user approved fixes for all three, committed as `c2d2b282` (finding 30). [S12 and R1](reports/S12_PRESSURE_LOAD_AND_JCP_REGRESSION_REPORT.md)

**30 November 2026, evening.** The solver clean-up s3s (s3r without the Galerkin retry, plus `[lsolve]` options) is committed as `43e49618`. It is bit-identical to s3r at its defaults. Fine-grid diagnostics show that the PCG misses are null-space breakdowns: a pinned cell removes all of them, and SMG misses only 0.3% of solves. [Solver clean-up](reports/S12_PRESSURE_LOAD_AND_JCP_REGRESSION_REPORT.md#solver-clean-up-s3s)

**30 November 2026.** The D/h = 100 set is complete: 20°–70° stand to t = 12 and 75° folds (first contact lost at t = 5.29), so the coarse transition lies between 70° and 75°, as in S9. Both D/h = 150 runs stopped on the pressure solver (75° at t = 3.50, 60° at t = 5.68). PCG + PFMG stops above tolerance on 44–54% of fine-grid solves (33–36% in the JCP runs, 0% on D/h = 100), and the projection loop aborted after 11 passes, twice when the last pass had converged. Binary s3r tests convergence first and redoes a failed solve with SMG (384 fallbacks, all converged in 3–4 iterations). Fine runs cancelled at the user's request. Results package for the supervisor: `analysis/figures/S11_results/`. Next: full-column collapses at D/h = 100 with s3r. [S11 status](reports/S11_FOUR_DISK_CORRECTED_REPORT.md#status-on-30-november)

**29 November 2026.** The fine 75° stack stopped at t = 2.88 on a one-step breakdown of the pressure solver (PCG returned with residual 0.98), with no physical trigger. It continues from t = 2.5 on 40 ranks. The fine 60° run was moved to a whole node, and both fine runs now take about 3 days. Before the breakdown, the fine 75° stack was leaving its initial position as on the coarse grid, about 15% more slowly. 60° and 70° remain at rest on both grids. [S11 status](reports/S11_FOUR_DISK_CORRECTED_REPORT.md#status-on-29-november)

**28 November 2026.** The fine-grid 60° pair exceeds equilibrium by 6.4% (15% on the coarse grid), so the pull error shrinks with refinement at every tested angle except 75°. On D/h = 100 the 20° and 40° stacks stood to t = 12 as in S9. The dry stack ends lower and slower than in S9. 60° and 70° are at rest at t = 5.9. 75° folds as in S9, losing its first link at t = 5.29 against 5.48, so the coarse-grid transition lies between 70° and 75°. The D/h = 150 runs have just passed release. [S11 status](reports/S11_FOUR_DISK_CORRECTED_REPORT.md#status-on-28-november)

**27 November 2026.** The s3q dry drop falls at 0.9984 g and rebounds at 0.8974 (prescribed 0.90). The 70° fixed pair with all corrections gives +6.2% over equilibrium on D/h = 100. At 20° and 40° the four-disk stacks are at rest 3.4 gravitational times after release, and the dry stack spreads as in S9. Three runs on node112 lost a day to shared core binding and were rebound in place. A fine-grid 60° fixed pair is queued. [S11 status](reports/S11_FOUR_DISK_CORRECTED_REPORT.md#status-on-27-november)

**26 November 2026.** The two-disk line force is correct at every tested angle. With both corrections, the dry rebound ratio is 0.898 at both time steps. On the fine grid, the recorded reaction plus the nominal-radius line force gives the load implied by the measured bridge at 40° (3.297 against 3.290). The remaining excess over equilibrium is in the pressure load: 0.3–6% at 20°–40° and 14% at 75° on D/h = 150. It shrinks with refinement at 20° and 40°, but not at 75°. At 75° that is 0.04 W′, about 1° of contact angle. The S10 interior-momentum option made every disk fall at 0.952 g. Binary s3q uses the same density-weighted mass in the gravity split, and its drop falls at 0.9989 g. The four-disk study restarts on s3q with all corrections on: dry, 20°, 40°, 60°, 70° and 75° at D/h = 100, plus 60° and 75° at D/h = 150. A gate job cancels the free-disk runs before release if the s3q drop fails its fall or rebound check. [Decision, weight fix and S11 runs](reports/S11_FOUR_DISK_CORRECTED_REPORT.md)

**24 November 2026.** The three dry coupling controls completed. With both face-weighted reaction and density-weighted interior momentum, the equal-height rebound ratio falls from 1.069 to 0.897 at the pilot step (prescribed wall restitution 0.90). Checkpoint interior momenta close the impact impulse budget. The combined half-step repeat is running. On fixed pairs the original single-plane line load is too small and the flat-wall saturation correction overshoots at 40°. The nominal-radius line force restores attraction at 75° in matched replays (0.609 coarse, 0.683 fine, equilibrium 0.600). The coarse 40° total remains 17.3% high. A fine-grid 75° control is testing the effect of interface width on the pressure load. The fine 40° bridge has reached t = 0.5 of 1.5. Its early pressure and curvature agree more closely than on the coarse grid. The four-disk and full-column studies remain on hold. [Forces, rebounds and pending controls](reports/S10_FORCE_BALANCE_REPORT.md)

**23 November 2026.** All five S9 four-disk pilots reached t = 12. The 20°, 40° and 60° stacks held their initial geometry for ten gravitational times after release. At 75° the stack folded and at least one disk was still bouncing at the end. The dry control spread farther. A dry grain's outgoing normal speed exceeded its incoming speed on three floor impacts. Two single-disk runs are testing that observation at different time steps. [Four-disk outcomes and rebound checks](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#four-disk-outcomes-on-23-november)

**19 November 2026, 17:06 Eastern.** The dry, 20°, 40° and 75° four-disk pilots are running. All four are still in the hold before release at t = 2. The 60° pilot is eligible and queued on priority. All six fixed-pair calibrations finished. Refining from 100 to 150 cells per diameter changed the 20°/75° attraction ratio from 7.69 to 5.93, compared with 6.67 from the bridge model. [S9 calibration and pilot status](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#completed-calibrations-and-pilot-status-on-19-november)

**18 November 2026, 08:45 Pacific.** The 3 mm fixed pairs at 20°, 40° and 75° completed. Their attractions exceed the bridge model by 19.5%, 22.6% and 3.7%, respectively. The 60° pair is still running. All three contact regressions passed. The dry impact rebounded within the penetration limit and is approaching its requested end time. All five four-disk pilots are waiting on dependencies. [S9 measurements](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#measurements-on-18-november-at-0845-pacific)

**17 November 2026.** The 20-disk columns at 3 mm and μᵣ = 0.1 stood through t = 12 at 20°, 40° and 60°. The touching-disk solver underestimates the 20° to 60° force contrast. All five pending S7 follow-ups were cancelled before starting. A corrected finite-gap contact model passed the two-disk regression and wet four-disk startup checks. Dry and four-angle comparisons at 3 mm are scheduled. A final collapse runout has yet to be established. [S8 audit and S9 cases](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)

| Stage | Content | Status | Report |
|---|---|---|---|
| S0 | Infrastructure: frozen binaries with provenance, run generator, C2/C5 code, budget log, smoke tests | Done 2026-09-30 | [S1 report §1](reports/S1_VERIFICATION_REPORT.md) |
| S1 | Verification before the cavity fix: V1(a) pocket, V1(b) pore, V2 bridge force, V4 contact | **Done 2026-10-01.** Contact representation fails at A_w = 0.0035; decisions A/B; water chosen: A_w = 0.021, walls × 0.6 (force 73–100% of model, θ ≤ 60°) | [S1 report](reports/S1_VERIFICATION_REPORT.md) |
| S2 | C1 cavity/volume fix, V1 after the fix | **Done 2026-10-05.** C1-B holds a static pocket to 1×10⁻⁶ over 20 t_g (44% left without it) and a pocket swept by a moving disk to 2.5×10⁻⁴ (4.8% loss without it). It holds the square pore at θ = 60° exactly and at θ = 20° to 0.2% (29% loss without it). It conserves the sharp contours, not the phase integrals (finding 12). The θ = 20° square-pore run failed at t = 3.52 on a one-step solver breakdown | [S2/S3 report](reports/S2_S3_REGIONS_AND_HOLD_REPORT.md) |
| S3 | V5 hold stage (column-20, θ = 20°/60°, D/h = 100) | **Done 2026-10-02.** Both to t = 2: pores held to 5×10⁻⁴, liquid targets within 0.08%. Restart regression with active contacts passed. The D/h = 50 pilot is dropped (decision A fixes the geometry; wedges under-resolved at D/h = 50) | [S2/S3 report](reports/S2_S3_REGIONS_AND_HOLD_REPORT.md) |
| S4 | Production P-A (D = 1 mm; θ = 20°, 40°, 60°, 75°, dry; t = 12) | **Ended 2026-10-07.** θ = 20–60° stand: static for 7–10 t_g (40° ran to t = 12). Dry topples and collapses. θ = 75° is pushed apart. Both moving cases failed on Poisson again after restarts at dt = 2.5×10⁻⁵ (75° at t = 3.25, dry at 5.92, the same events). The dry rerun with s3e (decision E) was submitted 2026-10-20, cancelled on 2026-10-22 at t = 0.28 because it sat on slow nodes (3.9 s/step), and has not been resubmitted. Pair force across 20–85°: code zero at 81.6° (model 71.7°), pull flat between 20° and 40° | [S4 report](reports/S4_PRODUCTION_INTERIM_REPORT.md) §7 |
| S4 | Production P-B (D = 3 mm, Bo = 1.21; θ = 20°, 40°, 60°) | **Failed, analysed 2026-10-20.** Graded onset: 60° deforms at release, 40° after 1.7 t_g, 20° creeps and accelerates after 5 t_g. Each run then gains liquid (+14 to +36% area at 40°/60°) and crashes 1–2.5 t_g later (Poisson, t = 5.19 / 6.66 / 8.61). No final state. Decision F(i) taken: rerun in S5 | [S4 report](reports/S4_PRODUCTION_INTERIM_REPORT.md) §7.2–7.3 |
| S5 | C1-B for moving grains: bookkeeping, sources, pulled-pore tests, P-B reruns | **Done 2026-10-28.** When grains separate, a sealed pore's area grows. C1-B held its gas area by raising the liquid share of the whole pocket, which filled the pores of deforming columns with haze (0.44 D² by t = 3.7) and droplets. Fixing the bookkeeping did not save the column (s3h: P-B 60° water +3% against +39% in S4, still failed at t = 4.75), and neither did fixing the rim source (`fresh_cell`, s3i: pulled-pore droplets −75%). `region_gas = 0` (s3j, C1-B on liquid bodies only, bit-identical when off) did. On the pulled pore, haze and droplets fall to the C1-B-off level with the water held (+0.1%, against +63% with C1-B off). The S4 haze burst preceded the motion, so the S4 3 mm onset was an artefact | [S5 report](reports/S5_C1B_MOVING_GRAINS_REPORT.md) §1–8 |
| S6 | Stand/fail transition, C1-B on liquid only (`runs/S6_stability`, `analyze_S6_stability.py`, `analyze_S6_impacts.py`) | **Done 2026-11-07, when 40° reached t = 20.** At D = 3 mm only 40° stands (finding 22). 60° and 75° fold: the base row rolls out and the square packing folds towards a rhombic one, 75° from release and 60° after rocking for 2.7 t_g (finding 19). 20° first rolls: its base row rolls without slip and the block above rides off it, accelerating. 7.2 t_g after release its contacts open and it folds the same way (finding 21). 40° keeps all 31 contacts to t = 20, 17.5 t_g after release, but swings on its rolling base, ±0.03 D with a 10.3 t_g period, growing slowly (finding 21). Every failure starts with the base grains rolling on the wall without slip, so all four runs depend on the contact model having no rolling resistance (finding 23). The numerics follow the onset and the fall with the water held, past the point where every S4 wet run crashed. They do not reach the deposit: all three folding runs failed on the pressure solve where the heap closed grains in with sub-cell contacts, one of them dry (75° at t = 7.31, 60° at 11.82, 20° at 11.09). A half-dt rerun of 75° failed the same way (finding 20). The 70°/80° continuations were cancelled on 2026-11-04 | [S5 report](reports/S5_C1B_MOVING_GRAINS_REPORT.md) §8–8.10 |
| S7 | Rolling resistance and 20-disk columns | Three 3 mm columns with μᵣ = 0.1 completed t = 12 and retained every initial neighbour. The five touching-disk follow-ups were cancelled on 17 November before starting. | [S7 final results](reports/S7_ROLLING_RESISTANCE_REPORT.md#43-final-columns-on-17-november) |
| S8 | Fixed-pair forces at two surface gaps | At 0.05 D, the 20°/60° pull ratio is 2.34 against 2.25 in the model. The absolute force is 14–18% high. The 20° contour fit gives no measurable intersection angle. | [Pair audit](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#what-the-fixed-disks-establish) |
| S9 | Free grains at finite separation, binary s3m | All five pilots completed. The stacks stood at 20°, 40° and 60°. At 75° and dry, they rearranged and were still moving at t = 12. Fixed-pair forces depend on resolution. Dry floor rebound is under investigation. | [Four-disk results](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md#four-disk-outcomes-on-23-november) |
| S10 | Fixed-pair line and pressure loads, isolated floor rebound | **Done 2026-11-25.** Three accounting errors corrected (storage-plane line sum, line weight, planar momentum coupling). Dry rebound 0.898 at both time steps. The fine-grid excess over equilibrium is a pressure-load resolution error (+0.3%, +5.9% and +14% at 20°, 40° and 75°). | [Force balance](reports/S10_FORCE_BALANCE_REPORT.md) |
| S11 | Four-disk stacks on s3q (interior-mass fix), all corrections on | **Done 2026-11-30.** Dry drop 0.9984 g, rebound 0.897. On D/h = 100, 20°–70° stand to t = 12 and 75° folds (first contact lost at t = 5.29), so the coarse transition lies between 70° and 75°. The 70° pair is +6.2%. Both D/h = 150 runs stopped on the pressure solver and were cancelled. | [S11 report](reports/S11_FOUR_DISK_CORRECTED_REPORT.md) |
| S12 | Solver clean-up (s3s), CH wall term in the CSF potential (`psi_wall`), JCP regression R1/R2 and fixes (`c2d2b282`) | **Done 2026-12-02.** s3s is bit-identical to s3r at its defaults. `psi_wall` does not remove the 75° bias, so it is reverted and the bias stated as a limitation. R1 found three bugs, fixed in `c2d2b282`. R2: both JCP runs reproduced, no abort. | [S12 report](reports/S12_PRESSURE_LOAD_AND_JCP_REGRESSION_REPORT.md) |
| S13 | Pressure-load re-analysis of the fixed pairs (saved fields only) | **Done 2026-12-02.** The control volume closes on the recorded reaction. The disks feel the band-integrated pressure, which matches σκ within 5% at 70–75°. The bulk +11% is offset by a suction lobe in the band. The force follows the model at θ_app on D/h = 150. The coarse 40–60° excess is the uncompensated lobe. The transition bias is ≤ 1° | [S13 report](reports/S13_PRESSURE_LOAD_REANALYSIS_REPORT.md) |
| S13b | New fixed pairs on s3w (`runs/S13_open_points`): convex 90–120°, Pe × 4, clip/MCL off, 70° D/h 150, 75° D/h 200 | **Done 2026-12-04.** 75°: bulk excess converges 12.7 → 8.3 → 4.1%, force = model at θ_app on all grids. 70° D/h 150 +4% at θ_app (offset ≤ 1.5°). Rim-off inconclusive. | [S13 §6](reports/S13_PRESSURE_LOAD_REANALYSIS_REPORT.md#6-new-fixed-pairs-23-december) |
| P0 | Paper Phase 0: subgrid lubrication across the contact gap (`bin/parties_p0a`; `p0b` adds `DRY_COLLISION`), tests T1–T4, wedge-theory fix, provenance module | **Tests analysed 2026-12-09**; model verified; `b60_on_dry` passed 12-10; freeze decision pending | [P0 report](reports/P0_SUBGRID_LUBRICATION_REPORT.md) |
| P1 | Paper Phase 1: fixed pairs (plan §2), `runs/Phase1/`, `analysis/Phase1/` | **Started 2026-12-11.** 7 S13 pairs moved in (steady); one-panel force figure; minimum-gap batch done 12-12: gap ≥ 3 cells reproduces the model at 75°/105°, 0–2 cells off by 0.5–1.4σ; gap 0.05 D kept 12-13; batch 2 (16 runs, D/h 100/150/200) done 12-16: model reproduced within 0.15σ at 60–120° on D/h ≥ 150, 45° +0.4σ (grid-converged), 30° unsteady on D/h 150/200 (liquid loss) | [Plan §2.6](JFM_PAPER_STUDY_PLAN.md) |

**Findings so far (details in the S1 report):**

1. **Touching grains are separated by a fluid channel in the diffuse representation.** `C_S = 0.5` lies 4.16 Cn (0.031 D at D/h = 100) inside the grain radius, and `C_S = 0.05` at the radius. Between two touching grains `C_S` only reaches ~0.08 at the contact point, so a channel about 6 cells wide at the `C_S = 0.5` level joins the two wedges of a contact and, when gas-filled, joins pores to the open air. §2.2 (point 3) and §6.3 assume sealed pores; that holds only while liquid fills the channels. See §6.6.
2. **The MCL projection is a non-conservative liquid source/sink of the same order as the clip.** It writes `C_L` in cells with `C_S ≥ 0.05` (the diffuse solid rim), which the article's mass integral leaves out. While seeded wedges relax (first 0.02 t_g, V2), it adds up to +7×10⁻³ D² per contact at θ = 30° and removes up to −4×10⁻³ at θ = 120°, the fluid-side wedge liquid being 7×10⁻³. See §6.6.
3. **In a resolved-particle 2D run the storage slab must be exactly one cell** (`twod_slab_thickness = h`); `Grid.c` requires dx = dy = dz. §4.2 is consistent at D/h = 100 (slab 0.01), but a D/h = 50 pilot needs slab 0.02.
4. **Measured cost at the production grid** (16 D × 6 D, D/h = 100, pyramid-15, 40 cores): 1.33 s/step, not ~1.0. A t = 20 run is 4×10⁵ steps ≈ 6.2 days. §4.4 updated.
5. **(Preliminary, V2 at t = 0.2–0.3) The wedge between touching grains gets the right shape but not the right force.** For pair θ = 30°, the measured meniscus (κ = −17.3, neck height 0.175, apparent θ = 32°) gives σ(1 − κs) within 2% of the equilibrium-wedge model. The code's F_IBM + F_CCF is 8× smaller, and the liquid is at ≈ 0 relative pressure instead of −137. Cause: `VOF_DIFFUSE_compute_f_sigma` puts no CSF on faces with C_S > 0.05, while along a β = 20° wedge the interface lies at C_S = 0.1–0.6 (the nominal gap there is 2–6 cells). CH still gives the equilibrium shape, but the momentum equation sees surface tension only at the meniscus apex. Probes queued: `[vof] csf_solid_cutoff` = 0.5 (new input, default 0.05 = article), D/h = 150 and 200, A_w × 4. See the S1 report §4.3.
   **Update at t = 4 (S1 report §6.1):** wetting wedges are steady but carry 18–100% of the model force (pair θ = 30°: 18%, pair 60°: 52%, wall 30°: 56%, wall 60°: 101%). **Non-wetting wedges dissolve even with global restoration on:** pair θ = 120° was gone by t ≈ 2.3 and wall θ = 90° by t ≈ 3. The clip removed 250× the liquid volume, and restoration put the water back as a C_L ≈ 10⁻³ haze in the air. At θ = 90° the pair's top wedge drained through the contact channel into the bottom one. With β = 20° wedges at D/h = 100, the θ sweep of §3.4 cannot run.
6. **Probes (S1 report §6.2–6.3).**
   - **More water** (A_w = 0.014, β ≈ 33°) raises the θ = 30° force from 18% to 61% of the model.
   - **Surface tension inside the solid** (`csf_solid_cutoff` = 0.5) is destructive: the wetting wedge disperses and the force flips sign. Dropped.
   - **A pair at gap 0.05 D gives the right force** (110–114% of model), so the deficit comes from the diffuse contact region of *touching* grains.
7. **Non-wetting bridges at a contact are not stable, probably physically.** At D/h = 100, 150 and 200 alike, θ = 90° wedges leave the contact point and gas enters the corner. A non-wetting liquid does not fill a cusp (Concus–Finn: a corner of half-angle α fills only if θ < 90° − α). In 2D nothing then holds the plug in the widening gap. The §2.2 table's θ ≥ 90° rows describe equilibria that are not stable, so non-wetting grains should be expected to shed water into drops rather than hold repulsive bridges. This reshapes the θ sweep (§8, decision 6).
8. **Scheduling on POD (2026-09-30):** `batch` would start in March 2027, `short` is drained, `largemem` starts at once. `largemem` node101 does not mount `/bigscratch`, so every job excludes it, leaving 80 cores (node103, node105). *Update 2026-10-05:* `batch` starts jobs at once on shared nodes (the "March 2027" estimate was a `--test-only` artefact). `gpu` was blocked by another user's head job (no backfill).
9. **At D = 1 mm the columns stand for θ ≤ 60° and fail at 75° (S4 report §2).**
   - θ = 20°, 40° and 60°: the grains move ≤ 0.009 D at release and then not at all for 5.5–6.9 t_g.
   - Dry: the column topples (base 4.0 → 5.4 D in 3 t_g after release) and then collapses.
   - θ = 75°: the column is pushed apart and rises.
   The 2D wedge model puts the zero of the pair pull at θ₀ = 90° − β/2 = 71.7° for A_w = 0.021, but the code's zero lies near 80–85° (finding 14), and the 75° failure is a pore-sealing effect (finding 13). Every wetting case keeps ≥ 4 W′ per contact at D = 1 mm, so the outcome there is binary. The graded θ-dependence has to come from D = 3 mm (P-B, 0.5–1.7 W′ per contact in the model).
10. **dt = 5×10⁻⁵ is too large once grains move fast.** It is ~2× the code's own capillary criterion (2.59×10⁻⁵, `Dtime.c`). The standing columns tolerate it. θ = 75° ran for 0.5 t_g at an effective convective CFL of 0.5–0.9 before failing. The recoveries use dt = 2.5×10⁻⁵ with Ndt_coll = 20: the collision time is Ndt_coll·dt, so the contact stiffness stays the same.
11. **A dry grain impact in air reaches a sub-cell gap at full speed.** ACTM acts only at zero gap and 2D air lubrication is only 0.1–1 W′ over the last cell, so the IBM stencils of the two grains overlap. The IBM force then does the "collision" (a ~200 W′ spike, F_coll ≈ 0.03) and later blows up as the next gap closes (dry failure at t = 5.914). Wet contacts are protected by water lubrication.
   *(Corrected 2026-11-16: the stencils do not overlap. `LAG_MARKER_FLAG` is on in every binary of this study, so each grain's markers within 3 h of the other grain's surface are switched off, and the delta function reaches 1.5 h. Next to a contact the fluid is therefore unforced on both grains, over ±14° of arc at D/h = 100, and only the lubrication model acts there, which is weak in air. What drives the blow-up in that unforced gap is not established. The same correction applies to finding 20.)*
12. **C1-B conserves geometry, not phase integrals.**
   - It holds sharp contours to 10⁻⁶–10⁻³.
   - Gas: to keep a static pocket's contour against the clip it adds gas, which dissolves into the liquid (+6% of the fluid ∫C_G over 20 t_g). Past a moving disk it adds 40% of the pocket.
   - Liquid at θ = 20°: the fluid ∫C_L grows 5.7% over 7 t_g in production (23% in the square pore over 3.5 t_g), into a wider interface band and haze. The sharp liquid area stays within 0.5% (S4 report §2.2).
13. **The θ = 75° column is split by pore suction, not by pair repulsion** (revised 2026-10-05 after the V2t pairs, S4 report §5.2). After release the θ = 75° pores go into strong suction (−20 to −60 against −2 to −8 at 60°). The bottom two pore rows then open to the outside air through the diffuse contact channels while the pores above stay sealed. Row 3 is pulled up (+26 to +34 W′) and separates from row 2. The failure starts inside a sealed pore next to the opening contacts. Whether the channel opening is physical is open (Concus–Finn says a θ < 90° liquid keeps filling the cusp).
14. **The code transmits only ~58% of the wedge Laplace pressure; the contact-line part is right** (V2t pairs, S4 report §5.1). With production numerics the CCF carries 2σ within 0–15%, the shapes match the model (κ within 2%, θ within 1°), and the IBM pressure load is 52–59% of −2σκs. The pair pull is therefore too weak where κ < 0 (θ ≲ 52°) and too strong where κ > 0. At 75° it is still attractive (+3.7 against −2.7 in the model), and its zero moves from 72° to ~80–85°. The cohesion contrast across the θ sweep is under-estimated at both ends. The same rule reproduces S1's 73/85/121% at θ = 20/40/60°.

15. **A deforming wet column cannot be followed at fixed water content (S4 report §7.3).** Every wet run in which grains moved crashed on the pressure solve 1–3 t_g after the motion started: θ = 75° twice and all three P-B runs. The sequence:
   - liquid droplets nucleate in the pores of the deforming rows (P-B 60°: 0 → 127 bodies of < 20 cells in 1.2 t_g);
   - C1-B adopts them into its targets (summed liquid target +63%, fluid ∫C_L +77%);
   - the gas in those pores reaches 20–55 √(gD).
   Halving dt only delays the crash (75°: t = 2.875 → 3.248). Without C1-B no droplets form, but the bridges drain (−19% area in 0.7 t_g). The static columns are unaffected (70 liquid bodies, area within 0.2% to t = 12).
16. *(Superseded 2026-10-28: an artefact of the gas-pocket constraint. With C1-B on liquid only the 60° column stands for 2.7 t_g after release and then collapses; see finding 19.)* **At D = 3 mm the onset of failure is graded in θ (S4 report §7.2).** 60° spreads from release, 40° holds 1.7 t_g, 20° creeps (0.065 D in 4 t_g) and accelerates after 5 t_g. The code's pair pull at D = 3 mm is 0.96 / 0.98 / 0.75 W′ at 20° / 40° / 60°, so the 20°/40° difference comes from the liquid ring that joins the 20° wedges of each pore, not from the pair force.
17. **Complete pair curve (S4 report §7.4).** The code's zero of cohesion is at 81.6° (model 71.7°).
   - θ ≥ 60°: 52–59% of the Laplace load is transmitted, with correct shapes.
   - Wetting wedges: only 22% (20°) and 34% (40°) is transmitted, with menisci 20–50% too curved and apparent angles 5–15° low.
   - The code's cohesion falls 1.3× across 20–60°, the model's 3.5×.
18. **An isolated dry impact is handled by the contact model at either dt (V4i).** The dry failure is the sub-cell approach after it. `PA_dry_r1` repeated it at t = 5.917, against 5.914 at twice the dt.
19. **At D = 3 mm, with C1-B on liquid only, the column collapses at both 60° and 75° (S5 report §8.2).**
   - **Same mode at both angles.** The base row moves out, the third row bulges and the upper rows drop: the square packing folds towards a rhombic one. The base grains roll out on the wall without slipping (finding 23).
   - **Timing.** 75° fails from release. 60° rocks for 2.7 t_g, then fails 2.1–2.6 t_g behind 75° at a similar rate.
   - **Why.** The code's pull per contact at 3 mm, 0.76 W′ at 60° and 0.20 W′ at 75° (finding 17 ÷ 9), does not hold five rows.
   - **The transition at 3 mm therefore lies below 60°.** 40° (0.99 W′) does not fold. 20° (0.96 W′, ring-joined wedges) folds the same way, but only after rolling off its base for 7.2 t_g (findings 21–22).
   - **The numerics follow the onset and the fall,** for 4.8 t_g (75°) and 9.1 t_g (60°) after release: no haze, and the bridges keep their water to within 2%. This is the first wet run to get this far. They do not reach the deposit (finding 20).
20. **A falling wet heap goes unstable where it boxes a grain in (S5 report §8.3–8.4, 8.7–8.8).**
   - **What failed.** All three folding runs failed on the pressure solve: 75° 4.8 t_g after release (t = 7.31), 60° 9.3 t_g after (t = 11.82) and 20° 8.6 t_g after (t = 11.09). 60° first survived a burst of CFL warnings at 8.0–8.9 t_g (|u| up to ~82 √(gD)). Its fatal burst warned on every step for 0.2 t_g (up to ~200 √(gD)), then ran away within 0.02 t_g.
   - **Where.** The 60° and 75° fatal bursts were at grain 6 in the same configuration: four neighbours within 0.015 D, one contact dry, sealed gas between them. The fast flow is in that gas and inside grain 6 (58 √(gD) at 75°, 96 at 60°). At 75° grain 6's IBM force then ran away from 17 to 660 W′ in 0.013 t_g; at 60° the fluid failed first, with the grain force at 15 W′. The burst that recovered was at a grain with two closed contacts.
   - **20° failed at grains 6 and 7.** Row 1 had settled into the base hollows and squeezed the pores below it shut (0.10 → 0.004–0.03 D²). The fluid forces on the four grains around the next pore up (6, 7, 10, 11) then ran away together to 2–8 W′, each pointing into that pore, and grain 7 was thrown out at 2.7 √(gD). Grains 6 and 7 had three contacts within 0.008 D each, and grain 7's closing contact with grain 2 was dry.
   - **The same grain because the same fold.** 60° and 75° fold by the same mode from the same row-shift seed (finding 19), so the same low grain gets boxed in. 20° reaches its fold by rolling (finding 21) and still ends with grain 6 closed in.
   - **Water is not involved**, and wet contacts do not prevent it. The signature resembles the dry failure of finding 11.
   - **Consequence.** The θ-dependence of the onset and the fall is measurable; the runout at rest is not, without a contact fix for impacting wet grains.
   - **Not a time-step effect.** 75° rerun from t = 7.0 at dt = 2.5×10⁻⁵ (collision time kept) failed at t = 7.307 against 7.314. The burst started at the same time, and the failure came at grain 6 in the same configuration (four neighbours within 0.0025 D, 6–9 dry). As for the dry failure (finding 18), dt does not move it.
21. **At D = 3 mm, 40° stands to t = 20 but swings on a rolling base row; 20° rolls off its base, then folds (S5 report §8.5–8.10).**
   - **The rolling mode.** The base grains roll without slip (u = −ωR), and rows 1–4 ride on them as a block at twice their speed. No loaded contact slips, so friction never acts and only the bridges' viscous resistance opposes the motion. (The base–base contacts do slip, but two of the three stand 2–3×10⁻⁶ D open and carry no contact force.)
   - **40°: a slowly growing swing.** The block turned at +0.0432 D (t = 7.5), −0.0105 D (t = 12.8) and +0.0450 D (t = 17.8). The run ends at t = 20 with the block at +0.013 D, moving left.
     - The two full half-swings took 5.3 and 5.0 t_g, a period of 10.3 t_g.
     - The swing is not damped. It grows by 4% per period at the right-hand turning point and by 13% per period in the speed at a fixed position (0.0172 → 0.0194 √(gD)).
     - All 31 contacts stay closed (B = 4.016 D, H = 5.000 D). The pull of 0.99 W′ per contact holds the square packing where 0.76 W′ (60°) did not.
     - Its largest row-1 offset is 0.022 D. 20° opened its first contact at 0.24 D. At this growth that is tens of periods away (3.7 days of run each), so a longer run cannot settle whether 40° eventually rolls off.
   - **20°: rolling off the base, then folding.** The block moved left and accelerated, with an e-folding time of 1.2–1.4 t_g.
     - Row 1's offset from the base grains grew from 0.024 D at t = 6.5 to 0.5 D at t ≈ 10.7, where it settled in the base hollows.
     - Rows 2–3 sheared back by ~0.3 D each, and the contacts opened from t = 9.67 (+7.2 t_g).
     - By t = 11.0 the column had folded (B = 4.74 D, H = 4.81 D, 2.3 W′D). It failed at t = 11.09 (finding 20).
   - **Not seen at D = 1 mm,** where 40° and 60° never moved and 20° rolled 0.009 D, then stopped.
   - **Caveat.** Real grains resist rolling (shape, asperities, pinned contact lines). The code's smooth disks and hysteresis-free contact lines do not, and the contact model has no rolling-resistance term. The 20° collapse carries that caveat.
22. **At D = 3 mm only 40° stands, so the outcome is not monotonic in θ (S5 report §8.8).**
   - **75°, 60° and 20° collapse; 40° stands to t = 20.** 75° folds from release, 60° after 2.7 t_g of rocking, and 20° after 7.2 t_g of rolling.
   - **The fold sets the upper transition, between 40° and 60°.** It tracks the code's pull, which drops from 0.99 to 0.76 W′ per contact there.
   - **The roll sets the lower one, between 20° and 40°.** The pull does not explain it (0.96 against 0.99 W′). The pore liquid does differ: at 20° the wedges of each pore join into a ring, while at 40° they stay separate. Whether that removes the swing's restoring force is open.
   - **Both transitions are about the model until rolling is resisted.** The 20° collapse is a rolling instability (finding 21, caveat). The 60° and 75° folds have no rolling phase before their contacts open, but their base rows also move out by rolling on the wall (finding 23). *(Revised 2026-11-09: this item had exempted the upper transition.)*
   - **At D = 1 mm every wetting column up to 60° stands** (finding 9). The θ-dependence appears at the larger Bond number, as P-B was meant to show.
23. **Every 3 mm failure starts with the base grains rolling on the wall, which the contact model does not resist (S5 report §8.10, S7 report).**
   - **The base grains never slip on the wall while the columns start to move.** Their slip stays below 2×10⁻⁴ √(gD). Meanwhile they roll at up to 0.24–0.34 in the failing runs (60° until t = 8, 75° until t = 6, 20° until t = 10.5) and at 0.010 in the 40° swing.
   - **So the base row of the 60° and 75° folds rolls out.** It does not slide (finding 19 said it did).
   - **LIN_TAN has no rolling resistance.** Its `ROLLING` state only means that a contact does not slide. Round disks with hysteresis-free contact lines roll freely; sand grains do not.
   - **All four 3 mm outcomes carry this caveat,** and so do both transitions of finding 22.
   - **s3k adds the missing term** (`[particle] mu_r`, §5 C8). The columns at 20°, 40° and 60° are rerun with μ_r = 0.1 (S7).
24. **A dry disk resting on a dry disk in air is unstable in this code, even at rest (S7 report §3.3).**
   - **What happens.** Two stacked dry disks on the wall, no tilt, D/h = 50: the fluid force on the bottom disk grows from round-off, e-folding in 0.10 t_g, and reaches 2–4% of the weight by t = 1.
   - **It does not come from the rolling term.** It grows at the same rate with μ_r = 0, where the new code is never called.
   - **With a tilt it starts larger,** and the stacked test runs fail on the pressure solve at t = 0.80–0.85.
   - **It is the dry failure of finding 11 without an impact.** At D/h = 100 it is slower but present: the fluid force on the bottom disk reaches 5% of the weight by t = 1, with the disks still in place. Whether it bears on the boxed-in grains of finding 20 (one dry contact each time) is open.
25. **With a rolling resistance of μ_r = 0.1 the 3 mm columns at 20°, 40° and 60° all stand to t = 12 (S7 report §4.1; final 2026-11-17).** 9.5 t_g after release every grain is within 8.1×10⁻⁴ D of its release position, with all 31 contacts closed and the water held. The values below are those of the interim check on 11-15.
   - **Nothing moves.** 3.1–3.3 t_g after release every grain is within 10⁻³ D of its release position, with all 31 contacts closed and residual speeds of 10⁻⁵–10⁻⁴ √(gD).
   - **The S6 runs had all departed by then.** 20° was rolling off at 0.05 √(gD), 40° had drifted 0.027 D, and 60° had started to fold.
   - **So finding 22 (only 40° stands, non-monotonic in θ) looks like a property of perfectly round disks.** With rolling resisted, θ ≤ 60° gives the same answer at 3 mm as at 1 mm.
   - **Final.** The runs reached t = 12, past the 7.2 t_g at which S6's 20° opened its first contact, and their positions did not change after t ≈ 5.8.
   - The unstarted touching-disk extensions were cancelled on 17 November. S9 tests the four wetting angles with a resolved gap.

26. **At gap 0.05 D the fixed-pair force reproduces the 20°/60° contrast with a positive absolute bias (S8, V7).** Two fixed disks, D = 1 mm, 0.042 D² of water per contact, production numerics, t = 1.5; the gapped-bridge model of `wedge_theory.py` with the same water.

   | gap | 20° code / model | 40° | 60° | code 20°/60° | model 20°/60° |
   |---|---|---|---|---|---|
   | touching | 18.0 / 31.6 (57%) | 18.5 / 22.4 (82%) | 14.2 / 9.0 (157%) | 1.27 | 3.51 |
   | 0.02 D (2 cells) | 17.5 / 34.0 (51%) | 18.5 / 25.1 (74%) | 14.3 / 12.0 (119%) | 1.23 | 2.84 |
   | **0.05 D (5 cells)** | **42.7 / 36.0 (118%)** | **32.5 / 28.0 (116%)** | **18.3 / 16.1 (114%)** | **2.34** | **2.25** |

   - At 0.05 D the absolute bias is +14% to +18%. The measured and model end-to-end ratios differ by 4%. The corrected upper apparent-angle fits give 35.8° and 58.8° at prescribed 40° and 60°. At 20° the fitted circles do not intersect. The older 11° estimate is withdrawn.
   - The 0.02 D case has nearly the touching-pair force. Its central face passes the solid-fraction cutoff. Changing the gap also changes which markers apply the immersed-boundary force. The contribution of each mechanism remains unresolved.
   - A finite gap changes both the mechanical contact and liquid bridge. A liquid bridge can still seal a gas pore between separated grains. S9 keeps the gap fixed at 0.05 D and tests its force at both D/h = 100 and 150 at the angular endpoints.
   - Free-grain S9 inputs use `contact_gap = 0.05`, a separate lubrication floor, corrected contact arms and fresh initial conditions. [Force audit, free-grain checks and queue](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)


27. **The two-disk force error left after S10 is in the pressure load (S10, S11 report).** The storage-plane double count and the flat-wall line weight of ½ cancel to within 1–5% at D/h = 100, so the S9 pilots had nearly the corrected pull. With the corrected line force the totals exceed equilibrium by 15–17% at 20°–60° and 1.5% at 75° on D/h = 100. On D/h = 150 the excess is 0.3%, 5.9% and 14% at 20°, 40° and 75°. At 40° the fine total matches the force implied by the fitted menisci. At 75° grid spacing and interface width each move it by about 0.04. The measured 75° pressure jump stays 10–14% above the curvature value on every grid, so convergence at 75° is not shown. On D/h = 100 the 70° pair gives +6.2%. On D/h = 150 the excess is at most 0.09 W′, about 1° of contact angle near the 60°–75° transition. *(Revised 2026-12-02 by finding 31: the fine-grid excess is the apparent-angle shortfall, and the coarse 40–60° residual is the band suction lobe. The 40° jump bias was a fit artefact.)*
28. **The density-weighted interior momentum (S10) made the disks 5% too light (S11 report).** Inside a disk, the mixture density averages 0.878 over its volume fraction because the diffuse rim holds gas. The gravity split still subtracted the full liquid-density volume, and the disk fell at 0.952 g against 0.999 g. The 0.897 rebound was measured with that error. s3q uses the same weighted mass in both terms, and its free fall is 0.9989 g.
29. **The 75° pressure-jump bias is not the CSF/CH wall-term mismatch (S12 report).** On fixed pairs at D/h = 100 the measured jump is 11.2% above the curvature value.
    - With the wall term removed from both potentials, it stays at +10.9%.
    - With the wall term added to the CSF force, the meniscus becomes more wetting and the 75° load is 60% high. At 40° the jump bias rises from 12% to 23%.
    - The bias appears unchanged from D/h = 100 to 150 (+11.2%, +11.3%), so it comes from the contact-line model, not from resolution or from the IBM transfer.
    - It is a stated limitation and an uncertainty on the 70°–75° transition. The clip/MCL mass cycle remains an untested cause.
    - *(Revised 2026-12-02 by finding 31: the +11% is a bulk-to-bulk pressure difference that does not reach the grains. It is not a load error.)*
30. **Three post-JCP code errors, found by rerunning the JCP sinking cylinder and fixed in `c2d2b282` (S12 report).**
    - **(a) The s3s fallback discarded a usable solve.** When PFMG missed and the SMG redo broke down, it kept the SMG result and the projection aborted. The fix keeps the lowest-residual attempt.
    - **(b) The 2D CCF was halved without `ccf_disk_rim`.**
      - The diffuse kernel's line weight of ½ had been compensated by the storage-plane double count of `jcp2026-v2`. s3n removed the double count, which exposed the ½.
      - The fix applies line weight 2 in both 2D modes. The JCP axisymmetric runs had the same compensation.
      - The study runs use the rim kernel (weight 1) and are unaffected.
    - **(c) `ibm_weight_interior` counts only in-domain mass.** A body on a symmetry plane gets half its mass. The code now refuses that setup; full disks are unaffected.
    - **Verification (R2).** The JCP axisymmetric half-sphere is bit-identical to t = 0.2. The planar half-cylinder agrees to round-off up to t = 3.1 and within 3×10⁻⁶ to t = 5. All D/h = 100 runs of S11–S12 had zero PFMG misses, so (a) does not change them.
31. **The grains feel the pressure integrated through the meniscus, not the bulk jump, and the force error near the transition is ≤ 1° of contact angle (S13 report).**
    - **The momentum balance closes.** On fixed pairs, Σ(−∇p + Kψ∇C)h² over a control volume around a disk reproduces the recorded F_IBM within 1–4%. At 40–75° the load is pressure: the CSF inside the volume is ≤ 0.06, and faces using the MCL-extended ψ carry ≤ 0.004 at 60–75°.
    - **The pressure through the diffuse band is not a step.** It has a suction lobe on the gas side, 0.5–1.1 below p_G at 75° and 2.4–5.3 below the gas at 40–60°. The band-integrated jump ∫(p − p_G)dy / 2s matches σκ (local apex fit) within −5% to +3% at 70–75°, where the bulk jump is 8–13% high. At 40–60° the bulk jump matches σκ, and the uncompensated lobe adds attraction: 0.43 and 0.36 too negative on D/h = 100, 0.28 and 0.16 on D/h = 150.
    - **The neck force 2σ − ∫(p − p_G)dy tracks the corrected totals within −2.4% to +4.6%.** The bulk-probe estimate misses by 10–25% at 70–75°.
    - **The force excess over the model has two parts.** The realised apparent angle sits 0.2–1° below θ at 60–75° and 3.4–4.6° below at 40°. Evaluated at θ_app, the model closes the fine 40° and 75° pairs (0.0%, +0.1%). The coarse 40–70° pairs keep +8.6%, +8.0% and +2.5%, which is the lobe.
    - **Mechanism.** ψ is not uniform across the band: Kψ is +2.6 to +8.9 on the liquid side and −2.2 to −12.5 on the gas side, against σκ at equilibrium. In the band, advection balances CH diffusion (correlation 0.74–0.88), so each meniscus sits in a steady cross-interface circulation. The spurious currents belong to it. A uniform ψ would give an exact gradient force and no current. The source is not identified.
      - *Ruled out:* a 75°-only clip/C1-B cycle (the clip↔MCL exchange runs at every θ and C1-B is idle at 75°), a clipped gas tail, ghost ψ at 60–75°, and the liquid inventory.
    - **The 40° "+12%" jump bias (S10–S12) was a global-fit artefact.** With the local apex fit it is 0.9%.
    - **Consequence.** The equivalent contact-angle offset is 0.1° (D/h 100) and 1.0° (D/h 150) at 75°, and 0.8° at 70°. The 70–75° bracket stands. Coarse absolute cohesion at 40–60° is about 8% high at θ_app. Quote θ_app with the forces. The θ > 85° extension is untested (convex bridges throughout).

---

## 1. Summary

We want to simulate 15–20 sand-like disks resting as an aggregate on a wall, in air, with water held in the pore space as liquid bridges. Gravity, liquid–gas surface tension, the solid capillary force (CCF), and grain–grain / grain–wall non-penetration forces are on. There is no cohesive force. The main parameter is the static contact angle `θ`.

**Most of the physics is already in the code.** The planar 2D mode, CH phase field, MCL projection, CCF with torque, gravity, the ACTM + LIN_TAN contact model on the domain walls, and cohesion switched off are all in place. Holding the grains fixed while the bridges form and then releasing them also exists (`STARTUP`).

**Implementation status on 17 November 2026**

| Item | Status for the collapse study |
|---|---|
| C1, volume drift | C1-B maintains sharp liquid areas. Constraining gas as pores deform created haze in S4. S6–S9 use liquid-only correction for moving grains and track the fluid-side integral separately. |
| C2, bridge seeds | `init_type = 28` seeds grain and floor contacts. The study uses 0.021 D² per half-bridge and a floor factor of 0.6. S9 includes neighbours through 0.06 D so its 0.05 D gaps are seeded. |
| C3, floor angle | The floor is neutral at 90°. The sweep changes the grain contact angle. |
| C4, close approach | The planar lubrication model is active outside mechanical contact within its configured range. Dynamic dry impacts still require verification through arrest. |
| C5, mass restoration | S9 disables global restoration and uses the per-region liquid constraint for wet runs. |
| C6, diagnostics | Grain histories, light fields, phase budgets and region logs are available. S9 corrects the finite-gap contact counts. MCL trace-failure counters remain open. |
| C7, surface-tension mask | Raising the solid cutoff to 0.5 spoiled the S1 pair calibration. The study uses 0.05. The cause of the force jump between the two S8 gaps remains open. |
| C8, rolling resistance | Implemented and tested in S7. At μᵣ = 0.1 the touching 3 mm columns stand at 20°, 40° and 60° through t = 12. |
| Finite-gap mechanical contact | s3m applies friction at a common contact point, checks the floor lever arm and reports mechanical overlap. The four-disk pilot tests this numerical change through impact. |

The remaining uncertainties for a paper comparison are the bridge force at weak and strong wetting, water drift during motion, and the stability of the impact and deposit. The five-cell gap changes the physical bridge geometry. The S9 comparisons use a common gap at both grid resolutions. [S8–S9 audit and tests](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)

---

## 2. Physical problem

### 2.1 Configuration

- N = 15 or 20 identical rigid disks (sand, `ρ_s/ρ_L = 2.65`) forming a compact aggregate on the bottom wall of a closed box filled with air.
- Water sits in the pore space as pendular bridges at grain–grain and grain–wall contacts.
- Gravity acts downward on grains and fluids.
- Grain–grain and grain–wall contacts use the non-penetration (ACTM normal) and Coulomb friction (LIN_TAN) models. No cohesion model.
- The CCF and IBM pressure load transmit the capillary force to the grains. The liquid–gas surface tension acts in the fluid.
- The main control parameter is the static contact angle `θ` of the grains. Secondary parameters are the Bond number (grain size) and the water content.

### 2.2 What planar 2D implies

These points shape both the physics and the numerics. They are worth agreeing on before running.

1. **Disks are infinite cylinders.** All forces are per unit span. The code integrates them over the storage slab `twod_slab_thickness` (0.01 in the article runs); particle mass and inertia are per slab (`Particle.c`).
2. **A "bridge" at a contact of two touching disks is two separate liquid wedges**, one on each side of the contact point. The contact point disconnects them.
3. **Pores are closed.** Three touching disks in hexagonal packing enclose a pore of area `(√3/4 − π/8) D² = 0.040 D²` (equivalent radius 0.11 D). Four disks in square packing enclose `(1 − π/4) D² = 0.215 D²` (equivalent radius 0.26 D). A pore between two touching bottom grains and the wall is 0.107 D². From the first time step, the aggregate's interior air is a set of small closed cavities. This is why §6 matters for every run.
4. **The 2D meniscus has one curvature, so the capillary pull between touching disks turns repulsive before θ = 90°.** Across the neck plane, the force per wedge is `F' = σ (1 − κ_s y_n)`, where `y_n` is the neck height above the contact point and `κ_s` is the signed meniscus curvature (> 0 convex, liquid pressure above gas). For the equilibrium circular-arc wedge between touching disks, the computed values are:

| filling angle β | θ = 30° | θ = 60° | θ = 90° | θ = 120° | F' = 0 at |
|---|---|---|---|---|---|
| 15° (wedge 0.0013–0.0016 D²) | +21.7 W' | +10.5 W' | −3.6 W' | −16.6 W' | θ = 82.5° |
| 20° (wedge 0.0029–0.0040 D²) | +15.7 W' | +7.0 W' | −3.6 W' | −13.2 W' | θ = 80° |
| 30° (wedge 0.0092–0.0145 D²) | +9.7 W' | +3.6 W' | −3.6 W' | −9.7 W' | θ = 75° |

Here `W'` is the net weight of one grain per unit span for D = 1 mm. Values scale as `1/Bo`, so they are ~9× smaller at D = 3 mm. Numerically the sign change sits at `θ = 90° − β/2`. In 3D, the small-bridge limit between touching spheres is `2πRσ cos θ`, which changes sign at exactly 90°. **Expect the 2D collapse transition between θ ≈ 60° and 90°, not at 90°.** Test V2 checks that the code reproduces this table (§3.4).

### 2.3 Material properties and scaling

| Property | Value |
|---|---|
| Water | ρ = 998 kg/m³, μ = 1.0×10⁻³ Pa·s, σ = 0.0728 N/m |
| Air | ρ = 1.20 kg/m³, μ = 1.81×10⁻⁵ Pa·s |
| Sand (quartz) | ρ_s = 2650 kg/m³ |
| Ratios | `λ_ρ = rho2 = 0.0012`, `λ_μ = mu2 = 0.0181`, `rho_s = 2.655` |

Scaling follows the article's sinking-cylinder case: `L = D`, `U = √(gD)`, `t_g = √(D/g)`. Then `Fr = 1`, `Re` is the Galileo number and `We` is the Bond number `ρ_L g D²/σ`.

| D | Re | We (= Bo) | Oh | t_g | D/ℓ_c | W'/(2σ) | capillary Δt limit at h = 0.01 |
|---|---|---|---|---|---|---|---|
| 0.5 mm | 34.9 | 0.0336 | 0.0053 | 7.1 ms | 0.18 | 0.035 | 5.2×10⁻⁵ |
| **1 mm** | **98.8** | **0.1345** | **0.0037** | **10.1 ms** | **0.37** | **0.14** | **1.0×10⁻⁴** |
| 2 mm | 279.6 | 0.538 | 0.0026 | 14.3 ms | 0.73 | 0.56 | 2.1×10⁻⁴ |
| 3 mm | 513.6 | 1.21 | 0.0021 | 17.5 ms | 1.10 | 1.26 | 3.1×10⁻⁴ |

`W'/(2σ)` is one grain's net weight over the pull of two σ lines. At the proposed baseline D = 1 mm, capillarity dominates by ~7× per contact, so `θ` decides the outcome. D = 3 mm puts gravity and capillarity at the same order and is the natural second Bond number.

---

## 3. Simulation plan

### 3.1 Aggregate geometries

Two candidates. The choice is a decision for §8.

- **A – Pyramid-15.** Hexagonal packing with rows 5-4-3-2-1 (15 disks), bottom row resting on the wall. It is statically stable when dry if base friction suffices. It fails by the base row spreading outward, which the bridges resist. It has 30 grain–grain contacts, 5 grain–wall contacts, 16 closed triangular pores and 4 wall pores.
- **B – Column-20.** Square packing, 4 wide × 5 high (20 disks). Square packing without cohesion is mechanically unstable: it can only stand if the capillary normal forces raise the frictional resistance enough. This is the "collapsing structure" case. It has 31 grain–grain contacts, 4 grain–wall contacts, 12 closed square pores and 3 wall pores.

A perfect lattice under purely vertical gravity can sit in an unstable equilibrium. Give each row of B a small random lateral shift of ≤ 0.01 D, keeping the bottom row fixed. Use **the same seed for every θ**, so that `θ` is the only difference between runs. A ±5% polydispersity is an alternative: `p_mobile.inp` takes a radius per particle.

Generator for `p_mobile.inp` (x, y, z, R per line; z = slab centre as in the article runs):

```python
import numpy as np
R, z = 0.5, 0.005            # D = 1, slab thickness 0.01

def pyramid15(xc=8.0):
    pts = []
    for row, n in enumerate([5, 4, 3, 2, 1]):
        y = R + row * np.sqrt(3.0) * R
        pts += [(xc - (n - 1) * R + 2 * R * i, y) for i in range(n)]
    return pts

def column20(xc=8.0, shift=0.01, seed=1):
    rng = np.random.default_rng(seed)
    s = np.r_[0.0, shift * rng.uniform(-1, 1, 4)]   # bottom row not shifted
    return [(xc + (i - 1.5) * 2 * R + s[j], R + 2 * R * j)
            for j in range(5) for i in range(4)]

def write(pts, fname="p_mobile.inp"):
    with open(fname, "w") as f:
        f.write(f"{len(pts)}\n")
        f.writelines(f"{x:.6f} {y:.6f} {z} {R}\n" for x, y in pts)
```

Grains start exactly in contact with each other and the wall (gap 0). `p_fixed.inp` contains `0`.

### 3.2 Water content

- Seed a fixed liquid area per wedge, `A_w`, at every grain–grain and grain–wall contact. Keep `A_w` **the same for all θ**, so the water content is constant across the sweep.
- Proposed baseline: `A_w = 0.0035 D²`, which corresponds to β ≈ 20° (table in §2.2). Pyramid-15 has about 70 wedges, so ~0.25 D² of water, roughly 20% of the enclosed pore area (pendular regime).
- **Resolution floor:** the contact line on each grain sits at arc length `Rβ` from the contact point, which is 17 cells at β = 20° and D/h = 100. Near the contact point the MCL normals are averaged across the `C_S` ridge between the two grains (normals come from the gradient of the max-combined `C_S`). Keep β ≥ 15–20° so the contact lines stay ≥ ~13 cells away from that ridge.
- Bridges will form only once C2 exists (§5).

### 3.3 Run sequence

1. **Hold, 0 ≤ t ≤ 2** (~5 capillary times `√(ρD³/σ)` = 0.37 t_g). Grains are held at zero velocity (`STARTUP`, `startup_velocity = {0,0,0}`, `startup_time = 2.0`). The seeded liquid relaxes to the θ-equilibrium wedges. Mass restoration is on (static configuration, as in the article's static tests).
2. **Release, 2 < t ≤ 20** (0.18 s physical at D = 1 mm). Grains are free and mass restoration is off, as in the article's moving-body cases, unless C1-B is in place. Collapse of a ~5 D column takes a few free-fall times (`√(2·5) ≈ 3 t_g`). A stable aggregate shows no motion over the remaining time.

### 3.4 Run matrix

**Verification (small domains, short runs; do these first):**

| ID | Purpose | Setup | Pass criterion |
|---|---|---|---|
| V1 | Measure cavity loss (§6.5) | (a) Gas pocket r = 0.05, 0.1, 0.2 D in a liquid box, no grains, no gravity. (b) Triangular pore between 3 fixed touching disks with seeded wedges, θ = 30°, 120°. Run before and after C1. | Pocket volume drift < 1% over t = 20 |
| V2 | 2D bridge force, sign change | Two fixed disks, touching and at gap 0.05 D. One disk on the wall. `A_w` as §3.2, θ = 30, 60, 90, 120° | CCF + IBM load vs `σ(1 − κ_s y_n)` from the measured contour. Sign change near 90° − β/2. Log MCL trace failures in the wedge. |
| V3 | Wall contact angle (only if C3 option ii) | 2D droplet on the flat wall, θ = 30–120° | Angle within ~2% (article: < 1.5% on the cylinder) |
| V4 | Contact mechanics | Dry (no water): one disk dropped on the wall; dry column-20 | Rebound consistent with `e`; overlaps < 1% R; grains at rest do not drift |
| V5 | Hold stage | Chosen aggregate, θ = 60°, t ≤ 2 only | Wedges steady; liquid volume per bridge conserved |

**Production (full domain 16 D × 6 D, D/h = 100):**

| ID | Purpose | Runs |
|---|---|---|
| P-A | Contact-angle sweep (main result) | D = 1 mm; column-20; θ = 20°, 40°, 60°, 75° plus a dry reference (decision B). *Ended: θ ≤ 60° stand (finding 9); 75° and dry failed after deforming (findings 15, 18); the dry rerun with s3e was cancelled on slow nodes and not resubmitted.* |
| P-B | Gravity vs capillarity | D = 3 mm (Bo = 1.21); θ = 20°, 40°, 60° (75° is repulsive at any D; dry differs only by the air's Re). Seeded from the D = 1 mm hold at t = 2, held to t = 2.5. *The S4 runs failed after a graded onset that was an artefact of the gas-pocket constraint (findings 15, 16). Rerun with C1-B on liquid only (S6): 60° and 75° fold (finding 19). 40° stands to t = 20, swinging on a rolling base row; 20° rolls off its base, then folds (finding 21). Only 40° stands (finding 22), and every folding run fails before the deposit (finding 20). All four start to move by rolling on the wall, which the contact model did not resist (finding 23); they are rerun with rolling resistance in S7.* |
| V2t | Code's force vs θ | Touching pair, A_w = 0.021, production numerics. θ = 20–85° done (findings 14, 17). |
| P-C | Water content | θ = 60°, `A_w` × 0.5 and × 2 |
| P-R | Resolution | θ = 60°, D/h = 150 (Cn = 0.75 h), 0 ≤ t ≤ 5 (hold + first 3 t_g after release) |

A D/h = 50 pilot costs ~1/11 of a production run and can screen the geometry choice. The bridges are too coarse at D/h = 50 (meniscus radius ~5 cells), so it is not usable for results.

### 3.5 Measurements

- **Grains** (from `Particle_*.h5`): trajectories, centre-of-mass height, aggregate height and base width (runout) vs time, kinetic energy, and the contact list and coordination number from surface distances.
- **Liquid** (from `Data_*.h5`, connected-component labelling of `C_L ≥ 0.5` and `C_G ≥ 0.5`): number and volume of liquid bodies, bridge rupture and coalescence events, and number and volume of enclosed air pockets. **Per-region volumes are the quality indicator for §6.** The global liquid integral cannot detect the problem: pocket-scale errors are ~0.1% of the global volume in the article's pool cases.
- **Forces per grain:** CCF, hydrodynamic, contact. Check which of these `Particle_*.h5` already stores (C6).
- **Final state:** repose angle (A) or collapse runout (B) vs θ and Bo.

---

## 4. Inputs

### 4.1 Compile-time flags (`src/Include/Boundary.h`)

Relative to `HEAD`:

| Flag | Setting | Note |
|---|---|---|
| `TWOD_CARTESIAN` | define (already) | `AXISYM_RZ` undef |
| No-slip box | already the default branch | Left/right/bottom/top no-slip, `ZPERIODIC` slab. Do **not** reuse the half-domain (free-slip left) builds of the sinking-cylinder runs. |
| `VOF`, `VOF_DIFFUSE`, `SURFACE_TENSION`, `VOF_GRAVITY`, `USE_HYPRE`, `VOF_IBM` | define (already) | |
| `LAG_PARTICLE_RESOLVED`, `SUBSTEP`, `LAG_MARKER_FLAG`, `GRID_UNIFORM` | define (already) | |
| `ACTM`, `LIN_TAN` | define (already) | Normal and tangential contact models; wall collisions active on the x and y walls |
| `COHESION` | undef (already) | No cohesive force, as requested |
| `DRY_COLLISION` | undef in p0a; **define in p0b** (9 Dec 2026) | No fluid or capillary force on a grain while it has a contact that began at St > 5 (Biegert et al. 2017). It is needed for the correct rebound in liquid (P0 report §6). Caveat: St is fixed at onset, so an enduring contact that began fast stays "dry". |
| `STARTUP` | **define (done in S0)** | Hold-then-release, §3.3. Harmless for runs without a hold (`startup_time = 0` releases at t = 0) |
| `LUBRICATION_NORMAL` | define (already) | 2D form since `dc49c334` (§5, C4) |
| `VOF_DIFFUSE_RESTORE_MASS_EVERY_STAGE` | 0 (default) | Compile-time macro in `VOF_DIFFUSE.c`; 1 forces restoration on always. Since S0 the runtime input `[vof] mass_restore_until` controls it (C5) |

### 4.2 `parties.inp` (baseline: D = 1 mm, θ = 60°, column-20)

```ini
[geometry]
xmin = 0.0
xmax = 16.0
ymin = 0.0
ymax = 6.0
zmin = 0.0
zmax = 0.01

[grid]
NXM = 1600
NYM = 600
NZM = 1
ImportGridFromFile = 0

[twod]
twod_slab_thickness = 0.01
axisym_theta_cells = 1
axisym_theta_span = 6.283185307179586

[simulation]
time_max = 20.0
output_time_interval = 0.02
output_time_interval_2d = 0.02
default_dt = 5.0e-5
max_dt = 5.0e-5
constant_dt = 1
cfl = 0.25
ghost_nodes = 3
resume = 0

[flow]
Re = 98.8
ubulk_target = 0.0
startup_time = 2.0
startup_init = 0
startup_velocity = {0.0, 0.0, 0.0}
vel_init_type = 0

[vof]
We = 0.1345
rho1 = 1.0
rho2 = 0.0012
mu1 = 1.0
mu2 = 0.0181
# aggregate-bridge initializer, see C2
init_type = 28
bridge_area_per_wedge = 0.0035
bridge_contact_tol = 0.02
contact_angle_deg = 60.0
weno_order = 5
ch_iter_max = 300
ch_tol = 1.0e-9
# restoration during the hold only (C5); liquid budget log every 20 steps
mass_restore_until = 2.0
vof_mass_log = 20

[particle]
rho_s = 2.655
grav = {0.0, -1.0, 0.0}
N_forcing_loops = 2
Ndt_coll = 10
e_dry_wall = 0.9
e_dry_particles = 0.9
mu_s = 0.8
mu_k = 0.15
roughness = 3e-3
lub_range = 2.0

[conc]
richardson = {1.0, 0.0}

[lsolve]
P_CG_ETOL = 1.0e-7
P_CG_MAXIT = 300
CG_ETOL = 1.0e-8
CG_MAXIT = 300

[output]
output_vfc = 1
```

Notes:

- `twod_slab_thickness` must equal h (`Grid.c` requires dx = dy = dz with resolved particles): 0.01 at D/h = 100, 0.02 at D/h = 50, 1/150 at D/h = 150. The generator `tools/wa_setup.py` sets it from h.
- Every run folder also needs `stop.inp` containing `0` (read every step; the run aborts without it).
- `Cn` and `Pe_CH` are left at their defaults (`Input.c`): `Cn = 0.75 h = 0.0075`, `Pe = 0.9/Cn = 120`, as in all article runs. §6 argues for testing a larger `Pe`.
- `Δt = 5×10⁻⁵` is half the capillary limit at D = 1 mm. The adaptive step (`constant_dt = 0`) already includes the capillary constraint `cfl·√((ρ1+ρ2)h³We/4π)` (`Dtime.c`) and is an alternative. At D = 3 mm use `Δt = 1×10⁻⁴`, `Re = 513.6`, `We = 1.21`.
- Since `dc49c334`, `actm_new_pp_collision` uses `e_dry_particles` for grain–grain contacts (it used `e_dry_wall` before). The two are kept equal here anyway.
- `output_time_interval = 0.02` is too frequent at this size: a `Data_N.h5` of the production grid is ~450 MB (29 fields) and each output also writes a `Resume_N.h5` (~270 MB). 1000 outputs would be ~0.7 TB per run. See C6 (lighter output) before production.
- **Production options since S11** (not in the block above; the columns keep them):
  - `[vof]`: `bridge_area_per_wedge = 0.021`, `bridge_area_wall_factor = 0.6`, `bridge_contact_tol = 0.06`, `region_constraint = 1`, `region_gas = 0`, `region_every = 5`, `ccf_disk_rim = 1`;
  - `[particle]`: `contact_gap = 0.05`, `mu_r = 0.1`, `ibm_face_reaction = 1`, `ibm_weight_interior = 1`;
  - `[lsolve]`: defaults (PCG + PFMG with the SMG fallback, `hypre_fallback = 1`).

  Without `ccf_disk_rim = 1` a planar run gets half the line force before `c2d2b282` (finding 30). `ibm_weight_interior = 1` is invalid for a body cut by a symmetry plane; `c2d2b282` aborts on it.
- `mu_s`/`mu_k` are the code defaults. Whether to use sand-like values (~0.5) is a decision (§8). Hold them fixed across the θ sweep either way.
- Contact stiffness: the ACTM stiffness floor supports one grain weight at 0.1% R overlap (`GRAV_OVERLAP`). Bottom contacts carry several weights plus the capillary pull (up to ~16 W' per wedge at θ = 30°, §2.2). Overlap grows as `(load/W')^{2/3}`, i.e. ~0.5% D for 30 W'. That is acceptable, but log the maximum overlap.

### 4.3 Particle files

`p_mobile.inp` comes from the generator in §3.1. `p_fixed.inp` contains `0`.

### 4.4 Cost

Measured from the article runs on one 40-core node: 0.30 s/step at 307k cells (sinking cylinder), 0.69 s/step at 614k cells (two cylinders), 0.22 s/step at 240k cells (sphere impact). That is **~1.0–1.1 µs per cell per step**.

**Measured in S0 with this study's pyramid-15 input (2026-09-30, `largemem`):** 1.33 s/step at 0.96 M cells on 40 cores (D/h = 100), 0.59 s/step at 0.24 M cells on 20 cores (D/h = 50), 0.18–0.21 s/step at 40–60 k cells on 8 cores (V-test boxes, nodes shared by 5 jobs). The production grid is ~30% slower than the article estimate.

| Run | Cells | s/step | Steps | Wall time (40 cores) |
|---|---|---|---|---|
| D = 1 mm, 16 D × 6 D, D/h = 100, t = 20 | 0.96 M | 1.33 (measured) | 4.0×10⁵ | ~148 h ≈ 6.2 days |
| D = 3 mm, same grid, Δt = 10⁻⁴ | 0.96 M | 1.33 | 2.0×10⁵ | ~3.1 days |
| D/h = 150 (P-R), t = 0–5, Δt = 2.8×10⁻⁵ | 2.2 M | ~3 | ~1.8×10⁵ | ~6 days |
| D/h = 50 pilot, t = 20 | 0.24 M | 0.59 (20 cores, measured) | ~1.4×10⁵ | ~23 h on 20 cores |
| **Measured in P-A (2026-10-02–05)**, D = 1 mm, C1-B every 5 steps, t = 2 → 12 at dt = 5×10⁻⁵ | 0.96 M | 1.29–1.58 | 2.0×10⁵ | 72–88 h |
| Same at dt = 2.5×10⁻⁵ (recoveries; finding 10) | 0.96 M | 1.36–1.55 | 4.0×10⁵ | 6–7 days |

The ~12 production runs (P-A including θ = 75°, P-B, P-C, P-R) total roughly 65 node-days. With only two usable `largemem` nodes that is about a month of wall time unless `batch` frees up. Runs longer than the 48 h wall limit need `resume`. **Verify that a restart with active contacts reproduces the unrestarted run** (collision history `zeta_t`, contact lists, lagged capillary force); no article run exercised this with grains in contact.

---

## 5. Code changes

### C1 – Air-cavity / liquid-volume drift (required)

See §6 for the mechanism, evidence and options. Recommended path: implement the per-region volume constraint (option B) and use a larger `Pe` (option C) as a sensitivity check.

**C1-B implemented, under test (S2, 2026-09-30, binary `s2e`):** `src/Eulerian/VOF_DIFFUSE_regions.c`, `VOF_DIFFUSE_region_constraint()`, planar 2D only. Inputs: `[vof] region_constraint` (0/1), `region_band` (3 cells), `region_min_cells` (20), `region_log` (steps between lines of `regions.dat`). It runs once per step after the MCL projection, and once at the end of initialization, which sets the targets from the initial condition. Use it with global restoration off (`mass_restore_until < 0`).

1. Rank 0 gathers `C_L` and `C_S` (physical cells) and labels, on fluid cells (`C_S < 0.05`) with 4-connectivity, the liquid bodies (liquid share `C_L/(1 − C_S) ≥ 0.5`) and gas regions. Cutting at `C_S < 0.05` also splits regions at the diffuse channel between touching grains (§6.6).
2. The gas region(s) touching the top row are the open atmosphere and are unconstrained. Every other region is constrained, including wall pores and liquid bodies touching walls.
3. Regions are tracked from the previous step by overlap. Old and new regions linked by overlap form a family. The family keeps the sum of its old targets and shares it among its new regions in proportion to their areas (merge = sum, split = proportional). A region without ancestors is born with its current area. A family that touches the atmosphere is released.
4. Measured quantity: the **sharp area**. The signed distance s is recovered by inverting the equilibrium profile, and A = Σ H(s) h² with H = (1 + tanh(2s/h))/2, over the region and a band of `region_band` fluid cells (each band cell goes to the nearest region of that phase). A bulk shift δ ~ 0.01–0.05 changes H by ~10⁻⁵ per bulk cell, where the plain integral ∫C_L would count it fully. (A first version used width h. That left ~5×10⁻⁴ per bulk cell, i.e. ~0.002 D² over the 40k-cell liquid of V1(a), which is 6% of an r = 0.1 pocket.) Dissolution into the bulk is therefore not mistaken for a volume change, while the contour motion caused by the clip, dissolution or MCL exchange is.
5. Correction: the liquid share of the band cells gets α φ(1 − φ), with α found by bisection so that A = target. Pockets are corrected first, then liquid bodies, in 3 Gauss-Seidel sweeps, because they share interfaces. Regions below `region_min_cells` are free (target = area), so no stale target enters a merge.
6. Rank 0 scatters `C_L` back. Cost: two gathers and one scatter of a 2D plane per step, plus serial labelling of NXM × NYM cells.

`vof_mass.dat` gains a `region_cum` column (all-cell liquid added by the constraint).

**Smoke tests (t = 0.5, `runs/S2_regions/smoke`).**
- **Pocket r = 0.1:** area held to 8×10⁻⁷ relative.
- **Triangle θ = 30°:** pore held to 1.4×10⁻⁵, and the six wedges (split at the contact channels) held exactly. Two 1-cell gas specks form where adjacent wedges meet.
- **Rate of correction:** the constraint removes ~0.13 D²/t_g, against the MCL projection adding liquid at about the same rate. That is six times the wedge liquid per t_g, which is also why the S1 global numbers drift.
- **Cost:** 0.38 s/step against 0.18 for the same box. The bisection evaluated every cell of a region's band, including the saturated interior of a big liquid body.
  - *Done (s2f):* bisection on interface cells only: 0.20 s/step.
  - *Production grid (V5):* the serial rank-0 gather and labelling of 0.96 M cells still costs ~0.6 s/step (2.0 against 1.33). s3c adds `[vof] region_every` (production uses 5; drift per step is ~10⁻⁵ D²).
  - s3c also counts only constrained regions in the "lost" total; flickering one-cell fragments had dominated it.
  - S5 (2026-10-21): `[vof] region_conserve` (default 0) makes the bookkeeping conserve liquid for moving grains. At 1, liquid with no constrained ancestor is erased and small bodies carry no target; at 2, detached droplets are also erased. Binary s3g. See the [S5 report](reports/S5_C1B_MOVING_GRAINS_REPORT.md).
  - S2/S3 results: [S2/S3 report](reports/S2_S3_REGIONS_AND_HOLD_REPORT.md). The moving-grain bookkeeping passed V1(c) (pocket held to 2.5×10⁻⁴ past a moving disk). It holds contours, not phase integrals (finding 12). Open point: resume does not store the previous labelling (targets restart from the current areas; the restart regression differs by 0.1% in the liquid integral).

### C2 – Aggregate bridge initializer (implemented in S0)

`VoF_init_aggregate_pendular_bridges_2d` (`VoF_Init.c`), `init_type = 28`, inputs `[vof] bridge_area_per_wedge` (A_w, default 0.0035) and `bridge_contact_tol` (default 0.02):

- Every rank collects all grains (mobile and fixed). A contact is a grain pair, or a grain and any of the four domain walls, with surface gap below `bridge_contact_tol`.
- Each contact gets the fluid part of `{x : (d_a(x) + d_b(x))/2 < ℓ}`: an ellipse with foci at the grain centres (a parabola for a wall contact), i.e. two smooth wedges either side of the contact point. The first version used `max(d_a, d_b) < ℓ`, as proposed here, but that set has sharp "ears" where the two offset circles cross.
- `ℓ` is found per contact so the region outside all solids has area 2 A_w (two wedges): the region is sampled on a fine square (R/400) and `ℓ` is the matching quantile of `(d_a + d_b)/2`, so no bisection is needed.
- The seed is the tanh profile of `((d_a + d_b)/2 − ℓ)/|∇|` (an approximate signed distance), clipped by `C_S` as in the other initializers.
- Rank 0 writes `bridge_seed.dat` (contacts, gaps, ℓ, estimated filling angle). A_w = 0.0035 gives β ≈ 20° at grain–grain contacts and ≈ 26° at grain–wall contacts, as intended in §3.2. Pyramid-15 gets 35 contacts (30 grain–grain, 5 grain–wall) and 16 closed pores of 0.041 D².
- `A_w = 0` gives the dry reference run.
- Also added for V1(a): `init_type = 27`, a static gas pocket of radius `[vof] pocket_radius` at the box centre.

### C3 – Wall contact angle (decision)

Today the bottom wall is a **90° wall**. `VOF_DIFFUSE_set_boundary_values` fills the no-slip-wall ghosts with a zero gradient, and the MCL ghost map (`mcl_global_map_y`) sends ghost rows to row 0. The PLIC wall-wetting path (`VOF_WETTING`) is explicitly blocked with `VOF_DIFFUSE` in `Boundary.h`.

- **(i) Keep the wall neutral (90°).** No work, and it is a clean design for a sweep over grain `θ`: the substrate stays the same. The grain–wall wedges are then asymmetric, with θ on the grain and 90° on the wall.
- **(ii) Wall with its own angle (`contact_angle_wall_deg`, default = grain θ).** Needed if the substrate should be the same material as the grains. Implement a flat-wall wetting ghost fill: the Liu–Ding characteristic construction specialised to a planar wall, or the geometric condition of Ding & Spelt (2007). Apply it consistently in three places: `VOF_DIFFUSE_set_boundary_values` (for `C_L` and `ψ_LG`), the MCL ghost map, and an explicit lagged boundary term in the implicit biharmonic solve. No CCF is needed on the wall because it is fixed. Validate with V3.

Recommendation: start with (i), and revisit after the first P-A results.

### C4 – Lubrication in 2D (implemented in `dc49c334`)

**Problem at the article commit.** `lubrication.c` applied the sphere–sphere formula `−6π μ R_eff² g_n / h`, with `μ = 1/Re` (liquid) whatever phase fills the gap. It was not scaled by the slab thickness, while every other force (IBM, CCF, gravity, ACTM stiffness through `M`) is. For two D = 1 disks at gaps of 0.5–2 cells it exceeded the consistent 2D value by 5–10× (slab = 0.01), and the excess scaled with `1/slab`, so results would have depended on the arbitrary storage thickness. No article case had grains in contact, so this was never exercised.

**What `dc49c334` does** (under `TWOD_CARTESIAN`):

- Normal force: the Reynolds-lubrication value for parallel cylinders, `F' = 3√2 π μ g_n (R_eff/h)^{3/2}` per unit span, multiplied by the slab thickness. For a grain–wall contact `R_eff = R`. The gap `h` is floored at `roughness × R`, as in the 3D formula.
- Viscosity: `μ/μ_L = φ + (1 − φ) λ_μ`, where `φ = C_L/(C_L + C_G)` is sampled at the contact point with a 3×3 delta kernel. Solid (`C_S`) tails are excluded from the mix.
- A 2D tangential (Couette) term also exists; it is inactive while `LUBRICATION_TANGENTIAL` stays undefined.

V4 exercised floor contact and V2 measured the static pair load. Static pairs do not test dynamic squeeze forces. S4 reports the dry impact failures, and S9 includes an oblique impact with fluid forces active. [S1 contact checks](reports/S1_VERIFICATION_REPORT.md#65-v4-contact) · [S9 tests](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)

### C5 – Runtime switch for mass restoration (implemented in S0)

`[vof] mass_restore_until` (default −1, off): global restoration runs every RK stage while t < this value. The compile-time macro, if set to 1, still forces it on. It is not needed if C1-B is implemented, because the per-region constraint then runs throughout. (A first version evaluated `params->time` during initialization, before the time loop sets it; ranks could disagree and deadlock in `MPI_Allreduce`. Initialization now uses t = 0.)

### C6 – Diagnostics (partly done in S0)

Done:
- `[vof] vof_mass_log = N` writes `vof_mass.dat` every N steps: fluid-side `∫C_L`, `∫C_G`, the areas of `C_L ≥ 0.5` and `C_G ≥ 0.5`, and the **all-cell liquid budget**. The budget is the running change of `∫C_L` over every physical cell, split into the CH solve, the per-stage clip, the MCL projection (with its admissibility clip), global restoration, and changes between stages (the `C_S` rebuild clip when grains move). It closes to ~10⁻¹¹, and the CH solve term stays at ~10⁻¹⁴.
- Region labelling (liquid bodies, enclosed pockets) in post-processing: `analysis/scripts/wa_fields.py`.
- `Particle_*.h5` already stores per grain `F_IBM`, `F_CCF_cum`, `F_coll`, `F_rigid`, `Fc`, `T_*`, `U`, `Omega`, `X`. `mobile.dat` gives every step for ≤ 2 mobile grains only.

Later stages implemented `[output] grain_log` for all mobile grains, contact counts and maximum overlap, lightweight fields via `output_vof_light`, and configurable checkpoint frequency. S9 updates overlap for finite-gap contacts. MCL trace-failure counters remain an open diagnostic.

### C8 – Rolling resistance (implemented in S7, binary s3k)

`lin_tan_rolling()` in `Lagrangian/collision_models/lin_tan.c`, called after `lin_tan()` for grain–grain and grain–wall contacts. Input `[particle] mu_r` (default 0: the function returns at once and s3k reproduces s3j byte for byte). Planar 2D only.

- **Model:** the rolling analogue of the LIN_TAN spring. The rolling velocity is v_r = R_r (ω_p − ω_p2), with R_r = R R₂/(R + R₂) (R at a wall). The rolling force −k_t ζ_r − d_t v_r is capped at μ_r F_n and applied as a pure couple ±R_r F_r. It reuses the contact's tangential stiffness and damping.
- **Checkpoint:** the spring is stored in the `zeta_t[2]` slot of the collision data, which is always zero in planar 2D. The file layout is unchanged, and old checkpoints read a zero spring.
- **Tests (V6, D/h = 50):** threshold and acceleration of one disk on an incline, one disk on a fixed disk (R_r = R/2), two stacked disks, and a restart. All within 1% of the model or exact. Details in the [S7 report](reports/S7_ROLLING_RESISTANCE_REPORT.md).

### Not needed

- Gravity on grains and fluid, surface tension, CCF force and torque in planar mode.
- The ACTM + LIN_TAN contact model with domain-wall collisions (x and y walls in the 2D box).
- No cohesion (`COHESION` already undef).
- Per-particle radius in `p_mobile.inp` (for polydispersity).
- Hold-then-release (`STARTUP`, `startup_init = 0`).
- The adaptive time step with the capillary limit.

---

## 6. The air-cavity dissipation problem

### 6.1 Mechanism

At a curved interface, the CH equilibrium has a uniform chemical potential `ψ_0`. The balanced potential-form force converts `ψ_0` into the Laplace jump: `p_L − p_G = (6√2/(Cn We)) ψ_0`. With `p_G − p_L = κ/We` for a gas pocket of curvature `κ`:

```
ψ_0 = −κ Cn / (6√2),   and both bulk values shift by   δ = ψ_0 / F''(bulk) = −κ Cn / (3√2) ≈ −0.24 κ Cn
```

since `F'' = 1/2` at `C_L = 0` and `C_L = 1` for this double well. Inside a gas pocket `C_L` therefore wants to sit at `δ < 0`. Two effects follow.

1. **Dissolution (conservative).** The pocket's gas spreads into the surrounding liquid as a small bulk deficit, so the `C_L = 0.5` contour shrinks even though total gas is conserved. This is the "spontaneous shrinkage" of Yue, Zhou & Feng (2007). Its rate is set by the mobility `1/Pe`.
2. **Clipping sink (non-conservative).** `diffuse_bound_liquid_fraction` clips `C_L` to `[0, 1 − C_S]` after every RK stage. Inside the pocket, the clip resets `δ < 0` to 0 each stage and CH diffusion re-creates it, so gas is destroyed continuously rather than just redistributed.

The same holds with the phases swapped. A convex liquid body (liquid at the higher pressure) sits at `1 + δ`, gets clipped to 1, and loses liquid. **Clipping removes whichever phase is at the higher pressure.** Moving-body runs have mass restoration off (article, *Mass redistribution* subsection), so nothing compensates.

### 6.2 Evidence: 1D radial model with the code's free energy

A 2D-polar Cahn–Hilliard model with the same bulk term, `Cn = 0.0075`, `h = 0.01`, `Pe = 120`, no flow, and a no-flux wall at r = 2 D (script in Appendix A). This is a model of the scheme, not a PARTIES run; V1 measures the real code.

- **Bulk shift check.** The pocket-centre `C_L` settles at −0.0187 and −0.0091, against −0.0207 and −0.0091 predicted by `δ = −κ Cn/(3√2)`.

| Pocket r₀ | Gas left, with clip (as in code), t = 10 / t = 20 | Contour radius at t = 20, clip / no clip |
|---|---|---|
| 0.05 D | pocket gone by t ≈ 10 (also without clip) | 0 / 0 |
| 0.10 D | 0.862 / 0.755 | 0.065 D / 0.086 D |
| 0.20 D | 0.957 / 0.914 | 0.185 D / 0.195 D |

Sensitivity at r₀ = 0.1 D (gas left at t = 20, with clip): baseline 0.755; `Pe × 4` gives 0.928; `h` and `Cn` halved (`Pe = 0.9/Cn`) gives 0.831. A convex *liquid* drop of r₀ = 0.1 D in gas loses exactly the same fraction (0.755), by the `C ↔ 1 − C` symmetry of the double well.

This matches the behaviour already observed: small cavities dragged into the water slowly dissipate. The time unit in the model is the same convective unit as in the runs.

### 6.3 Why it is central for this study

- **Every interior pore is a closed pocket from t = 0 (§2.2).** Hexagonal pores hold ~0.030 D² of air after seeding (equivalent radius ≈ 0.10 D), right in the r₀ = 0.1 D row above.
- **The relevant curvature is that of the corner menisci** (`r_m` = 0.02–0.17 D, §2.2 table), not the pore radius. The shift `δ` is then ~0.01–0.05, so pores can lose faster than the circular estimate suggests.
- **The sign follows θ.** For wetting grains (concave menisci, θ < 90° − β) the pore air is at the higher pressure: air is removed, water is added, and pores fill artificially, so cohesion is **overestimated**. For non-wetting grains (convex wedges) the water is at the higher pressure: bridges drain, so cohesion is **underestimated**. The error amplifies the θ trend being measured.
- **Order of magnitude.** If each of pyramid-15's 16 pores lost ~25% of its air over a run, the added water (~0.12 D²) would be ~50% of the seeded water (~0.25 D²). This estimate is for circular pockets; V1(b) gives the real number.
- **Why the article did not see it.** The article's global conservation figures (≤ 0.03%) cannot detect this: a pocket is ~0.1% of a pool.

### 6.4 Fix options

| Option | What | Removes | Cost / risk |
|---|---|---|---|
| **A. Clip only where needed** | Stop clipping the transported `C_L` to [0, 1] in fluid cells. Keep `C_L ≤ 1 − C_S` in the diffuse solid (needed by MCL/CCF). Clamp `C_L` to [0, 1 − C_S] only when building `ρ`, `μ` and `C_G`. | Clipping sink | Hours. Dissolution remains: in the model the r₀ = 0.1 D contour still shrinks to 0.086 D. Watch every place that assumes `C_L ≥ 0`, especially `C_G = clamp(1 − C_L − C_S)` in the property update: without the clamp, `ρ` could go negative. |
| **B. Per-region volume constraint (recommended)** | Each enclosed air pocket and each liquid body is incompressible and closed, and no evaporation or dissolution is modelled, so **its volume is a physical invariant**. Label connected regions (`C_G ≥ 0.5` and `C_L ≥ 0.5`, excluding `C_S ≥ 0.05`). Track identity across steps by overlap, with the target set at birth; merges sum targets and splits divide by current volume. After each stage, restore each region with the existing `w = C_L(1 − C_L)` redistribution restricted to its own interface band. The open atmosphere is left free. | Clipping sink, dissolution, Ostwald exchange between bridges, MCL-projection loss | ~1 week with tests. Labelling a 2D field of ≤ 1–2 M cells by gathering to one rank is affordable. Main risk: bookkeeping when a grain sweeps the diffuse band next to a pocket (why the article disables global restoration for moving bodies). Here the target is the physical constant rather than a measured integral, but it must be tested (V1 with a moving disk). |
| **C. Lower mobility and/or finer Cn** | Raise `Pe` above `0.9/Cn`, refine `h` and `Cn` | Slows both effects: `Pe × 4` cuts the model loss 24.5% → 7.2%; halving `Cn` cuts it to 16.9% | No code change. Mobility sets how the contact line moves in CH (Yue, Zhou & Feng 2010), and the article's wetting validation used `Pe = 0.9/Cn`, so the droplet-on-cylinder test must be repeated at the new `Pe`. With a capillary-limited `Δt ∝ h^{3/2}`, each halving of `h` costs ~11× in 2D. |

Recommendation: implement **B** (with **A** as a cheap first step that can be tested in a day), and run **C** as a sensitivity check on one production case.

### 6.5 Test V1 (before and after the fix)

- (a) Static gas pocket, r = 0.05, 0.1, 0.2 D, in a liquid box of ~4 D × 4 D, no grains, no gravity, `Pe` = 120 and 480, t = 20. Log the pocket volume (labelled region), `min C_L`, and the per-stage clipped amount.
- (b) Triangular pore between three fixed touching disks with seeded wedges, θ = 30° and 120°. Log pore air volume and wedge volumes: this directly measures the sign-flipping bias of §6.3.
- (c) After C1-B: case (a) with a disk translating past the pocket at the release-stage speeds, to check the moving-solid bookkeeping.

Target: pocket-volume drift < 1% over t = 20.

As run in S1 (2026-09-30): (a) uses a 2 D × 2 D box. The clip loss is local to the pocket, and the 1D model gives the same numbers in an equal-area disk (R = 2/√π) as at R = 2 (`analysis/scripts/model_ch1d_pocket.py`). (b) runs without restoration. The budget log (C6) splits the change of the all-cell liquid integral into clip, MCL and restoration.

### 6.6 Two further non-conservative paths found in S0 (2026-09-30)

**Diffuse contact channel.** The solid profile `C_S = ½ − ½ tanh((r − R + 4.16 Cn)/(2√2 Cn))` puts `C_S = 0.05` at r = R and `C_S = 0.5` at r = R − 4.16 Cn. Where two grains touch, `C_S = max(C_S,a, C_S,b)` dips to ~0.08 at the contact point, so the phase field sees a channel ~8.3 Cn (6 cells at D/h = 100) wide at the `C_S = 0.5` level. Consequences:
- the two wedges of a contact are one liquid body (seeded liquid fills the channel), not two;
- a pore is sealed only while liquid fills the channels of its contacts. A dry contact joins the pore to the open air, so "every pore is a closed pocket from t = 0" (§2.2, §6.3) holds for wetted contacts only;
- the IBM forces the flow only at the markers (r = R), so advection through the channel is weak, but CH diffusion acts there freely.

With the C1-B labelling cut at `C_S ≥ 0.05` (as proposed in §6.4), the channel cells are excluded and the regions split as in the sharp 2D topology. Exchange through the channel then shows up as a transfer between regions, which the per-region constraint would undo.

**MCL projection into the solid rim.** `VOF_DIFFUSE_apply_contact_angle` overwrites `C_L` in cells with `C_S ≥ 0.05` (the extension that imposes θ). The CH solve then exchanges liquid freely between rim and fluid. The rim holds a lot of liquid next to small wedges: a seeded pair has 0.019 D² of `C_L` in the rim (`0.05 ≤ C_S < 0.5`) against 0.007 in the fluid. The article's mass integral (and the restoration target) covers `C_S < 0.05` only, so the projection acts as a source/sink it cannot see. In the first 0.02 t_g of the V2 pair runs, while the seeded wedges relax, the projection adds 7.1×10⁻³ D² at θ = 30° (as much as the whole fluid-side liquid, 7.1×10⁻³) and removes 3.7×10⁻³ at θ = 120°. The clip removes 1.6×10⁻³ and 6.4×10⁻³, and restoration holds the fluid integral fixed by moving the difference through the interfaces. The sign again follows θ. Whether this persists once the wedges are at equilibrium is what the long S1 runs measure (V1(b) without restoration).

---

## 7. Other known limitations to keep in view

- **Static contact angle only**, with no hysteresis (article conclusion). Bridge rupture on separation depends on the receding angle in reality.
- **Bridge rupture is diffuse.** The neck pinches when it thins to a few `Cn`, so rupture distance depends on resolution. P-R checks this.
- **Wedge resolution near contacts.** MCL normals are averaged across the `C_S` ridge between touching grains, and near a no-slip wall the MCL samples row 0. Keep β ≥ 15–20° (§3.2) and log trace failures (V2).
- **Non-equilibrium diffuse menisci** (finding 31). Each bridge carries a steady cross-interface CH flux, so the bulk pressure difference is not σκ and spurious currents persist. The grain load is the band-integrated pressure. Report forces against the measured apparent angle, and treat the coarse-grid cohesion at 40–60° as about 8% high.
- **2D ≠ 3D capillary cohesion** (§2.2). The paper should frame results as planar (liquid prisms between parallel rods), not as spheres.

---

## 8. Decisions needed

**2026-12-06 (user): commit and push the current work, then start Phase 0 of `JFM_PAPER_STUDY_PLAN.md`** in a clean tree: `runs/Phase0/<sub-step>/` and `analysis/Phase0/<sub-step>/`. Code, jobs and roadmap updated the same day. The plan's decisions D2–D7, D9 and D10 are not yet confirmed one by one. Phase 1 pairs have not been submitted.

**2026-12-02 (user): re-analyse the pressure load from the saved data before going on** (S13, finding 31). Done: the bias does not threaten the transition. Runs proposed in S13 §6 (90–120° pairs, Pe × 4, MCL/clip off, fine 70° and D/h = 200 at 75°) wait for the user's go, as do the columns.

**2026-12-01 (user): step 1, the code fixes, then the columns on the user's go.**
- Fix the fallback, the 2D CCF line weight and the half-body guard; verify against the JCP runs; commit under the user's name to m-jalabert. *Done: `c2d2b282`, verified in R2 (finding 30).*
- The JCP paper runs in `2D_TESTS` are read only.
- **Next, waiting for the user's go:** full columns at D/h = 100 with s3u and the production options of §4.2.

**2026-11-30 (user): keep the solver clean-up s3s and move on with the 75° pressure bias as a limitation,** after S12 ruled out the wall-term mismatch (finding 29). The `psi_wall` code was reverted. The fine S12 runs were cancelled.

**17 November 2026.** Stop the five queued touching-disk follow-ups and test free four-disk aggregates at a common finite gap. The S7 conclusion is restricted to its observation window and contact model. [Test conditions and status](reports/S8_S9_FINITE_GAP_COLLAPSE_REPORT.md)

**Taken 2026-09-30 22:35 (user):**

- **A → more water per contact** (option iii): touching grains, no asperity gap, no grid refinement as the main remedy. **Chosen (2026-10-01): A_w = 0.021, grain–wall wedges 0.6 × A_w** (`bridge_area_wall_factor`). Pair force 73% (20°), 85% (40°), ~100% (60°) of the model. θ = 75° bridges decay at D/h = 100 (S1 report §6.7).
  - *Caveat (2026-10-01, S2 square-pore seed):* at θ = 20° the equilibrium filling angle is β = 41.7° at grain–grain contacts. In square packing that leaves 90° − 2β = 6.6° (≈ 6 cells) between neighbouring contact lines on a grain, and on bottom-row grains 3.8° to the wall wedge. These gaps are below the diffuse resolution, so at θ = 20° the four wedges of a pore join into one liquid ring at t = 0, while at θ = 60° (β = 37.5°) they stay separate. θ = 20° therefore sits at the pendular–funicular boundary. Kept as the default.
  - Alternative if one regime is wanted across the sweep: A_w ≈ 0.017 with walls × 0.55 keeps ≥ 10 cells between wedges at θ = 20°, at the cost of θ = 60° steadiness (A_w = 0.014 was unsteady at 60°). V5 can be switched before it starts. Consequence: hexagonal packing holds pendular wedges only up to β = 30° (A_w ≲ 0.006). With more water its pores flood, so the aggregate is **column-20** (square packing, pendular to β = 45°; decision 1 below follows from A).
- **B → wetting angles only**, the range of real sands: **θ = 20°, 40°, 60°, 75° plus dry**. Clean quartz is 0–30°, aged or organically coated sand 40–80°. With A_w = 0.014 the 2D pull between touching grains vanishes near θ = 90° − β/2 ≈ 74°, so 75° marks the loss of cohesion. θ = 90°/120° are dropped (finding 7).
- Cancelled after the decision: the gap series, the resolution series at the old water content, the CSF-cutoff regression at 0.5, V1(b) at the old water content, and 5 of the 6 V1(a) pocket runs. List in `runs/S1_verification/CANCELLED_after_decision_A_B.txt`.

**2026-11-16 (user): test the finite gap on pairs at 20° and 40°.** Decision A (2026-09-30) took more water instead of a gap, and the gap series at wetting angles was cancelled then. It is reopened as a test only: the capillary pull is too weak at wetting angles, and a gap would also keep contacts from going sub-cell (finding 20) and connect the pores. 60° is added for the 20°/60° contrast, and a second gap (0.02 D). The S7 column jobs are kept (three running, five pending).

**2026-11-15: the user leaves the S7 choices to the analysis ("proceed, I trust your decisions").** μ_r = 0.1 and the 60° run stand as taken on 11-09. Taken on 11-15 (S7 report §4.2):
- **The three μ_r = 0.1 columns run on to t = 12.** They are at rest, but S6's 20° failed late.
- **Queued:** 75° at 3 mm with μ_r = 0.1; 20°, 40° and 60° at 3 mm with μ_r = 0.01; 75° at 1 mm with liquid-only C1-B, μ_r = 0.1 and dt = 2.5×10⁻⁵ (the gap flagged on 11-05). Jobs 555272–555276.
- **Held back:** a D = 5 mm series (Bo = 3.4) with μ_r = 0.1, until 75° at 3 mm has shown whether the transition sits between 60° and 75°. It needs its own hold test.
- **Still open:** K (50°, now moot unless μ_r = 0.01 restores the fold), and the dry reference.

**2026-11-09: J started, extended to 60° (S7 report).** The user asked to proceed after 40° reached t = 20.
- **40° stands to t = 20, and its swing still grows.** A longer run cannot settle it (finding 21).
- **Every 3 mm failure starts with rolling on the wall** (finding 23), so J now concerns the folds at 60° and 75° as well as the 20° roll-off.
- **Done:** rolling resistance in LIN_TAN (s3k, off by default), tested on one and two disks.
- **Queued in batch:** 20°, 40° and 60° at D = 3 mm with μ_r = 0.1, from the t = 2 seeds, to t = 12 (jobs 547136–547138).
- **To confirm (user):**
  - **μ_r = 0.1.** It is a new physical parameter of the model. The jobs can be cancelled or regenerated with another value before they start (`tools/gen_S7_columns.py s3k <mu_r>`).
  - **60° in the set.** J as put on 11-04 named 20° and 40° only.
- **Not started:** K (50°), a second μ_r, 75°, and the two gaps flagged on 11-05 (1 mm 75° with liquid-only C1-B; the dry reference).

**2026-11-04 (user): I and L.**
- **40° continues in place** from its t = 12 checkpoint to t = 20 (job 541874, largemem, 28 ranks as before). Only time_max changed (12 → 20). The first job's logs are kept as `output_t2-12.log` and `error_t2-12.log`.
- **The 70°/80° continuations (537503, 537505) are cancelled.** Their folders and the 80° hold checkpoint remain.
- **J and K are not taken for now.**

**Raised by S6 on 2026-11-04** (S5 report §8.8). The 3 mm runs have ended. Only 40° stands, and 20° fails through the rolling mode.
- **I. 40° to t = 20.** Continue from its t = 12 checkpoint (~3 days on largemem, no code change) to see whether the undamped swing grows, holds or damps.
- **J. Rolling resistance.** Add a rolling-resistance torque to LIN_TAN, which has none, and test it on one disk (~1–2 days). Then rerun 20° (and 40°) from the t = 2 seed (~4 days each). This decides whether the lower transition (finding 22) is physics or model.
- **K. 50° at 3 mm,** to narrow the fold transition: a 1 mm hold to t = 2, then the 3 mm run (~4.5 days).
- **L. Cancel the 70°/80° continuations** (537503, 537505), which lie on the folding side.
- **Recommendation:** I and L now. J before the 20° result is used.

**2026-10-31 (user):** **test the late failure for dt.** 75° is rerun from its t = 7.0 checkpoint with dt = 2.5×10⁻⁵ and Ndt_coll = 20, so the collision time is unchanged (job 539358, `PB_D3mm_th075_s3j_liq_r1`; S5 report §8.4). The 60° run is not restarted. *2026-11-03: it failed at t = 7.307 at the same grain, so dt is not the cause (finding 20).*

**2026-10-30 (user):** **bracket the 3 mm transition from below.** 40° and 20° with C1-B on liquid only, from the t = 2 holds that seeded S4 P-B (no new hold). The 70°/80° continuations are put on Slurm hold, and the 80° hold runs on to t = 2 so its checkpoint stays usable (S5 report §8.2).

**2026-10-28 (user):** once the liquid-only 60° column at D = 3 mm stood past t = 4, **bracket the transition in θ at D = 3 mm** (θ = 70°, 75°, 80°, C1-B on liquid only) instead of running the D = 2 mm series. *2026-10-30: 60° and 75° both collapse (finding 19), so the transition lies below 60° and 70°/80° fall on the failing side.*

**2026-10-25 (user):** after (i) fell short, F → **both in parallel**: the stability study F(ii) with a D = 2 mm series (S6), and work on the source of the deforming-column failure (S5).

**Raised by S4 on 2026-10-20:** F → **(i), user 2026-10-20**: fix C1-B so that new droplets cannot add water, test on a pulled pore, rerun P-B (S5 report). G (queue for `PA_dry_s3e`): left pending in `batch`. H (wetting-wedge pull): open. Options and recommendation in the [S4 report §8](reports/S4_PRODUCTION_INTERIM_REPORT.md).

**Raised by S4, taken 2026-10-05 (user):**

- **C. Stop P-A θ = 20–60° at t ≈ 9 → yes.** They have been static for 5–7 t_g. `tools/stop_at_time.sh` writes `stop.inp` once a run passes t = 9.002 with its t = 9.0 checkpoint written, and the code then saves a final Data/Resume/Particle set. Stopping releases P-B θ = 20° (after P-A θ = 20°, batch) and θ = 40° (after P-A θ = 60°, largemem).
- **D. Time step → stay below the code's capillary criterion.** dt ≤ 2.5×10⁻⁵ at D = 1 mm, with Ndt_coll scaled so Ndt_coll·dt = 5×10⁻⁴ (same contact stiffness). P-B at D = 3 mm keeps dt = 5×10⁻⁵, below its criterion of 7.8×10⁻⁵.
- **E. Dry impacts in air → approved if `PA_dry_r1` fails at an impact.**
  - *Fix:* binary **s3e** = s3d + `ROUGH_COLLISION` + `DRY_COLLISION`, with roughness = 0.02. The contact then starts at a surface gap of 0.02 R = 1 h, before the IBM stencils overlap, and the fluid force is switched off while a collision with St = (2/9)ρ_s g_n R Re > 5 is active. St uses the liquid Re, so `DRY_COLLISION` would also remove capillary forces at fast wet contacts. s3e is therefore for the dry reference only.
  - *No restart:* touching grains would start in overlap, so s3e cannot continue a checkpoint. The dry reference would be rerun from t = 0 with grains spaced by 1 h.
  - *Checked now:* the dry impact tests `V4i_impact` T1–T3 replay the failing impact under the P-A numerics, the `PA_dry_r1` numerics and s3e.

**Raised by S1 (2026-09-30), for the record:**

- **A. Contact representation.** Touching grains in the diffuse IBM give 18–61% of the wedge force at D/h = 100. Options:
  - (i) finer grid, if the D/h = 150/200 probes converge (cost ~11× per halving of h);
  - (ii) a finite asperity gap at contacts (`ROUGH_COLLISION`, contact at surface distance g ≈ 0.02–0.05 D), which turns wedge pairs into single bridges that the code represents within ~10% (probe at gap 0.05);
  - (iii) more water per contact (β ≈ 30–35°, 61% at θ = 30°).
  The gap and resolution probes running now decide between (i) and (ii).
- **B. θ ≥ 90°.** Non-wetting liquid leaves the contacts (finding 7). Either restrict the sweep to wetting angles (e.g. 30°, 45°, 60°, 75°, plus dry) with one non-wetting case showing the shedding, or keep 90°/120° as "water shed into drops" cases.

1. Geometry: pyramid-15 (A), column-20 (B), or both; perfect lattice with row shifts, or polydisperse. **→ column-20, implied by decision A (more water).**
2. Grain size: D = 1 mm baseline, plus D = 3 mm as the second Bond number?
3. Wall wettability: neutral 90° (no code) or same θ as the grains (C3-ii).
4. Friction and restitution: code defaults (`mu_s = 0.8`, `mu_k = 0.15`, `e = 0.9`) or sand-like values.
5. Water content: single `A_w = 0.0035 D²`, or the P-C sweep. **→ A_w = 0.021, walls × 0.6 (decision A, S1 report §6.7).**
6. Contact-angle list: 30, 60, 90, 120° plus dry, with 75° added once the 2D transition is bracketed. **→ 20, 40, 60, 75° plus dry (decision B).**
7. Cavity fix path: B (recommended) or A + C.

---

## 9. References

- Jalabert, M. & Meiburg, E. (2026). A diffuse-interface immersed-boundary method with continuum capillary forcing for wetting fluid–structure interaction. *J. Comput. Phys.* (manuscript, `mainV2.tex`).
- Liu, H.-R. & Ding, H. (2015); Liu, H.-R. et al. (2017); Washino, K. et al. (2013): as cited in the manuscript (MCL characteristic construction and CCF).
- Yue, P., Zhou, C. & Feng, J. J. (2007). Spontaneous shrinkage of drops and mass conservation in phase-field simulations. *J. Comput. Phys.* 223, 1–9.
- Yue, P., Zhou, C. & Feng, J. J. (2010). Sharp-interface limit of the Cahn–Hilliard model for moving contact lines. *J. Fluid Mech.* 645, 279–294.
- Ding, H. & Spelt, P. D. M. (2007). Wetting condition in diffuse interface simulations of contact line motion. *Phys. Rev. E* 75, 046708.
- Kempe, T. & Fröhlich, J. (2012). Collision modelling for the interface-resolved simulation of spherical particles in viscous fluids. *J. Fluid Mech.* 709, 445–489 (ACTM).
- Biegert, E., Vowinckel, B. & Meiburg, E. (2017). A collision model for grain-resolving simulations of flows over dense, mobile, polydisperse granular sediment beds. *J. Comput. Phys.* 340, 105–127.

---

## Appendix A – 1D radial Cahn–Hilliard model used in §6.2

```python
# 2D-polar CH with the PARTIES free energy:
#   psi = C^3 - 1.5 C^2 + 0.5 C - Cn^2 lap(C),   dC/dt = (1/Pe) lap(psi)
# Gas pocket (C_L = 0) of radius r0 in liquid, no flow, no-flux wall at r = 2.
import numpy as np
h, Cn = 0.01, 0.0075
Pe = 0.9 / Cn
Rdom = 2.0
N = int(Rdom / h)
r = (np.arange(N) + 0.5) * h
rf = np.arange(N + 1) * h
dA = 2 * np.pi * r * h

def lap(q):
    g = np.zeros(N + 1)
    g[1:N] = rf[1:N] * (q[1:] - q[:-1]) / h
    return (g[1:] - g[:-1]) / (r * h)

def run(r0, clip, T=20.0, dt=5e-4):
    C = 0.5 * (1 + np.tanh((r - r0) / (2 * np.sqrt(2) * Cn)))
    gas0 = np.sum((1 - C) * dA)
    for _ in range(int(round(T / dt))):
        psi = C**3 - 1.5 * C**2 + 0.5 * C - Cn**2 * lap(C)
        C = C + dt / Pe * lap(psi)
        if clip:                      # as diffuse_bound_liquid_fraction
            C = np.clip(C, 0.0, 1.0)
    return np.sum((1 - C) * dA) / gas0, C

for r0 in (0.05, 0.10, 0.20):
    for clip in (False, True):
        gas, C = run(r0, clip)
        print(f"r0={r0:.2f} clip={clip}: gas left={gas:.3f}, C_L(centre)={C[0]:+.4f}")
```
