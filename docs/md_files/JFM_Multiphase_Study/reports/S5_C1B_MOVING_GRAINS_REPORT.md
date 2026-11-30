# S5 — C1-B for moving grains: no new water from droplets

Study plan and roadmap: [`../WET_AGGREGATE_COLLAPSE_STUDY.md`](../WET_AGGREGATE_COLLAPSE_STUDY.md)
Previous stage: [`S4_PRODUCTION_INTERIM_REPORT.md`](S4_PRODUCTION_INTERIM_REPORT.md) (§7.3 found the failure, §8 decision F chose this fix)

**Locations.**
- *Runs:* `/bigscratch/mjalabert314/JFM_WET_AGGREGATE_STUDY/runs/S5_moving` (job IDs in `submitted.txt`).
- *Figures:* `analysis/figures/S5_moving/`. *Table:* `analysis/data/S5_pull_summary.csv`.
- *Scripts:* `analysis/scripts/analyze_S5_pull.py`. Generators `tools/gen_S5_pull.py` (pore test) and `tools/gen_S5_PB.py` (P-B reruns).

Status: **done**, 2026-11-09. 40° reached t = 20 (§8.10). The work continues in the [S7 report](S7_ROLLING_RESISTANCE_REPORT.md): rolling resistance in the contact model.
- **The fix is `region_gas` = 0 (binary s3j, §7): C1-B holds the liquid bodies only.** Holding the sealed-pore gas areas had filled the pores of deforming columns with haze and droplets. The earlier fixes did not save the column: the bookkeeping (s3h, §2–5) and the rim source (`fresh_cell`, s3i, §6).
- **With it, a collapsing wet column can be followed through its fall** (§8.2). The 3 mm columns at 60° and 75° fold over with no haze, and the bridges keep their water to within 2%.
- **The deposit is out of reach** (§8.3–8.4, 8.8). Once the falling heap boxes a grain in with several sub-cell contacts, the flow there goes unstable. 75° failed 4.8 t_g after release, 60° 9.3 t_g after and 20° 8.6 t_g after. The first two failed at grain 6 in the same configuration, and 20° at grains 6 and 7 in a similar one. Halving dt does not move it: a half-dt rerun of 75° failed at t = 7.307 against 7.314, at the same grain (§8.7).
- **At D = 3 mm both 60° and 75° collapse** (75° from release, 60° after 2.7 t_g), so the stand/fail transition there lies below 60° (§8.2).
- **At D = 3 mm only 40° stands** (§8.5–8.8).
  - **40°** keeps every contact closed to t = 20, 17.5 t_g after release. It swings on its rolling base row (±0.03 D, period 10.3 t_g), and the swing grows slowly (§8.10).
  - **20°** rolls off its base row, then folds 7.2 t_g after release like 60° and 75°, and fails at t = 11.09.
  - **So there are two transitions:** the fold between 40° and 60°, and the roll between 20° and 40°.
  - **All four runs need a caveat.** These disks have no rolling resistance and their contact lines no hysteresis, and every failure starts with the base grains rolling on the wall (§8.10).

Decision (user, 2026-10-20): option F(i). Fix C1-B so that new droplets cannot add water. First reproduce the droplets on a cheap 4-grain pore with one grain pulled out, then rerun the 3 mm columns.

---

## 1. Where the droplets come from (S4 data)

- **Place of birth.** In P-B 60° the first droplets (t = 2.9–3.2, 4 → 30 bodies under 20 cells) sit 0.4–0.7 cells outside r = R of a moving grain. That is the C_S = 0.05 edge of the fluid mask. None form at a contact.
- **Side.** At first they are mostly on the trailing side (4 of 4 at t = 2.9, 19 of 30 at t = 3.2). By t = 3.6 they have detached into the pore: median distance 4.7 cells, 55 of 107 touching no rim.
- **Source of the liquid.** In the static P-A 60° column, the MCL projection (+4.4 D²/t_g) and the clip (−4.7) balance. In the deforming P-B 60° column the MCL projection's injection exceeds the clip by 0.3–0.8 D²/t_g, and the all-cell ∫C_L rises from 2.71 to 3.86. The solid update (`other_cum`) is small and negative, and C1-B's own net is small. Liquid therefore leaves the MCL-filled rim of moving grains.
- **Why the water grew.** C1-B gave every liquid body under `region_min_cells` (= 20) target = area. A region without ancestors was born with its area as target, and those targets were summed into any later merge. Rim liquid exposed as droplets therefore became permanent water.
- **The strong-wetting specks are different.** At P-B 20° and 40°, every small liquid body (96 of 96 and 22 of 22) touches a rim cell. They are the one-cell specks of the MCL churn, not droplets.

## 2. Code: `[vof] region_conserve` (`Eulerian/VOF_DIFFUSE_regions.c`)

### 2.1 Current version (s3h, 2026-10-22)

| Value | Effect |
|---|---|
| 0 (default) | as before (s3d) |
| 1 | A liquid body below `region_min_cells` that touches no rim cell is a **droplet**. A liquid region born with no ancestor at all is **new water**. Both take no target and are erased: liquid share 0 on the region's cells and band. The gas they leave is added to the target of the gas region owning those cells, which skips that step's correction. Families otherwise follow the s3d rules: every ancestor carries its target and every member except droplets takes a share. |

**Why the s3g rules were dropped (§4).**
- **The no-target rule drained the wetting churn.** Under s3g, "liquid below `region_min_cells` carries no target" applied to every small body. At strong wetting the MCL churn keeps one-cell specks on the rims, and they split from and merge into the wedges every few steps. That rule stripped the liquid of each merging speck out of the wedge.
- **Speck clusters became new water.** Clusters of specks counted as "no constrained ancestor" were erased, and the sealed pocket that gained their area converted gas back into liquid.

**Regression.** s3h with `region_conserve` = 0 matches s3d bit for bit, like s3f and s3g.

### 2.2 First version (s3f/s3g, 2026-10-20/21; superseded)

| Value | Effect on liquid regions (gas regions unchanged) |
|---|---|
| 0 (default) | as before (s3d) |
| 1 | Liquid below `region_min_cells` neither brings a target into a family nor takes a share of one; the constrained members keep it all. A liquid region with no constrained ancestor is new water: its target is 0, and its cells and band are set to gas at once. The bisection could not empty a core whose share is exactly 1 after the clip. |
| 2 | As 1, and every liquid body below `region_min_cells` that touches no rim cell (no 4-neighbour with C_S ≥ 0.05) is erased the same way at each correction. Bodies on a rim are kept. |

`regions.dat` gains a fourth number on its id-0 lines, `erased_cum`: the C_L area removed by the rule.

**Binaries.**
- **s3f (superseded):** a split-off sliver kept its share of the family target and lost it on rejoining. The liquid target then fell 3.2% in 0.06 t_g of pulling. Runs in `runs/S5_moving/square_th060_D3mm/_superseded/`.
- **s3g (current):** the constrained members keep the whole target.

**Regression.** s3f and s3g with `region_conserve` = 0 reproduce s3d bit for bit over the first 0.1 t_g of the pull: 100 of 100 `vof_mass.dat` rows and 20 of 20 `regions.dat` steps identical.

## 3. Reproduction and test: the pulled square pore

**Setup** (`tools/gen_S5_pull.py`):
- four touching grains in a 4 D × 3 D box; three fixed, the top-right one mobile;
- P-B numerics: D = 3 mm (Re = 513.6, We = 1.21), θ = 60°, A_w = 0.021, C1-B every 5 steps, dt = 5×10⁻⁵, gravity on;
- held to t = 1;
- then the mobile grain is prescribed to move at 0.25 √(gD) in +x (the P-B grain speeds are 0.1–0.5). This opens both its contacts. Run to t = 2.6, 0.4 D of travel.

Values are at t = 2.6 unless stated, relative to t = 1. The C1-B target column counts the constrained bodies only (≥ 20 cells). Peak gas speed is the maximum inside enclosed gas over the run.

| Case | C1-B liquid target | Fluid ∫C_L | Liquid area C_L ≥ 0.5 (all cells) | Peak droplets (< 20 cells) | Erased (D²) | Peak gas speed (√(gD)) |
|---|---|---|---|---|---|---|
| `pull_C1B` (s3d) | 0.971 (min 0.945 at t = 1.5) | 1.117 | 0.825 | 12 (0.008 D²) | — | ~5 |
| `pull_noC1B` (s3d) | — | **1.634** | 1.208 | 0 | — | ~2 |
| `pull_C1Bc1` (s3g, 1) | 0.988 (0.9999 to t = 1.5, then one event) | 1.079 | 0.850 | 7 | 0.052 | ~8 |
| `pull_C1Bc2` (s3g, 2) | **0.9999 throughout** | 1.052 | 0.865 | 5 (0.002 D²) | 0.043 | **~20** at t ≈ 1.45 and 2.1–2.2 |

The liquid in the constrained bodies is 0.167 D². Figures: `S5_pull_history.png`, `S5_pull_snapshots.png`.

**Reading.**
- **The failure reproduces on one pore.** With the old C1-B the sealed pore fills with liquid and its gas fragments by +0.5 t_g (12 droplets), and the C1-B ledger is not conserved. The pore then opens to the air through the widening top gap, in every C1-B case.
- **Without C1-B the pulled pore floods.** ∫C_L rises 63% in 1.6 t_g. At θ = 75° in S4 it drained instead.
- **Level 2 holds the water of the bridges exactly** and keeps the fewest droplets. The rule removed 0.043 D² of new liquid, 26% of the bridge water, almost all of it during the pore breakup (t = 1.43–1.65; 0.019 D² in a single correction). With the old code that liquid would have been adopted or lost by chance.
- **The cost is pressure "pops".** Erasing a large new body at once raises the peak gas speed to ~20 √(gD) for ~0.1 t_g, against ~5 with the old code. That is still below the convective limit at dt = 5×10⁻⁵ (|u| ≈ 50), and no run warned.
- **Level 1** leaves the droplets free; one constrained body was lost into small pieces at t ≈ 1.55 (−1.2%).
- **The source remains.** The extra liquid still comes from the rim of the moving grain: the fluid ∫C_L rises 5% even at level 2, as diffuse band and haze. The fix stops C1-B from turning that liquid into constrained water; it does not stop the MCL projection from producing it.

**Choice for P-B: `region_conserve` = 2.** It is the only variant that conserves the constrained water, and its gas speeds stay within the time-step limit.

## 4. P-B reruns with s3g (`region_conserve` = 2), 2026-10-21/22

| Run | Job | Outcome |
|---|---|---|
| `PB_D3mm_th060_c2` | 529681 (largemem) | **Failed at t = 3.912** (Poisson), against 5.192 in S4. Warnings from t = 3.08 (S4: 4.0) |
| `PB_D3mm_th040_c2` | 529682 (batch) | **Failed at t = 4.778** (Poisson), against 6.656 in S4. Warnings from t = 3.57 (S4: 5.99). Erased 2.73 D² while C1-B added 0.96; the constrained target fell 1.399 → 1.275 |
| `PB_D3mm_th020_c2` | 529683 (batch) | **cancelled at t = 2.157** |

**60°: the erasure fed itself.**
- **Same column as S4 up to t = 2.9:** width, displacement, contacts and ∫C_L all match.
- **Then the erasure ran far ahead of the true source.** From t = 3.0 to 3.9 the rule erased **1.32 D²**, about the whole water of the column (1.40), at up to 0.11 D² per logged interval. The true source (MCL minus clip) was only +0.3–0.6 D²/t_g.
- **C1-B kept putting the liquid back.** Its own corrections added 0.9–1.4 D²/t_g over the same window.
- **The loop:** erasing new liquid enlarges the sealed pocket around it, and the pocket pass converts that gas back into liquid in its band. That liquid has no constrained ancestor, so it is erased again.
- **Effect on the books and on the run:** the constrained target stayed near 1.397 → 1.347 and the fluid ∫C_L near 1.5 (S4: 2.0). But the repeated erasure kept the pore gas moving, and the run failed 1.3 t_g sooner than S4.
- **Why the pore test missed it:** the pulled pore had one short episode of this (C1-B +0.14 D²/t_g at t = 1.4–1.6).

**20°: the rule disturbed the static churn.**
- **Nothing was erased**, yet the spurious currents after the restart did not decay. From the same seed state (56 √(gD) at t = 2.0), the S4 run was at 18 by t = 2.1 and the s3g run at 40. The run warned at nearly every step.
- **The cause is the no-target rule for small liquid** (§2.1).
- **The run also sat on slow nodes:** node12 and node44, with HYPRE 1.25 s per solve and 14 s/step. They are now excluded in `gen_S5_PB.py`, together with node28/30, which slowed the dry rerun to 3.9 s/step. That rerun was cancelled at t = 0.28 (S4 report).

## 5. Revised fix (s3h) on the pulled pore and on P-B 60°

| Run | Job | State (2026-10-22) |
|---|---|---|
| `square_th060_D3mm/regress_s3h` | 530322 | bit for bit with s3d (100/100 rows, 20/20 region steps) |
| `square_th060_D3mm/pull_C1Bv3` | 530323 | done (below) |
| `PB_D3mm_th060_s3h` | 530321 (largemem node103) | **Failed at t = 4.753** (Poisson). Slurm then logged NODE_FAIL on teardown and requeued the job, which was cancelled before it restarted; node103 is drained |

**Pulled pore with s3h** (same test as §3; `analyze_S5_pull.py`; "C1-B added" is liquid added by C1-B's own corrections, applied_cum + erased_cum):

| Case | C1-B liquid target | Fluid ∫C_L | Erased (D²) | C1-B added (D²) | Peak gas speed (√(gD)) |
|---|---|---|---|---|---|
| s3d | 0.971 | 1.117 | — | −0.011 | ~5 |
| s3g, level 2 | 1.000 | 1.052 | 0.043 | +0.005 | ~20 |
| **s3h** | 0.945 | 1.177 | **0.010** | **+0.003** | **~6** |

- **The s3g pathologies are gone.** Erasure is 4× smaller than with s3g, there is no refill (C1-B adds +0.003 D²), and the gas stays as quiet as with s3d.
- **The bridges' target creeps down, as it does with s3d.** It falls in steps of 1–3×10⁻⁴, each matching a rim-attached speck that splits off a bridge. Under the s3d family rules the speck takes its share of the target. When it then dissolves rather than rejoining, that share is gone and the liquid ends up in the diffuse haze: the fluid ∫C_L is +18%.
- **The leak is second order** next to the S4 ratchet (+63% of target), but it is a real leak.
- **A conserving variant exists if needed.** Specks split from a constrained body would take no share and carry nothing back, while newborn specks carry their area as in s3d. The P-B 60° run decides whether this is needed.

**P-B 60° with s3h**, with S4 at the same times (t = 3.0 / 3.5 / 4.0 / 4.5 / 4.75):

| Quantity | S4 (s3d) | s3h |
|---|---|---|
| Base width B (D) | 4.03 / 4.16 / 4.31 / 4.52 / 4.64 | 4.03 / 4.16 / 4.30 / 4.48 / 4.59 |
| Constrained liquid target (D²) | 1.399 / 1.400 / 1.605 / 1.836 / 1.949 | 1.396 / 1.388 / 1.418 / 1.434 / 1.442 |
| Fluid ∫C_L (D²) | 1.53 / 1.84 / 2.03 / 2.26 / 2.31 | 1.53 / 1.73 / 1.86 / 1.94 / 1.93 |
| Erased since release (D²) | — | 0.00 / 0.21 / 0.48 / 0.78 / 0.95 |
| C1-B corrections since release (D²) | +0.02 / +0.16 / +0.20 / +0.24 / +0.19 | +0.02 / +0.27 / +0.52 / +0.75 / +0.82 |

First warning after release: S4 t = 4.00, s3h t = 3.91. Failure: S4 t = 5.19, s3h t = 4.75.

**Reading.**
- **The bookkeeping is fixed.** The constrained water rises 3% instead of 39%, and the column deforms as in S4 (same base widening).
- **The erase–refill flux remains, at ~0.4 D²/t_g.** The gas credit did not stop it, because this refill is legitimate. A bridge on a moving grain keeps shedding liquid at its rim, the shed droplet is erased, and C1-B restores the bridge to its target.
- **So the leak itself must stop.** C1-B can only choose between letting the water grow and churning droplets through the pores.

40° and 20° with s3h are not run; the source fix (§6) comes first. `batch` is currently blocked by 40-core head jobs.

## 6. Source fix: `[vof] fresh_cell` (binary s3i, 2026-10-23)

**Mechanism.**
- **How the projection writes the rim.** `VOF_DIFFUSE_apply_contact_angle` (`VOF_IBM_wetting.c`) sets C_L in every rim cell (C_S ≥ 0.05) next to the interface band, from two characteristic directions at angle θ. For θ ≤ 90° it keeps the larger of the two values.
- **Liquid ends up under the gas.** Next to a contact line this extends the liquid wedge into the rim underneath the adjacent gas. At rest that is ~12 rim cells per grain (1–2 per contact line); next to deforming menisci, 20–41.
- **The trailing side carries more.** On the pulled grain the trailing side holds 13–16 such cells against 3 on the leading side while the droplets form (t = 1.2–1.4).
- **Nothing resets those cells.** `VOF_DIFFUSE_compute_C_S` rebuilds the solid every step and clips C_L ≤ 1 − C_S, but leaves C_L untouched in cells the solid has just left. So that liquid appears in the gas behind a moving grain, at r ≈ R, as the S4 droplets did.

**Change.** `[vof] fresh_cell = 1` keeps the previous C_S. A cell whose C_S falls below 0.05 takes the mean liquid share of its planar neighbours that were fluid before and still are, instead of keeping the extended value. Default 0: the code is unchanged.

**Pulled-pore tests** (ran 2026-10-24). `regress_s3i`, with both switches off, matches s3d bit for bit (100/100 rows, 20/20 region steps). Droplets are liquid bodies under 20 cells. "Droplet-time" is their area integrated over the pull (D²·t_g), and the bridge target is the C1-B target of the constrained liquid at the end.

| Case | Peak droplets | Droplet-time | Erased (D²) | Bridge target | Fluid ∫C_L | Peak gas speed (√(gD)) |
|---|---|---|---|---|---|---|
| s3d | 12 | 0.0038 | — | 0.971 | 1.117 | 5.2 |
| s3h, `region_conserve` = 1 | 7 | 0.0019 | 0.0099 | 0.945 | 1.177 | 5.7 |
| s3i, `fresh_cell` only | 5 | **0.0011** | — | 0.936 | 1.150 | 5.2 |
| **s3i, `fresh_cell` + `region_conserve` = 1** | 5 | **0.0008** | **0.0021** | 0.953 | 1.165 | 12.5 (one brief peak) |

**Reading.**
- **`fresh_cell` removes about three quarters of the droplet supply:** droplet-time −72% on its own and −78% with `region_conserve`. In the combination the erased liquid falls by 79% against s3h.
- **Some droplets remain** (peak 5).
- **The −5 to −6% creep of the bridge target is unchanged.** It is the separate speck-dissolution leak (§5).
- **The combination is the candidate for the column.** `PB_D3mm_th060_s3i_fresh` (job 535405, `tools/gen_S5_PB.py s3i 1 --fresh 60`) was submitted to `batch` on 2026-10-24. It was pending, with the queue blocked by a 76-core head job and our fairshare low after the week's use.

## 7. The column with `fresh_cell`, and the sealed-pore haze (2026-10-25)

**`PB_D3mm_th060_s3i_fresh`** (job 535405; `fresh_cell` = 1, `region_conserve` = 1). It tracked s3h step for step:

| Quantity at t = 3.7 | s3h | s3i fresh |
|---|---|---|
| Erased (D²) | 0.310 | 0.312 |
| C1-B corrections (D²) | +0.383 | +0.369 |
| Small liquid bodies | 37 | 40 |
| Constrained liquid target | 1.398 | 1.402 |

It was cancelled at t ≈ 3.8. In the column the grains drift at 0.03–0.05 √(gD), so uncovering is not what feeds the droplets: the small liquid bodies there are all rim-attached (40 of 40 at t = 3.7).

**The pores fill with liquid haze.**
- **In the column:** inside the sealed pores, liquid at share 0.05–0.5 grows from 0.06 D² at t = 2.7 to 0.20 (t = 2.9), 0.32 (3.1) and 0.44 (3.7) D², over 8 300 → 15 200 of the 15 600–18 700 sealed-pore cells. That is about 30% of the bridge water, invisible to every sharp measure.
- **In the pulled pore it is C1-B that does it.** With C1-B on (s3d, s3h, s3i), the pore haze rises from 0.005 D² over 254 cells at t = 1.0 to 0.030 over 1 132 of 1 397 cells at t = 1.2, and fills every pore cell by t = 1.5 (0.05 D²). With C1-B off it stays at 0.006 D² over ~290 cells, the interface band.

**Mechanism.**
- When grains separate, a sealed pore's enclosed area grows (1 300 → 1 600 cells in the pull).
- C1-B holds the gas pocket at its old area. Its only means is α φ(1 − φ) on the liquid share of every band cell of the pocket, and the band includes the whole pocket interior wherever φ ≠ 0.
- The sharp area hardly responds to φ < 0.5, so the bisection saturates at α = 1. Every correction then multiplies the interior liquid share by up to (2 − φ) per sweep.
- The resulting haze separates into speckle, the pore gas breaks up, and the run fails.
- This also explains the sealed-pocket "C1-B adds gas that dissolves into the liquid" of S2 (finding 12), in the other direction.

**Fix: `[vof] region_gas = 0`** (binary s3j; default 1 keeps everything as before). Gas regions are tracked but not corrected. The liquid bodies keep their targets, which is all a water-content study needs, and the gas takes whatever area the pore has.

**Pulled-pore tests** (ran 2026-10-27). `regress_s3j`, at defaults, matches s3d bit for bit (100/100 rows, 20/20 region steps). Over the pull: peak droplets, droplet-time (D²·t_g), peak liquid haze inside the enclosed gas (D²), then at t = 2.6 the bridge target and fluid ∫C_L relative to t = 1, and the peak gas speed (√(gD)):

| Case | Peak droplets | Droplet-time | Peak pore haze | Bridge target | Fluid ∫C_L | Peak gas speed |
|---|---|---|---|---|---|---|
| s3d (old C1-B) | 12 | 0.0038 | 0.053 | 0.971 | 1.117 | 5.2 |
| C1-B off | 2 | 0.00005 | 0.008 | — | **1.634** | 2.0 |
| s3h (`region_conserve` = 1) | 7 | 0.0019 | 0.050 | 0.945 | 1.177 | 5.7 |
| s3i (conserve + `fresh_cell`) | 5 | 0.0008 | 0.052 | 0.953 | 1.165 | 12.5 |
| **s3j, `region_gas` = 0** | **2** | **0.00007** | **0.007** | **0.991** | **1.001** | **1.3** |
| s3j, `region_gas` = 0 + conserve + `fresh_cell` | 2 | 0.00004 | 0.007 | 0.997 | 1.007 | 1.5 |

Figure: `S5_pull_liquid_only_snapshots.png`.
- **Haze and droplets** fall to the C1-B-off level.
- **The water is held:** fluid ∫C_L within 0.1–0.7%, where C1-B off gains 63%.
- **The pore gas is the quietest of any run.**
- **In the snapshots** the pore stays one clean gas region as it grows, and the bridges between the separating grains stretch into liquid bridges.
- **The extra switches add nothing**, so the column uses `region_gas` = 0 alone.

**Physical reading and limitation.**
- **Sealed pores are a 2D artefact.** In planar 2D every pore between touching disks is enclosed. In 3D packings the pores connect and air moves between them. Letting the pore gas take the area the grains leave is therefore closer to real sand than holding each 2D pocket incompressible.
- **What is dropped is sealed-pore suction**, which drove the θ = 75° split in S4 (S4 report §5.2).
- **A static pore keeps its gas area anyway**, by complement, because its liquid bodies are held.

**Column runs (2026-10-27).**
- `PB_D3mm_th060_s3j_liq` (job 537170) runs on largemem node105 with 28 ranks, from the 40-rank seed. The restart reader works by global hyperslab offsets, and the first logged budget matches S4 to 2–7×10⁻⁵. It runs at 1.78 s/step.
- The D = 2 mm series is now `runs/S6_stability/PB2_D2mm_th*_s3j_liq` (jobs 537172–4, `batch`). The s3d versions were cancelled before they started (`_unused_s3d/`).



## 8. The 3 mm column with C1-B on liquid only (2026-10-28)

`PB_D3mm_th060_s3j_liq` (job 537170, largemem node105, 28 ranks). At t = 4.09 it had given no stability warning. Liquid-only means s3j with `region_gas` = 0; "gas-constrained" means the S4 run, s3d.

| t | Base B: gas-constrained / liquid-only | Contacts closed | Small liquid bodies | Pore haze (D²) | Fluid ∫C_L | Peak gas speed (√(gD)) |
|---|---|---|---|---|---|---|
| 3.0 | 4.032 / 4.016 | 27 / 31 | 11 / 0 | 0.237 / 0.064 | 1.529 / 1.401 | 6.8 / 0.6 |
| 3.5 | 4.156 / 4.016 | 25 / 31 | 97 / 0 | 0.458 / 0.062 | 1.838 / 1.396 | 5.9 / 0.4 |
| 4.0 | 4.314 / 4.016 | 25 / 31 | 127 / 0 | 0.494 / 0.064 | 2.033 / 1.395 | 41.8 / 0.5 |

**The column stands.**
- The grains are free: `startup_flag` = 0 in the checkpoint, and the release settling matches S4 (dmax 3×10⁻⁴ at t = 2.55, 8×10⁻⁴ at 2.7).
- After that settling the column stops. At t = 4.0, dmax = 2.8×10⁻³ D, the kinetic energy is 9×10⁻⁶ W′D and the peak grain speed 10⁻³ √(gD).
- The constrained liquid target stays at 1.397 to four digits. The fluid ∫C_L stays flat, and so does the pore haze, at the interface-band level.

**The S4 collapse started in the pores, not in the grains.** In the S4 run the pore haze jumps from 0.057 to 0.184 D² between t = 2.7 and 2.8. At that point both runs have barely moved (dmax 1–2×10⁻³). Only then does the S4 column take off (dmax 8.4×10⁻³ at t = 2.9). So:
1. The release settling reshapes the pores slightly.
2. The gas-pocket pass answers with a burst of haze.
3. The haze redistributes the capillary forces and pushes the grains.
4. The deformation feeds the next burst.

**Consequences.**
- **The S4 3 mm "graded onset" (60° < 40° < 20°, S4 report §7.2) is most likely an artefact** of the gas-pocket constraint. So, probably, is the 1 mm θ = 75° split, which was driven by sealed-pore suction (S4 report §5.2).
- **The 1 mm static results (θ ≤ 60° stand) are unaffected.**
- **Decision (user, 2026-10-28):** bracket the transition in θ at D = 3 mm instead of running D = 2 mm. The runs are θ = 70°, 75° and 80° with C1-B on liquid only, built like the 60° run (D = 1 mm hold to t = 2, then D = 3 mm, held to t = 2.5, released, t = 12):
  - `tools/gen_S6_theta3mm.py`, `runs/S6_stability`;
  - 75° is seeded from the S4 P-A hold (job 537501);
  - 70° and 80° first run their own hold (537502, 537504), chained to 537503 and 537505.
- **The D = 2 mm runs were cancelled before they started** (`_unused_D2mm_s3j/`).
- **The 60° run continues to t = 12**, to see whether it keeps standing.

### 8.1 Update 2026-10-29: the liquid-only columns, 60° and 75°

**Source.** `analysis/scripts/analyze_S6_stability.py`, which writes `analysis/figures/S6_stability/S6_theta3mm_history.png` and `_snapshots.png`, and `analysis/data/S6_theta3mm_summary.csv`. The "clean" column below means: no droplets, pore haze flat at the interface-band level, constrained liquid target exact, and peak pore gas speed ≤ 0.6 √(gD).

| Run (t reached) | Behaviour after release (t − 2.5, in t_g) | Base B | Contacts closed | Fluid ∫C_L | Clean? |
|---|---|---|---|---|---|
| 60°, liquid-only (t = 6.57) | Rocks elastically for 2.7 t_g (displacement 10⁻³–3×10⁻³, period ~0.4). Then an accelerating failure: dmax 5×10⁻², kinetic energy 2×10⁻² | 4.016 → 4.085 | 31 → 29 (at +3.6 and +3.7) | 0.991 | yes, no stability warning |
| 75°, liquid-only (t = 3.38) | Creeps from release: dmax 1.4×10⁻² at +0.9, kinetic energy ~10⁻³ | 4.016 → 4.022 | 31 | 0.991 | yes |
| 60°, gas-constrained (S4) | Deforms from +0.4, crashes at +2.7 | → 4.90 | → 26 | 1.77 | no (haze 0.57 D², pore gas up to 75 √(gD)) |

**Reading.**
- **With water conserved, the 3 mm column still responds to θ.** At 60° it stands for ~2.7 t_g and then fails slowly; at 75° it creeps from the release.
- **This response is not a numerical artefact.** Liquid, haze and pore gas stay at their static levels throughout.
- **The order of the earlier S4 result (60° failing after release) survives, but its timing and violence do not.** S4 failed 6× faster, with haze and gas blow-up.

**Runs.**
- The 70° and 80° holds (1 mm) are running on shared nodes: the 70° hold at 2.7 s/step, ~18 h left; the 80° hold at 4.6 s/step (node31/48 overloaded), ~43 h left. Requeuing the 80° hold was not worth it: `batch` was blocked by a 40-core head job.
- Their 3 mm continuations start automatically after the holds.
- The hold warnings are all the code's constant capillary criterion (dt ≥ 2.59×10⁻⁵ at D = 1 mm), as in every S4 P-A hold; the grains are held.

### 8.2 Update 2026-10-30: the 60° and 75° columns collapse

**Source.** As §8.1, regenerated at t = 9.13 (60°) and t = 6.36 (75°). Times are after release (t − 2.5, in t_g).

| Run (t reached) | First contact opens | B reaches 4.1 / 4.5 / 5.0 D | At the last output: B, H, contacts closed, kinetic energy |
|---|---|---|---|
| 60°, liquid-only (t = 9.13) | +3.6 | +4.2 / +5.6 / +6.4 | 5.19 D, 4.77 D, 22, 1.8 W′D |
| 75°, liquid-only (t = 6.36) | +1.2 | +2.1 / +3.3 / +3.8 | 5.02 D, 4.70 D, 20, 2.4 W′D |
| 60°, gas-constrained (S4, crashed at t = 5.19) | +0.4 | +0.8 / +2.0 / — | 4.90 D, 4.99 D, 26, 0.7 W′D |

**Reading.**
- **The slow failure of §8.1 was the start of a collapse.** At 60° the column rocked for 2.7 t_g, then crept, and is now falling. Its base has widened by 1.2 D and its top has dropped by 0.23 D. The fastest grain moves at 0.76 √(gD).
- **Both angles fail by the same mode.** The base row slides left (by 0.3–0.4 D on average) and the third row bulges right (+0.4 to +0.6 D). The rows above drop by ~0.3 D, so the square packing folds towards a denser, rhombic one. Every case uses the same row-shift seed, so the failure goes to the same side.
- **75° runs 2.1–2.6 t_g ahead of 60°.** Once moving, the two collapse at similar rates: B goes from 4.1 to 5.0 D in 1.8 t_g at 75° and in 2.2 t_g at 60°.
- **The code's pull at 3 mm is 0.76 W′ per contact at 60° and 0.20 W′ at 75°** (S4 report §7.4, divided by 9). Neither holds a five-row square column.
- **40° and 20° are untested.** Their pulls are 0.99 W′ and 0.96 W′, and at 20° the wedges of each pore join into a ring. Neither has been run with C1-B on liquid only.
- **So the 3 mm transition lies below 60°.** The bracket of §8 (70°, 75°, 80°) assumed that 60° stands. All three angles now sit on the failing side, where the code's pull falls to 0.35, 0.20 and 0.05 W′. They can only add failure delays.

**The numerics hold through the collapse.** No wet run had been followed this far. Every S4 run in which grains moved crashed 1–3 t_g after the onset, the 60° one at B = 4.90 D.
- **No stability warning.** The pore haze stays at the interface-band level (0.05–0.06 D²).
- **The bridges' target falls slightly:** by 1.7% at 60° and 1.4% at 75°, as contacts open and wedges merge (70 → 51–53 constrained bodies). This is the speck-dissolution leak of §5.
- **Small liquid bodies appear once grains move faster than ~0.1 √(gD).** That happens at 60° from t ≈ 7.0 and at 75° from t ≈ 5.0. There are 25 and 36 of them, holding 0.003 and 0.005 D² (0.2–0.4% of the water). This is the uncovering source of §6, which the column's earlier drift (0.03–0.05 √(gD)) did not trigger.
- **The peak gas speed in sealed pores rises with the grain speed,** to 10–12 √(gD), about 15× the fastest grain. It is still below the convective limit of §3 (|u| ≈ 50), and it is the quantity to watch as the collapse speeds up.

**Runs and queue (2026-10-30, 10:00).**
- **60° and 75° continue to t = 12 for the deposit.** 60° (537170, largemem) has ~28 h left at 1.77 s/step; 75° (537501, batch) has ~48 h at 1.54 s/step.
- **The 70° continuation is waiting on priority.** The 70° hold finished at t = 2 (02:01), and its 3 mm continuation (537503) is pending.
  - An exclusive whole-node array task heads `batch`. Our priority is 74.5k, below the ~200k of the jobs behind that task.
  - `gpu` is blocked by a 4-GPU head job.
  - `largemem` has no free node that mounts `/bigscratch`.
- **The 80° hold has ~19 h left.** It is at t = 1.25 of 2, at 4.7 s/step on node31/48.

**Decision (user, 2026-10-30): bracket from below.** 40° and 20° at D = 3 mm, C1-B on liquid only, built like the 75° run (`tools/gen_S6_theta3mm.py`).
- **No new hold is needed.** They start from the t = 2 checkpoints that seeded the S4 P-B runs: `S4_production/PA_th040` and `S3_hold/V5_column20_th020`, Resume_20, both still held (`startup_flag` = 1).
- **40° (job 538783)** runs on largemem with 28 ranks, chained (afterany) to the 60° run, which frees node105 in ~28 h.
- **20° (job 538784)** is in `batch` with 40 ranks.
- **The 70° and 80° continuations (537503, 537505) are on Slurm hold** (`scontrol release` to resume). The 80° hold runs on, so its checkpoint stays usable.

### 8.3 Update 2026-10-31: the falling heap goes unstable at closing contacts

**Source.** `analyze_S6_stability.py` (regenerated) and `analyze_S6_impacts.py`, which writes `S6_impact_zoom.png`.

**What happened.**
- **75° failed on the pressure solve at t = 7.314** (+4.8 t_g after release; job 537501, 18:44 on 2026-10-30). The column had fallen to B = 5.99 D and H = 4.31 D.
  - CFL warnings began at t = 7.226, when some velocity passed 50 √(gD).
  - By the last step the required dt had dropped to 9×10⁻⁸.
- **60° had a burst of 1 178 CFL warnings at t = 10.52–11.44.** The peak was ~82 √(gD) at t = 10.66, and the run recovered.
  - At t = 11.6 it is a heap (B = 7.08 D, H = 4.28 D) still spreading by ~0.7 D per t_g. It is slowing (kinetic energy 3.3 → 1.5 W′D since t = 10), but it will not be at rest at t = 12.

**Where.** The fastest fluid sits at grain contacts that close during the fall, then inside the grains.
- **Before a burst** it is in the gas of the contact channel of a grain pair at a sub-cell gap (0–0.02 D), 0.01–0.02 D from both surfaces, at 10–25 √(gD).
- **At 75°, grain 6 had four neighbours within 0.014 D at t = 7.2–7.3.** One contact was dry (6–9: liquid share 0.00, gap 0.0007 D); the other three were wet.
- **Within 0.1 t_g the flow inside grain 6 went from calm to vortices at up to 58 √(gD).** Its IBM force then ran away, from 17 to 660 W′ in 0.013 t_g, while its contact force stayed small.
- **At 60°, the burst came at the partly wet 15–10 contact** (gap 0.0003 D), with collision spikes up to 1 370 W′. Interior speeds reached ~24 √(gD) in the 0.1 t_g outputs (t = 10.7), then the flow calmed again.

**Reading.**
- **The water is not the cause.** The bridges' target is 0.99, the fluid ∫C_L stays within 4% of release and the pore haze stays flat (0.055–0.06 D²).
- **The signature resembles the dry failure of finding 11:** grains at sub-cell gaps whose IBM stencils overlap. *(Corrected 2026-11-16: they do not overlap; `LAG_MARKER_FLAG` switches off the markers within 3 h of the other grain, so the gap is unforced. Roadmap finding 11.)* Here it happens in a falling heap where most contacts are wet, so water lubrication does not prevent it once a grain closes several gaps at ~1 √(gD).
- **So the code follows the collapse for 5–8 t_g after release.** That covers the onset and the fall, which carry the θ-dependence, but not the deposit.
- **The runout at rest is out of reach without a contact fix for impacting wet grains.**
  - s3e's roughness cannot restart from touching grains (decision E).
  - Halving dt did not move the dry failure in S4.

**Runs.**
- **60° (537170) reaches t = 12 at about 14:00 today.** Then 40° (538783) starts on node105. The 1-CPU largemem jobs queued ahead of it finish in seconds. *It failed at t = 11.816 instead (§8.4).*
- **20° (538784) is pending in `batch`** at priority 120k, against ~179k for the head.
- **The 75° run is not restarted.** A restart from Resume_70 (t = 7.0) with dt = 2.5×10⁻⁵ and Ndt_coll = 20 would test whether this failure depends on dt.

### 8.4 Update 2026-10-31 (afternoon): 60° fails the same way, at the same grain

**Source.** `analyze_S6_stability.py` (regenerated at the end of the run). `analyze_S6_impacts.py` adds a third row to `S6_impact_zoom.png`: 60° at t = 11.7 and 11.8, centred on grain 6.

**What happened.**
- **60° failed on the pressure solve at t = 11.816** (+9.3 t_g after release; job 537170, 12:46). It was 0.18 t_g short of t = 12.
  - CFL warnings came back at t = 11.62 and then fired on every step.
  - The peak speed rose to ~200 √(gD) at t = 11.70 and stayed at 70–170 for 0.1 t_g. From t = 11.80 it ran away (145 → 460 → 2 850 √(gD) over 0.02 t_g).
  - The pressure iteration then stalled at a divergence of 2×10⁻⁶.
- **The last clean output is t = 11.6.** There the heap had B = 7.08 D, H = 4.28 D and kinetic energy 1.5 W′D. It was still spreading at 0.65 D per t_g.
  - Later outputs were written under warnings on every step. Over them the kinetic energy went back up to 2.7 W′D (grain 18, resting on grain 14, sped up from 0.6 to 1.3 √(gD)).

**Where: grain 6 again.**
- **Same configuration as at 75°.** At t = 11.7, grain 6 had four neighbours within 0.009 D (2, 3, 9, 14), and one contact was dry (6–3: liquid share 0.01, gap 0). At 75°, the neighbours were 2, 3, 9, 10 and the dry contact was 6–9. Grain 14 starts one row above grain 10. By t = 11.7 it holds the spot that grain 10 held at 75°, upper right of grain 6.
- **The fast flow is in the fluid.** It ran at 110 √(gD) in the sealed gas between grains 6 and 14, and at 96 √(gD) inside grain 6, 0.1 D below its surface. Inside grain 14 it reached 33; the other neighbours stayed below 5.
- **The grains themselves stay below 1 √(gD).** Grain 6's IBM force was only 15 W′ at the last output, two steps before the crash. Here the fluid ran away before the grain force did; at 75° the force had run away to 660 W′.
- **Why the same grain.** Grain 6 starts in the second row. Both runs fold by the same mode from the same row-shift seed (§8.2), so the same grain ends up boxed in low in the heap.
- **The burst that recovered (60°, t = 10.5–11.4) was at grain 15,** which had two closed contacts. Both fatal ones were at a grain with four.

**Reading.**
- **The failure is reproducible, not random.** Two angles, 4.5 t_g apart, failed at the same grain in the same configuration: four sub-cell contacts, one of them dry, with sealed gas between them. This narrows finding 20 from "closing contacts" to a grain boxed in by four of them.
- **The code follows the collapse for 4.8 t_g (75°) and 9.1 t_g (60°, clean) after release.** That covers the onset and the fall at both angles, not the deposit.
- **Grain 6 is the place to watch.** A dt test on either run can be judged there. If 40° also collapses, it folds from the same seed and should box in the same grain.

**Runs (2026-10-31, 12:55).**
- **40° (538783) started at 12:47 on node105**, from the t = 2 seed, at 1.77 s/step (as 60°). It reaches release (t = 2.5) at about 17:40 today and t = 12 about 4 November.
- **20° (538784) is still pending in `batch`.** It is at priority 127k, with 133 jobs (2 900 CPUs, mostly 16-core 6 h jobs) ahead of it. node105 has no free cores (12 + 28 of 40).
- **The 70°/80° continuations stay on hold.**
- **Not restarted: 60° and 75°.** A dt test (dt = 2.5×10⁻⁵, Ndt_coll = 20) is cheapest on 75°: from Resume_70 (t = 7.0) it reaches t = 7.4, past the failure, in ~7 h on `batch`. 60° from Resume_110 (t = 11.0) would need ~18 h to reach t = 11.9.

**Decision (user, 2026-10-31): the dt test on 75°.**
- **Job 539358** (`PB_D3mm_th075_s3j_liq_r1`, made by `gen_S6_theta3mm.py --restart s3j 75 70`) continues the 75° run from Resume_70 (t = 7.0).
  - **Only dt (2.5×10⁻⁵) and Ndt_coll (20) change.** The collision time Ndt_coll·dt stays the same, as in the S4 recovery runs.
  - **Everything else is the same:** binary (s3j), 40 ranks, and output times (every 0.1). So t = 7.1–7.3 compare directly with the failed run.
  - **time_max stays 12.** If the run passes t = 7.31, it carries on towards the deposit.
- **It waits in `batch`** at priority 48k (fairshare only; no age yet), behind 202 jobs (4 740 CPUs). The 20° run is behind 119. At the current turnover the 20° run could start this evening and the dt test overnight.
- **How to read the result.**
  - If 75° fails again near t = 7.31 at grain 6, the failure does not depend on dt (as for the S4 dry failure, finding 18).
  - If it passes, the time step is part of the cause. Collapsing runs could then switch to half dt from their last checkpoint before a grain is boxed in.

### 8.5 Update 2026-11-02: 40° and 20° do not fold; their columns roll on the base row

**Source.** `analyze_S6_stability.py` (regenerated: 40° to t = 7.01, 20° to t = 5.02, 75° at half dt to t = 7.025), plus row displacements and base-grain spin from `grains.dat`.

**Runs.**
- **20° (538784) started 2026-11-01 at 11:26** on node[1,23] and runs at 1.33 s/step.
  - It logged 945 CFL warnings in its first 0.056 t_g (t = 2.000–2.056, up to ~80 √(gD)), then none.
  - This is a start-up transient from its seed while the grains are still held. Its seed is the S3 hold, not an S4 P-A run; the other angles had no such transient.
- **40° (538783)** has reached t = 7.01 at 1.65 s/step, with no warning.
- **The 75° half-dt test (539358) started 2026-11-02 at 08:29**, split over node16 (28 ranks) and node13 (12 ranks, shared with two other users' jobs).
  - **It runs at 4.3 s/step.** HYPRE costs 2.6× more per iteration than in the original run and needs 10.6 iterations against 8.0.
  - **It follows the original closely.** Grain positions differ by at most 1.5×10⁻⁵ D after 0.024 t_g.
  - **Timing.** It reaches the failure time (t = 7.31) at about 23:00 today and t = 7.4 at about 04:00 on 11-03.

**40° stands but drifts.**
- **No folding at +4.5 t_g (t = 7.01).** All 31 contacts are closed, the kinetic energy is ~10⁻³ W′D and the fastest grain moves at 0.01 √(gD). At the same time after release, 60° had opened four contacts and was falling (§8.2).
- **The column moves right as a block.** Rows 1–4 have moved +0.040 D, the same for every grain to 10⁻⁴ D, and the base row +0.020 D.
- **The base grains roll without slip.** They move at u = +0.00464 √(gD) and spin at ω = −0.00928, so u = −ωR exactly; the grains above do not spin.
  - No contact slips, so the friction model never acts; only the viscous resistance of the bridges does.
  - As the block moves off the base-row centres (0.020 D so far), the top drops by 0.0005 D.
- **The drift is steady.** The block speed oscillates between 0.004 and 0.016 √(gD) with a period of ~1 t_g. On average it is ~0.01 D per t_g and not growing.
- **At D = 1 mm nothing of the kind.** The 40° and 60° columns never moved (largest displacement ≤ 0.0004 D). The 1 mm 20° column rolled the same way by 0.009 D, then stopped.

**20° drifts the same way, faster and growing.**
- **No folding at +2.5 t_g (t = 5.02).** All 31 contacts are closed and the base is 4.02 D wide.
- **Same rolling motion, to the left.** The base row rolls (u = −ωR) and rows 1–4 move as a block. Rows 2–4 trail row 1 by 0.006 D, an offset fixed since t ≈ 4.
- **The block is speeding up.** Its speed rose from 0.004 √(gD) at t = 4.0 to 0.007 at 4.5 and 0.021 at 5.0. The e-folding time fell from ~1 t_g to ~0.5 t_g.

**Reading.**
- **The folding failure of 60° and 75° has not appeared at 40° or 20°.** At 3 mm the code's pull is 0.99 W′ per contact at 40° and 0.96 W′ at 20°, against 0.76 at 60°, and it keeps the square packing intact. For this mode the 3 mm transition lies between 40° and 60°.
- **A column can still leave its base without folding.** Pure rolling meets no friction, and the bridges resist it only viscously.
  - At 40° the drift is steady; at 20° it is growing.
  - Whether either ends in a collapse is open. Both runs reach t = 12 around 4 November.
- **A failure by this mode would need a caveat.** Real grains resist rolling (shape, asperities, pinned contact lines). The code's smooth disks and hysteresis-free contact lines do not.

### 8.6 Update 2026-11-02 (evening): the 40° drift reverses, 20° levels off, and the dt test repeats the burst

**Source.** As §8.5, regenerated at 20:20: 40° at t = 8.18, 20° at t = 6.46, 75° at half dt at t = 7.258.

**40°: the column rocks back.**
- **The drift reversed.** The block slowed from +0.009 √(gD) at t = 7.0 and stopped at t ≈ 7.38, at +0.043 D. It is now moving back at −0.007 √(gD) (+0.039 D at t = 8.18).
- **The motion is unchanged in kind.** The base grains still roll without slip and carry the block at twice their speed. All 31 contacts are closed and the kinetic energy is ~5×10⁻⁴ W′D.
- **So something restores the column.** The rolling mode is a slow oscillation, not a one-way drift: the excursion to the right (§8.5) lasted ~4.9 t_g from release.

**20°: the drift levelled off.**
- **The block speed peaked at 0.047 √(gD) at t = 5.8** and has held at ~0.040 since. At t = 6.46 it is pure rolling again: base u = −ωR = −0.0205, rows 1–4 at −0.041 without spin.
- **The column has moved 0.05–0.07 D left.** The base and rows 2–4 have moved 0.048 D, and row 1 0.070 D. The extra 0.022 D of row 1 slipped in between t ≈ 4 and 6 and is now fixed.
- **The packing is intact.** All 31 contacts are closed and the top has dropped 0.001 D.

**75° at half dt: the burst comes back on time.**
- **Warnings start at t = 7.230,** against 7.226 in the original. At half dt they flag |u| > 100 √(gD) (50 before), and since t ≈ 7.231 they fire on every step.
- **The peak speeds match.** They are 143, 231 and 163 √(gD) in the windows at t = 7.23, 7.24 and 7.25; the original had 216, 300 and 188.
- **The grains follow the original.** Grain 10 accelerates from 0.82 to 1.30 √(gD) (1.49 in the original). Grain 6's IBM force peaks at 1.6 W′, against 3.2 W′.
- **The deciding time is t = 7.31,** due at about 23:00 tonight at 4.1 s/step. The original ran away from t = 7.30 and failed at 7.314.

### 8.7 Update 2026-11-03: dt is not the cause; 40° swings back; 20° rolls off its base

**Source.** `analyze_S6_stability.py` and `analyze_S6_impacts.contacts`, regenerated at 09:40: 75° at half dt to its end, 40° to t = 9.63, 20° to t = 8.19.

**The dt test: the same failure at the same grain.**
- **The half-dt run failed on the pressure solve at t = 7.307** (job 539358, 22:52 on 11-02). The original failed at t = 7.314.
  - **Same burst.** Warnings from t = 7.230 (original 7.226), with peaks of 120–230 √(gD) in each 0.01 window.
  - **Same runaway.** It began at t = 7.30 and ended at a required dt of 1.7×10⁻⁸.
- **Same configuration at t = 7.30.** Grain 6 had four neighbours within 0.0025 D (2, 3, 9, 10). The 6–9 contact was dry (liquid share 0.01), as in the original. The fastest flow ran at 147 √(gD) at the 6–2 contact and inside grains 2 and 6.
- **So halving dt (with the collision time kept) does not move the failure,** as for the S4 dry failure (finding 18). It cost 47 h of wall time per t_g against 8.6 h, and bought 0.007 t_g less.

**40°: the column swings back.**
- **The block has come back** from +0.043 D at t ≈ 7.4 to +0.022 D at t = 9.63. It now moves left at 0.018 √(gD), faster than its outward peak (0.016).
- **Still rigid.** Rows 1–4 move as one block on the rolling base, all 31 contacts are closed and the top has dropped 0.0004 D.
- **It fits a slow oscillation.** The outward half matches an oscillation about x ≈ +0.02 D with a period of ~10 t_g; the return speed is ~30% above that fit. The run reaches t = 12 at about 07:00 on 11-04, before a full period ends.

**20°: the column rolls off its base row.**
- **Pure rolling, and accelerating.** The base grains roll (u = −ωR) and rows 1–4 ride at twice their speed. The block now moves at 0.107 √(gD) (0.044 at t = 6.4).
- **The block is leaving the base grains.** Row 1's offset from the base grains below grew 0.024 → 0.035 → 0.051 → 0.070 → 0.080 D at t = 6.5, 7.0, 7.5, 8.0, 8.19: ×1.4–1.5 per 0.5 t_g, an e-folding time of ~1.3 t_g.
  - The kinetic energy rose from 0.015 to 0.080 W′D.
  - The footprint widened to B = 4.08 D, and the top dropped 0.004 D.
- **Still intact.** All 31 contacts are closed and the water is held (target 1.005, haze 0.084 D², flat).
- **At this rate the row-1 grains are 0.5 D off their supports by t ≈ 10.8,** before the run ends (t = 12, about 15:00 on 11-04).

**Reading.**
- **The 3 mm column has two ways to fail.**
  - The fold (60°, 75°) shears the packing; it needs a weak pull.
  - The roll (20°) keeps the packing and carries it off a base row that rolls without slip; no friction acts on it.
  - 40° sits between: it holds the fold and rocks on the roll.
- **The roll is the model's least physical freedom.** Real grains resist rolling and real contact lines pin; these disks and hysteresis-free contact lines do not. If 20° collapses this way, that result is about the model as much as about wet sand.
- **For the fold alone the 3 mm transition lies between 40° and 60°.** Whether 40° stands depends on the swing, which t = 12 may not settle.

### 8.8 Update 2026-11-04: 40° stands to t = 12; 20° rolls off its base, then folds and fails

**Source.** `analyze_S6_stability.py` (regenerated at the end of both runs). `analyze_S6_impacts.py` adds a fourth row to `S6_impact_zoom.png`: 20° at t = 10.9 and 11.0, centred on grain 6. Also the CFL warnings in `output.log`, and the positions and fluid forces in `grains.dat`.

**40°: the column stands to t = 12 and keeps swinging.**
- **The run reached t = 12** (job 538783, 06:30 on 11-04), 9.5 t_g after release, without a single CFL warning.
- **No contact opened.** All 31 contacts stayed closed. At t = 12, B = 4.016 D and H = 5.000 D (the top has dropped 0.0003 D). The kinetic energy stayed below 2.8×10⁻³ W′D, and no grain moved faster than 0.03 √(gD).
- **The swing went on.** The block passed back through its release position at t ≈ 11.1 and reached −0.009 D at t = 12, still moving left at 0.006 √(gD) but slowing. It is still pure rolling: the base grains have u = −ωR to four digits, and rows 1–4 move together to 10⁻⁴ D.
- **It is not damping.** The record fits an oscillation with a period of ~9.5 t_g about +0.02 D.
  - The return half is the larger one. It peaked at 0.018 √(gD) against 0.016 on the way out, and it is already 0.028 D past the centre against 0.024 D on the way out.
  - One swing cannot tell a slow growth from a constant amplitude.

**20°: the roll ran on, and the column folded.**
- **Row 1 left its supports as projected.** Its offset from the base grains kept its e-folding time of 1.2–1.4 t_g: 0.080 D at t = 8.19, 0.21 at 9.5 and 0.45 at 10.5. It reached 0.5 D at t ≈ 10.7 (projected 10.8) and stopped at 0.54 D, settled in the hollows between the base grains.
- **The block sheared on the way.** Row 2 trailed row 1 by 0.026 D at t = 8.19 and by 0.08 D at t = 9.5. Row 3 began to trail row 2 from t ≈ 9.
- **Contacts opened from t = 9.67,** 7.2 t_g after release (60° opened its first at +3.6, 75° at +1.2). Row 1 was then 0.24 D off the base grains.
- **By t = 11.0, the last clean output, the column had folded.**
  - **Base row:** it had rolled 0.53–0.66 D left. It rolled without slip until t ≈ 10.5 and slipped after.
  - **Row 1:** it sat 0.50–0.61 D further left, in the base hollows, 0.14 D lower (0.20 D for the outermost grain). The drop into a hexagonal stacking is 0.134 D.
  - **Rows 2 and 3:** each had sheared back right by 0.30–0.32 D on the row below. Rows 3 and 4 were still stacked square, and the top had dropped 0.19–0.34 D.
  - **Bulk:** B = 4.74 D, H = 4.81 D and 23 contacts closed. The kinetic energy was 2.3 W′D, as large as the 60° fold during its fall (2.2–4.6 W′D).
- **So the roll ends in the same kind of fold as at 60° and 75°:** the square packing goes rhombic. Here the fold starts with row 1 running out from under the block, not with the base sliding out.
- **The run failed on the pressure solve at t = 11.089** (job 538784, 07:38 on 11-04), 8.6 t_g after release.
  - CFL warnings came at t = 10.98 (~50 √(gD)) and then on every step from t = 11.03.
  - The peaks were 67–122 √(gD) per 0.01 window up to t = 11.07, then 470 and 1.2×10⁵ in the last two windows.

**Where: low in the heap, at grains 6 and 7.**
- **Row 1 squeezed the pores below it shut.** As it settled into the base hollows, the sealed pores between the base and row 1 shrank from 0.10–0.11 D² (t = 9.5) to 0.004–0.03 D² (t = 11.0).
  - The pore above them, between grains 5, 6, 9 and 10, shrank from 0.127 to 0.070 D².
  - At t = 11.0 it held the fastest flow, 29 √(gD), in its gas next to the 5–9 contact.
- **The runaway hit the four grains around the next pore, 6–7–10–11.** In the last 0.005 t_g their fluid forces rose together to 2–8 W′, each pointing into that pore, and grain 7 was thrown left at 2.7 √(gD).
  - Three sides of that pore were closed contacts (6–10, 7–11 and 10–11, all within 0.0001 D). The fourth (6–7) was 0.043 D open.
  - Grains 6 and 7 sat in the base hollows with three contacts within 0.008 D each.
  - Grain 7's contact with base grain 2 was dry at t = 11.0 (liquid share 0.07) and closing (0.023 → 0.008 D).
- **So this is the failure of finding 20 again:** grains low in a folding heap, closed in by sub-cell contacts with one of them dry, next to sealed gas. Grain 6 is in it a third time.
- **The water is not involved.** The bridges' target is 1.008 of release and ∫C_L 1.03, and the haze stays at 0.076 D².

**Reading.**
- **At D = 3 mm only 40° stands.** 75° folds from release, 60° after 2.7 t_g of rocking, and 20° after 7.2 t_g of rolling. 40° holds against both modes to t = 12 and only swings.
- **The outcome is not monotonic in θ.**
  - **The fold sets the upper transition,** between 40° and 60°. That is where the code's pull drops from 0.99 to 0.76 W′ per contact.
  - **The roll sets the lower one,** between 20° and 40°. The pull cannot explain it (0.96 against 0.99 W′), but the pore liquid differs. At 20° the four wedges of a pore join into a ring (roadmap decision A caveat, finding 16); at 40° they stay separate. Whether the ring removes the swing's restoring force is open.
- **The lower transition is a result about the model until rolling is resisted.**
  - The roll needs disks with no rolling resistance and contact lines with no hysteresis (§8.7). The fold does not: at 60° and 75° the contacts open without a rolling phase.
  - The contact model has no rolling resistance. LIN_TAN's `ROLLING` state only means that a contact does not slide, and ATFM's no-slip branch cannot be combined with LIN_TAN.
- **What the 3 mm runs give:** the onset time and mode against θ, and 5–9 t_g of the fall with the water held. They do not give the deposit (finding 20), nor the long-time fate of 40°, which was still swinging at t = 12.

**Runs.** No S6 job is running. The 70°/80° continuations (537503, 537505) are still on Slurm hold. Both angles lie on the folding side, where they could only add failure delays.

**Next step (to decide; roadmap §8, "Raised by S6").**
- **I. 40° to t = 20.** Continue from the t = 12 checkpoint with time_max = 20: ~3 days on largemem at 1.63 s/step, no code change. It shows whether the swing grows, holds or damps.
- **J. Rolling resistance.** Add a rolling-resistance torque to LIN_TAN and test it on one disk (~1–2 days). Then rerun 20° (and 40°) from the t = 2 seed (~4 days each). This decides whether the 20° collapse survives a sand-like rolling resistance.
- **K. 50° at 3 mm,** to narrow the fold transition: a 1 mm hold to t = 2 (~15 h), then the 3 mm run (~3.5 days).
- **L. Cancel the 70°/80° continuations.**

**Decision (user, 2026-11-04): I and L.**
- **40° continues in place to t = 20 (job 541874).** It restarted from Resume_120 at 09:59 on node105 (largemem, 28 ranks as before) and resumed `grains.dat` without a jump. Only time_max changed (12 → 20). The first job's logs and input are kept as `output_t2-12.log`, `error_t2-12.log` and `parties_t2-12.inp`.
  - **Timing.** About 3 days at 1.6–1.8 s/step, so t = 20 around 11-07.
  - **What it shows.** It covers about one more swing period. If the amplitude grows, the column should roll off its base the way 20° did; if it damps, 40° stands.
- **537503 and 537505 (70°/80°) are cancelled.** Their folders and the 80° hold checkpoint remain.
- **J (rolling resistance) and K (50°) are not taken for now.**

### 8.9 Update 2026-11-05: the 40° swing turns back, slightly larger

**Source.** `grains.dat` of the continuation (job 541874), at t = 14.71.

- **The run is clean.** It is at t = 14.71 after 22 h, at 1.47 s/step, with no CFL warning. It reaches t = 20 at about 03:00 on 11-07.
- **The column is unchanged in kind.** All 31 contacts are closed, B = 4.016 D and H = 5.000 D. It still moves as one block on base grains rolling without slip (u = −ωR).
- **The swing turned.** The block stopped at −0.0105 D at t = 12.79 and is moving right again. It passed its release position at t ≈ 14.5 at 0.013 √(gD), still accelerating.
- **It grows slowly.**
  - The two half-swings so far took 4.98 and 5.31 t_g, a period of ~10.3 t_g.
  - The second spanned 0.054 D, 24% more than the first (0.043 D).
  - At that rate the next turn comes at about +0.05 D near t ≈ 18, inside the run. The turn after that (~t = 23) would need a further extension.

### 8.10 Update 2026-11-09: 40° stands to t = 20 with its swing still growing; every failure starts with rolling on the wall

**Source.** `analyze_S6_swing.py` (new; figure `S6_swing40.png`, table `analysis/data/S6_roll_slip.csv`) and `analyze_S6_stability.py` (regenerated). Both read `grains.dat`; the second also reads the fields.

**40°: the column stands to t = 20.**
- **The run completed** (job 541874, 06:29 on 11-07), 17.5 t_g after release, at 1.54 s/step and without a CFL warning.
- **No contact opened.** All 31 contacts are closed, B = 4.016 D and H = 5.000 D (the top has dropped 0.0003 D). No grain moved faster than 0.021 √(gD), and the kinetic energy stayed below 4×10⁻³ W′D.
- **The water is held.** The bridges' target is 1.003 of its release value and the sharp liquid area 0.993. The haze in the sealed pores is flat at 0.066–0.068 D². The fluid ∫C_L still creeps up by 0.3% per t_g, to 1.050 at t = 20, as in finding 12.

**The swing is not damped, and it grows slowly.**

| Turn | t | Block position | Span of the half-swing | Its peak speed (1 t_g mean) |
|---|---|---|---|---|
| release | 2.50 | 0 | | |
| right | 7.51 | +0.0432 D | 0.0432 D (from rest) | 0.0127 √(gD) |
| left | 12.81 | −0.0105 D | 0.0537 D | 0.0164 |
| right | 17.80 | +0.0450 D | 0.0555 D | 0.0172 |
| (run ends) | 20.00 | +0.0134 D, moving left | | ≥ 0.0194 |

- **Period.** The two full half-swings took 5.3 and 5.0 t_g, so the period is 10.3 t_g.
- **Growth.** It depends on the measure, and one and a half periods do not fix it.
  - The span grew by 3% from the second half-swing to the third.
  - The right-hand turning point moved out by 4% in one period (+0.0432 → +0.0450 D).
  - At +0.0134 D, where the run ends, the block passed leftwards at 0.0172 √(gD) at t = 10.15 and at 0.0194 at t = 20.0: 13% faster one period later, 27% more kinetic energy.
  - With that energy the next left turn should lie near −0.015 D at t ≈ 23, against −0.0105 D.
- **The swing is lopsided.** It turns sharply on the right and slowly on the left, about a centre near +0.017 D.
- **It is still pure rolling.** The base grains slip on the wall by ~10⁻⁶ √(gD) while they roll at up to 0.010, and rows 1–4 move together to 10⁻⁴ D.
- **Extending the run cannot settle its fate.** 20° opened its first contact when row 1 was 0.24 D off its base grains. The 40° block's largest offset is 0.022 D, ten times less. At 4–13% per period that is tens of periods away, and one period costs 3.7 days.

**Every 3 mm failure starts with the base grains rolling on the wall.** `S6_roll_slip.csv` compares, at each closed contact, the slip speed of the contact point with the rolling speed R_r|ω_i − ω_j|.

| Run | Window | Base grains: slip on the wall | Base grains: rolling speed | Fastest grain |
|---|---|---|---|---|
| 60° | t = 5–8 (fold starts) | ≤ 4×10⁻⁶ | 0.002 → 0.24 | 0.02 → 0.25 |
| 75° | t = 3–6 | ≤ 2×10⁻⁵ | 0.006 → 0.26 | 0.015 → 0.59 |
| 20° | t = 4–10.5 | ≤ 1×10⁻⁴ | 0.004 → 0.34 | 0.004 → 0.69 |
| 40° | t = 6–19.6 | ≤ 6×10⁻⁵ | 0.007 → 0.010 | 0.013 → 0.021 |

Speeds in √(gD).
- **The base row never slides out. It rolls out.** In the 60° and 75° folds the base grains keep u = −ωR on the wall until the heap is falling (60° to t = 8, 75° to t = 6). §8.2 and finding 19 said the base row "slides".
- **From t ≈ 7 the fastest grain of the 60° fold is a rolling base grain** (0.074 of 0.078 √(gD) at t = 7, 0.146 of 0.146 at t = 7.5). Before that the upper rows lead.
- **Grain–grain contacts both roll and slip** during the folds (mean rolling 0.03–0.08 against mean slip 0.01–0.02 at 60°, t = 7–8).
- **The base–base contacts carry no friction.** In the 40° run two of the three stand 2–3×10⁻⁶ D open, where ACTM gives no force. Their surfaces pass each other at the block speed (0.021 √(gD) at t = 19.6), the only slip in the column.

**Reading.**
- **40° stands for the 17.5 t_g simulated,** on a rolling mode that nothing in the model damps.
- **The no-rolling-resistance caveat covers all four 3 mm runs,** not only 20° (§8.8 had limited it to the lower transition). Smooth disks with hysteresis-free contact lines let the base row roll freely; real grains resist rolling. Whether 60° and 75° still fold with a sand-like rolling resistance is not known.
- **So the next step is option J for the whole 3 mm series:** rolling resistance in the contact model, tested on single disks, then 20°, 40° and 60° rerun from their t = 2 seeds. It is the subject of the [S7 report](S7_ROLLING_RESISTANCE_REPORT.md).

## 9. Open points

1. **The rim source:** being addressed by `fresh_cell` (§6). If it is not enough, the next candidate is the hydrophilic branch choice (the larger of two samples) in `VOF_DIFFUSE_apply_contact_angle`, which is part of the published method.
2. **Gentler erasure.** If the P-B runs crash on gas pops, ramp the erasure over a few corrections instead of zeroing a body at once.
3. **`area_CL05` includes the rim.** The S4 report §7 has been corrected: it had called this quantity the fluid liquid area.
