# Sub-step 0b: the reduction tool and the reduced cut pair

**Plan:** `JFM_campaign/PLAN.md` §7 (step 0), §6.5 (reduced product), §6.2
item 4. **Inputs:** 0a (tools, frozen build, health results); the archived
P1b cut pair (raw, on project) and its publication package
(`testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/media/cut_pair_24_32/`).
**State:** P8, accepted 2026-12-07; details in State at the end.

## Goal

Write `tools/jfm_reduce.py`, which turns a finished run into the §6.5
reduced product, then reduce the four reference runs. From then on every
analysis reads these reduced products and never the raw fields. The
acceptance test: the publication numbers come out **exactly** the same from
the reduced products.

## Runs (no simulation: four existing runs are reduced)

| Campaign case | P1b name | Job | Grid | Outputs | Raw | Raw location |
|---|---|---|---|---|---|---|
| `R0_n24` | cut24 | 21795499 | 192×528×192 | 84 (every 0.1) | 556 GB | `raw/R0_n24_21795499` |
| `R0_n32` | cut32 | 21795500 | 256×704×256 | 84 | 1.31 TB | `raw/R0_n32_21795500` |
| `R0_n24_ctrl` | strip24c | 21795501 | 4×528×4 | 5 (every 2.0) | 0.1 GB | `raw/R0_n24_ctrl_21795501` |
| `R0_n32_ctrl` | strip32c | 21795502 | 4×704×4 | 5 | 0.1 GB | `raw/R0_n32_ctrl_21795502` |

Campaign names follow the plan §6.1 rule (group R, value 0). The P1b names
go into the registry `notes`, and `registry.py --find` will also accept them
as aliases.

**Raw storage amendment (user, 2026-12-07).** Granite is not available yet,
so the raw runs and their reduced products live **together on project**,
under `/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/steps/0_infrastructure/0b_reduction/`
in `raw/<case>_<jobid>/` and `reduced/<case>_<jobid>/`. A copy cannot fit
(1.7 TB of raw data, 281 GB free), but the P1b archive and `JFM_campaign`
are on the same GPFS filesystem. The runs were therefore **renamed** (`mv`),
which copies and rewrites no bytes. Symlinks at the old
`P1b_shelf/run_*` paths keep the P1b scripts and
`archive_control/SHA256SUMS` working. Proof:
`results/inventory/*_before.json` against `*_after_move.json`; all 642
entries keep the same inode, size and mtime. The raw files are **read only**
from here on. 0d copies them to Granite when it exists; until then, this
project copy is the only one (project space is not purged, but it is a single
copy).

## What `jfm_reduce.py` writes (plan §6.5)

Output folder:
`/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/steps/0_infrastructure/0b_reduction/reduced/<case>_<jobid>/`.
HDF5 files use lossless gzip-1 with shuffle. Each dataset has its time,
grid and units attached. Fields are read from `Data_N.h5`: `Conc/0`=T,
`Conc/1`=S, `Conc/2`=c (meltwater tracer), `VOF/C_S` (ice), `VOF/C_L`,
`vfc` (grain fraction), `u v w p`. The grain position comes from
`Particle_N.h5` `/mobile/X`, at the exact output time.

| File | Content | 24/d | 32/d |
|---|---|---|---|
| `provenance/` | decks, `case.json`, `plan.json`, job script, `run.log`, Slurm logs, `run.sha256`, build sha | < 10 MB | < 10 MB |
| `timeseries/` | `ecco_profiles.csv`, `mobile.dat`, `dthistory.dat`, `timesteps.dat`, `dpdx_history.dat`: **byte copies** | 35 MB | 50 MB |
| `ice_thickness.h5` | h_I(x,z,t) = Σ_y C_S Δy, **float64** (D3 needs differences ≈ 10⁻³ of the total), every output | 25 MB | 45 MB |
| `near_ice_plane.h5` | T, S, c, v on y = 19.75 (0.25 d below the initial interface, linear in y), every output | 50 MB | 90 MB |
| `midplanes.h5` | the x = x_p and z = z_p planes through the grain: T, S, c, u, v, w, p, C_S, C_L, vfc, every output | 0.7 GB | 1.2 GB |
| `grain_crop.h5` | 4 × 10 × 4 d box following the grain (3 d below to 7 d above it): T, S, c, u, v, w, C_S, C_L, vfc, every 0.2 | 3.3 GB | 7.8 GB |
| `snapshots.h5` | the full box at t = 0 and at the outputs nearest grain depths 4, 8 and 16 d: T, S, c, u, v, w, C_S, C_L | 2.5 GB | 5.9 GB |
| `Resume_83.h5` | the final restart file, **cut24 only**: R1 (sub-step 1a) restarts from it | 2.0 GB | — |
| `MANIFEST.json` | every file with its size and sha256, and the raw files it came from (their sha256 from `archive_control/SHA256SUMS`) | | |
| `REDUCED_OK` | written last, only after `--verify` passes | | |

For the strips, the whole run (30 MB) is the reduced product: a byte copy,
plus the same `ice_thickness.h5`.

**Total ≈ 9 GB (24/d) + 15 GB (32/d) + 0.1 GB ≈ 24 GB on project**, which
has 260 GB free.

**How it runs.** It runs as one batch job per run on Anvil's `shared`
partition (16 cores, 32 GB, files processed in parallel), never on the login
node. Most items need only hyperslab reads. A full field is read only for
C_S (thickness map) and for the four snapshots, so the job reads about
0.1 TB from 1.7 TB of raw data. `--verify` re-reads the product and checks
it against the raw files (C3). A run can be reduced again into a new folder.
The tool never writes inside a raw run directory.

**Development order.**
1. The strips, on the login node (30 MB each).
2. A `debug` job on `R0_n24` with three outputs only.
3. The four full jobs.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Publication numbers | `plot_publication_curves.py`'s cache and `derive()`, run unchanged on the **reduced** `timeseries/`, reproduce **byte for byte** every `publication_*.csv` and `publication_summary.json`. That covers all six figures, not only 01/02/05. Numbers checked include the excess ice loss 3.207/3.140 × 10⁻³ d³, the 4 d meltwater peak 0.970/0.972 gv and the settling speeds |
| C2 | Integrity | The time-series copies have the same sha256 as the raw files. `MANIFEST.json` lists every reduced file, and the check `sha256sum -c` passes. Every raw source is listed with its archived sha256 |
| C3 | Extraction fidelity | For 3 outputs per run (first, middle, last), every plane, crop and snapshot value equals `float32(raw)` **exactly**, at every point |
| C4 | Ice-map consistency | (a) Σ h_I Δx Δz at each output time equals the profile `ice_volume` summed over y within 10⁻⁸ relative (interpolated in time if no profile row falls exactly on the output). (b) The map-derived excess ice loss at t* = 8.3 (grain − area-scaled strip) equals the publication value within 0.5% |
| C5 | Size | Each 24/d product (excluding Resume) ≤ 8 GB, each 32/d ≤ 18 GB; total ≤ 30 GB |
| C6 | Raw untouched | The raw run directories have the same file list, inodes, sizes and mtimes before the move, after the move and after the reduction (`scripts/inventory.py`) |
| C7 | Registry | `runs.csv` rows say `reduced`. `registry.py --find R0_n24` (and `--find cut24`) returns raw, reduced and Granite-placeholder paths. `REDUCED_OK` exists only where C2 and C3 passed |

## Analysis and deliverables

- **Tool:** `tools/jfm_reduce.py` (+ `--verify`) and a small `registry.py`
  alias addition. The approved plan allows both shared-tool changes (§6.3).
- **Scripts:** `scripts/check_publication.py` (C1), `scripts/check_maps.py`
  (C4).
- **Figures:** quality-check figures only, PNG, not JFM style (that is 0c).
  `qa_ice_map` shows the grain − control δh_I map at t* = 8.3 for 24/d and
  32/d, as a first look at D3. `qa_crop` shows one crop frame with the grain.
- **Ledger keys:** `0b.reduced.<case>.{bytes, manifest_sha256}`,
  `0b.c1.publication_identical`, `0b.c4.map_excess_ice_loss.{n24,n32}`
  (d³), `0b.c4.max_rel_ice_volume_mismatch`.
- **REPORT.md** follows the template.

## Resources

| SU (estimate / cap) | Scratch peak | Project (reduced) | Granite |
|---|---|---|---|
| ≈ 60 (shared, 16 cores: ~1 h 24/d, ~2.5 h 32/d, + verify) / cap 150 | < 5 GB (`work/`) | ≈ 24 GB | none (0d) |

## State

- 2026-12-07: plan written and presented.
- 2026-12-07: approved by the user, with the amendment that raw and reduced data stay together on project.
- 2026-12-07: raw runs moved to `…/JFM_campaign/steps/0_infrastructure/0b_reduction/raw/` (a rename), with symlinks left at the P1b paths; inventories identical (C6, part 1).
- 2026-12-07: `tools/jfm_reduce.py` written. Both strips reduced and verified on the login node (`REDUCED_OK`). Registry rows written (`runs.csv`, status `reducing`; `aka=cut24` etc.).
- 2026-12-07: debug test on 3 outputs of R0_n24 = job 22586701 (scratch `work/test_n24`; PASS). The full jobs were submitted without waiting for it, at the user's request: R0_n24 = **22586849** (shared, 16 cores, with `--resume-copy`), R0_n32 = **22586850** (shared, 32 cores, 16 workers). Logs: scratch `steps/0_infrastructure/0b_reduction/logs/red_*.out`.
- Plan correction: `VOF/C_S` is the grain fraction. Ice = max(0, 1 − C_S − C_L) where C_S < 0.05, the solver's profile definition. The near-ice plane keeps the two cell rows bracketing y = 19.75 unchanged (C3 stays exact).
- 2026-12-07: all jobs COMPLETED and self-verified (2 min / 4 min; 3.1 SU in total). C1–C7 PASS (REPORT.md). Runs marked `reduced` in `runs.csv`; `ledger.json` written.
- 2026-12-07: report accepted by the user; committed and pushed; scratch `work/` test outputs deleted with the user's OK. Next: sub-step 0d (Granite archive of `raw/`).
