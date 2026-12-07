# Sub-step 0b: the reduction tool and the reduced cut pair — report

**Date:** 2026-12-07. **Status:** **accepted by the user on 2026-12-07.**
**Commit:** pending (after review).

## 1. Goal

Write `tools/jfm_reduce.py`, reduce the four reference runs (cut24, cut32 and
their strip controls) to the plan §6.5 product, and show that analysis can
rely on the reduced products alone. Acceptance: the published cut-pair
numbers come out exactly the same from the reduced products.

## 2. Runs (existing runs; no simulation)

| Case (alias) | Job | Grid | Raw | Reduced | Reduction job | SU | Health | Reduced | Archived |
|---|---|---|---|---|---|---|---|---|---|
| `R0_n24` (cut24) | 21795499 | 192×528×192 | 556 GB | 4.42 GB (incl. 2.05 GB `Resume_83.h5`) | 22586849, 2 min, 16 cores | 0.6 | PASS (0a) | yes | no (0d) |
| `R0_n32` (cut32) | 21795500 | 256×704×256 | 1.31 TB | 5.25 GB | 22586850, 4 min, 32 cores | 2.5 | PASS (0a) | yes | no (0d) |
| `R0_n24_ctrl` (strip24c) | 21795501 | 4×528×4 | 0.06 GB | 0.06 GB (whole run + ice map) | login node | 0 | PASS (0a) | yes | no (0d) |
| `R0_n32_ctrl` (strip32c) | 21795502 | 4×704×4 | 0.11 GB | 0.11 GB | login node | 0 | PASS (0a) | yes | no (0d) |

The debug test (job 22586701, 3 outputs of R0_n24) passed as well. **Total:
3.1 SU** (cap 150), **9.8 GB** on project.

**Where the data is** (`registry.py --find <case or alias>`):
- **raw:** `/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/steps/0_infrastructure/0b_reduction/raw/<case>_<jobid>/`.
  The runs were moved there from the P1b archive by a rename on the same
  GPFS filesystem: no bytes were copied. Symlinks at the old
  `P1b_shelf/run_*` paths keep the P1b scripts and
  `archive_control/SHA256SUMS` working.
- **reduced:** `…/0b_reduction/reduced/<case>_<jobid>/`, with `MANIFEST.json`,
  `SHA256SUMS` and `REDUCED_OK`.
- **Granite:** not yet (0d). Until then the raw cut pair is a **single copy**.

## 3. Method

`jfm_reduce.py` reads every `Data_N.h5` once, on parallel workers. It reads
each needed field in full and cuts every product from memory. It writes:
- byte copies of the time series and the input/provenance files;
- `ice_thickness.h5`: h_I(x,z) at every output, float64;
- `near_ice_plane.h5`: the two cell rows bracketing y = 19.75;
- `midplanes.h5`: the x = x_p and z = z_p cell planes, 10 fields;
- `grain_crop.h5`: a 4 × 10 × 4 d box following the grain, 9 fields, every 0.2;
- `snapshots/`: the full box at t = 0 and at the outputs nearest grain depths
  4, 8 and 16 d (outputs 20/41/82 at 24/d, 21/41/82 at 32/d);
- `geometry.json`, `MANIFEST.json`, `SHA256SUMS`.

Field values are stored as `float32(raw)`, lossless gzip.
`--verify` re-hashes every file and compares the extracted values with the
raw files; it alone writes `REDUCED_OK`. The strips are kept whole (the
strip itself is the reduced product), plus their ice map.

**Deviations from the plan:**
- **Ice definition.** `VOF/C_S` is the grain fraction, not ice. The ice
  fraction is the solver's own profile definition: max(0, 1 − C_S − C_L) where
  C_S < 0.05 (`post_processing.c`, `DIFFUSE_SOLID_MASS_CUTOFF`).
- **Near-ice plane.** y = 19.75 falls exactly between two cell centres at
  both resolutions, so both rows are kept unchanged instead of
  interpolated.
- **Sizes.** The products are far below the §6.5 targets (24/d: 2.4 GB
  without the Resume file, against 6–8; 32/d: 5.2 GB against 15–18). The
  reasons are gzip and the large uniform regions (ice, still water).
- **Queue.** The jobs ran on `shared`, as planned. The full jobs were
  submitted before the debug test ended, at the user's request.

## 4. Declared criteria

| # | Criterion | Requirement | Result | Verdict |
|---|---|---|---|---|
| C1 | Publication numbers | Every `publication_*.csv` and `publication_summary.json` byte-identical when rebuilt from the reduced time series | **34/34 files byte-identical**; the rebuilt cache equals the accepted `publication_data.npz` in **78/78 arrays** (NaN-aware: the mean profiles are NaN inside the ice). All six figures, not only 01/02/05 | **PASS** |
| C2 | Integrity | Copies = raw sha256; manifest check passes; raw sources listed with their archived sha256 | All four `--verify` runs: no problem. Every raw `.h5` source has its sha256 from `archive_control/SHA256SUMS` | **PASS** |
| C3 | Extraction fidelity | `float32(raw)` exactly, 3 outputs per run | Outputs 0, 42 and 83: **exact** at 6.6 × 10⁸ values (24/d) and 1.6 × 10⁹ values (32/d), including the ice map (float64, exact) and the four snapshots; crop cells outside the domain are NaN | **PASS** |
| C4a | Ice map against profiles | ≤ 10⁻⁸ relative | Every output has a profile row at the same time; max mismatch **3.9 × 10⁻¹⁵** | **PASS** |
| C4b | Map-derived excess ice loss | Within 0.5% of the publication | 24/d **3.2067 × 10⁻³ d³** against 3.2072 (0.016%); 32/d **3.1397 × 10⁻³ d³** against 3.1399 (0.008%). The residual is the time offset: the output falls at t* = 8.299, the publication interpolates to 8.300 | **PASS** |
| C5 | Size | ≤ 8 / 18 GB per run, ≤ 30 GB in total | 2.4 / 5.2 GB (excluding Resume); **9.8 GB** in total | **PASS** |
| C6 | Raw untouched | Same files, inodes, sizes and mtimes before the move, after the move and after the reduction | 642/642 entries identical at both comparisons (`results/inventory/`) | **PASS** |
| C7 | Registry | Rows `reduced`; `--find` works by case and by alias; `REDUCED_OK` only where C2 and C3 passed | `--find cut24` → `R0_n24` with its raw, reduced and Granite paths; four `REDUCED_OK` | **PASS** |

## 5. Results

| Quantity | Value | Ledger key |
|---|---|---|
| Publication outputs reproduced from the reduced products | 34/34 files, 78/78 arrays | `0b.c1.publication_identical` |
| Excess ice loss from the maps, 24/d (t* = 8.299) | 3.2067 × 10⁻³ d³ | `0b.c4.map_excess_ice_loss.n24` |
| Excess ice loss from the maps, 32/d (t* = 8.300) | 3.1397 × 10⁻³ d³ | `0b.c4.map_excess_ice_loss.n32` |
| Ice-map/profile mismatch (max) | 3.9 × 10⁻¹⁵ | `0b.c4.max_rel_ice_volume_mismatch` |
| Reduced sizes | 4.42 / 5.25 / 0.06 / 0.11 GB | `0b.reduced.<case>.bytes` |
| SU used | 3.1 | `0b.su_used` |

**First look at the footprint (an observation for 0c, not a 0b result).**
Directly above the release point, the grain run loses **less** ice than the
control (`qa_ice_map`). The net excess is spread over the whole 8 × 8 d box.
Two parts are mixed in that patch:
- **A starting offset.** At t = 0, h_I above the grain is already
  3.8 × 10⁻⁴ d below the mean, a footprint of the initial set-up. Ice partly
  grows back there during the first t* ≈ 1.
- **A lasting effect.** From t* = 1 to 8.3, the ice above the release point
  melts at about **53%** of the box-mean rate (1.36 against
  2.57 × 10⁻³ d).

D3 in 0c must therefore define its baseline (t = 0 or t* = 1) explicitly,
and check whether the local melt suppression is physical, through the
near-ice planes, before any interpretation.

## 6. Figures (quality checks only, PNG; not JFM style)

- `figures/qa_ice_map.png`: −δh_I (extra ice loss, grain − control mean)
  at t* = 8.3, 24/d and 32/d; + marks the grain's (x, z).
  Data: `figdata/qa_ice_map.npz`. Script: `scripts/check_maps.py`.
- `figures/qa_crop.png`: meltwater tracer c and salinity S on the crop's
  mid-plane at t* = 4.0, with the grain outline (C_S = 0.5), 24/d against
  32/d. Data: `figdata/qa_crop.npz`. Script: `scripts/qa_crop.py`.

## 7. Limits and caveats

- **Single copy.** The raw cut pair has one copy, on project, until 0d copies
  it to Granite.
- **Crop resolution.** The crop is every 0.2 (42 frames). The planes and
  maps are every 0.1. A finer crop needs a re-reduction from raw, cheap now
  (minutes).
- **Grid convention.** Planes and crops use cell indices, with no
  interpolation. u, v and w are stored on their staggered faces, as the
  solver writes them.
- **Verification sample.** C3 samples 3 outputs per run. The other outputs
  share the same code path, and every file is checksummed.
- **Scratch to tidy.** `work/test_n24`, `work/test_strip24` and
  `work/check_publication` (≈ 0.2 GB) are test outputs, not raw data. They
  are proposed for deletion below.

## 8. Decision and consequences

The reduced products are faithful. Analysis can rely on them alone.
- **0c** builds `jfm_lib` on `registry.find()` + the reduced products.
  `check_publication.py` already shows that the publication pipeline runs on
  them unchanged.
- **1a** restarts from `reduced/R0_n24_21795499/Resume_83.h5` (or the raw
  copy).
- **0d** (Granite now approved, waiting for NCSA's set-up and your Globus
  login) archives `0b_reduction/raw/` first. Under the user's rule, raw data is
  only deleted after the user approves it.
- **Cost.** A reduction costs ~1–3 SU per run, negligible against the
  simulations.
