# Sub-step 1a: persistence of the melt enhancement (R1)

**Plan:** `PLAN.md` §7 step 1, §4.0 (R1). **Inputs:** 0b (raw + reduced
cut24), 0c (D1–D9, D3 core/ring). **State:** done, accepted
2026-12-09; see State at the end. Runs are submitted in the joint Step-1 batch
([../README.md](../README.md)).

## Goal

After the grain lands (t* ≈ 10), does the excess ice loss saturate, decay
or keep growing? Does the 0c core/ring footprint (suppressed core r < 1.6 d,
weak outer ring) persist? On what timescale does the water column
restratify?

## Runs

| Case | Change from the reference deck | Grid | Nodes × wall | SU est. | Raw GB | Control |
|---|---|---|---|---|---|---|
| `R1gate_n24` | resume of cut24 from output 82 (t* = 8.2) to t* = 8.3 | 192×528×192 | 5 × 1 h | ≈ 30 | 7 | — (compared with archived `Data_83`) |
| ~~`R1_n24` as a resume~~ → `R1_n24` | **from t = 0** to t* = 30, output every 0.25 (the restart gate failed; user's choice 2026-12-07) | 192×528×192 | 5 × 20 h | 8.3k | ≈ 800 | `R1_n24_ctrl` |
| `R1_n24_ctrl` | fresh strip to t* = 30 (strips write every 2.0); identical to `R0_n24_ctrl` otherwise. Also the control of `R5_n24` (1b) | 4×528×4 | shared, 8 ranks × 4 h | ≈ 20 | < 1 | — |

`python tools/jfm_case.py --case R1_n24 --t-end 30 --output-dt 0.25` (the reference deck; only time_max and the output interval differ).
The control is rerun from t = 0 rather than resumed: it costs a few SU and
avoids a second restart path.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Health | `jfm_health.py` PASS on R1 and its control. A dt drop at landing is reported, not a failure |
| C2 | Restart gate | `R1gate_n24` `Data_83.h5` bit-identical to the archived cut24 `Data_83.h5` (every field), and its `mobile.dat` row at t* = 8.3 too. If it is not bit-identical but ≤ 1e-10 relative, report it and ask the user. Otherwise R1 is not submitted |
| C3 (amended 2026-12-07) | Reproduction | Since R1 runs from t = 0: `mobile.dat` and `ecco_profiles.csv` (rows on common steps) bit-identical to cut24 up to t* = 8.3 |
| C4 | Control | `R1_n24_ctrl` reproduces `R0_n24_ctrl` `ice_volume` bit for bit up to t* = 8.3 |
| C5 | Landing | The grain stops on the bottom wall with a gap ≥ 0 and no solver failure; its rest position is reported |
| O1 | Outcome (classified, not passed or failed) | Over 25 ≤ t* ≤ 30, the excess-loss rate dΔV_I/dt is compared with its value at t* = 8.3: **saturating** if < 10%, **decaying** if ΔV_I falls by more than the 24/32 difference (2.1%), **growing** otherwise |
| O2 | Restratification timescale | e-folding time of the D6 mean S/T anomaly integral after landing |

## Analysis and deliverables

- **Figures:** R-a (D2 over 0–30 with the grain's depth on a twin axis) →
  Fig. 6 long panel. R-d (D6 profiles at t* = 8, 15, 30, cumulative D7) →
  Fig. 10 part. D3 footprint map at t* = 15 and 30, with core/ring radii.
- **Ledger keys:** `R1.excess_ice_loss.t{10,15,20,30}`,
  `R1.enhancement_pct.t30`, `R1.late_rate_ratio`, `R1.class`,
  `R1.footprint.core_pct.t30`, `R1.footprint.ring_pct.t30`,
  `R1.restrat_timescale`, `R1.landing.gap_d`, `R1.landing.t`, `1a.su_used`.
- REPORT.md follows the template.

## Resources

| SU (estimate / cap) | Scratch peak | Scratch (reduced) | Granite |
|---|---|---|---|
| 8.4k / 10k | ≈ 0.8 TB | ≈ 8 GB (crop every 0.5 after landing) | ≈ 0.6 TB |

## State

- 2026-12-07: plan written; waiting for approval.
- 2026-12-07: plan approved, with the joint Step-1 batch. Gate `R1gate_n24` = job 22598690 and `R1_n24_ctrl` = job 22598698 submitted. **Next:** gate check (C2) → submit `R1_n24`.
- 2026-12-07 18:30: gate 22598690 ran (3 min). **C2 FAIL: not bit-identical.** The very first
  step after the resume already differs (mobile y at 1e-12). At t* = 8.31 (22 steps): u, v, w, p ≈ 1e-8
  relative; salt/tracer pointwise max 2e-5 / 7e-5 relative; profile integrals ≤ 4e-7; ice_volume
  3e-13. `Resume_*.h5` holds only the CH/VOF state; u, p, scalars come from `Data_82`, so some
  time-level history (scalar/momentum RHS, melt_src_old…) is not restored. Results in
  `results/check_restart_gate.json`. R1 NOT submitted; asking the user (rerun from t = 0,
  or accept the resume with a documented deviation).
  `R1_n24_ctrl` 22598698 done: C4 PASS (ice_volume bit-identical to `R0_n24_ctrl` up to 8.3; 89,760 rows).
- 2026-12-07: the user chose to run R1 from t = 0 (no restart). `R1_n24` = job 22601212 (5 × 20 h, ≈ 8.3k SU).
  C2 stays recorded as FAIL (an unresolved restart deficiency of build_jfm_v6, noted for later continuations).
  **Next:** first-hour health; at completion, C3 (bit-identical to cut24 up to 8.3), then reduce.
- 2026-12-08: R1_n24 22601212 done (11.5 h, 7357 SU), health PASS. Reductions held (their `--verify` needs the
  Granite sha256). **Deviation (user, 2026-12-08): 1a analyses the RAW runs instead of waiting for REDUCED_OK.**
  `jfm_lib.io.Run` gained an opt-in raw fallback (`JFM_ALLOW_RAW=1`; reduced products still preferred; 0c
  regression C1 61/61 bit-identical, C2 0 raw opened) and `Run.scales` now reads the campaign `case.json` schema
  (it only knew the P1b one). The ice maps come from `tools/jfm_icemap_raw.py` (jfm_reduce's own `ice()`), cached in
  scratch `1a_persistence/work/R1_n24_22601212/ice_thickness.h5` (job 22614118). Scripts: `scripts/_setup.py`,
  `fig06_excess_ice_R1.py`, `fig10_strat_R1.py`, `fig02_footprint_R1.py`, `build_ledger.py`.
  **Next:** footprint figure once the ice map exists → ledger → REPORT.md → user review.
- 2026-12-08: the queued ice-map job was cancelled; the map was built on the login node (29 s, 1 core).
  Footprint, ledger (25 keys, `ledger.py --check` 0 problems) and REPORT.md drafted. C3, C4, C5 PASS;
  O1 growing (late-rate ratio 0.63); O2 not determined within t* = 30. **Next:** user review → commit and push.
- 2026-12-08: videos `video/1a_R1_persistence_{2D,3D}.mp4` (+ JSON sidecars) from `scripts/make_videos_1a.py`
  (login node; 2D from the reduced midplanes + ice map, 3D from raw Data_N every second cell). The 3D render needs
  pyvista 0.49 / vtk 9.7.1: `PYTHONPATH=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/viz_full_domain_20261118/deps
  VTK_DEFAULT_OPENGL_WINDOW=vtkEGLRenderWindow` (scratch, purgeable: reinstall with `pip install --target`).
- 2026-12-09: **accepted by the user.** Conclusions in [../README.md](../README.md) (Step-1 conclusions); article §4 / App. B drafted from the ledger; raw runs archived to Granite (see the step README).
