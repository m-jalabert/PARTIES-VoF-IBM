# Sub-step 0a: case builder, frozen build, submission and health tools

**Plan:** `JFM_campaign/PLAN.md` §7 (step 0) and
§6.2–6.4. **Inputs:** the archived cut24 run (`run_cut24_21795499`) and
`build_v6`. **State:** **done** (report accepted 2026-12-07).

## Goal

Build the shared tools every later sub-step relies on, and prove that they
reproduce the reference run exactly. No science and no new physics.

## Work

1. **Frozen build `build_jfm_v6`.** Copy `P1b_shelf/build_v6` (binary
   `ea6dd098…5e6b`, identical to cut24's) to
   `/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/builds/build_jfm_v6/`, with
   a source tarball, `Boundary.scenario.h`, `make.def.generic` and a
   `SHA256SUMS` file. No recompilation.
2. **`tools/jfm_case.py`, the case builder.**
   - Base template = cut24's archived `parties.inp`, `p_mobile.inp`,
     `p_fixed.inp`, `stop.inp`, `Boundary.scenario.h` and `case.json`. The
     deck descends from edited snapshots, so `prepare.py`'s output is not
     the authority.
   - A physics module ported from `prepare.py` and parametrised: the
     three-equation state, the EOS refit, the liquidus, ℓ_T, ℓ_S and s_i,
     the scaling (Re, Pe_T, Pe_S, St, G*, ρ_s), the grain position from the
     gap, the box and grid from L, H and n/d, and T_END from the D16 rule.
   - Writes only the keys that depend on the physics. Every other key is
     copied from the base.
   - Flags: `--d --gap --L --H --n-per-d --sc --ct-m --ustar --t-end
     --output-dt --cn-from` (the last for R3). Several grains come in step 8,
     out of scope here.
   - Also writes the matched strip control (4×4 cells, buoyancy off, as for
     strip24c) and a `case.json` holding every nondimensional group of plan
     §2 (Ga, Re_p, w_s, δ_S/d, δ_T/d, Pe_S, Ri_L, St, the cost estimate).
3. **`tools/jfm_submit.py` and `tools/job_template.sh`.**
   - The template is cut24's job script, generalised: job-id-unique run
     directory under `/anvil/scratch/x-mjalabert/JFM_campaign/steps/<id>_<slug>/runs/`,
     plain `mkdir` with no `rm -rf`, the `flock` guard, the stop-file
     watchdog, `run.sha256`.
   - `jfm_submit.py` stages, submits and appends a row to the sub-step's
     `runs.csv`. It refuses to start a case again until the earlier run of
     that case is reduced, unless given `--force-new "<reason>"`.
4. **`tools/jfm_health.py`** (the D9 checks), from `ecco_profiles.csv`,
   `mobile.dat`, `run.log` and `sacct`:
   - finite fields;
   - liquid tracer ≥ −10⁻⁶;
   - salt drift;
   - closed-cell content;
   - dt history;
   - bulk-ice speed;
   - SU used.

   It prints PASS/WARN/FAIL with the numbers.
5. **`tools/registry.py`** (merged read-only view of all `runs.csv`) and
   **`tools/templates/`** (`SUBSTEP_README.md`, `REPORT.md`).
6. **Smoke run `R0smoke_n24`:** the default case to t* = 0.5, submitted with
   `jfm_submit.py` on the same 640 ranks as cut24, so that bit-identity can be
   tested.

## Resources

| Item | Estimate |
|---|---|
| Smoke run | 5 nodes (`wholenode`), 640 ranks, ≈ 13 min of run time, 40 min wall cap: **≈ 140 SU, cap 430 SU** |
| Scratch | ≈ 33 GB (5 Data + 5 Resume files) |
| Project | build copy ≈ 50 MB |

**Smoke runs are validation runs, not campaign runs.** They are neither
reduced nor archived, and are deleted after the report with the user's
confirmation.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Deck regression | `jfm_case.py` with default arguments reproduces cut24's `parties.inp`, `p_mobile.inp` and `p_fixed.inp` **key for key**. Allowed to differ: `time_max` and comment lines. Every recomputed physics key equals the base value to ≤ 10⁻¹² relative |
| C2 | Build | The `build_jfm_v6/parties` sha256 = `ea6dd0980620d7686e44375c4df00f29d5ca960d5eaed51236ee0c523b2e5e6b` |
| C3 | Smoke run bit-identical | Every dataset of `Data_1…5.h5` and `Particle_1…5.h5` is identical to cut24's (`h5diff` exit 0). The `mobile.dat` and `ecco_profiles.csv` rows up to t* = 0.5 are identical |
| C4 | Health tool | `jfm_health.py` gives PASS on the smoke run, cut24 and cut32, and reports the known cut-pair numbers (closed cells ≤ 2.5 × 10⁻¹¹ gv; no negative liquid tracer) |
| C5 | Job safety | The rendered job script has no `rm -rf` and a unique run directory. A second start in the same directory is refused (lock) |
| C6 | Parametrisation sanity | Decks for H075, C12, D030, FU100 and S140 generate without error. Their `case.json` values of Ga, Re_p, w_s/U_ref, δ_S/d and Ri_L match plan §2 within 1%, and only the expected keys differ from the base |

If C3 fails only at the last output, because of `time_max` clipping, the
report says so. The pass then rests on `Data_1…4` plus a second smoke run
that ends at t* = 0.55.

## Deliverables

- `tools/`: the tools above.
- `steps/0_infrastructure/0a_case_builder/`: this README, `REPORT.md`, `runs.csv`,
  `inputs/` (the smoke deck), `scripts/` (the regression and C6 checks),
  `ledger.json` (build sha256, the measured cost of the smoke run per
  M cells per t*).
- No figures: this is an infrastructure sub-step.

**Commits:** P3 (README + `tools/` + smoke inputs), P8 (REPORT, ledger,
runs.csv, the check scripts).

## State

- 2026-12-06: plan written and approved by the user.
- 2026-12-06: **C2 PASS.** `build_jfm_v6` was copied to project space;
  `parties` sha256 = `ea6dd098…5e6b`.
- 2026-12-06: **C1 PASS** (`scripts/check_decks.py`). The default deck is
  key-for-key text-identical to cut24's, recomputed physics included. The
  strip deck equals strip24c's. `p_mobile`, `p_fixed`, `stop` and
  `Boundary.scenario.h` are byte-identical. **C6 PASS**: H075, C12, D030,
  FU100 and S140 are within 0.5% of plan §2, and only the expected keys
  change.
- 2026-12-06: **C5 PASS** (dry run on the login node). A second start with
  the same job id is refused by `mkdir`; `flock` refuses a concurrent start;
  no `rm -rf`.
- 2026-12-06 21:24 UTC: smoke run `R0smoke_n24` submitted as **22581243**
  (wholenode, 5 nodes, 640 ranks, 1 h wall). The cap is 640 SU rather than
  the planned 430: the watchdog stops a run 20 min before the wall limit, so
  a 40 min limit could have cut it short. Expected use ≈ 140 SU.
- **Next:** finish `jfm_health.py`, `registry.py` and the templates. When
  22581243 ends: C3 (`h5diff` against cut24), C4 (health on the smoke run,
  cut24 and cut32), then REPORT.md.
- 2026-12-07: smoke run 22581243 COMPLETED (16 min, 171 SU). **C3 PASS**:
  every Data/Particle file from t* = 0 to 0.5 is bit-identical to cut24, and
  so are `mobile.dat` and the profiles. **C4 PASS**: smoke run, cut24, cut32
  and strip24c. All six criteria pass. REPORT.md and ledger.json written.
- **Next:** the user reviews REPORT.md. Then: commit (P8), status `done`,
  delete the smoke run's scratch directory (with confirmation). Next
  sub-step: 0b.
- 2026-12-07: report **accepted** by the user. Smoke run scratch deleted (user OK).
  Campaign tree reorganised (see the note in REPORT.md); C1/C6 re-run: PASS.
