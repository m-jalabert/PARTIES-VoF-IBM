# Sub-step 0a: case builder, frozen build, submission and health tools — report

**Date:** 2026-12-07. **Status:** review (awaiting the user).
**Commits:** `22879ef7`, `eea38b93`, `78f759a9`, `a5e85da8`, + this report.

## 1. Goal

Build the shared tools every later sub-step relies on, and prove that they
reproduce the reference run (cut24) exactly. Infrastructure only: no
science, no new physics, no figures.

## 2. Runs

| Case | Job | Grid | SU used | Wall | Health | Reduced | Archived |
|---|---|---|---|---|---|---|---|
| `R0smoke_n24` (cut24 physics, t* = 0.5) | 22581243 | 192×528×192, 640 ranks | 171 | 16 min | PASS | no (validation run) | no (validation run) |

Its raw output (38 GB) is at
`/anvil/scratch/x-mjalabert/JFM_campaign/R/R0smoke_n24_22581243`; it will
be deleted after the user confirms.

## 3. What was built

| Tool | Location | Role |
|---|---|---|
| Frozen build | `/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/build_jfm_v6/` | cut24's binary, Makefile, `make.def.generic`, `Boundary.scenario.h`, source tarball, `SHA256SUMS` |
| Base deck | `common/base_cut24/` | cut24's archived `parties.inp`, `p_mobile.inp`, `p_fixed.inp`, `stop.inp`, `Boundary.scenario.h`, `case.json`, strip24c's deck; sha256 equal to the run's own `run.sha256` |
| `jfm_case.py` | `common/` | Case builder. It recomputes only the keys that depend on the physics, the geometry, the resolution or the run length; every other key is copied from the base. The physics is `prepare.py`'s, parametrised. It writes a `case.json` with every nondimensional group, the cost and storage estimates, and the matched strip control |
| `jfm_submit.py` + `job_template.sh` | `common/` | Stage → sbatch → a `runs.csv` row. Job-id-unique run directories, no deletion, `flock`, stop-file watchdog. It refuses to start an unreduced case again without `--force-new` |
| `jfm_health.py` | `common/` | Checks H1–H11 (plan D9) from the profiles, `mobile.dat`, `dthistory.dat`, `run.log`, `sacct`, and the closed-cell content (cut-cell geometry compiled from the frozen source) |
| `registry.py` | `common/` | Read-only merged view of every `runs.csv`, with live Slurm state |
| Templates | `common/templates/` | `SUBSTEP_README.md`, `REPORT.md` |
| Checks | `steps/0a_case_builder/scripts/` | `check_decks.py` (C1, C6), `check_smoke.py` (C3) |

## 4. Declared criteria

| # | Criterion | Requirement | Result | Verdict |
|---|---|---|---|---|
| C1 | Deck regression | Default arguments reproduce cut24 key for key (except `time_max` and comments); physics ≤ 10⁻¹² relative | **Every key text-identical**, including the recomputed EOS, three-equation state, liquidus and Péclet numbers (0 keys merely "numerically equal"). Strip deck = strip24c. `p_mobile`, `p_fixed`, `stop`, `Boundary.scenario.h` byte-identical | **PASS** |
| C2 | Build | sha256 = `ea6dd098…5e6b` | Equal; also equal to the archived cut24 run's binary | **PASS** |
| C3 | Smoke bit-identity | `h5diff` exit 0 on `Data_1…5`, `Particle_1…5`; `mobile.dat` and profile rows identical to t* = 0.5 | `Data_0…5` and `Particle_0…5` all identical (12 files, same dataset names). 131/131 `mobile.dat` rows and 7,392/7,392 profile rows identical. No `time_max` clipping effect | **PASS** |
| C4 | Health tool | PASS on the smoke run, cut24, cut32; known cut-pair numbers reported | PASS on all three and on strip24c (table below) | **PASS** |
| C5 | Job safety | No `rm -rf`; unique directory; a second start refused | Dry run on the login node: a second start with the same job id fails at `mkdir`; `flock` refuses a concurrent start; the rendered script contains no `rm -rf` | **PASS** |
| C6 | Parametrisation sanity | H075, C12, D030, FU100, S140 generate; groups within 1% of plan §2; only the expected keys change | Largest deviation 0.49% (Ri_L of D030; the plan table is rounded to 3 figures). No unexpected key changed | **PASS** |

## 5. Results

**Health of the reference runs** (`results/health_*.json`):

| Check | cut24 | cut32 | Smoke run | Threshold (FAIL) |
|---|---|---|---|---|
| Liquid tracer min | −5.1 × 10⁻⁸ | −7.2 × 10⁻⁸ | −2.5 × 10⁻²⁴ | ≥ −10⁻⁶ |
| Salt inventory drift | 2.2 × 10⁻⁷ | 1.2 × 10⁻⁷ | 6.5 × 10⁻⁸ | 10⁻³ (WARN 10⁻⁵) |
| Meltwater budget, fluid tracer gain against ice loss | 1.5 × 10⁻⁵ | 2.6 × 10⁻⁵ | 5.8 × 10⁻⁶ | 10⁻³ |
| Ice-row speed / grain speed | 1.1 × 10⁻⁵ | 4.4 × 10⁻⁶ | 3.5 × 10⁻⁶ | 10⁻² |
| Cut-cell projection, max residual | 1.0 × 10⁻¹⁰ | 1.0 × 10⁻¹⁰ | 1.0 × 10⁻¹⁰ | 10⁻⁹ |
| Closed-cell tracer (last output, grain volumes) | 9.6 × 10⁻¹⁶ | 1.1 × 10⁻¹⁵ | 2.0 × 10⁻¹¹ | 10⁻⁹ |
| Grain depth at the end | 16.3 d | 16.2 d | 1.35 d | — |
| SU used | 2,294 | 10,670 | 171 | — |

**Cost.** The smoke run used 171 SU for t* = 0.5. That is 17.6 SU per
million cells per unit time, against the production basis of 14.2: a short
run pays start-up and six full outputs.

**Ledger** (`ledger.json`):
- the build hash;
- the smoke run's cost, and the cost basis (14.2 SU/(Mcell·t*));
- the cut24/cut32 health numbers above.

## 6. Figures

None: infrastructure sub-step.

## 7. Limits and caveats

- **Health thresholds.** They are physical tolerances, written before the
  checks were run. The cut-pair values given for scale were measured during
  this sub-step.
- **Closed-cell check (H10).** By default it reads only the **last** output.
  `--closed all` scans every output and takes about a minute per file at
  24/d.
- **Reproducibility scope.** Bit-identity holds at **640 ranks**. Another
  rank count may change floating-point summation order: results then agree
  to round-off but not bit for bit.
- **End-time estimate.** The D16 rule (with its 10% margin) predicts
  t* = 9.14 for the reference case, against 8.3 measured. The margin is
  intended, and the analysis truncates at D16.
- **Git.** `PARTIES/.gitignore` ignores `*.inp`. Decks must be staged with
  `git add -f`; this is now in the memory card.
- **Several grains.** `jfm_case.py` does not handle them yet (step 8).

## 8. Decision and consequences

The tools are ready.
- **0b** can reduce cut24 and cut32 with confidence that new runs share their
  build and deck conventions exactly.
- Every later sub-step builds decks with `jfm_case.py`, submits with
  `jfm_submit.py` and checks with `jfm_health.py`.
- **Proposed:** delete the smoke run's scratch directory (38 GB) once the
  user accepts this report.
