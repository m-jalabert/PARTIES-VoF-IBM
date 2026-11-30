# Simulation health and dependency recovery — 2026-10-02

Checked 2026-10-02 13:30 PDT. Live scheduler/accounting, recent output, complete mass/grain logs,
latest completed HDF5 fields, and region logs were inspected. Rates below use a
63-second observation and are estimates, not completion guarantees.

## Running simulations

All six original running jobs are advancing. Error logs are empty, recent
pressure/velocity/CH solves converge, mass/grain histories and latest checked
fields are finite. Production grains are still held (t < 2): this does not yet
validate collapse dynamics after release.

| Job | Case | Simulation time / target | Seconds/step | Estimated remaining runtime |
|---|---|---|---|---|
| 502187 | th020_C1B | 1.529 / 5 | 0.33 | 6.4 h |
| 502210 | PA_th075 | 0.382 / 12 | 1.47 | 95.1 h |
| 502211 | PA_dry | 0.448 / 12 | 1.29 | 83.0 h |
| 499978 | r010_Pe120 | 13.978 / 20 | 0.32 | 10.5 h |
| 499977 | V5_column20_th060 | 1.309 / 2 | 1.86 | 7.1 h |
| 502209 | PA_th040 | 0.294 / 12 | 1.58 | 103.0 h |

Walltime: the production, hold and square-pore jobs have sufficient allowance
at these rates. Pocket job 499978 has only about 10.75 h of allocation remaining
versus 10.54 h estimated work: roughly 13 minutes of margin, so it risks timeout
if it slows. Its latest checkpoint is t=13.5. No running job was cancelled or
restarted during this recovery.

Region checks (snapshots near t=1.51 square, 0.375 PA75, 13.955 pocket,
1.305 V5-60, 0.285 PA40; only closed regions with at least 20 cells count as
constrained):

- Pocket: gas area/target differs by 0.00012%; contour area is unchanged.
- V5 θ=60°: constrained gas differs by 0.00015%; constrained liquid and its
  total targets are conserved. The C_L≥0.5 area is about 4.85% below its initial
  value at t≈1.30, consistent with the previously observed contact-channel loss.
- PA θ=75°: constrained gas differs by 0.00056%; constrained liquid targets
  and areas are conserved.
- PA θ=40°: summed constrained gas is 0.174% below target (worst pore 0.266%);
  constrained liquid matches its current targets, whose sum is 0.119% below
  the initial sum.
- Square θ=20°: gas is 0.225% below target. Constrained liquid matches its
  current targets, but their sum has grown 1.20%; liquid fragmentation remains
  a caveat. The liquid contour area was about 3.2% above initial at t≈1.488.
- Dry production has zero liquid, stationary held grains and negligible overlap.

**Numerical caveat shared by the running jobs:** constant dt=5e-5 exceeds the
code's capillary timestep criterion, 2.58795e-5 at CFL=0.25. The warning is
repeated, including in the dry run because the bound is unconditional when
surface tension is compiled in (`PARTIES/src/Dtime.c`). No blow-up was observed,
but operational progress is not proof of timestep convergence. The timestep
was left unchanged to preserve the existing experiment and restart comparison.
The previously reported strong-wetting MCL/clipping exchange remains unresolved.

## Failed restart and repaired queue

The straight test 502204 finished at t=1, and part 1 (502205) finished at t=0.6.
Part 2 (502206) failed after four seconds: `Resume_h5_data` demanded `/VOF/F`
from light `Data_6.h5`. Light output also omits IBM normals, another unconditional
read in the old reader. The full restart file already contains F, CH history
and lagged capillary-force fields; no checkpoint values were synthesized.

Repairs:

1. `PARTIES/src/IO/Resume.c`: diffuse restarts retain F already read from
   `Resume.h5` when light Data lacks it. Missing derived IBM normals are reset;
   diffuse MCL rebuilds them before use. Full-output and PLIC loading paths
   retain their required reads.
2. Clean-built and froze `bin/parties_s3d` with provenance. Its source difference
   from s3c is confined to that reader fix. Only the restarted test and pending
   θ=20°/60° production copies were replaced.
3. Production staging now validates t=2 and copies the matching **Resume,
   Data and Particle** files, plus logs. The old scripts omitted Data entirely.
   `tools/seed_hold_restart.py` and `tools/gen_S4_production.py` contain the fix.
4. The checker now returns a nonzero job exit on comparison failure, requires
   both field outputs at t=1, and gates production through `afterok` instead of
   manually releasing held jobs. Original numerical thresholds are unchanged.
5. θ=20° uses batch, 40 ranks across up to two nodes, excluding node7/8/101,
   with 32 GiB per node instead of the inherited 710000 MiB request. θ=60° stays
   on largemem, 40 ranks, node101 excluded, also with 32 GiB. Observed production
   batch-step RSS was about 4.4–10.1 GiB on the inspected placements.

| Old job | Replacement | State at verification | Prerequisite |
|---|---|---|---|
| 502206 rstB2 (failed) | **503234** | Running, node33; passed t=0.62 | Existing t=0.6 checkpoint |
| 502360 rstCHK | **503237** | Pending: Dependency | 503234 succeeds; comparison must pass |
| 502207 PA_th20 | **503238** | Pending: Dependency | 503237 succeeds |
| 502208 PA_th60 | **503239** | Pending: Dependency | 503237 and V5 job 499977 succeed |

The three obsolete pending jobs were cancelled after all replacements were
submitted successfully. There are no `DependencyNeverSatisfied` or held jobs
left in the user's queue at this check. The full t=1 regression has **not yet
passed**; production continuations correctly remain pending.

Validation: clean compilation succeeded; shell syntax and Python compilation
checks passed. The t=2 θ=20° checkpoint passed staging validation; the incomplete
θ=60° checkpoint was correctly rejected. An incomplete restart comparison
returned failure as intended. Restart 503234 passed the formerly failing
initialization and advanced with finite diagnostics and an empty error log.
At t≈0.625, max grain-position difference from the straight run was 1.25e-7 D,
velocity difference 8.60e-5, and liquid-integral difference 0.120%; these are
interim diagnostics, not a regression pass.

## Other completed/failed work

The S2 moving-disk job **499979 timed out** at 12:13 PDT, with diagnostics through
about t=4.76 of 4.8 and a full checkpoint at t=4.7. Its last gas region was within
0.025% of target. It is no longer running and has not been resubmitted here;
this recovery resubmitted the broken restart/dependency chain requested.

Artifacts: old rstB2 logs/input/script are in
`runs/S4_production/_restart_test/B_restarted/_failed_502206/`.
Previous production and checker scripts were retained with `before_recovery`
suffixes. New IDs are appended to `runs/S4_production/submitted.txt`.

## Outcome of the jobs above (follow-up 2026-10-05 09:30 PDT)

| Job | Case | Outcome |
|---|---|---|
| 502187 | th020_C1B (square pore) | **failed** at t = 3.52: the momentum solves jumped to ~50 iterations, then PCG broke down in one step. The pore was held to 0.2% until then. |
| 502210 | PA_th075 | **failed** at t = 2.875 (Poisson). The convective limit had been below the imposed dt since t = 2.384, after an instability inside a closed pore while the column was pushed apart. |
| 502211 | PA_dry | **failed** at t = 5.914 (Poisson), as two grains closed a sub-cell air gap |
| 499978 | r010_Pe120 (pocket) | timed out at t = 19.83 of 20, as feared above; pocket held to 1.2×10⁻⁶ |
| 499977 | V5_column20_th060 | completed (t = 2) |
| 502209 | PA_th040 | running, t = 7.5 |
| 503234 / 503237 | restart test / checker | completed; comparison **passed** |
| 503238 / 503239 | PA_th020 / PA_th060 | running, t = 8.9 / 8.8 |

Diagnosis, recovery runs (dt = 2.5×10⁻⁵ with Ndt_coll = 20) and the new submissions are in the [S4 report](S4_PRODUCTION_INTERIM_REPORT.md) §3–4. The timestep caveat above turned out to matter: both production failures occurred in runs where grains moved fast, at dt ≈ 2× the code's capillary criterion.
