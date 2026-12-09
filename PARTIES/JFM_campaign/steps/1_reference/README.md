# Step 1: reference and mechanism (group R)

**Plan:** `PLAN.md` §7 step 1, §4.0. **Inputs:** 0a (tools), 0b (reduced cut
pair), 0c (jfm_lib, D1–D9). **State:** P4, the whole batch is submitted (2026-12-07); R1 runs from t = 0.

The three sub-steps share **one submission batch** (approved by the user on
2026-12-07, together with the nested `steps/<N>_<slug>/` layout). Their analyses then run in turn, one conversation each:
1a → 1b → 1c. Each sub-step keeps its own `README.md`, `runs.csv`,
`ledger.json` and `REPORT.md`.

| Sub-step | Runs | SU (est.) | Raw on scratch |
|---|---|---|---|
| [1a persistence](1a_persistence/README.md) | gate `R1gate_n24` (FAIL), `R1_n24` (from t = 0 to t* = 30), `R1_n24_ctrl` | 8.4k | ≈ 0.8 TB |
| [1b mechanism twins](1b_mechanism_twins/README.md) | `R4_n24` + ctrl (melting off), `R5_n24` (passive scalars; control = `R1_n24_ctrl`) | 5.1k | ≈ 1.2 TB |
| [1c credibility](1c_credibility/README.md) | `R2_n24` (half dt), `R3_n32` (32/d, 24/d Cn), `R6_n24` (H = 30 d), + ctrls | 20.5k | ≈ 2.9 TB |
| **Total** | 6 runs + 5 strips + 1 gate | **≈ 34k** (cap 40k) | **≈ 4.9 TB** |

The estimates are the builder's own (`case.json`). New runs end at the D16
rule, t_end = 9.14 (predicted D16 time + 10%), not 8.3 as cut24 did; the
analysis truncates at D16. That adds ≈ 10% to the plan's 29k.
`R5_n24` needs no strip of its own: the strips already run without buoyancy, so its
strip deck equals the reference strip (checked by diff), and `R1_n24_ctrl`
(the same deck, run to t* = 30) serves both.

## Shared tool changes (approved with this plan; PLAN §6.3 "tools change only…")

| Tool | Change |
|---|---|
| `jfm_case.py` | new flags `--stefan-off` (stefan = 0), `--passive` (eos_betaT = eos_betaS = 0), `--cfl`, `--resume-from <run dir> --resume-index N` (resume = 1, keeps the source deck's physics, sets time_max and the output interval) |
| `jfm_submit.py`, `job_template.sh` | resume staging: the job copies `Resume_N.h5 → Resume.h5`, `Data_N.h5`, `Particle_N.h5` from the source run into the new run folder (read-only on the source) |
| `registry.py`, `jfm_submit.py`, `ledger.py` | nested layout `steps/<N>_<slug>/<id>_<slug>/` (see below) |

No solver change: the build stays `build_jfm_v6`, so no new bit-identity
regression is needed. `steps/0a…/scripts/check_decks.py` is rerun to show the
default decks still reproduce cut24 exactly.

## Batch order

1. Tools + `check_decks.py` regression.
2. Build all decks; `R1gate_n24` (wholenode, 5 nodes, ≈ 40 SU) first.
3. When the gate passes: submit the 6 production runs + 7 strips together (wholenode, 5 nodes, 640 ranks like cut24).
   R4, R5, R2, R3 and R6 do not depend on the gate and may go with it.
4. First-hour `jfm_health.py` on every run; cancel and report on any FAIL.
5. Reduce every run as it ends (≤ 7 d), whichever sub-step is being analysed.

## Submitted (2026-12-07)

| Case | Job | Sub-step | Partition × wall |
|---|---|---|---|
| `R1gate_n24` | 22598690 | 1a | wholenode 5 × 1 h |
| `R1_n24_ctrl` | 22598698 | 1a | shared 8 ranks × 4 h |
| `R4_n24`, `R4_n24_ctrl` | 22598693, 22598699 | 1b | 5 × 7 h; shared |
| `R5_n24` | 22598694 | 1b | 5 × 7 h |
| `R2_n24`, `R2_n24_ctrl` | 22598695, 22598700 | 1c | 5 × 12 h; shared |
| `R3_n32`, `R3_n32_ctrl` | 22598696, 22598701 | 1c | 5 × 23.5 h; shared |
| `R6_n24`, `R6_n24_ctrl` | 22598697, 22598703 | 1c | 5 × 9 h; shared |
| `R1_n24` | 22601212 | 1a | from t = 0 (the gate failed; user's choice): 5 × 20 h, ≈ 8.3k SU |

## Next actions

1. ~~Gate~~ done: C2 FAIL (not bit-identical); R1 runs from t = 0 instead (job 22601212).
2. First-hour `jfm_health.py` on every production run; any FAIL → cancel and report.
3. Each run ending → `jfm_reduce.py` within 7 days, whichever sub-step is being analysed.
4. All of a sub-step's runs reduced → that sub-step's analysis conversation (1a, then 1b, then 1c).

## Storage (updated 2026-12-08)

Granite is live (0d done). **Project space is not used for JFM any more** (user, 2026-12-08). The reductions
were resubmitted on 2026-12-08 with their output on scratch, `<sub-step>/reduced/<case>_<jobid>/`.
The first submission targeted project; it was cancelled and its partial strip products (315 MB) removed.
Raw and reduced products both go to Granite with `tools/jfm_archive.py` (≤ 14 d); the scratch purge
(30 d after last access) then only touches copies.

## Reductions (2026-12-08)

The queued jobs 22613044–22613054 were cancelled (user: one CPU is enough; no queue). All six grain runs
were reduced on the login node, one core, in sequence, 21:00–21:27 UTC (26 min in all; R3_n32 11 min),
into `<sub-step>/reduced/<case>_<jobid>/` on scratch; logs `<sub-step>/logs/red_<case>_<jobid>_login.out`.
The strip controls were reduced earlier.

**No `REDUCED_OK` yet, by design.** `jfm_reduce.py --verify` passes its exact-equality check on every run
(0.66–1.56 G values each, no mismatch); its only failure is `raw source without archived sha256`, so it
needs the Granite archive (`tools/jfm_archive.py`) first. After archiving, rerun only
`python tools/jfm_reduce.py --verify RUN_DIR OUT_DIR` (seconds). Until then the analyses read raw
(`JFM_ALLOW_RAW=1`, see 1a). Check: the reduced R1 `ice_thickness.h5` equals 1a's raw cache bit for bit.
