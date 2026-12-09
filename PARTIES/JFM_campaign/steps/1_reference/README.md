# Step 1: reference and mechanism (group R)

**Plan:** `PLAN.md` §7 step 1, §4.0. **Inputs:** 0a (tools), 0b (reduced cut
pair), 0c (jfm_lib, D1–D9). **State:** **done** — 1a, 1b, 1c accepted by the user on 2026-12-09; conclusions below.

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

## Conclusions of Step 1 (accepted 2026-12-09)

Total **34.8k SU** (1a 7.4k, 1b 5.0k, 1c 22.5k; plan 29k, batch estimate 34k). Numbers below come
from the sub-step ledgers; details in each REPORT.

1. **Q2, melt enhancement: robust and persistent (1a).** The grain raises the ice loss by
   ≈ 1.8 % over the control at D16, and the enhancement stays nearly flat (peak 1.96 % at
   t* ≈ 17, 1.85 % at t* = 30) after the grain lands at t* ≈ 11: the excess loss keeps growing
   (late rate 0.63 × the rate at D16). The footprint is a suppressed core (r < 1.6 d, −53 % at D16)
   plus a weak ring (+4 %); the core fills in with time (−28 % at t* = 30). The net value therefore
   depends on the averaging area: groups C and H must report core and ring separately.
2. **The two mechanisms are independent (1b).**
   - Drag-down (Q1) needs no melting: R4 (stefan = 0) equals R0 to 1e-6. The grain drags the
     pre-existing layer.
   - Scalar buoyancy limits it: passive scalars (R5) give +8–21 % drag-down; the grain is 1.6 %
     faster.
   - The melt enhancement is a heat-flux effect: without melting the grain still raises the heat
     conducted into the ice by 1.9 % (R0 ice-loss enhancement 1.8 %).
   - Q1 and Q2 stay co-equal headlines; group order unchanged (R > H > C > D > S > F > M); group F
     (layer thickness) gains weight.
3. **Numerical credibility, with measured errors (1c).**
   - Bottom wall immaterial (R6 = R0 to 1e-3 % down to 12 d; ≤ 0.02 % at D16): H = 22 d stays.
   - Timestep (R2, dt/2): settling −1.3 %, drag-down +3.5…+8.6 %, ice loss +4.1 %.
   - Grid at fixed dt (R3 − R2): settling +1.2 %, drag-down −2.8…−6.5 %, ice loss −2.3 %.
     The two errors cancel in the 24/32 pair (all 32/d decks run at dt = 0.0025), so the 0c
     screens understated each error alone.
   - Band width (R3 vs R0 n32): ΔV_I 3.5 %, the rest ≤ 2.6 %.
   - **Decision (user, 2026-12-09): keep dt = 0.005** for later groups and quote the timestep and
     grid differences as the numerical uncertainty (App. B). dt/2 everywhere (≈ 2.2 × SU per 24/d
     run, ≈ 250–300k for steps 2–8) is not affordable and would not converge the result.
4. **Consequences for later steps.** Compare runs at the same dt and grid (ratios); report the
   footprint core and ring; drag-down numbers carry ±4–9 %, melt numbers a few per cent. If a
   referee asks for the order of the dt error: one 24/d run at dt/4 to 8 d (≈ 5k SU).
5. **Article.** §4 (reference case) and Appendix B (credibility) drafted from the ledgers
   (2026-12-09); `check_numbers`: 0 numerals outside the ledger.

## Archive (2026-12-09)

All Step-1 production runs and strips are copied in full to Granite with `tools/jfm_archive.py`
(`plan --before-reduced-ok`, then `submit`, `verify --recall`); `ARCHIVED_OK` then lets
`jfm_reduce.py --verify` write `REDUCED_OK`. Tool change (user's request to archive): `jfm_archive.py
plan` gained `--before-reduced-ok` (needs the reduced MANIFEST), and `jfm_reduce.py --verify` accepts
the archive SHA256SUMS once `ARCHIVED_OK` exists — the two markers had waited on each other.
`R1gate_n24` (failed restart gate, a validation run) is not archived and may be deleted with the user's OK.

