# Sub-step 0d: the Granite archive tool and the archived cut pair

**Plan:** `JFM_campaign/PLAN.md` §7 (step 0), §6.6–6.8 (storage, Granite).
**Inputs:** 0b (the raw cut pair on project, its reduced products, the
registry rows); the P1b `archive_control/SHA256SUMS` (2026-11-29, one sha256
for every raw file). **State:** P8, accepted 2026-12-08; details in State at the end.

## Goal

Write `tools/jfm_archive.py`, which copies a finished run's raw output in
full to NCSA Granite, verified end to end. Its acceptance test is the cut pair
(4 runs, 1.87 TB), which today exists as a **single copy** on project. When
0d is done, every later run can leave scratch through the same tool.

## Granite facts established on 2026-12-08 (set-up §6.8 steps 1–5 done)

| Item | Value |
|---|---|
| Collection | "NCSA Granite" `a6444820-30dd-4cf0-bb6b-4b2acc0bf62d` (not the "… Test" or "_OLD" ones) |
| Our root | `/nsf/access/bkhy/mjalabert/` (project code `bkhy`, group `granite_nsf_access_bkhy`). PLAN and `registry.py` still say `/granite/nsf/access/<project-code>/`: 0d fixes them |
| Source | "ACCESS Anvil" `c42f0096-2d87-42f9-8e6a-edd08f2e1834`; it sees both `/anvil/projects/…` and `/anvil/scratch/…` |
| CLI | `globus` 3.41 on the login node, logged in as `mjalabert@access-ci.org`; data-access consents for both collections granted |
| Currently on Granite | `test.txt` (5 B, the user's test). 0d leaves it alone |

## What is archived

| Case | Job | Files | Bytes | Files < 100 MB (bytes) | Symlinks |
|---|---|---|---|---|---|
| `R0_n24` | 21795499 | 278 | 556.2 GB | 110 (43 MB) | `Resume.h5 → Resume_83.h5` |
| `R0_n32` | 21795500 | 278 | 1314.3 GB | 110 (96 MB) | same |
| `R0_n24_ctrl` | 21795501 | 41 | 0.054 GB | 41 | `Resume.h5 → Resume_4.h5` |
| `R0_n32_ctrl` | 21795502 | 41 | 0.103 GB | 41 | same |
| **Total** | | **638** | **1.871 TB** | | |

Source: `/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/steps/0_infrastructure/0b_reduction/raw/<case>_<jobid>/`
(read only; never modified by 0d).
Destination: `/nsf/access/bkhy/mjalabert/JFM_campaign/steps/0_infrastructure/0b_reduction/raw/<case>_<jobid>/`
(the same relative address, PLAN §6.1).

## Design: one deviation from PLAN §6.7 (needs your approval)

PLAN §6.7 bundles every run into **tar parts of 100–500 GB**, because of
Granite's file-count limit. The measured file sizes make this unnecessary
and costly:
- **Count:** a 24/d run is 278 files for 556 GB, i.e. ~500 files per TB.
  The limit is 10,000 files per TB (or 25,000). Even the whole 35 TB campaign
  sent file by file stays far below it.
- **Recall:** with tar parts, recalling one `Data_N.h5` (4.6 GB) from tape
  means recalling a 100–500 GB part. File by file, one file is recalled.
- **Staging:** tar parts need a full copy on scratch first (1.9 TB here,
  roughly 0.5 TB per future run) and a second read pass. File by file needs
  no staging at all.

**Proposal (hybrid):**
- every regular file of **≥ 100 MB** (`Data_*.h5`, `Resume_*.h5`, the large
  `Particle`/time-series files) goes to Granite **as it is**;
- all files **< 100 MB** and every symlink go into **one `small.tar`** per
  run, built in scratch `work/` (≤ 0.1 GB per run). Tar keeps the symlinks
  as links; Globus would otherwise follow them and copy 2–11 GB twice;
- next to them: `MANIFEST.json` (every original path, size, mtime, sha256,
  and where it lives: a file or a `small.tar` member) and `SHA256SUMS`.

The average file size per run stays ≥ 100 MB (cut24: 169 objects, ~3.3 GB
on average; a strip is a single tar of 54–103 MB plus 2 text files). The fall-back,
if you prefer the plan as written: tar parts of ~200 GB, same verification.

## Verification: three independent layers

1. **Against the 2026-11-29 reference.** Every large file is sent with
   `--external-checksum <sha256 from archive_control/SHA256SUMS>
   --checksum-algorithm SHA256`, so Globus rejects any source file that
   changed since the original archive. Small files are re-hashed and checked
   against the same list before they enter `small.tar`.
2. **At transfer.** `--verify-checksum` (SHA256 if Granite supports it,
   otherwise Globus' default MD5): Globus re-reads the destination and
   compares. `--sync-level checksum` makes a restart safe.
3. **Recall.** After the task succeeds, three objects are copied **back** from
   Granite to scratch `work/recall/` and sha256-checked against the
   reference: `R0_n32/Data_83.h5` (10.8 GB, the largest file),
   `R0_n24/Resume_41.h5`, and `R0_n24_ctrl/small.tar`, which is
   unpacked and checked member by member. **Caveat:** right after the write,
   these files may still be in Granite's disk cache, so this step proves the
   copy but not tape recall. A **second recall after ≥ 7 days** (one file,
   with its delay recorded) is added to 1a's archive step, so the tape path
   gets tested without holding 0d open.

`ARCHIVED_OK` (JSON: Globus task id, object count, bytes, and the date of
each layer) is written next to `REDUCED_OK` in the project `reduced/` folder,
and only when all three layers pass. Registry rows: status `archived`,
`granite_path`, `globus_task`, `tar_parts` = object count (column kept;
meaning noted), `archived_bytes`.

## `tools/jfm_archive.py` (also used by every later run)

```
jfm_archive.py plan    <case|alias>...   # inventory + MANIFEST/SHA256SUMS + small.tar, no transfer
jfm_archive.py submit  <case|alias>...   # one Globus task per run; records the task id
jfm_archive.py status  [<case>...]       # polls Globus, never blocks
jfm_archive.py verify  <case> [--recall FILE...]   # layers 2–3; writes ARCHIVED_OK
```
- Runs on the login node: the Globus transfer runs on Globus' side, so it
  costs **0 SU** and survives a disconnection.
- It resolves paths through `registry.find()` only. It refuses a run that
  has no `REDUCED_OK`, and it never deletes anything, on any tier.
- Hashing for new scratch runs (no existing sha256): parallel `sha256sum`
  on the login node; about 0.5 TB per run, roughly 10–20 min.
- Defaults: `--notify failed`, `--preserve-mtime`, `--fail-on-quota-errors`.

## Declared criteria (before any result)

| # | Criterion | Requirement |
|---|---|---|
| C1 | Completeness | Every one of the 638 source files (plus the 4 symlinks) appears in `MANIFEST.json`, as a Granite object or a `small.tar` member; the number of Granite objects equals the manifest's count; the byte total equals the source total exactly |
| C2 | Source integrity | 638/638 source sha256 equal to the 2026-11-29 `archive_control/SHA256SUMS` |
| C3 | Transfer integrity | All 4 Globus tasks `SUCCEEDED`, with checksum verification on and 0 faults left unresolved |
| C4 | Recall | The 3 recalled objects (+ every `small.tar` member) match the reference sha256 bit for bit |
| C5 | Non-destruction | Source tree unchanged: same inode, size and mtime for every entry before and after (as 0b C6) |
| C6 | Records | `ARCHIVED_OK` on all 4 reduced folders; registry rows `archived` with Granite path and task id; `registry.py --find cut24` shows the real Granite path |
| C7 | Cost | 0 SU; Granite use ≈ 1.87 TB of 50 TB; scratch `work/` ≤ 15 GB, removed after C4 (it only holds tar and recall copies) |

## Deliverables

- `tools/jfm_archive.py`, plus the `GRANITE` constant in `tools/registry.py`
  set to the real root;
- PLAN §6.1/§6.7/§6.8 and the README "Where data lives" table corrected
  (path, collection ids, the hybrid layout if approved);
- `results/`: inventories before and after, Globus task JSON, recall
  hashes; `runs.csv`; `ledger.json` (`0d.archived_bytes`, `0d.objects`,
  `0d.recall_ok`, `0d.su_used`);
- `REPORT.md` (no figures: an infrastructure sub-step).

**After the report, your decisions:**
1. whether to remove the raw cut pair from project. That frees 1.87 TB;
   project is at 94.9%. If yes, the P1b symlinks at the old `run_*` paths would
   dangle; `archive_control` would get a pointer to Granite instead.
   Nothing is removed in 0d itself;
2. whether you want the Granite copy of the frozen build
   (`builds/build_jfm_v6`, small) and the P1b `archive_control` as well. I
   propose yes: they are tiny and make the archive self-contained.

## Resources

| SU | Scratch peak | Project | Granite | Wall time |
|---|---|---|---|---|
| 0 | ≤ 15 GB (temporary) | +few MB (ARCHIVED_OK, manifests) | 1.87 TB (3.7% of 50 TB) | transfer: ~0.5–3 h (Globus rate unknown, it is measured); recall test: unknown delay, it is measured |

**Timing.** The Step-1 runs started on 2026-12-07. Their scratch output must be
archived before it is 14 days old (PLAN §7, 0d), so by about **2026-12-21**.
0d should therefore finish this week.

## State

- 2026-12-08: Granite set-up §6.8 steps 1–5 done (CLI login and consents
  checked with `globus ls` on both collections). Plan written; **waiting for
  approval** (the hybrid layout, C1–C7).
- 2026-12-08: **approved** (hybrid layout); plan committed (d1eb8ea0).
  Probes on Granite (`…/0d_granite_archive/probe/`): SHA256 is supported; a
  wrong `--external-checksum` fails the task at once
  (`EXTERNAL_CHECKSUM_MISMATCH`); with **any `--sync-level`** Granite records
  **SHA1** instead of SHA256, so the tool sends without one (and a resend
  uses `submit --again`, not a sync).
- 2026-12-08: strips `R0_n24_ctrl`, `R0_n32_ctrl` archived and recalled
  (small.tar 42/42 members + SHA256SUMS bit-identical), **ARCHIVED_OK**.
  Their first tasks (4ec9caa7…, 4fc322d0…) recorded SHA1 and were resent
  (817b7c37…, 82562f63…).
- 2026-12-08 18:20Z: `R0_n24` task `1128c882-f334-11f1-a4d5-0affc602d875`,
  `R0_n32` task `1218ed6a-f334-11f1-b6f1-0effc68fde15` submitted (171 objects
  each). Next: `jfm_archive.py verify R0_n24 --recall Resume_41.h5 small.tar`,
  `verify R0_n32 --recall Data_83.h5 small.tar`, then REPORT. Tool state:
  scratch `…/0d_granite_archive/work/archive/<case>_<jobid>/state.json`.
- 2026-12-08 18:44Z: both tasks SUCCEEDED (693 / 926 MB/s; 1 transient
  CONNECT_FAILED each, retried). Layer 2 PASS (342/342 SHA256). Recall:
  `R0_n24` Resume_41, Data_18, small.tar; `R0_n32` Data_83, Data_11,
  small.tar: all bit-identical. **ARCHIVED_OK ×4**; registry rows
  `archived`; recall copies deleted. REPORT written → **user review**
  (decisions §8: project raw deletion, build + archive_control, probes).
- 2026-12-08: user decisions: keep the raw pair on project; archive the
  build + P1b archive_control (done, recall OK); delete the probes +
  test.txt (done). REPORT §8 updated → waiting for acceptance, then commit.
- 2026-12-08: **accepted** by the user; committed and pushed.
