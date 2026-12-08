# Sub-step 0d: the Granite archive tool and the archived cut pair — report

**Date:** 2026-12-08. **Status:** **accepted by the user on 2026-12-08**; decisions of §8 executed.
**Commit:** plan d1eb8ea0; results in the commit `JFM 0d: …`.

## 1. Goal

Write `tools/jfm_archive.py`, which copies a finished run's raw output in
full to NCSA Granite and verifies it end to end. The acceptance test: the cut
pair (4 runs, 1.87 TB), until now a single copy on project.

## 2. Runs archived (no simulation)

| Case | Job | Files (links) | Raw bytes | Granite objects | Globus task | Time (UTC) | Rate | Recalled and re-hashed |
|---|---|---|---|---|---|---|---|---|
| `R0_n24` | 21795499 | 278 (1) | 556.19 GB | 171 | `1128c882-f334-11f1-a4d5-0affc602d875` | 18:20–18:34 | 693 MB/s | `Resume_41.h5`, `Data_18.h5`, `small.tar` (111 members) |
| `R0_n32` | 21795500 | 278 (1) | 1314.34 GB | 171 | `1218ed6a-f334-11f1-b6f1-0effc68fde15` | 18:20–18:44 | 926 MB/s | `Data_83.h5` (10.8 GB), `Data_11.h5`, `small.tar` (111) |
| `R0_n24_ctrl` | 21795501 | 41 (1) | 0.054 GB | 3 | `817b7c37-f333-11f1-a637-02ffe3faed53` | 18:16–18:19 | — | `small.tar` (42), `SHA256SUMS` |
| `R0_n32_ctrl` | 21795502 | 41 (1) | 0.103 GB | 3 | `82562f63-f333-11f1-9093-02ffe3faed53` | 18:16 | — | `small.tar` (42), `SHA256SUMS` |
| **Total** | | **638 (4)** | **1.8707 TB** | **348** | | | | **10 objects + 306 members** |

Granite: `/nsf/access/bkhy/mjalabert/JFM_campaign/steps/0_infrastructure/0b_reduction/raw/<case>_<jobid>/`
(collection "NCSA Granite" `a6444820-30dd-4cf0-bb6b-4b2acc0bf62d`).
`registry.py --find cut24` returns it. `ARCHIVED_OK` sits next to
`REDUCED_OK` in each `reduced/<case>_<jobid>/`.

## 3. Method

Hybrid layout, approved at P1: every file of 100 MB or more goes to Granite as
it is (168 per large run); the files under 100 MB and the `Resume.h5` symlink
go into one `small.tar` (pax) per run; `MANIFEST.json` and `SHA256SUMS`
(`sha256sum -c`-compatible for the restored run) go along. 1 transfer task
per run, 0 SU (Globus does the transfer; the tool runs on the login node).

**Three verification layers**, all required for `ARCHIVED_OK`:
1. **Source against the 2026-11-29 reference.** Every object carries
   `--external-checksum` (SHA256 from the P1b `archive_control/SHA256SUMS`;
   computed for small.tar, MANIFEST and SHA256SUMS). The small files were
   re-hashed against the reference before entering `small.tar`, and the tar
   was re-read member by member.
2. **Transfer.** `--verify-checksum` with SHA256. The destination SHA256 that
   Globus records for each object equals the manifest, and the Granite listing
   (names and sizes) equals the manifest exactly.
3. **Recall.** Chosen objects were copied back to scratch and re-hashed;
   each `small.tar` was checked member by member (symlinks by target).

**Probes before the real transfer** (`results/probe/`, 1 MiB file under
`…/0d_granite_archive/probe/` on Granite):
- Granite supports SHA256; a wrong external checksum fails the task at once
  with `EXTERNAL_CHECKSUM_MISMATCH`, so layer 1 is real;
- **with any `--sync-level` (checksum or size), Granite records SHA1 instead
  of SHA256.** The tool therefore never uses one; a resend is
  `submit --again`. The strips' first tasks (`4ec9caa7…`, `4fc322d0…`) fell
  into this and were resent; the tool keeps their ids (`earlier_tasks`).

## 4. Declared criteria

| # | Criterion | Requirement | Result | Verdict |
|---|---|---|---|---|
| C1 | Completeness | Every source file and symlink in the manifest; Granite objects = manifest; bytes exact | 638 files + 4 links in the manifests; 348 objects on Granite = 348 expected, no extra; 1,870,687,881,210 B = source total | **PASS** |
| C2 | Source integrity | 638/638 = 2026-11-29 reference | 336 large files accepted by Globus against the reference sha256 (a mismatch is fatal, probe); 302 small files re-hashed: all equal | **PASS** |
| C3 | Transfer integrity | 4 tasks SUCCEEDED, SHA256 verification, no unresolved fault | 4/4 SUCCEEDED; every object has a SHA256 destination checksum equal to the manifest. 3 transient `CONNECT_FAILED` faults on the Anvil data mover 128.211.133.143 (18:18:54, 18:22:55 ×2), retried automatically; the 3 files concerned pass the checksum and were all recalled (2 on purpose, the third is the strip's `SHA256SUMS`) | **PASS** |
| C4 | Recall | Recalled objects + `small.tar` members bit-identical | 10/10 objects, 306/306 members | **PASS** |
| C5 | Non-destruction | Source inode, size, mtime unchanged | 4 × inventory before = after (279, 279, 42, 42 entries) | **PASS** |
| C6 | Records | ARCHIVED_OK ×4; registry rows `archived`; `--find` gives the real path | All present; `runs.csv` of 0b updated (status, granite_path, globus_task, `tar_parts` = object count, archived_bytes) | **PASS** |
| C7 | Cost | 0 SU; ≈ 1.87 TB of Granite; scratch ≤ 15 GB, cleaned | 0 SU; 1.87 TB (3.7% of 50 TB). **Scratch peaked at ~28 GB**, over the declared 15 GB, because 2 extra files (the retried ones) were recalled; the recall copies are deleted; `work/` now 294 MB (small.tars + tool state, kept for `status`) | **PASS** (scratch overrun noted) |

## 5. Results

| Quantity | Value | Ledger key |
|---|---|---|
| Archived raw bytes | 1.8707 TB | `0d.archived_bytes` |
| Granite objects | 348 | `0d.objects` |
| Source files checked against the reference | 638 | `0d.files` |
| Recall | 10/10 objects, 306/306 members | `0d.recall_ok` |
| Transfer rate, project → Granite | 926 MB/s (R0_n32) | `0d.rate_MBps.R0_n32` |
| SU | 0 | `0d.su_used` |

Per run: `0d.archived.<case>.{bytes,objects,globus_task}`.

**Planning consequence.** At ~0.7–0.9 GB/s, a 24/d campaign run (~0.55 TB)
archives in ~12 min and a 32/d run in ~25 min. Archiving is not a
bottleneck; the 14-day window is easy to meet.

## 6. Deviations from the plan

- Recall: 2 extra objects (`R0_n24/Data_18.h5`, `R0_n32/Data_11.h5`, the
  files hit by the transient faults); hence the scratch overrun (C7).
- Strips: resent once (SHA1 finding above).
- Registry: 0d wrote the archive columns of 0b's rows. The archive is a stage
  in the life of each run, so `jfm_archive.py` updates the run's own
  `runs.csv`, wherever it lives (noted in the tool's docstring).

## 7. Limits and caveats

- **Tape recall not yet tested.** The recall took 5–224 s; the files were
  very likely still in Granite's disk cache. The tape path is tested by
  recalling one file after ≥ 7 days (a task for 1a's archive step:
  `jfm_archive.py verify R0_n32 --recall Data_41.h5 --no-mark`, delay
  recorded).
- **The tool's state lives on scratch** (`work/archive/*/state.json`, copied
  to `results/`). The 30-day purge only matters for `status`; the results
  copy is the record.
- **The Globus login on Anvil expires** after a period of inactivity. If
  `submit` fails with a login error, the user reruns
  `globus login --no-local-server` (and any `session consent` it asks for).

## 8. Decisions of the user (2026-12-08) and their execution

1. **The raw cut pair stays on project** (not deleted). It now has two
   verified copies: project and Granite.
2. **Frozen build and P1b `archive_control` archived** with
   `scripts/archive_extras.py` (one pax tar each + MANIFEST.json +
   SHA256SUMS; the same three layers). Task `d09136ee-f339-11f1-845c-0affc602d875`, recall
   `d6d8f74a-f339-11f1-be1d-02ffe3faed53`:
   - `build_jfm_v6`: 7 files, 1.9 MB → `/nsf/access/bkhy/mjalabert/JFM_campaign/builds/build_jfm_v6/`
     (same place as on project); the build's own `SHA256SUMS` checks OK;
   - `p1b_archive_control`: 78 files, 5.4 MB →
     `…/steps/0_infrastructure/0b_reduction/raw/p1b_archive_control/`;
   - recall: both tars bit-identical, 7 + 86 members checked; sources unchanged.
3. **Probes and `test.txt` deleted** (Globus delete task
   `b9eba97d-f339-11f1-9f85-0affc602d875`). **Finding:** the probe folder
   also held `probe_badsum.bin`, written in full although its task FAILED
   on the external checksum. A failed task can therefore leave objects on
   Granite. `verify` already catches this (the Granite listing must equal
   the manifest, with no extras); after a failure, resend with
   `submit --again`, which overwrites.

## 9. Files

- `tools/jfm_archive.py` (new), `tools/registry.py` (`GRANITE` root);
- `PLAN.md` §6.1, §6.2 item 5, §6.7, §6.8 and the resources table;
  `README.md` (data table, 0d row);
- `steps/0_infrastructure/0b_reduction/runs.csv` (archive columns);
- here: `README.md`, `REPORT.md`, `ledger.json`, `scripts/archive_extras.py`,
  `results/<run>/` (state, manifest, SHA256SUMS, inventories, batches),
  `results/extras/`, `results/probe/`.
