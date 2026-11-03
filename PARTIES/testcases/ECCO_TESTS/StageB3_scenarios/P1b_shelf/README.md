# P1b shelf study

Latest work (October 25): **the open failures trace to the resolved grain**. The grain interior
starts with ambient meltwater tracer, which the penetration metric counted. The Yang capacity reads
the grain as part ice. Early ice creep is real, and the advected ice band follows the grain. A
flag-gated repair is under test; see the [diagnosis report](reports/RESULTS_DIAG_20261025.md).
Transport numbers from October 1–6 are superseded until the repaired pair is rerun.

Previous comparison: **repaired Yang at 24 and 32 cells per grain diameter**.

Start with the [new comparison videos and graphs](media/yang_refinement_24_32/README.md),
then the [refinement report](reports/RESULTS_YANG_P2_20261006.md).
The controlling design record is [YANG_ECCO_B3_P1b_SHELF.md](../../../../../docs/md_files/NASA-JPL/YANG_ECCO_B3_P1b_SHELF.md).

| Folder | Contents |
|---|---|
| [media/](media/README.md) | New paired 2D/3D movies and comparison graphs; earlier movies and supervisor figures in `archive/` |
| [reports/](reports/README.md) | Dated scientific reports and the file-move record |
| [results/](results/README.md) | Numerical audits grouped by campaign: default 24, default refinement, Yang 24, Yang refinement |
| [scripts/](scripts/README.md) | Input generation, analysis, video rendering and verification |
| [inputs/](inputs/README.md) | Base deck, controls, gates, variants and exact input snapshots of the completed Yang pair |
| [jobs/](jobs/README.md) | Batch launchers retained with their original resource and stage guards |

Large simulation fields and completed run directories stay in scratch:
`/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/`.
No simulation was submitted or restarted while making these videos or organizing this folder.

## Reproduce and stage

Run commands from this study directory. The Anvil Python is
`/apps/anvil/external/apps/anaconda/2025.06/bin/python3`.

```bash
python scripts/compare_yang_p2.py --out /path/to/new/scratch/analysis
python scripts/make_refinement_videos.py 2d --out /path/to/new/scratch/videos
python scripts/make_refinement_videos.py 3d --out /path/to/new/scratch/videos
python scripts/verify_refinement_videos.py --out /path/to/new/scratch/videos
```

The video package records dependencies and source pairing. To stage the historical base inputs
in the flat layout expected by the generic launchers:

```bash
python scripts/stage_case.py --out /path/to/new/scratch/stage
```

This copies the existing inputs, scripts and jobs; it does not submit. The historical bounded
and resume Yang launchers still require their recorded campaign stage/run paths.
`python scripts/prepare.py --out /path/to/new/scratch/generated_inputs` regenerates the
physical template into an explicit directory. It does not regenerate the completed-run snapshots.

The [reorganization manifest](reports/reorganization_manifest_20261006.json) maps every
original file to its new location. Existing input, numerical-data and movie bytes were retained.
