# Cut cells: 24 versus 32 cells per diameter

<!-- cut-pair-project-archive -->
The four production/control runs, all saved fields and checkpoints, `build_v6`, and the submission record are preserved at:

```text
/anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf
```

The `analysis/` subdirectory contains this study, including figures, scripts and cached plot data. SHA256 verification is recorded in `archive_control/verified_manifest.json` and `archive_control/SHA256SUMS`. Scratch originals were retained. Active cut-pair analysis paths now use project storage; old paths inside provenance manifests identify the original sources. Scratch-only rendering environments and earlier development campaigns are outside this production archive.


## New full-domain videos — 18 November 2026

Each of these three videos contains **both a 2D central slice and a 3D view**,
with 24 cells/d in the upper row and 32 cells/d in the lower row. Depth stays
horizontal, increasing to the right. The complete simulation box is shown:
`x,z = 0–8d`, `y = 0–22d`, or depth below the initial ice base `−2–20d`.
The full 2d-thick ice block is included; no lateral core is cropped out.

| Video | Field and display |
|---|---|
| [Full-domain salinity](Cut_cells_full_domain_salinity.mp4) | Actual liquid Absolute Salinity in g/kg, including the background; 3D surfaces at 24, 28 and 32 g/kg |
| [Full-domain meltwater](Cut_cells_full_domain_meltwater.mp4) | Total meltwater tracer in percent, including the initial sublayer; 3D surfaces at 1%, 5% and 20% |
| [Full-domain flow and settling](Cut_cells_full_domain_flow_settling.mp4) | Fluid speed in mm/s and 2D direction arrows; 3D speed surfaces at 1, 5 and 10 mm/s; grain settling speed and excess meltwater below 8d |

Preview stills near 109.5 ms: [salinity](Full_domain_salinity_preview.png),
[meltwater](Full_domain_meltwater_preview.png), [flow](Full_domain_flow_preview.png).

All **84 saved outputs**, from t = 0 to the last saved state near t = 8.3
(227.27 ms), appear in each movie. These videos compare the same output index
in the two runs, rather than matching grain depth. Each row shows its own time
and centre depth; the largest physical-time offset is about 0.014 ms. Each
movie is 2560 × 1440 H.264 at 30 fps, about 45.4 seconds long, including a
1.5-second opening hold and 3-second final hold. No field interpolation is
used to invent intermediate states.

The 2D fields use the native grid. The 3D surfaces are extracted from every
second grid point in all directions across the **entire** volume, with a
fixed oblique orthographic camera. This is display sampling only. The box
outline shows the full extent; a transparent central sheet provides scalar
context, and the white sphere shows the grain. Isosurfaces indicate the
specified field values, not material boundaries or cumulative transport.
The same fixed colour scale and surface levels apply to both resolutions
throughout each movie. Ice and the solid interior are excluded from liquid
scalar displays. Surface shading and transparency affect the apparent colour.
The rendered surfaces/sheet have a 0.015d clearance outside the geometric grain
to avoid intersections introduced by the coarser display sampling; the sphere
itself retains its actual radius of 0.5d. This does not alter any simulation
field or transport measurement.

Unlike the original excess-tracer movies below, the new salinity and meltwater
movies **do not subtract a grain-free control**. The flow video's lower-right
curve still reports control-subtracted meltwater inventory below 8d, from the
existing audited comparison. That curve starts at the audited grain-depth
window of 2d; the flow fields and settling-speed curve include release at t = 0.
Arrow lengths represent direction only, and arrows are hidden below 0.05 mm/s.
In both diagnostic curves, the bright line tracks the current saved state and
the faint line shows the remainder of the recorded trajectory.

Reproduce with [make_full_domain_videos.py](../../scripts/make_full_domain_videos.py):

```bash
PYTHONPATH=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/viz_full_domain_20261118/deps \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LP_NUM_THREADS=2 \
python3 scripts/make_full_domain_videos.py \
  --work /path/to/scratch/frames --out media/cut_pair_24_32 --procs 2
```

`full_domain_manifest.json` records every input snapshot, its time and grain
position, rendering settings and movie hashes. `provenance/full_domain/`
contains the renderer, numerical range checks and video verification record.
The original movies and their provenance below are retained.

## Original cropped excess-tracer videos — 3 November 2026

Movies and figures of the cut-cell P1b pair (November 1, 2026), in which the
tracer and the salt both use exact cut cells (build_v6). The user accepted
these results on November 3, with the near-grain flux limitation recorded.

| File | What it shows |
|---|---|
| [Cut_cells_24_vs_32_2D.mp4](Cut_cells_24_vs_32_2D.mp4) | Excess meltwater tracer on the central vertical slice, 24/d above, 32/d below |
| [Cut_cells_24_vs_32_3D.mp4](Cut_cells_24_vs_32_3D.mp4) | The same wake as two excess-tracer surfaces in the central 3 d × 3 d core |
| [Cut_cells_pair_summary.png](Cut_cells_pair_summary.png) / [PDF](Cut_cells_pair_summary.pdf) | Penetration curves, the October-vs-cut scorecard, and the salt-flux profiles at the grain |
| [Cut_cells_validation.png](Cut_cells_validation.png) / [PDF](Cut_cells_validation.pdf) | The dev6/dev7 machinery checks and the t = 2 transport convergence against build_v4 |
| [2D still](Cut_cells_2D_still.png) / [3D still](Cut_cells_3D_still.png) | Movie frames at 20 s (grain depth about 8.7 d) |

## The movies

**Runs.** cut24 (21795499) is paired with cut32 (21795500), each minus its own
grain-free strip (21795501, 21795502) at the same time. Both movies cover the
common window to t = 8.30, about 0–227 ms of physical time, with 84 saved
pairs. Depth increases to the right, and the grain diameter is 0.20 mm. Each
movie is 1080p H.264 at 30 fps, lasts about 40 s, and holds the first and last
frames.

**Pairing.** Panels are matched by the nearest saved grain depth, not by
identical time. Each panel shows its own saved time and depth, and no field is
interpolated in time. The paired depths differ by at most 0.047 d.

**2D movie.**
- One symmetric logarithmic colour scale for both runs: yellow for excess
  meltwater, violet for a deficit, near-black for zero.
- The white disc is the grain, outlined in its run's colour (blue for 24/d,
  orange for 32/d).
- The dashed line marks 8 d, where the October scheme failed its screen.

**3D movie.**
- Outer surface: excess tracer +0.005, in the run's colour. Inner core: +0.05,
  pale.
- Same levels, scale and orthographic camera for both runs.
- Open rings at the top and bottom of the surfaces are display cuts at the
  3 d core boundary, not holes in the wake.

**Graphs under each movie** (the audited matched-depth comparison):
- Left: the 32 − 24 settling-speed difference, at most 0.43% against the 2%
  limit.
- Right: meltwater carried below 8 d, 24/d and 32/d at most 1.5% apart against
  the 5% limit.

## The figures

**Pair summary.**
- **Penetration.** Meltwater below 2, 4 and 8 d agrees to 0.4–1.5%.
- **Scorecard.** For each criterion, the October build_v4 difference (hollow)
  and the cut-cell difference (filled), on a log scale. Penetration now passes
  everywhere. The flux mismatch falls from up to 173% to at most 8.1%.
- **Flux profiles.** Salt flux against height above the grain at grain depths
  8 and 12 d. The only miss is the peak just above the grain top, its trailing
  boundary layer. The wake above agrees.

**Validation.**
- Uniform tracer: within 2.8 × 10⁻⁶ of uniform.
- No-ice twin: S + c = 1 to 1.2 × 10⁻⁶.
- Closed cells: ≤ 2.5 × 10⁻¹¹ grain volumes.
- t = 2 transport: 24/32 differ by 0.81% with cut cells, against 2.62% with
  build_v4.

## Reproduce

From the study root, with PyVista on the path for 3D:

```bash
python3 scripts/make_cut_pair_figures.py --out <dir>
python3 scripts/make_cut_pair_videos.py 2d --out <dir> --procs 16
PYTHONPATH=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/viz_refinement_20261006/deps \
  python3 scripts/make_cut_pair_videos.py 3d --out <dir> --procs 8
```

**Provenance.** `provenance/` holds the scripts, both movie manifests (every
source file and pairing) and the runtime versions. The 2D movie was rendered
before the final 3D camera setting was chosen. Its manifest records that
script revision, which differs only in the 3D camera. The frames are kept in
`/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/viz_cut_pair_20261103/`.

**Palette.** 24/d is blue `#3987e5` and 32/d orange `#d95926`. In the
scorecard, cut cells are `#9085e9` and October `#7d8a99`. The palette passes
every check of the dataviz validator in dark mode on the `#0b1622` surface.
