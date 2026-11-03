# Repaired Yang: 24 versus 32 cells per diameter

New dark-background comparison movies with broad stacked simulation views and refinement graphs:

- [2D comparison](Yang_refinement_24_vs_32_2D.mp4)
- [3D comparison](Yang_refinement_24_vs_32_3D.mp4)
- [Comparison graph, PNG](Yang_refinement_comparison.png) / [PDF](Yang_refinement_comparison.pdf)

The movies pair the repaired 24-cell Yang run (21021157, continued by 21061279)
with the repaired 32-cell run (21093999). Each subtracts its own Yang no-grain
control (21019101 and 21093997). They show the common pre-bottom window,
approximately **0–227 ms**, with 84 saved pairs. Depth increases to the right.
The physical grain diameter is 0.20 mm. Both movies use 1080p H.264 at 30 fps,
with a reading hold at the beginning and end.
Each movie lasts approximately **39.6 seconds**. Preview stills:
[2D](Yang_refinement_2D_still.png) / [3D](Yang_refinement_3D_still.png).

## How to read them

Panels are synchronized by the nearest **saved particle depth**, not identical
physical time. Each panel shows its actual saved timestamp and particle depth.
No simulation field is interpolated in time. The provenance records every source
file and the maximum mismatch between paired particle depths.

The 2D movie shows excess stored meltwater tracer on the central vertical slice.
Both resolutions share one symmetric logarithmic color scale; positive excess
is warm/bright, negative excess blue, and zero dark. The white circle is the
physical grain. The dashed line marks depth 12 d. Only the central x = 2.5–5.5 d
strip is displayed, with the true spatial aspect ratio retained.

The 3D movie shows selected excess-tracer surfaces: **+0.005 outside** and
**+0.05 inside**. Cyan identifies 24 cells; amber identifies 32 cells.
The same contour levels, spatial scale and orthographic camera apply to both.
Only the central **3 d × 3 d wake core** is displayed; open surface edges at
its boundaries are display cuts, not holes in the fluid or evidence of melting.
The pale surface is the measured half-ice contour; the translucent ice block
provides context. Shading derives from the surface normals. Contour-enclosed
volume is not the transported-tracer integral.

The left graph shows signed 32-minus-24 settling-speed change normalized by
the larger peak speed on the audit window. The shaded ±2% band is the declared
acceptance range. The right graph shows control-subtracted tracer below 12 d,
in grain volumes. Its 15.37% maximum difference is normalized by the 24-cell
peak on matched particle depths. Faint lines show the full recorded comparison;
brighter curves and markers track the movie's current state.

**Finding:** settling passes (0.40%); deep transport misses the 5% target
(15.37%). This combined grid/timestep/interface-width screen does not establish
full convergence. Salt conservation, overshoot, wake ice and startup ice
rigidity remain open. See [the complete report](../../reports/RESULTS_YANG_P2_20261006.md).

## Saved code and reproduction

Working scripts:
[make_refinement_videos.py](../../scripts/make_refinement_videos.py) and
[verify_refinement_videos.py](../../scripts/verify_refinement_videos.py).
Exact source snapshots, requirements, source manifests and decoding checks are
retained in `provenance/`. Simulation outputs remain read-only in scratch.

From the study root, in an environment with `provenance/requirements.txt`:

```bash
python scripts/make_refinement_videos.py 2d --out /path/to/new/scratch/videos --procs 2
VTK_DEFAULT_OPENGL_WINDOW=vtkEGLRenderWindow python scripts/make_refinement_videos.py 3d --out /path/to/new/scratch/videos --procs 2
python scripts/verify_refinement_videos.py --out /path/to/new/scratch/videos
```

Install the saved requirements with `python -m pip install -r media/yang_refinement_24_32/provenance/requirements.txt`.
Set `--analysis` to the relocated numerical audit directory if needed. The
rendered PNG sequences remain in scratch; this compact package contains the
movies, graph, stills and reproducibility records.
