# Repaired Yang P1b — supervisor videos

These videos show the completed **24-cell-per-grain-diameter Yang run**:
initial job **21021157**, continued by **21061279**, with matched Yang no-grain
control **21019101**. They use the saved simulation fields, not the old default
operator run. Each video is **1920 × 1080, H.264 MP4, 30 fps**, approximately
19 seconds long, with a short opening and closing hold.

| Video | What to show |
|---|---|
| [P1b_Yang_24_2D_midplane.mp4](P1b_Yang_24_2D_midplane.mp4) | Full fall, landing and subsequent evolution: meltwater fraction, grain-induced tracer excess, water velocity, grain speed and net ice melted |
| [P1b_Yang_24_2D_grain_closeup.mp4](P1b_Yang_24_2D_grain_closeup.mp4) | A view following the grain, with tracer excess and instantaneous streamlines in the grain frame |
| [P1b_Yang_24_3D_meltwater.mp4](P1b_Yang_24_3D_meltwater.mp4) | Fixed oblique 3D view of the ice, grain and meltwater trail, alongside the net-melting history |

The grain is **0.20 mm** quartz in a **1.6 × 4.4 × 1.6 mm** box. The physical
window is **0–561.3 ms** (code time 0–20.4990). Playback is slowed **30 times**;
the labels always show physical time. Saved frames have a nonuniform early
restart interval, so movie frame durations follow the actual timestamps.
The video uses 206 source fields; output frames are repeated to achieve 30 fps.
Simulation fields themselves are never temporally interpolated.

## Reading the images

- Pale blue is ice; charcoal is the grain. Depth is measured below the initial ice base, in grain diameters d. The bottom of the box is depth 20 d.
- In 2D, red is excess meltwater tracer and blue is a deficit, after subtracting the same Yang no-grain background at the same physical time. The velocity panel uses negative values for downward motion.
- Close-up streamlines describe instantaneous in-plane flow relative to the moving grain; they are not material trajectories.
- In 3D, blue marks tracer fraction **0.15** and red marks tracer excess **0.01**. These selected contour levels visualize the trail; their enclosed volumes are not the total amount of transported meltwater. The ice base uses the measured half-ice contour.
- The right-hand melting history reports **net ice lost across the whole box**, in grain volumes. The dashed line is the matched no-grain control, scaled to the full cross-section. It is not a measurement of grain-induced melting alone. The equivalent **mean retreat** is about 1.4 µm over the full run; the localized downward interface bend is substantially larger and has a different origin.

The 2D fields exclude sediment support values. 3D tracer surfaces use every
second grid cell for rendering and mask sediment support before extraction.
The grain is drawn with its physical radius and measured centre; tiny lateral
drift is retained. Color scales and camera position are fixed throughout.

Numerical findings and remaining salt/wake issues are documented in
[RESULTS_YANG_20261005.md](../../../reports/RESULTS_YANG_20261005.md). The subsequent
[October 6 refinement report](../../../reports/RESULTS_YANG_P2_20261006.md) finds that the
early downward 50%-ice bulge shrinks from 19.4 to 15.1 µm at 32 cells/d,
while deep transport still misses its refinement target. Added early samples
also reveal a startup ice-rigidity failure in both runs. Present the curvature
as flow/phase-field deformation under evaluation; the model does not calculate
elastic shelf bending. These movies show the 24-cell result alone.

## Saved Python and reproduction

[make_videos_yang.py](make_videos_yang.py) is the self-contained generator for
all three views. [verify_yang_videos.py](verify_yang_videos.py) checks dimensions,
timing, codec, checksums and complete MP4 decoding. Both are also saved one
directory above this package.

Dependencies: Python, numpy, h5py, matplotlib, scikit-image and imageio-ffmpeg.
The Anvil anaconda/2025.06 environment supplies these. From this directory:

```bash
task_python=/apps/anvil/external/apps/anaconda/2025.06/bin/python3
task_output=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/videos_yang_rebuild
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$task_python" make_videos_yang.py 2d --out "$task_output" --procs 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$task_python" make_videos_yang.py closeup --out "$task_output" --procs 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$task_python" make_videos_yang.py 3d --out "$task_output" --procs 4
"$task_python" verify_yang_videos.py --out "$task_output"
```

Defaults read the original scratch directories:

```text
/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/run_p1b_yang_21021157/
/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/run_strip24_yang_21019101/
```

Use `--run` and `--control` to point to relocated copies. Full HDF5 fields,
`ecco_profiles.csv`, `mobile.dat`, `case.json` and the numeric input decks are
needed to regenerate. The MP4s themselves play without these inputs. Per-view
JSON manifests retain source timestamps, contour settings and checksums;
`video_validation.json` records the decoding checks. Rendered PNG sequences
remain in scratch and are not included in this compact presentation package.
