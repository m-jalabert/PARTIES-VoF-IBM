#!/usr/bin/env python3
"""Near-ice plane v (rows bracketing y_int0 - 0.25 d) for outputs with t* <= 2.05, from a RAW run,
with jfm_reduce.py's own grid/plan_geometry/read and its float32 cast (reductions are the user's).

    python near_plane_raw.py CASE [--out FILE]   -> SCRATCH/work/<case>_<jobid>/near_ice_plane_early.h5
"""
import argparse
from pathlib import Path

import h5py
import numpy as np

from _setup import SCRATCH  # noqa: F401  (sets sys.path)
import jfm_reduce as R
from jfm_lib import Run


def main():
    a = argparse.ArgumentParser(); a.add_argument('case'); a.add_argument('--out'); a = a.parse_args()
    row = Run(a.case).row
    run = Path(row['run_dir'])
    outs = R.outputs(run)
    g = R.grid(run)
    geo = R.plan_geometry(run, g, outs)
    sel = [n for n in outs if geo['pos'][n][1] <= 2.05]
    v, t, gx = [], [], []
    for n in sel:
        with h5py.File(run / f'Data_{n}.h5', 'r') as f:
            v.append(R.read(f, 'v')[:, geo['near_rows'], :].astype(np.float32)); t.append(float(f['time'][0]))
        gx.append(geo['pos'][n][0])
    out = Path(a.out) if a.out else Path(str(run).replace('/runs/', '/work/')) / 'near_ice_plane_early.h5'
    out.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out, 'w') as h:
        h['v'] = np.stack(v); h['time'] = np.array(t); h['output'] = np.array(sel); h['grain_x'] = np.array(gx)
        h['rows_j'] = np.array(geo['near_rows']); h['rows_y'] = g['yc'][geo['near_rows']]
        R.attach_grid(h, g)
        h.attrs['layout'] = '[t,z,row,x]; raw, outputs with t* <= 2.05 (3a copy of 2b near_plane_raw.py)'
    print(a.case, len(sel), 'outputs ->', out)


if __name__ == '__main__':
    main()
