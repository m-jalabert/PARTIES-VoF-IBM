#!/usr/bin/env python3
"""Ice-thickness map h_I(t, z, x) straight from a raw run (1a, user 2026-12-08:
analyse from raw data rather than wait for REDUCED_OK).

    python jfm_icemap_raw.py CASE [--workers 16]

Writes the cache `jfm_lib.io.raw_icemap_path()` reads:
<step scratch>/work/<case>_<jobid>/ice_thickness.h5, same datasets and the same
float64 arithmetic as jfm_reduce.py (ice(), read(), grid() are imported from
it), so the reduced ice_thickness.h5 must later equal it bit for bit. RUN_DIR
is only read. Refuses to overwrite an existing cache.
"""
import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

import h5py
import numpy as np

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS))
from jfm_reduce import H5, attach_grid, grid, ice, outputs, read  # noqa: E402
from jfm_lib.io import raw_icemap_path  # noqa: E402
from registry import find  # noqa: E402


def one(args):
    run, n, dy = args
    with h5py.File(run / f'Data_{n}.h5', 'r') as f:
        t = float(f['time'][0])
        h = ice(read(f, 'C_S'), read(f, 'C_L')).sum(axis=1) * dy
    X = None
    if (run / f'Particle_{n}.h5').exists():
        with h5py.File(run / f'Particle_{n}.h5', 'r') as f:
            if 'mobile/X' in f and len(f['mobile/X']):
                X = f['mobile/X'][0].astype(float)
                assert abs(float(f['time'][0]) - t) < 1e-9, f'Particle_{n} time differs from Data_{n}'
    return n, t, h, X


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('case'); p.add_argument('--workers', type=int, default=8)
    a = p.parse_args()
    row = next(r for r in find(a.case) if r.get('status') == 'done')
    run = Path(row['paths']['scratch'])
    out = raw_icemap_path(row)
    assert not out.exists(), f'{out} exists'
    out.parent.mkdir(parents=True, exist_ok=True)
    g = grid(run)
    ns = outputs(run)
    with Pool(a.workers) as pool:
        res = sorted(pool.imap_unordered(one, [(run, n, g['dy']) for n in ns]))
    tmp = out.with_suffix('.tmp')
    with h5py.File(tmp, 'w') as h:
        h.create_dataset('h_ice', data=np.stack([r[2] for r in res]), **H5)
        h.create_dataset('time', data=np.array([r[1] for r in res]))
        h.create_dataset('output', data=np.array([r[0] for r in res]))
        if all(r[3] is not None for r in res):
            h.create_dataset('grain_x', data=np.array([r[3] for r in res]))
        attach_grid(h, g)
        h.attrs.update(definition='sum_y max(0,1-C_S-C_L)[C_S<0.05] dy, float64, layout [t,z,x], units d',
                       source=str(run), note='raw cache (jfm_icemap_raw.py); not a reduced product')
    tmp.rename(out)
    print(f'{a.case}: {len(ns)} outputs -> {out}')


if __name__ == '__main__':
    main()
