#!/usr/bin/env python3
"""2a gate G1: initial ice overlap with the grain (H025 vs the far-from-ice H300).

    python g1_overlap.py CASE [CASE ...] [--n 0 1 2]

(a) slab: ice fraction phi_i = 1 - C_S - C_L in a far corner column (x = z = 0.5 d
    from the grain's periodic image) at the grain-top height y_p + d/2;
(b) near grain: phi_i with jfm_reduce.ice() (C_S < 0.05 cutoff, the reduction's
    own definition) summed over |x - X_p| < d/2 + 2h, in grain volumes (V_g = pi/6).
    The H300 grain sits 3 d below the ice, so its value is the grain-representation
    baseline; H025 - H300 is the overlap due to the ice.
Writes ../results/g1_overlap.json.
"""
import argparse, json, math, sys
from pathlib import Path
import h5py, numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / 'tools'))
from registry import find  # noqa: E402
from jfm_reduce import read, grid, grain_pos, ice  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument('cases', nargs='+'); ap.add_argument('--n', type=int, nargs='+', default=[0, 1, 2])
a = ap.parse_args()
out = {}
for case in a.cases:
    run = Path(find(case)[0]['paths']['scratch'])
    g = grid(run); h = g['dx']
    Z, Y, X = np.meshgrid(g['zc'], g['yc'], g['xc'], indexing='ij')   # arrays are [z, y, x]
    for n in a.n:
        P, t = grain_pos(run, n)
        with h5py.File(run / f'Data_{n}.h5', 'r') as f:
            cs = read(f, 'C_S'); cl = read(f, 'C_L')
        phi = ice(cs, cl)
        j = int(np.argmin(abs(g['yc'] - (P[1] + 0.5))))
        slab = float(1 - cs[0, j, 0] - cl[0, j, 0])
        r = np.sqrt((X - P[0])**2 + (Y - P[1])**2 + (Z - P[2])**2)
        near = float(phi[r < 0.5 + 2 * h].sum() * h**3 / (math.pi / 6))
        rec = dict(t=t, y_p=float(P[1]), slab_at_grain_top=slab, near_grain_ice_gv=near)
        out[f'{case}@{n}'] = rec
        print(f'{case:9s} n={n} t={t:.3f} y_p={P[1]:.3f} slab(top)={slab:.3e} near-grain ice={near:.3e} gv', flush=True)
(HERE.parent / 'results').mkdir(exist_ok=True)
(HERE.parent / 'results' / 'g1_overlap.json').write_text(json.dumps(out, indent=1) + '\n')
