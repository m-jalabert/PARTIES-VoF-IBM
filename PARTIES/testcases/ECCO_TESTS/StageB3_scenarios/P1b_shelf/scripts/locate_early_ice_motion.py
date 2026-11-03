#!/usr/bin/env python3
"""Read-only: where is the early bulk-ice motion, and is it a staggering artifact?

For the first saved frames of a run, compare three measures of bulk-ice speed
relative to the domain maximum:
  audit    same-index face velocities in cells with ice > 0.95, C_S < 0.001
           (the RESULTS_YANG_P2 definition)
  centred  cell-centred speed from the two faces in each direction
  damped   |v| on y-faces the solver actually damps (face ice > 0.9, C_S < 0.05)
All three agreeing rules out a sampling artifact.

  python scripts/locate_early_ice_motion.py <run> --frames 12 --out <json>
"""
import argparse
import glob
import json
import re
from pathlib import Path

import h5py
import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument('run', type=Path)
    p.add_argument('--frames', type=int, default=12)
    p.add_argument('--y-int', type=float, default=20.0)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    files = sorted(glob.glob(str(a.run / 'Data_*.h5')), key=lambda s: int(re.findall(r'_(\d+)\.h5', s)[0]))
    rows = []
    for path in files[1:a.frames]:
        with h5py.File(path) as f:
            t = float(f['time'][0])
            yc = f['grid/yc'][...].ravel()
            xc = f['grid/xc'][...].ravel()
            j0, j1 = np.searchsorted(yc, a.y_int - 1.0), np.searchsorted(yc, a.y_int + 1.5)
            nx = f['u'].shape[2] - 1
            sl = (slice(0, nx), slice(j0 - 1, j1 + 1), slice(0, nx))
            cl, cs = f['VOF/C_L'][sl], f['VOF/C_S'][sl]
            u, v, w = f['u'][sl], f['v'][sl], f['w'][sl]
            dom = 0.0
            for k in range(0, f['v'].shape[0] - 1, 32):
                s2 = sum(f[q][k:k + 32, :-1, :-1] ** 2 for q in ('u', 'v', 'w'))
                dom = max(dom, float(np.sqrt(s2.max())))
        ice = np.clip(1 - cl - cs, 0, 1)
        bulk = (ice > .95) & (cs < .001)
        audit = np.where(bulk, np.sqrt(u ** 2 + v ** 2 + w ** 2), 0)
        k, jj, i = np.unravel_index(audit.argmax(), audit.shape)
        uc = .5 * (u[:, 1:-1, :-1] + u[:, 1:-1, 1:])
        vc = .5 * (v[:, 1:-1, :-1] + v[:, 2:, :-1])
        wc = .5 * (w[:-1, 1:-1, :-1] + w[1:, 1:-1, :-1])
        n = min(uc.shape[0], wc.shape[0])
        centred = np.where(bulk[:n, 1:-1, :-1], np.sqrt(uc[:n] ** 2 + vc[:n] ** 2 + wc[:n] ** 2), 0)
        face_ice = .5 * (ice[:, 1:, :] + ice[:, :-1, :])
        face_cs = .5 * (cs[:, 1:, :] + cs[:, :-1, :])
        damped = np.where((face_ice > .9) & (face_cs < .05), np.abs(v[:, 1:, :]), 0)
        rows.append(dict(t=t, domain_max=dom, audit_ratio=float(audit.max() / dom),
                         centred_ratio=float(centred.max() / dom), damped_face_ratio=float(damped.max() / dom),
                         at_y=float(yc[j0 - 1 + jj]), at_x=float(xc[i]),
                         ice_below_at_above=[float(ice[k, jj - 1, i]), float(ice[k, jj, i]), float(ice[k, jj + 1, i])],
                         uvw=[float(u[k, jj, i]), float(v[k, jj, i]), float(w[k, jj, i])]))
    a.out.write_text(json.dumps(dict(run=str(a.run), rows=rows), indent=2) + '\n')
    for r in rows:
        print(f"t={r['t']:.3f} audit={r['audit_ratio']:.3%} centred={r['centred_ratio']:.3%} "
              f"damped={r['damped_face_ratio']:.3%} y={r['at_y']:.3f} x={r['at_x']:.3f}")


if __name__ == '__main__':
    main()
