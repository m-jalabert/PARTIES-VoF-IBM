#!/usr/bin/env python3
"""Make one neutral sphere buoyant at a restart point (periodic-release runs).

    python bottle_release.py RUN_DIR --rho 0.2 --expect-time T [--target X Y Z]

Reads the restart index K from RUN_DIR/Resume.h5 (a link to Resume_K.h5), checks
that Particle_K.h5 is at time T, picks the neutral sphere (rho_s == 1) whose
centre is closest to the target point (default: centre of the bottom wall),
sets its rho_s to --rho, and appends a line to RUN_DIR/releases.csv.

The untouched file is kept as Particle_K.pre_release.h5. On resume, PARTIES
reads mobile/rho_s and recomputes mass and inertia from it
(ParticleInput_h5_data -> Particle_calc_derived_data), so this edit is the
whole release; the sphere keeps its position and velocity.
"""
import argparse
import math
import os
import re
import shutil
import sys

import h5py
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('--rho', type=float, required=True)
    ap.add_argument('--expect-time', type=float, required=True)
    ap.add_argument('--target', type=float, nargs=3)
    a = ap.parse_args()

    link = os.path.join(a.run, 'Resume.h5')
    k = int(re.fullmatch(r'Resume_(\d+)\.h5', os.readlink(link)).group(1))
    pf = os.path.join(a.run, f'Particle_{k}.h5')
    backup = os.path.join(a.run, f'Particle_{k}.pre_release.h5')
    if os.path.exists(backup):
        sys.exit(f'{backup} exists: index {k} was already released')

    with h5py.File(pf, 'r') as h:
        t = float(h['time'][0])
        X = h['mobile/X'][:]
        rho = h['mobile/rho_s'][:, 0]
        lo = [float(h[f'domain/{c}min'][0]) for c in 'xyz']
        hi = [float(h[f'domain/{c}max'][0]) for c in 'xyz']
    if abs(t - a.expect_time) > 1e-6:
        sys.exit(f'Particle_{k}.h5 is at t = {t!r}, expected {a.expect_time}')

    target = np.array(a.target if a.target else
                      [0.5 * (lo[0] + hi[0]), lo[1], 0.5 * (lo[2] + hi[2])])
    neutral = np.flatnonzero(rho == 1.0)
    if neutral.size == 0:
        sys.exit('no neutral sphere left')
    d = np.linalg.norm(X[neutral] - target, axis=1)
    i = int(neutral[np.argmin(d)])

    shutil.copy2(pf, backup)
    with h5py.File(pf, 'r+') as h:
        h['mobile/rho_s'][i, 0] = a.rho
    with h5py.File(pf, 'r') as h:
        assert h['mobile/rho_s'][i, 0] == a.rho

    log = os.path.join(a.run, 'releases.csv')
    new = not os.path.exists(log)
    with open(log, 'a') as f:
        if new:
            f.write('index,time,particle,x,y,z,distance,rho_s\n')
        f.write(f'{k},{t:.6f},{i},{X[i,0]:.4f},{X[i,1]:.4f},{X[i,2]:.4f},'
                f'{math.dist(X[i], target):.4f},{a.rho}\n')
    print(f'release at t = {t:.4f} (index {k}): particle {i} at '
          f'({X[i,0]:.3f}, {X[i,1]:.3f}, {X[i,2]:.3f}) -> rho_s = {a.rho}')


if __name__ == '__main__':
    main()
