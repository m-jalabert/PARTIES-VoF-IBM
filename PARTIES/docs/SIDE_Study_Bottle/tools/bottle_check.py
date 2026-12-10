#!/usr/bin/env python3
"""Checks for the bottle side-study preflights (3D_PROOF_OF_CONCEPT.md).

    python bottle_check.py identical RUN_A RUN_B          # bit-for-bit, every common dataset
    python bottle_check.py restart RUN_CONT RUN_RESUME     # max |diff| on the outputs both hold
    python bottle_check.py series RUN [--json OUT]         # per-output diagnostics table

'series' reads every Particle_N.h5 (and Data_N.h5 when present) and reports: the large
sphere (largest R) height and vertical speed; the neutral-sphere count, density ratios,
mean vertical speed in the central column r < 1 and in the sidewall band (centre within
0.75 of a sidewall), both with 1.5 < y < Ly - 1.5; the minimum surface gap between
particles and to the walls (negative = overlap); fluid kinetic energy, max |u|, and the
largest net v-flux through a horizontal face plane relative to A*max|v| (closed box:
discrete continuity makes it zero).
"""
import argparse
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np


def outputs(run, prefix):
    out = {}
    for f in Path(run).glob(f'{prefix}_*.h5'):
        m = re.fullmatch(rf'{prefix}_(\d+)\.h5', f.name)
        if m:
            out[int(m.group(1))] = f
    return dict(sorted(out.items()))


def datasets(f):
    names = []
    f.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
    return names


def cmd_identical(a, b, tol=0.0, label='identical'):
    worst, n_cmp, bad = 0.0, 0, []
    for prefix in ('Data', 'Particle'):
        oa, ob = outputs(a, prefix), outputs(b, prefix)
        common = sorted(set(oa) & set(ob))
        if not common:
            print(f'{prefix}: no common outputs'); continue
        for k in common:
            with h5py.File(oa[k], 'r') as fa, h5py.File(ob[k], 'r') as fb:
                na, nb = set(datasets(fa)), set(datasets(fb))
                only = sorted(na ^ nb)
                if only and k == common[0]:
                    print(f'{prefix}: datasets in one run only: {only}')
                for n in sorted(na & nb):
                    xa, xb = fa[n][()], fb[n][()]
                    n_cmp += 1
                    if xa.shape != xb.shape:
                        bad.append(f'{prefix}_{k}:{n} shape {xa.shape} vs {xb.shape}'); continue
                    if tol == 0.0:
                        same = xa.tobytes() == xb.tobytes()
                        if not same:
                            d = float(np.nanmax(np.abs(xa.astype(float) - xb.astype(float))))
                            bad.append(f'{prefix}_{k}:{n} max|diff| {d:.3e}')
                    else:
                        d = float(np.nanmax(np.abs(xa.astype(float) - xb.astype(float)))) if xa.size else 0.0
                        worst = max(worst, d)
                        if d > tol:
                            bad.append(f'{prefix}_{k}:{n} max|diff| {d:.3e}')
        print(f'{prefix}: outputs compared {common}')
    print(f'{n_cmp} dataset comparisons')
    if tol:
        print(f'worst max|diff| {worst:.3e}')
    for line in bad[:40]:
        print('  DIFF', line)
    verdict = 'PASS' if not bad else 'FAIL'
    print(f'{label}: {verdict}')
    return verdict


def box_of(run):
    deck = Path(run, 'parties.inp').read_text()
    get = lambda k: float(re.search(rf'^{k}\s*=\s*(\S+)', deck, re.M).group(1))
    return np.array([get('xmax') - get('xmin'), get('ymax') - get('ymin'), get('zmax') - get('zmin')])


def particle_stats(pf, box):
    with h5py.File(pf, 'r') as f:
        t = float(f['time'][0])
        g = f['mobile']
        R = g['R'][:, 0]
        X, U = g['X'][()], g['U'][()]
        rho = g['rho_s'][:, 0] if 'rho_s' in g else None
    order = np.argsort(np.argsort(-R, kind='stable'), kind='stable')  # rank by size
    big = int(np.argmax(R))
    d = {'t': t, 'N': int(len(R)), 'finite': bool(np.isfinite(X).all() and np.isfinite(U).all())}
    d['big'] = dict(R=float(R[big]), y=float(X[big, 1]), v=float(U[big, 1]),
                    rho=None if rho is None else float(rho[big]))
    if rho is not None:
        d['rho_by_R'] = {f'{r:g}': sorted({float(x) for x in rho[R == r]}) for r in np.unique(R)}
    small = R < R[big]
    if small.any():
        Xs, Us = X[small], U[small]
        rr = np.hypot(Xs[:, 0] - box[0] / 2, Xs[:, 2] - box[2] / 2)
        dwall = np.minimum.reduce([Xs[:, 0], box[0] - Xs[:, 0], Xs[:, 2], box[2] - Xs[:, 2]])
        band = (Xs[:, 1] > 1.5) & (Xs[:, 1] < box[1] - 1.5)
        cen, wal = band & (rr < 1.0), band & (dwall < 0.75)
        d['neutral'] = dict(n=int(small.sum()), mean_v=float(Us[:, 1].mean()),
                            rms_speed=float(np.sqrt((Us ** 2).sum(1).mean())),
                            centre_n=int(cen.sum()), centre_v=float(Us[cen, 1].mean()) if cen.any() else None,
                            wall_n=int(wal.sum()), wall_v=float(Us[wal, 1].mean()) if wal.any() else None)
    # gaps
    gw = np.min(np.concatenate([X - R[:, None], box - X - R[:, None]], axis=1))
    gp = np.inf
    if len(R) > 1:
        D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2) - (R[:, None] + R[None, :])
        np.fill_diagonal(D, np.inf)
        gp = float(D.min())
    d['min_gap_particles'] = gp
    d['min_gap_wall'] = float(gw)
    return d


def fluid_stats(df):
    with h5py.File(df, 'r') as f:
        u, v, w = f['u'][()], f['v'][()], f['w'][()]
        xc, yc = f['grid/xc'][()], f['grid/yc'][()]
    dx = float(np.median(np.diff(xc)))
    inner = (slice(1, -1),) * 3
    ke = 0.5 * float(((u[inner] ** 2 + v[inner] ** 2 + w[inner] ** 2)).sum()) * dx ** 3
    vmax = float(np.abs(v[inner]).max())
    umax = float(max(np.abs(u[inner]).max(), vmax, np.abs(w[inner]).max()))
    # net flux through every interior horizontal v-face plane (interior x,z cells)
    flux = v[1:-1, :, 1:-1].sum(axis=(0, 2)) * dx * dx
    area = (v.shape[0] - 2) * (v.shape[2] - 2) * dx * dx
    rel = float(np.abs(flux[1:-1]).max() / (area * vmax)) if vmax > 0 else 0.0
    return dict(KE=ke, max_speed=umax, max_rel_plane_flux=rel)


def cmd_series(run, json_out=None):
    box = box_of(run)
    po, do = outputs(run, 'Particle'), outputs(run, 'Data')
    rows = []
    for k, pf in po.items():
        r = dict(k=k, **particle_stats(pf, box))
        if k in do:
            try:
                r.update(fluid_stats(do[k]))
            except Exception as e:  # noqa: BLE001 - diagnostics only
                r['fluid_error'] = str(e)
        rows.append(r)
    hdr = f"{'k':>4} {'t':>6} {'N':>4} {'y_big':>7} {'v_big':>8} {'v_cen':>8} {'v_wall':>8} {'gap_p':>8} {'gap_w':>8} {'KE':>9} {'|u|max':>7} {'flux':>8}"
    print(hdr)
    for r in rows:
        n = r.get('neutral', {})
        f = lambda x, p='8.4f': ('{:' + p + '}').format(x) if isinstance(x, (int, float)) and x is not None and np.isfinite(x) else f"{'-':>{p.split('.')[0]}}"
        print(f"{r['k']:>4} {r['t']:6.3f} {r['N']:>4} {r['big']['y']:7.4f} {r['big']['v']:8.4f} "
              f"{f(n.get('centre_v'))} {f(n.get('wall_v'))} {f(r['min_gap_particles'])} {f(r['min_gap_wall'])} "
              f"{f(r.get('KE'), '9.2e')} {f(r.get('max_speed'), '7.3f')} {f(r.get('max_rel_plane_flux'), '8.1e')}")
    if rows and 'rho_by_R' in rows[-1]:
        print('density ratio by radius (last output):', rows[-1]['rho_by_R'])
        print('density ratio by radius (first output):', rows[0]['rho_by_R'])
    print('all finite:', all(r['finite'] for r in rows))
    if json_out:
        Path(json_out).write_text(json.dumps(rows, indent=1, default=float))
    return rows


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('identical'); p.add_argument('a'); p.add_argument('b')
    p = sp.add_parser('restart'); p.add_argument('a'); p.add_argument('b')
    p.add_argument('--tol', type=float, default=1e-10)
    p = sp.add_parser('series'); p.add_argument('run'); p.add_argument('--json')
    a = ap.parse_args()
    if a.cmd == 'identical':
        sys.exit(0 if cmd_identical(a.a, a.b) == 'PASS' else 1)
    if a.cmd == 'restart':
        sys.exit(0 if cmd_identical(a.a, a.b, tol=a.tol, label='restart') == 'PASS' else 1)
    cmd_series(a.run, a.json)


if __name__ == '__main__':
    main()
