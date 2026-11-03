#!/usr/bin/env python3
"""Exact discrete advective source of the Yang salt inventory (read-only).

  python scripts/salt_advection_budget.py <run> [<run> ...] --out <file.json>

The Yang salt step convects S with the central conservative term of
Conc_set_conv_viscous_central_mixed, conv = div(u S) with face values
S_f = (S_- + S_+)/2, while the inventory the solver audits (SALT_AUDIT,
Conc_salt_inventory) is Q = sum (F + delta) S dv, F the Yang capacity
clamp(C_L + C_S), set to 1 inside the support when yang_support_capacity = 1.
Summation by parts gives the rate at which convection changes Q:

    R_adv = -sum (F + delta) conv dv = sum_faces u_f S_f (W_+ - W_-) dA,

W = F + delta.  R_adv vanishes where W is uniform, so it isolates faces that
cross a capacity gradient: the ice band, or a support rim if W jumps there.
Each saved snapshot is evaluated with the solver's stencil, faces touching the
support (C_S >= 0.05 on either side) are separated from the rest, R_adv is
integrated in time and compared with the SALT_AUDIT history.  A quiescent run
(u = 0) must give exactly zero.
"""
import argparse
import glob
import json
import re
from pathlib import Path

import h5py
import numpy as np

from make_videos_yang import deck

CUTOFF, BLOCK = 0.05, 24


def audit(run):
    """SALT_AUDIT history: times, Q - Q0, phase and salt channels."""
    num = lambda key, line: float(re.search(r'(?:^|\s)' + key + r'=(\S+)', line).group(1))
    q0, rows = None, []
    for line in open(run / 'run.log', errors='replace'):
        if 'SALT_AUDIT start' in line:
            q0 = num('Q0', line)
        elif 'SALT_AUDIT ntime' in line:
            rows.append((num('time', line), num('Q', line), num('phase', line), num('salt', line)))
    if q0 is None:
        return None
    a = np.array(rows)
    return dict(q0=q0, t=a[:, 0], dq=a[:, 1] - q0, phase=a[:, 2], salt=a[:, 3])


def snapshot(path, support_one, delta):
    """R_adv of one Data file, split by face class and by row."""
    with h5py.File(path) as f:
        t = float(f['time'][0])
        nz, ny, nx = (np.array(f['Conc/1'].shape) - 1).tolist()
        dx = float(f['grid/xc'][1] - f['grid/xc'][0])
        dy = float(f['grid/yc'][1] - f['grid/yc'][0]); dz = float(f['grid/zc'][1] - f['grid/zc'][0])
        assert abs(dy - dx) < 1e-12 and abs(dz - dx) < 1e-12, 'uniform grid expected'
        yc = f['grid/yc'][...].ravel()[:ny]
        out = dict(t=t, total=0., support=0., other=0., x=0., y=0., z=0.)
        row = np.zeros(ny); ice_row = np.zeros(ny)
        for j0 in range(0, ny, BLOCK):
            j1 = min(j0 + BLOCK, ny); jt = min(j1 + 1, ny + 1)   # one extra row for the north faces
            cl = f['VOF/C_L'][:nz, j0:jt, :nx]; cs = f['VOF/C_S'][:nz, j0:jt, :nx]
            S = f['Conc/1'][:nz, j0:jt, :nx]
            cap = np.clip(cl + cs, 0., 1.)
            if support_one:
                cap = np.where(cs >= CUTOFF, 1., cap)
            W = cap + delta; sup = cs >= CUTOFF
            n = j1 - j0
            ice_row[j0:j1] = np.clip(1 - cl[:, :n] - cs[:, :n], 0, 1).mean(axis=(0, 2))
            # x faces (periodic): u[..., i+1] is the east face of cell i.
            u = f['u'][:nz, j0:j1, 1:nx + 1]
            Sx, Wx, sx = S[:, :n], W[:, :n], sup[:, :n]
            cx = u * .5 * (Sx + np.roll(Sx, -1, 2)) * (np.roll(Wx, -1, 2) - Wx) * dx * dx
            kx = sx | np.roll(sx, -1, 2)
            # z faces (periodic): w[k+1] is the front face of cell k.
            w = f['w'][1:nz + 1, j0:j1, :nx]
            cz = w * .5 * (Sx + np.roll(Sx, -1, 0)) * (np.roll(Wx, -1, 0) - Wx) * dx * dx
            kz = sx | np.roll(sx, -1, 0)
            # y faces (walls, v = 0 there): v[j+1] is the north face of cell j.
            m = jt - j0 - 1
            v = f['v'][:nz, j0 + 1:j0 + 1 + m, :nx]
            cy = v * .5 * (S[:, :m] + S[:, 1:m + 1]) * (W[:, 1:m + 1] - W[:, :m]) * dx * dx
            ky = sup[:, :m] | sup[:, 1:m + 1]
            for c, k, name in ((cx, kx, 'x'), (cy, ky, 'y'), (cz, kz, 'z')):
                out[name] += float(c.sum()); out['support'] += float(c[k].sum()); out['other'] += float(c[~k].sum())
            row[j0:j1] += cx.sum(axis=(0, 2)) + cz.sum(axis=(0, 2))
            row[j0:j0 + m] += cy.sum(axis=(0, 2))
    out['total'] = out['x'] + out['y'] + out['z']
    crossing = np.where(np.diff(np.sign(ice_row - .5)) != 0)[0]
    y_int = float(np.interp(.5, ice_row[crossing[-1]:crossing[-1] + 2], yc[crossing[-1]:crossing[-1] + 2])) \
        if len(crossing) else float('nan')
    band = np.abs(yc - y_int) <= .3
    out.update(y_interface=y_int, band_rows_fraction=float(row[band].sum() / out['total']) if out['total'] else 0.,
               row_peak_y=float(yc[np.argmax(np.abs(row))]))
    return out


def budget(run):
    run = Path(run)
    d = deck(run / 'parties.inp')
    support_one = int(d.get('yang_support_capacity', [0])[0])
    delta = float(d.get('yang_salt_delta', [1e-6])[0])
    lx = d['xmax'][0] - d['xmin'][0]; lz = d['zmax'][0] - d['zmin'][0]
    snaps = sorted((snapshot(Path(p), support_one, delta) for p in glob.glob(str(run / 'Data_*.h5'))),
                   key=lambda r: r['t'])
    t = np.array([s['t'] for s in snaps]); r = np.array([s['total'] for s in snaps])
    rs = np.array([s['support'] for s in snaps])
    integ = np.r_[0., np.cumsum(.5 * (r[1:] + r[:-1]) * np.diff(t))]
    integ_s = np.r_[0., np.cumsum(.5 * (rs[1:] + rs[:-1]) * np.diff(t))]
    res = dict(run=str(run), area_d2=lx * lz, yang_support_capacity=support_one, delta=delta,
               snapshots=snaps, t=t.tolist(), integral=integ.tolist(), integral_support=integ_s.tolist())
    a = audit(run)
    if a is not None:
        dq = np.interp(t, a['t'], a['dq'], left=0.)
        res.update(q0=a['q0'], audit_dq=dq.tolist(),
                   final=dict(t=float(t[-1]), audit_dq=float(dq[-1]), integral=float(integ[-1]),
                              integral_support=float(integ_s[-1]),
                              integral_over_audit=float(integ[-1] / dq[-1]) if dq[-1] else None,
                              audit_dq_per_d2=float(dq[-1] / (lx * lz)),
                              integral_per_d2=float(integ[-1] / (lx * lz))))
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument('runs', nargs='+', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    res = {}
    for run in a.runs:
        res[run.name] = budget(run)
        f = res[run.name].get('final', {})
        print(f"{run.name}: t={f.get('t', float('nan')):.3f} audit dQ={f.get('audit_dq', float('nan')):+.4e} "
              f"int R_adv={f.get('integral', float('nan')):+.4e} (support faces {f.get('integral_support', float('nan')):+.4e}) "
              f"ratio={f.get('integral_over_audit')}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, allow_nan=True) + '\n')


if __name__ == '__main__':
    main()
