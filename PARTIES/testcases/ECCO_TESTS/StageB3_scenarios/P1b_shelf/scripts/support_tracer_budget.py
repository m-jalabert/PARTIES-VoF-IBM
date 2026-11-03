#!/usr/bin/env python3
"""Read-only: how does tracer get into the sealed sediment support?

  python scripts/support_tracer_budget.py <run> [<run> ...] --out <file.json>

The support is M = (C_S >= 0.05).  With the seal its faces carry no diffusion,
so its tracer content changes only by
  * convection across support faces (not sealed): with the solver's central
    stencil, R_conv = -sum_M conv dv = sum_faces q_f (M_+ - M_-) dA,
    q_f = u_f (c_- + c_+)/2, evaluated exactly on each snapshot;
  * cells switching into or out of M as the grain moves (the remainder).
R_conv is split by face position relative to the grain centre (upper and lower
hemisphere) and by sign (into / out of the support).  The content history comes
from the profile column tracer_support_integral.
"""
import argparse
import glob
import json
from pathlib import Path

import h5py
import numpy as np

import analyze_p1b as A

CUTOFF, BLOCK = 0.05, 24


def snapshot(path, yc_grain):
    with h5py.File(path) as f:
        t = float(f['time'][0])
        nz, ny, nx = (np.array(f['Conc/2'].shape) - 1).tolist()
        dx = float(f['grid/xc'][1] - f['grid/xc'][0])
        yc = f['grid/yc'][...].ravel()[:ny]
        yv = f['grid/yv'][...].ravel()[:ny + 1]
        j = np.flatnonzero(np.abs(yc - yc_grain(t)) <= .6)
        j0, j1 = max(j[0] - 1, 0), min(j[-1] + 2, ny)
        cs = f['VOF/C_S'][:nz, j0:j1 + 1, :nx]; c = f['Conc/2'][:nz, j0:j1 + 1, :nx]
        u = f['u'][:nz, j0:j1, 1:nx + 1]; w = f['w'][1:nz + 1, j0:j1, :nx]
        v = f['v'][:nz, j0 + 1:j1 + 1, :nx]
    M = (cs >= CUTOFF).astype(float); n = j1 - j0
    yg = yc_grain(t)
    out = dict(t=t, upper_in=0., upper_out=0., lower_in=0., lower_out=0.,
               content=float((c[:, :n] * M[:, :n]).sum() * dx ** 3))
    Mn, cn = M[:, :n], c[:, :n]
    terms = []
    for axis, vel in ((2, u), (0, w)):
        q = vel * .5 * (cn + np.roll(cn, -1, axis))
        terms.append((q * (np.roll(Mn, -1, axis) - Mn), np.broadcast_to(yc[j0:j1][None, :, None], q.shape)))
    q = v * .5 * (c[:, :n] + c[:, 1:n + 1])
    terms.append((q * (M[:, 1:n + 1] - M[:, :n]), np.broadcast_to(yv[j0 + 1:j1 + 1][None, :, None], q.shape)))
    for r, yf in terms:
        r = r * dx * dx
        up = yf >= yg
        out['upper_in'] += float(r[up & (r > 0)].sum()); out['upper_out'] += float(r[up & (r < 0)].sum())
        out['lower_in'] += float(r[~up & (r > 0)].sum()); out['lower_out'] += float(r[~up & (r < 0)].sum())
    out['total'] = out['upper_in'] + out['upper_out'] + out['lower_in'] + out['lower_out']
    return out


def budget(run):
    run = Path(run)
    m = np.loadtxt(run / 'mobile.dat', delimiter=',')
    yc_grain = lambda t: float(np.interp(t, m[:, 0], m[:, 3]))
    snaps = sorted((snapshot(Path(p), yc_grain) for p in glob.glob(str(run / 'Data_*.h5'))), key=lambda s: s['t'])
    t = np.array([s['t'] for s in snaps])
    cum = lambda k: np.r_[0., np.cumsum(.5 * (np.array([s[k] for s in snaps])[1:] +
                                              np.array([s[k] for s in snaps])[:-1]) * np.diff(t))]
    tp, _, sp = A.profiles(run)
    content = np.interp(t, tp, sp['tracer_support_integral'].sum(1))
    conv = cum('total')
    res = dict(run=str(run), t=t.tolist(), content_gv=(content / A.VG).tolist(),
               convection_cum_gv=(conv / A.VG).tolist(),
               switching_cum_gv=((content - content[0] - conv) / A.VG).tolist(),
               parts_cum_gv={k: (cum(k) / A.VG).tolist() for k in ('upper_in', 'upper_out', 'lower_in', 'lower_out')},
               snapshots=snaps)
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument('runs', nargs='+', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    res = {}
    for run in a.runs:
        r = budget(run); res[run.name] = r
        for q in (.1, .5, 1., 2.):
            i = int(np.argmin(np.abs(np.array(r['t']) - q)))
            parts = {k: round(v[i], 4) for k, v in r['parts_cum_gv'].items()}
            print(f"{run.name} t={r['t'][i]:.2f} content={r['content_gv'][i]:.4f} conv={r['convection_cum_gv'][i]:+.4f} "
                  f"switch={r['switching_cum_gv'][i]:+.4f} {parts}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    main()
