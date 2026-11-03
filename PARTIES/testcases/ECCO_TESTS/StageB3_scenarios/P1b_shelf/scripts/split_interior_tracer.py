#!/usr/bin/env python3
"""Read-only: split the profile tracer inventory into grain-interior and fluid parts.

tracer_integral sums tr*dv over ALL cells (sediment support included); the
liquid-weighted columns use C_L*dv over fluid cells (C_S < 0.05) only.  Below
the ice band C_L ~ 1 in fluid, so liquid_volume*mean_tracer is the fluid-only
inventory and the difference is the tracer stored inside the grain support.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf')
RUNS = {'24': ROOT / 'run_p1b_yang_21021157', '32': ROOT / 'run_p2_yang_short_21093999'}
CTRL = {'24': ROOT / 'run_strip24_yang_21019101', '32': ROOT / 'run_strip32_yang_short_21093997'}
Y_INT, VG = 20.0, np.pi / 6
DEPTHS = (2, 4, 6, 8, 12)


def profiles(run):
    a = pd.read_csv(run / 'ecco_profiles.csv')
    ny = a['y'].nunique()
    blocks = []
    for t, b in a.groupby('time', sort=True):
        b = b.iloc[-ny:]
        if len(b) == ny:
            blocks.append(b.sort_values('y'))
    t = np.array([b['time'].iloc[0] for b in blocks])
    y = blocks[0]['y'].to_numpy()
    s = {k: np.array([b[k].to_numpy() for b in blocks]) for k in a.columns}
    return t, y, s


def at_times(ts, f, tn):
    return np.array([np.interp(tn, ts, f[:, j]) for j in range(f.shape[1])]).T


def grain(run):
    m = np.loadtxt(run / 'mobile.dat', delimiter=',')
    return dict(t=m[:, 0], z=Y_INT - m[:, 3], gap=m[:, 3] - 0.5)


def deck_area(run):
    d = {}
    for line in (run / 'parties.inp').read_text().splitlines():
        if '=' in line and not line.strip().startswith('#'):
            k, v = line.split('=', 1)
            d[k.strip()] = v.strip()
    return (float(d['xmax']) - float(d['xmin'])) * (float(d['zmax']) - float(d['zmin']))


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    res = {}
    E = {}
    G = {k: grain(r) for k, r in RUNS.items()}
    for k in RUNS:
        t, y, s = profiles(RUNS[k])
        tc, yc, sc = profiles(CTRL[k])
        assert np.allclose(y, yc)
        scale = deck_area(RUNS[k]) / deck_area(CTRL[k])
        tt = t[t <= tc[-1] + 1e-9]
        n = len(tt)
        fluid = (s['liquid_volume'] * np.nan_to_num(s['mean_tracer']))[:n]
        allc = s['tracer_integral'][:n]
        cfluid = scale * at_times(tc, sc['liquid_volume'] * np.nan_to_num(sc['mean_tracer']), tt)
        call = scale * at_times(tc, sc['tracer_integral'], tt)
        below2 = Y_INT - y > 2
        interior = (allc - fluid)[:, below2].sum(1) / VG
        ctrl_gap = (call - cfluid)[:, below2].sum(1) / VG
        E[k] = dict(t=tt,
                    all={d: (allc - call)[:, Y_INT - y > d].sum(1) / VG for d in DEPTHS},
                    fluid={d: (fluid - cfluid)[:, Y_INT - y > d].sum(1) / VG for d in DEPTHS},
                    interior=interior)
        res[k] = dict(scale=scale,
                      interior_grain_volumes_at=dict((f'{q:g}', float(np.interp(q, tt, interior)))
                                                     for q in (0.05, 0.5, 1, 2, 4, 6, 8)),
                      control_all_minus_fluid_below2d_max=float(abs(ctrl_gap).max()))
        np.savetxt(out / f'interior_{k}.csv', np.c_[tt, interior, ctrl_gap], delimiter=',',
                   header='time,grain_support_tracer_grain_volumes,control_all_minus_fluid', comments='')
    tend = min(E[k]['t'][-1] for k in E)
    zhi = min(float(g['z'][g['gap'] >= 3].max()) for g in G.values())
    zhi = min(zhi, *[float(np.interp(tend, g['t'], g['z'])) for g in G.values()])
    zq = np.linspace(2, zhi, 1200)
    res['window'] = [2.0, zhi]
    for kind in ('all', 'fluid'):
        res[kind] = {}
        for d in DEPTHS:
            c = {k: np.interp(zq, np.interp(E[k]['t'], G[k]['t'], G[k]['z']), E[k][kind][d]) for k in RUNS}
            norm = float(abs(c['24']).max())
            delta = abs(c['32'] - c['24'])
            res[kind][str(d)] = dict(peak24=norm, peak32=float(abs(c['32']).max()),
                                     max_diff=float(delta.max()), normalized=float(delta.max() / norm),
                                     at_depth=float(zq[delta.argmax()]))
            np.savetxt(out / f'matched_{kind}_below_{d}d.csv', np.c_[zq, c['24'], c['32']], delimiter=',',
                       header='grain_depth_d,24,32', comments='')
    gi = {k: np.interp(zq, np.interp(E[k]['t'], G[k]['t'], G[k]['z']), E[k]['interior']) for k in RUNS}
    res['interior_matched'] = {k: {f'{q:g}': float(np.interp(q, zq, gi[k])) for q in (2, 4, 8, 12, 16) if q <= zhi}
                               for k in RUNS}
    (out / 'interior_tracer.json').write_text(json.dumps(res, indent=2) + '\n')
    print(json.dumps(res, indent=2))


if __name__ == '__main__':
    main()
