#!/usr/bin/env python3
"""Read-only refinement screen of the repaired P1b pair (grain-support repair, build_v4).

  python scripts/compare_repair_p2.py --run24 <dir> --run32 <dir> --ctrl24 <dir> --ctrl32 <dir> \
      --out <new dir> [--profiles-only]

Same matched-depth method and thresholds as compare_yang_p2.py (October 6):
settling 2%, penetration 5% (scored when the 24-cell peak >= 0.1 grain
volumes), liquid-weighted flux profiles 5%.  Differences from October 6:
  * penetration is scored on FLUID cells (profile column tracer_fluid_integral);
    the all-cell metric and the support content are reported beside it;
  * salt conservation uses the solver's own inventory (profile column
    salt_inventory, capacity 1 inside the support), not a post-hoc C_L+C_S;
  * field health samples use the same support convention.
Each grain run is subtracted from its own strip control at matching times.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

import analyze_p1b as A
from compare_p2 import grain
from compare_yang_p2 import geometry, row_at
from make_videos_yang import deck
from analyze_yang import files

DEPTHS = (2, 4, 6, 8, 12)
SAMPLES = (0, .1, .2, .3, .5, .7, 1, 2, 4, 6, 8, 8.3)


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, default=float) + '\n')


def health(path):
    """Physical-cell slabs; capacity 1 in the support (yang_support_capacity = 1)."""
    row = dict(file=path.name, finite=True, salt_inventory=0., speed_max=0., bulk_ice_speed_max=0.,
               S_liquid_max=-np.inf, S_liquid_min=np.inf, tracer_liquid_min=np.inf,
               tracer_physical_min=np.inf, tracer_support=0., tracer_negative_physical_d3=0.)
    with h5py.File(path) as f:
        row['t'] = float(f['time'][0])
        n = np.array(f['Conc/1'].shape) - 1
        dx = float(f['grid/xc'][1] - f['grid/xc'][0]); dv = dx ** 3
        for k in range(0, n[0], 16):
            sl = (slice(k, min(k + 16, n[0])), slice(0, n[1]), slice(0, n[2]))
            cs, cl = f['VOF/C_S'][sl], f['VOF/C_L'][sl]
            S, tr = f['Conc/1'][sl], f['Conc/2'][sl]
            support = cs >= .05
            physical = ~support
            liquid = physical & (cl > .95)
            bulk = (np.clip(1 - cs - cl, 0, 1) > .95) & (cs < .001)
            cap = np.where(support, 1.0, np.clip(cl + cs, 0, 1))
            speed2 = sum(f[q][sl] ** 2 for q in ('u', 'v', 'w'))
            row['finite'] &= bool(np.isfinite(cs).all() and np.isfinite(cl).all() and np.isfinite(S).all()
                                  and np.isfinite(tr).all() and np.isfinite(speed2).all())
            row['salt_inventory'] += float(((cap + 1e-6) * S).sum() * dv)
            row['speed_max'] = max(row['speed_max'], float(np.sqrt(speed2.max())))
            if bulk.any():
                row['bulk_ice_speed_max'] = max(row['bulk_ice_speed_max'], float(np.sqrt(speed2[bulk].max())))
            if liquid.any():
                row['S_liquid_max'] = max(row['S_liquid_max'], float(S[liquid].max()))
                row['S_liquid_min'] = min(row['S_liquid_min'], float(S[liquid].min()))
                row['tracer_liquid_min'] = min(row['tracer_liquid_min'], float(tr[liquid].min()))
            row['tracer_physical_min'] = min(row['tracer_physical_min'], float(tr[physical].min()))
            row['tracer_negative_physical_d3'] += float(-np.minimum(tr[physical], 0).sum() * dv)
            row['tracer_support'] += float(tr[support].sum() * dv)
    row['ice_speed_ratio'] = row['bulk_ice_speed_max'] / row['speed_max'] if row['speed_max'] else 0.
    return row


def main():
    p = argparse.ArgumentParser()
    for k in ('run24', 'run32', 'ctrl24', 'ctrl32'):
        p.add_argument('--' + k, type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--profiles-only', action='store_true')
    a = p.parse_args()
    out = a.out; out.mkdir(parents=True, exist_ok=True)
    RUNS = {'24': a.run24, '32': a.run32}
    CTRL = {'24': a.ctrl24, '32': a.ctrl32}
    P = {k: A.profiles(r) for k, r in RUNS.items()}
    C = {k: A.profiles(r) for k, r in CTRL.items()}
    G = {k: grain(r) for k, r in RUNS.items()}
    decks = {k: deck(r / 'parties.inp') for k, r in RUNS.items()}
    for k in RUNS:
        assert decks[k].get('yang_support_capacity') == [1] and decks[k].get('sediment_scalar_seal') == [1], k
        assert 'tracer_fluid_integral' in P[k][2], k
        # A no-grain control has no support, so its fluid and all-cell tracer
        # are the same; older strip controls (build_v3) lack the new columns.
        if 'tracer_fluid_integral' not in C[k][2]:
            C[k][2]['tracer_fluid_integral'] = C[k][2]['tracer_integral']
            C[k][2]['tracer_support_integral'] = np.zeros_like(C[k][2]['tracer_integral'])
    res = dict(runs={k: str(v) for k, v in RUNS.items()}, controls={k: str(v) for k, v in CTRL.items()},
               keys={k: {q: decks[k].get(q) for q in ('yang_support_capacity', 'sediment_scalar_seal',
                                                       'sediment_tracer_init_zero', 'ice_phase_advection',
                                                       'darcy_tau')} for k in RUNS},
               transport={'fluid': {}, 'all': {}}, flux={}, salt={}, net_melt={}, wake_ice={},
               support_tracer={}, interface={}, grain={})
    E = {}
    for k in RUNS:
        d, dc = decks[k], deck(CTRL[k] / 'parties.inp')
        scale = (d['xmax'][0] - d['xmin'][0]) * (d['zmax'][0] - d['zmin'][0]) / (
            (dc['xmax'][0] - dc['xmin'][0]) * (dc['zmax'][0] - dc['zmin'][0]))
        t, y, s = P[k]; tc, yc, sc = C[k]
        assert np.allclose(y, yc)
        tt = t[t <= tc[-1] + 1e-9]; n = len(tt)
        E[k] = dict(t=tt)
        for kind, col in (('fluid', 'tracer_fluid_integral'), ('all', 'tracer_integral')):
            diff = s[col][:n] - scale * A.at_times(tc, sc[col], tt)
            E[k][kind] = {dd: diff[:, A.Y_INT - y > dd].sum(1) / A.VG for dd in DEPTHS}
        E[k]['support'] = s['tracer_support_integral'][:n].sum(1) / A.VG
        q = s['salt_inventory'].sum(1)
        qc = sc['salt_inventory'].sum(1) if 'salt_inventory' in sc else None
        res['salt'][k] = dict(profile_max_rel_drift=float(np.max(np.abs(q / q[0] - 1))),
                              control_profile_max_rel_drift=(float(np.max(np.abs(qc / qc[0] - 1)))
                                                             if qc is not None else None),
                              final_rel=float(q[-1] / q[0] - 1))
        melt = s['ice_volume'][0].sum() - s['ice_volume'].sum(1)
        cmelt = scale * (sc['ice_volume'][0].sum() - sc['ice_volume'].sum(1))
        res['net_melt'][k] = dict(final_t=float(t[-1]), final_d3=float(melt[-1]),
                                  control_at_final_d3=float(np.interp(t[-1], tc, cmelt)))
        res['wake_ice'][k] = dict(max_d3=float(s['ice_volume'][:, A.Y_INT - y > .5].sum(1).max()))
        res['support_tracer'][k] = dict(max_abs_grain_volumes=float(np.abs(E[k]['support']).max()))
    tend = min(E[k]['t'][-1] for k in E)
    zhi = min(float(g['z'][g['gap'] >= 3].max()) for g in G.values())
    zhi = min(zhi, *[float(np.interp(tend, g['t'], g['z'])) for g in G.values()])
    zq = np.linspace(2, zhi, 1200)
    w = {k: np.interp(zq, g['z'], g['w']) for k, g in G.items()}
    peak = max(float(v.max()) for v in w.values()); dw = np.abs(w['32'] - w['24'])
    res['settling'] = dict(window=[2., zhi], max_difference_over_peak=float(dw.max() / peak),
                           passes=bool(dw.max() / peak <= .02))
    for kind in ('fluid', 'all'):
        for dd in DEPTHS:
            c = {k: np.interp(zq, np.interp(E[k]['t'], G[k]['t'], G[k]['z']), E[k][kind][dd]) for k in RUNS}
            norm = float(abs(c['24']).max()); delta = abs(c['32'] - c['24'])
            res['transport'][kind][str(dd)] = dict(peak24=norm, peak32=float(abs(c['32']).max()),
                max_difference=float(delta.max()), normalized=float(delta.max() / norm) if norm else None,
                at_depth=float(zq[delta.argmax()]), scored=bool(norm >= .1))
            np.savetxt(out / f'repair_matched_{kind}_below_{dd}d.csv', np.c_[zq, c['24'], c['32']],
                       delimiter=',', header='grain_depth_d,24,32', comments='')
    scored = [r['normalized'] for r in res['transport']['fluid'].values() if r['scored']]
    res['transport_verdict'] = dict(metric='fluid cells', criterion=.05, worst=max(scored),
                                    passes=bool(max(scored) <= .05))
    for depth in (4., 8., 12., 16.):
        if depth > zhi:
            continue
        times = {k: float(np.interp(depth, g['z'], g['t'])) for k, g in G.items()}
        yy = P['32'][1]; sel = (A.Y_INT - yy > 2) & (yy > 3.5)
        entry = {}
        for field in ('flux_vT', 'flux_vS', 'flux_vtracer'):
            v = {k: row_at(*P[k], field, times[k], yy) for k in RUNS}
            mask = sel & np.isfinite(v['24']) & np.isfinite(v['32'])
            scale = max(float(abs(v[k][mask]).max()) for k in RUNS)
            delta = abs(v['32'][mask] - v['24'][mask])
            entry[field] = dict(scale=scale, max_abs=float(delta.max()),
                                normalized=float(delta.max() / scale) if scale else None)
        res['flux'][str(depth)] = entry
    nf = [v['normalized'] for r in res['flux'].values() for v in r.values() if v['normalized'] is not None]
    res['flux_verdict'] = dict(criterion=.05, worst=max(nf), passes=bool(max(nf) <= .05))
    for k, run in RUNS.items():
        geo = []
        for path in files(run):
            with h5py.File(path) as f:
                tf = float(f['time'][0])
            if tf <= tend + .01:
                geo.append(geometry(path))
        save(out / f'repair_interface_{k}.json', geo)
        worst = max(geo, key=lambda r: r['downward_protrusion_d'])
        res['interface'][k] = dict(max_downward_protrusion_d=worst['downward_protrusion_d'],
                                   max_protrusion_um=worst['downward_protrusion_d'] * 200,
                                   at_t=worst['t'], cells=worst['downward_protrusion_d'] * int(k))
        g = G[k]
        res['grain'][k] = dict(final_t=float(g['t'][-1]), final_gap_d=float(g['gap'][-1]))
    save(out / 'repair_summary.json', res)
    if not a.profiles_only:
        res['health'] = {}
        for k, run in RUNS.items():
            fs = files(run); ft = []
            for path in fs:
                with h5py.File(path) as f:
                    ft.append(float(f['time'][0]))
            sel = sorted({int(np.argmin(abs(np.array(ft) - q))) for q in SAMPLES})
            rows = [health(fs[i]) for i in sel]
            save(out / f'repair_frames_{k}.json', rows)
            q0 = rows[0]['salt_inventory']
            res['health'][k] = dict(times=[r['t'] for r in rows], finite=all(r['finite'] for r in rows),
                field_salt_max_rel_drift=max(abs(r['salt_inventory'] / q0 - 1) for r in rows),
                S_liquid_max=max(r['S_liquid_max'] for r in rows),
                tracer_liquid_min=min(r['tracer_liquid_min'] for r in rows),
                tracer_physical_min=min(r['tracer_physical_min'] for r in rows),
                tracer_negative_physical_d3=max(r['tracer_negative_physical_d3'] for r in rows),
                tracer_support_max_grain_volumes=max(abs(r['tracer_support']) for r in rows) / A.VG,
                ice_ratio_max=max(r['ice_speed_ratio'] for r in rows),
                ice_ratio_by_time={f"{r['t']:.3f}": r['ice_speed_ratio'] for r in rows})
        save(out / 'repair_summary.json', res)
    brief = {q: res[q] for q in ('settling', 'transport_verdict', 'flux_verdict', 'salt', 'net_melt',
                                 'wake_ice', 'support_tracer', 'interface')}
    if 'health' in res:
        brief['health'] = {k: {q: v for q, v in h.items() if q not in ('times', 'ice_ratio_by_time')}
                           for k, h in res['health'].items()}
    print(json.dumps(brief, indent=1, default=float))


if __name__ == '__main__':
    main()
