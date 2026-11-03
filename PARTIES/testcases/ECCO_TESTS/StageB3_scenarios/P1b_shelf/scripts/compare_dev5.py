#!/usr/bin/env python3
"""Read-only scoring of dev5 (October 26, 2026): do the residual exchanges converge?

  python scripts/compare_dev5.py --dev5 <dev5a dir> [--ref <dev4 A4 dir>] --out <file.json>

Arms: M32_A4 (A4 at 32 cells/d), A6_noseal (A4 with the seal off, 24/d) and the
dev4 A4 reference (24/d).  compare_dev4.py cannot score this round: its
regression step would compare different grids, and it skips arms whose name
does not start with "A".

Declared readouts (make_dev5.py CRITERIA, report section 6):
  * support tracer (grain volumes) and the plug's relative salt change
    dQ_s/Q_s(0) (SALT_AUDIT support=) at t = 2: a residual whose 32/24 ratio is
    <= 3/4 counts as discretization error, and repair32 follows;
  * band convection (salt_advection_budget.py) per d2 at t = 2 <= 9.0e-6 counts
    as discretization error; recorded, not a gate;
  * A6_noseal against A4: support tracer and plug exchange with the seal off;
    band convection expected equal within 5%;
  * salt drift, rigidity, interface, wake ice, settling (32/24 at matched depth,
    2% as in the refinement screen).
The plug's mean-salinity relaxation toward the surrounding water (a shell
R < r <= 1.5 R of non-support cells) is reported for interpretation only.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

import analyze_p1b as A
from compare_dev4 import CUT, VG, deck, field_audit, frames, salt_audit_lines
from salt_advection_budget import budget

DEV4_A4 = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/dev4b_21653656/A4_tau1e-4')
TIMES = (.1, .5, 1., 1.5, 2.)
RATIO, BAND_LIMIT, SEAL_TOL, SETTLE = .75, 9.0e-6, .05, .02


def series(t, v, times):
    # outputs land a few 1e-3 short of the nominal times; np.interp holds the last value
    return {f'{q:.1f}': float(np.interp(q, t, v)) for q in times if q <= t[-1] + .01}


def shell_salinity(path, centre):
    """Mean S of non-support cells with R < r <= 1.5 R around the grain centre."""
    with h5py.File(path) as f:
        n = np.array(f['Conc/1'].shape) - 1
        xc, yc, zc = (f['grid/' + q][...].ravel()[:m] for q, m in (('xc', n[2]), ('yc', n[1]), ('zc', n[0])))
        cx, cy, cz = centre
        j = np.flatnonzero(np.abs(yc - cy) <= .76)
        sl = (slice(0, n[0]), slice(j[0], j[-1] + 1), slice(0, n[2]))
        cs, S = f['VOF/C_S'][sl], f['Conc/1'][sl]
        lx, lz = xc[-1] - xc[0] + (xc[1] - xc[0]), zc[-1] - zc[0] + (zc[1] - zc[0])
        dxp = (xc - cx + lx / 2) % lx - lx / 2      # periodic x and z
        dzp = (zc - cz + lz / 2) % lz - lz / 2
        r = np.sqrt(dzp[:, None, None] ** 2 + (yc[j] - cy)[None, :, None] ** 2 + dxp[None, None, :] ** 2)
        m = (r > .5) & (r <= .75) & (cs < CUT)
        return float(S[m].mean()), float(f['time'][0])


def arm(run):
    d = deck(run / 'parties.inp')
    y_int = float(d['ymin']) + float(d['vof_slab_x0']) * (float(d['ymax']) - float(d['ymin']))
    cpd = float(d['NXM']) / (float(d['xmax']) - float(d['xmin']))
    support_one = int(d.get('yang_support_capacity', '0')) == 1
    rows = [field_audit(Path(f), support_one, y_int, cpd) for f in frames(run)]
    rows.sort(key=lambda r: r['t'])
    au = salt_audit_lines(run)
    start = next(r for r in au if r.get('start'))
    lines = [r for r in au if not r.get('start')]
    ta = np.r_[start['time'], [r['time'] for r in lines]]
    q = np.r_[start['Q0'], [r['Q'] for r in lines]]
    qs = np.r_[start['support'], [r['support'] for r in lines]]
    t, _, s = A.profiles(run)
    sup_tr = s['tracer_support_integral'].sum(1) / VG
    sup_vol = s['support_volume'].sum(1)
    m = np.loadtxt(run / 'mobile.dat', delimiter=',')
    b = budget(run)
    area = b['area_d2']
    tb = np.array(b['t']); ib = np.array(b['integral'])
    e = dict(run=str(run), cells_per_d=cpd, y_interface=y_int,
             support_tracer=series(t, sup_tr, TIMES),
             support_tracer_max=float(np.abs(sup_tr).max()),
             plug_rel_change=series(ta, qs / qs[0] - 1, TIMES),
             support_volume=series(t, sup_vol, TIMES),
             salt_drift_rel=series(ta, q / q[0] - 1, TIMES),
             salt_drift_per_d2=series(ta, (q - q[0]) / area, TIMES),
             band_convection_per_d2=series(tb, ib / area, TIMES),
             band_share_of_drift=b['final'].get('integral_over_audit'),
             band_support_faces=b['final'].get('integral_support'),
             rigidity_max=max(r['ice_speed_ratio'] for r in rows),
             rigidity_early_max=max(r['ice_speed_ratio'] for r in rows if r['t'] <= .7 + 1e-9),
             protrusion_cells_max=max(r.get('protrusion_cells', 0.) for r in rows),
             wake_ice_max=max(r['ice_below_half_d'] for r in rows),
             S_liquid_max=max(r['S_liquid_max'] for r in rows),
             tracer_liquid_min=min(r['tracer_liquid_min'] for r in rows),
             finite=all(r['finite'] for r in rows),
             grain=dict(t=m[:, 0], depth=y_int - m[:, 3], w=-m[:, 6], final_t=float(m[-1, 0]),
                        final_depth=float(y_int - m[-1, 3])))
    # plug relaxation toward the surrounding water (interpretation only)
    relax = {}
    for f in frames(run):
        with h5py.File(f) as h:
            tf = float(h['time'][0])
        if not any(abs(tf - x) < .02 for x in (0., 1., 2.)):
            continue
        k = int(np.argmin(np.abs(m[:, 0] - tf)))
        s_amb, _ = shell_salinity(Path(f), (m[k, 2], m[k, 3], m[k, 4]))
        mean_plug = float(np.interp(tf, ta, qs) / np.interp(tf, t, sup_vol))
        relax[f'{tf:.1f}'] = dict(shell_S=s_amb, plug_mean_S=mean_plug)
    if '0.0' in relax:
        p0 = relax['0.0']['plug_mean_S']
        for v in relax.values():
            v['made_up_fraction'] = (v['plug_mean_S'] - p0) / (v['shell_S'] - p0) if v['shell_S'] != p0 else 0.
    e['plug_relaxation'] = relax
    e['frames'] = rows
    return e


def settling(a, b):
    """Max |w_a - w_b| over the common depth window >= 1 d, over the peak of b."""
    za, wa, zb, wb = a['depth'], a['w'], b['depth'], b['w']
    hi = min(za.max(), zb.max())
    zq = np.linspace(1., hi, 400)
    dw = np.abs(np.interp(zq, za, wa) - np.interp(zq, zb, wb))
    return dict(window=[1., float(hi)], max_rel=float(dw.max() / np.abs(wb).max()))


def ratio(x, y):
    return float(abs(x) / abs(y)) if y else None


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--dev5', type=Path, required=True)
    p.add_argument('--ref', type=Path, default=DEV4_A4)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    arms = {'A4_24': arm(a.ref), 'M32_A4': arm(a.dev5 / 'M32_A4'), 'A6_noseal': arm(a.dev5 / 'A6_noseal')}
    r24, r32, r6 = arms['A4_24'], arms['M32_A4'], arms['A6_noseal']
    T = '2.0'
    scaling = {k: dict(at24=r24[k][T], at32=r32[k][T], ratio_32_24=ratio(r32[k][T], r24[k][T]))
               for k in ('support_tracer', 'plug_rel_change', 'salt_drift_per_d2', 'band_convection_per_d2')}
    startup = dict(at24=r24['support_tracer']['0.1'], at32=r32['support_tracer']['0.1'],
                   ratio_32_24=ratio(r32['support_tracer']['0.1'], r24['support_tracer']['0.1']))
    verdict = dict(
        support_tracer_converges=scaling['support_tracer']['ratio_32_24'] <= RATIO,
        plug_exchange_converges=scaling['plug_rel_change']['ratio_32_24'] <= RATIO,
        band_convection_discretization=abs(scaling['band_convection_per_d2']['at32']) <= BAND_LIMIT,
        settling_32_24=settling(r32['grain'], r24['grain']),
        seal=dict(support_tracer_noseal_over_seal=ratio(r6['support_tracer'][T], r24['support_tracer'][T]),
                  plug_change_noseal_over_seal=ratio(r6['plug_rel_change'][T], r24['plug_rel_change'][T]),
                  band_noseal_over_seal=ratio(r6['band_convection_per_d2'][T], r24['band_convection_per_d2'][T]),
                  settling_noseal_vs_seal=settling(r6['grain'], r24['grain'])))
    verdict['settling_32_24']['passes'] = verdict['settling_32_24']['max_rel'] <= SETTLE
    bn = verdict['seal']['band_noseal_over_seal']
    verdict['seal']['band_equal_within_5pct'] = bn is not None and abs(bn - 1) <= SEAL_TOL
    verdict['repair32_goes'] = verdict['support_tracer_converges'] and verdict['plug_exchange_converges']
    health = {n: {k: e[k] for k in ('rigidity_max', 'rigidity_early_max', 'protrusion_cells_max', 'wake_ice_max',
                                     'S_liquid_max', 'tracer_liquid_min', 'finite', 'band_share_of_drift',
                                     'band_support_faces', 'plug_relaxation')}
              for n, e in arms.items()}
    res = dict(date='2026-10-26 (scorer written before dev5 ran)', criteria=dict(
        ratio=RATIO, band_limit_per_d2=BAND_LIMIT, seal_band_tolerance=SEAL_TOL, settling=SETTLE),
        scaling_at_t2=scaling, startup_capture_t01=startup, verdict=verdict, health=health, arms=arms)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o))
                     + '\n')
    print(json.dumps(dict(scaling_at_t2=scaling, startup_capture_t01=startup, verdict=verdict,
                          health=health), indent=1, default=float))


if __name__ == '__main__':
    main()
