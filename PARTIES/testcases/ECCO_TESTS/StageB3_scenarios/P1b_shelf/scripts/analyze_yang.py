#!/usr/bin/env python3
"""Audit repaired-Yang P1b against its own control and the default baseline.

Read-only simulation analysis. Yang stores liquid salinity: the algorithmic
salt inventory is integral((clip(C_L+C_S,0,1)+delta)*S), including the sediment
extension. S_integral in the existing profiles is unweighted and is not a
Yang conservation diagnostic. Report liquid salt separately. Sample full
fields at the listed times; this does not certify unsampled field extrema.
"""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import analyze_p1b as A
from audit_followup import solver_steps

RUN = A.ROOT / 'run_p1b_yang_21021157'
CONTROL = A.ROOT / 'run_strip24_yang_21019101'
DEFAULT = A.ROOT / 'run_prod_20977443'
DEFAULT_CONTROL = A.ROOT / 'run_ctrl_20977444'
DEPTHS = (2, 4, 6, 8, 12)
SAMPLE_TIMES = (0, 0.7, 1, 2, 4, 6, 8, 9.5, 10.5, 15, 20.5)


def files(run):
    return sorted(run.glob('Data_*.h5'), key=lambda p: int(p.stem.split('_')[-1]))


def inventory_and_health(path):
    """Integrate physical cells in bounded-memory slabs, omitting high planes."""
    row = dict(file=path.name, finite=True, capacity_salt=0., liquid_salt=0.,
               sediment_salt=0., raw_salt=0., speed_max=0., bulk_ice_speed_max=0.)
    for key in ('S', 'tracer', 'T'):
        row[key + '_liquid_min'] = np.inf
        row[key + '_liquid_max'] = -np.inf
    with h5py.File(path) as f:
        row['t'] = float(f['time'][0])
        n = np.array(f['Conc/1'].shape) - 1
        spacing = [np.diff(f['grid/' + axis][...].ravel()) for axis in ('xc', 'yc', 'zc')]
        for widths in spacing:
            assert np.allclose(widths, widths[0], rtol=1e-10, atol=1e-12), 'Uniform-grid audit only'
        dv = float(np.prod([v[0] for v in spacing]))
        for k in range(0, n[0], 16):
            sl = (slice(k, min(k + 16, n[0])), slice(0, n[1]), slice(0, n[2]))
            cs, cl = f['VOF/C_S'][sl], f['VOF/C_L'][sl]
            row['finite'] &= bool(np.isfinite(cs).all() and np.isfinite(cl).all())
            liquid = (cs < .05) & (cl > .95)
            bulk = (np.clip(1 - cs - cl, 0, 1) > .95) & (cs < .001)
            speed2 = np.zeros_like(cs)
            for key in ('u', 'v', 'w'):
                v = f[key][sl]
                row['finite'] &= bool(np.isfinite(v).all())
                speed2 += v * v
            row['speed_max'] = max(row['speed_max'], float(np.sqrt(speed2.max())))
            if bulk.any():
                row['bulk_ice_speed_max'] = max(row['bulk_ice_speed_max'], float(np.sqrt(speed2[bulk].max())))
            for i, key in enumerate(('T', 'S', 'tracer')):
                v = f[f'Conc/{i}'][sl]
                row['finite'] &= bool(np.isfinite(v).all())
                if liquid.any():
                    row[key + '_liquid_min'] = min(row[key + '_liquid_min'], float(v[liquid].min()))
                    row[key + '_liquid_max'] = max(row[key + '_liquid_max'], float(v[liquid].max()))
                if key == 'S':
                    row['capacity_salt'] += float(np.sum((np.clip(cl + cs, 0, 1) + 1e-6) * v) * dv)
                    row['liquid_salt'] += float(np.sum(cl * v) * dv)
                    row['sediment_salt'] += float(np.sum(cs * v) * dv)
                    row['raw_salt'] += float(v.sum() * dv)
    row['ice_speed_ratio'] = row['bulk_ice_speed_max'] / row['speed_max'] if row['speed_max'] else 0.
    return row


def transport(run, control, scale):
    t, y, s = A.profiles(run)
    full_t = t
    tc, yc, sc = A.profiles(control)
    assert np.allclose(y, yc)
    t = t[t <= tc[-1] + 1e-10]
    excess = s['tracer_integral'][:len(t)] - scale * A.at_times(tc, sc['tracer_integral'], t)
    return t, {d: excess[:, A.Y_INT - y > d].sum(1) / A.VG for d in DEPTHS}, (full_t, y, s), (tc, yc, sc)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--skip-frames', action='store_true', help='Reuse yang_frames.json')
    args = p.parse_args(); args.out.mkdir(parents=True, exist_ok=True)
    out = args.out
    A.style()
    case = json.loads((RUN / 'case.json').read_text())
    result = dict(run=str(RUN), control=str(CONTROL), control_area_scale=2304.,
                  resume_job=21061279, initial_job=21021157,
                  resume_elapsed_s=24033, resume_SU=640 * 24033 / 3600,
                  binary_sha256=hashlib.sha256((RUN / 'parties').read_bytes()).hexdigest())
    profiles, grains, transports = {}, {}, {}
    for name, run, control, scale in [('Yang', RUN, CONTROL, 2304.), ('default', DEFAULT, DEFAULT_CONTROL, 1.)]:
        tt, e, prof, ctrl = transport(run, control, scale)
        profiles[name] = prof; transports[name] = (tt, e)
        m = np.loadtxt(run / 'mobile.dat', delimiter=',')
        g = dict(t=m[:, 0], depth=A.Y_INT - m[:, 3], speed=-m[:, 6], gap=m[:, 3] - .5)
        grains[name] = g
        plateau = (g['t'] > 4) & (g['gap'] > 3)
        lands = np.flatnonzero(g['gap'] < .05)
        t, y, s = prof
        ice = s['ice_volume'].sum(1); melt = ice[0] - ice
        result.setdefault('cases', {})[name] = dict(
            final_profile_time=float(t[-1]), final_grain_time=float(g['t'][-1]),
            terminal_speed_m_s=float(g['speed'][plateau].mean() * case['scaling']['U_ref_m_s']),
            terminal_speed_code=float(g['speed'][plateau].mean()),
            contact_time=float(g['t'][lands[0]]) if lands.size else None,
            final_gap=float(g['gap'][-1]), net_melt_d3=float(melt[-1]),
            minimum_net_melt_d3=float(melt.min()),
            net_melt_at_times_d3={str(q): float(np.interp(q, t, melt)) for q in (1, 5, 9.5, 15, 18) if q <= t[-1]},
            wake_ice_below_0p5d_max_d3=float(s['ice_volume'][:, A.Y_INT - y > .5].sum(1).max()),
            transport_final_grain_volumes={str(d): float(e[d][-1]) for d in DEPTHS},
            transport_final_time=float(tt[-1]),
            transport_peak_grain_volumes={str(d): float(e[d].max()) for d in DEPTHS})
        if name == 'Yang':
            tc, yc, sc = ctrl; ci = sc['ice_volume'].sum(1) * scale
            result['control_net_melt_d3'] = float(ci[0] - ci[-1])
        np.savetxt(out / f'yang_excess_{name}.csv', np.c_[tt, *[e[d] for d in DEPTHS]],
                   delimiter=',', header='time,' + ','.join(f'below_{d}d_grain_volumes' for d in DEPTHS), comments='')
    zq = np.linspace(2, 16.49, 1200)
    speeds = {k: np.interp(zq, g['depth'], g['speed']) for k, g in grains.items()}
    result['operator_speed_max_difference_over_peak'] = float(np.abs(speeds['Yang'] - speeds['default']).max() /
                                                             max(v.max() for v in speeds.values()))
    result['transport_at_matched_depth'] = {}
    for depth in (4, 8, 12, 16):
        result['transport_at_matched_depth'][str(depth)] = {
            k: {str(d): float(np.interp(depth, np.interp(tt, grains[k]['t'], grains[k]['depth']), e[d])) for d in DEPTHS}
            for k, (tt, e) in transports.items()}
    result['operator_transport_difference'] = {}
    for d in DEPTHS:
        eq = {k: np.interp(zq, np.interp(tt, grains[k]['t'], grains[k]['depth']), e[d])
              for k, (tt, e) in transports.items()}
        norm = float(np.abs(eq['default']).max())
        result['operator_transport_difference'][str(d)] = dict(
            depth_window=[float(zq[0]), float(zq[-1])], default_peak_grain_volumes=norm,
            max_absolute_difference_grain_volumes=float(np.abs(eq['Yang'] - eq['default']).max()),
            max_difference_over_default_peak=float(np.abs(eq['Yang'] - eq['default']).max() / norm))
    result['standard_budget_output'] = json.loads((RUN / 'budgets_21061279.json').read_text())
    result['standard_budget_output']['salt_note'] = 'Unweighted integral(S); NOT the Yang conserved salt inventory.'

    if args.skip_frames:
        frames = json.loads((out / 'yang_frames.json').read_text())
    else:
        fs = files(RUN); times = []
        for path in fs:
            with h5py.File(path) as f:
                times.append(float(f['time'][0]))
        selected = sorted({int(np.argmin(abs(np.array(times) - t))) for t in SAMPLE_TIMES})
        frames = []
        for i in selected:
            frames.append(inventory_and_health(fs[i]))
            print('Audited', fs[i].name, 't=', frames[-1]['t'], flush=True)
        (out / 'yang_frames.json').write_text(json.dumps(frames, indent=2) + '\n')
    initial = frames[0]['capacity_salt']
    result['salt_capacity'] = dict(definition='integral((clip(C_L+C_S,0,1)+1e-6)*S) over all physical cells',
        initial=initial, final=frames[-1]['capacity_salt'],
        max_relative_drift=float(max(abs(r['capacity_salt'] - initial) for r in frames) / abs(initial)),
        final_absolute_change=float(frames[-1]['capacity_salt'] - initial))
    result['field_health'] = dict(sampled_times=[r['t'] for r in frames],
        finite=all(r['finite'] for r in frames),
        S_liquid_min=min(r['S_liquid_min'] for r in frames), S_liquid_max=max(r['S_liquid_max'] for r in frames),
        tracer_liquid_min=min(r['tracer_liquid_min'] for r in frames),
        max_ice_speed_ratio=max(r['ice_speed_ratio'] for r in frames))
    # Audit the no-grain control independently, at every small stored field.
    control_salt = [inventory_and_health(path) for path in files(CONTROL)]
    c0 = control_salt[0]['capacity_salt']
    result['control_salt_capacity'] = dict(initial_scaled=c0 * 2304,
        final_change_scaled=(control_salt[-1]['capacity_salt'] - c0) * 2304,
        max_relative_drift=max(abs(r['capacity_salt'] - c0) for r in control_salt) / abs(c0))
    (out / 'yang_control_frames.json').write_text(json.dumps(control_salt, indent=2) + '\n')
    with h5py.File(RUN / 'Resume.h5') as f:
        result['checkpoint'] = {key: f[key][...].tolist() for key in ('time', 'ntime', 'noutput')}
        n = abs(int(f['noutput'][0])); tr = float(f['time'][0])
    for stem in ('Data', 'Particle'):
        with h5py.File(RUN / f'{stem}_{n}.h5') as f:
            assert abs(float(f['time'][0]) - tr) < 1e-10, 'Mismatched checkpoint'
    steps = solver_steps(RUN)
    np.savetxt(out / 'yang_pressure_steps.csv', [[r[k] for k in steps[0]] for r in steps],
               delimiter=',', header=','.join(steps[0]), comments='')
    result['pressure_windows'] = {}
    for lo, hi in ((0, 8), (8, 9.2), (9.2, 9.6), (9.6, 10.5), (10.5, 20.6)):
        rr = [r for r in steps if lo <= r['start_t'] < hi]
        result['pressure_windows'][f'{lo}-{hi}'] = dict(steps=len(rr),
            median_pressure_wall_s_per_step=float(np.median([r['pressure_wall_s'] for r in rr])),
            median_max_iterations=float(np.median([r['max_iterations'] for r in rr])),
            calls_at_2000=sum(r['calls_at_2000'] for r in rr),
            max_outer_iteration=max(r['max_outer_iteration'] for r in rr))
    # Cost intervals include field writes, using unchanged output modification times.
    result['interval_cost'] = []
    fs = files(RUN)
    pts = []
    for i in (10, 40, 80, 90, 100, 150, 205):
        path = RUN / f'Data_{i}.h5'
        with h5py.File(path) as f:
            pts.append((float(f['time'][0]), path.stat().st_mtime))
    for (t0, w0), (t1, w1) in zip(pts, pts[1:]):
        result['interval_cost'].append(dict(start_t=t0, end_t=t1, wall_s=w1 - w0,
            SU_per_code_time=640 * (w1 - w0) / 3600 / (t1 - t0)))

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    colors = {'Yang': '#1baf7a', 'default': '#2a78d6'}
    for k, (t, y, s) in profiles.items():
        ax[0, 0].plot(t, s['ice_volume'][0].sum() - s['ice_volume'].sum(1), color=colors[k], label=k)
        g = grains[k]; ax[0, 1].plot(g['depth'], g['speed'], color=colors[k], label=k)
        tt, e = transports[k]
        for d, ls in ((4, '-'), (12, '--')):
            ax[1, 0].plot(np.interp(tt, g['t'], g['depth']), e[d], color=colors[k], ls=ls, label=f'{k}, below {d} d')
    ax[0, 0].set(xlabel='t (code units)', ylabel='net melt (d³)', title='Melting changes sign with Yang')
    ax[0, 1].set(xlim=(2, 16.5), xlabel='grain centre depth (d)', ylabel='settling speed / Uref', title='Grain motion')
    ax[1, 0].set(xlim=(2, 16.5), xlabel='grain centre depth (d)', ylabel='excess tracer (grain volumes)', title='Each run minus its own control')
    ax[1, 1].plot([r['t'] for r in frames], [(r['capacity_salt'] / initial - 1) * 1e6 for r in frames], color=colors['Yang'])
    ax[1, 1].set(xlabel='t (code units)', ylabel='capacity-weighted salt change (ppm)', title='Salt conservation remains open')
    for a in ax.flat:
        if a is not ax[1, 1]: a.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out / 'F11_yang_comparison.png', dpi=160); plt.close(fig)
    (out / 'yang_summary.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2), flush=True)


if __name__ == '__main__':
    main()
