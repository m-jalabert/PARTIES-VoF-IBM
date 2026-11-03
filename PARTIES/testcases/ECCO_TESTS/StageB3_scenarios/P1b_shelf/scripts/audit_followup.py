#!/usr/bin/env python3
"""Audit saved P2 transport, scalar fluxes, sampling and pressure-solver cost.

No solver runs or submissions. Reuses the verified frame audit in p2_summary.json.
Writes followup_audit.json, CSVs and F9/F10 to --out.
"""
import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import analyze_p1b as A
import compare_p2 as P


def solver_steps(run):
    rows, row = [], None
    iteration = re.compile(r'!!! Iteration (\d+), dt = ([\deE.+-]+), time = ([\deE.+-]+)')
    hypre = re.compile(r'\[HYPRE-CPU\].*?after (\d+) iterations \| wall ([\deE.+-]+) s')
    divergence = re.compile(r'Maximum Velocity Divergence: ([\deE.+-]+) at poisson iteration iteration (\d+)')
    for line in (run / 'run.log').open():
        m = iteration.search(line)
        if m:
            if row is not None:
                rows.append(row)
            row = dict(step=int(m[1]), start_t=float(m[3]), dt=float(m[2]), calls=0,
                       pressure_wall_s=0., max_iterations=0, calls_at_2000=0,
                       max_outer_iteration=0, max_divergence=0.)
        if row is None:
            continue
        m = hypre.search(line)
        if m:
            n = int(m[1]); row['calls'] += 1
            row['pressure_wall_s'] += float(m[2])
            row['max_iterations'] = max(n, row['max_iterations'])
            row['calls_at_2000'] += int(n >= 2000)
        m = divergence.search(line)
        if m:
            row['max_divergence'] = max(row['max_divergence'], float(m[1]))
            row['max_outer_iteration'] = max(row['max_outer_iteration'], int(m[2]))
    if row is not None:
        rows.append(row)
    return [r for r in rows if r['calls']]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(); args.out.mkdir(parents=True, exist_ok=True)
    A.style()
    res = {}
    data = {k: P.excess(k) for k in P.RUNS}
    grains = {k: P.grain(v) for k, v in P.RUNS.items()}
    profiles = {k: A.profiles(v) for k, v in P.RUNS.items()}
    zg = {k: np.interp(v[0], grains[k]['t'], grains[k]['z']) for k, v in data.items()}
    zq = np.linspace(2, 16.49, 1200)
    res['transport_sampling'] = {}
    for depth in P.EXCESS_DEPTHS:
        f = {k: np.interp(zq, zg[k], v[3][depth]) for k, v in data.items()}
        norm = np.max(np.abs(np.interp(data['P2'][0], data['P1b'][0], data['P1b'][3][depth])))
        p2coarse = np.interp(zq, zg['P2'][::2], data['P2'][3][depth][::2])
        err = np.abs(f['P2'] - f['P1b'])
        i = int(np.argmax(err))
        res['transport_sampling'][f'below_{depth}d'] = dict(
            normalized_difference=float(err[i] / norm), grain_depth_at_max=float(zq[i]),
            P2_sampling_change_normalized=float(np.max(np.abs(p2coarse - f['P2'])) / norm),
            peak_scale_grain_volumes=float(norm))
        np.savetxt(args.out / f'p2_transport_below_{depth}d.csv',
                   np.c_[zq, f['P1b'], f['P2'], p2coarse], delimiter=',',
                   header='grain_depth_d,P1b_grain_volumes,P2_grain_volumes,P2_coarsened_profile_sampling', comments='')

    # Liquid covariance fluxes at matched grain depths. The background is quiescent.
    res['flux_at_matched_depth'] = {}
    for depth in (4., 8., 12., 16.):
        fields, times = {}, {}
        for k, (tt, yy, ss) in profiles.items():
            times[k] = float(np.interp(depth, grains[k]['z'], grains[k]['t']))
            fields[k] = {key: A.at_times(tt, ss[key], [times[k]])[0]
                         for key in ('flux_vT', 'flux_vS', 'flux_vtracer')}
        y2 = profiles['P2'][1]; sel = (A.Y_INT - y2 > 2) & (y2 > 3.5)
        row = {}
        for key in fields['P1b']:
            f1 = np.interp(y2, profiles['P1b'][1], fields['P1b'][key])
            f2 = fields['P2'][key]
            scale = float(max(np.abs(f1[sel]).max(), np.abs(f2[sel]).max()))
            row[key] = dict(peak_scale=scale, max_absolute_difference=float(np.abs(f2[sel] - f1[sel]).max()),
                            normalized_difference=float(np.abs(f2[sel] - f1[sel]).max() / scale) if scale > 1e-12 else None)
        res['flux_at_matched_depth'][f'{depth:g}d'] = dict(times=times, profiles=row)

    steps = solver_steps(P.RUNS['P2'])
    np.savetxt(args.out / 'p2_pressure_steps.csv', np.array([[r[k] for k in steps[0]] for r in steps]),
               delimiter=',', header=','.join(steps[0]), comments='')
    res['pressure_windows'] = {}
    for lo, hi in ((0., 8.), (8., 9.2), (9.2, 9.4), (9.4, 9.6), (9.6, 10.)):
        rr = [r for r in steps if lo <= r['start_t'] < hi]
        res['pressure_windows'][f'{lo:g}-{hi:g}'] = dict(
            steps=len(rr), median_pressure_wall_s_per_step=float(np.median([r['pressure_wall_s'] for r in rr])),
            median_max_iterations=float(np.median([r['max_iterations'] for r in rr])),
            calls_at_2000=sum(r['calls_at_2000'] for r in rr),
            max_outer_iteration=max(r['max_outer_iteration'] for r in rr))
    capped = [r for r in steps if r['calls_at_2000']]
    res['first_pressure_call_at_2000'] = capped[0] if capped else None

    # Output modification times supply an independent elapsed-cost check, including I/O.
    checkpoints = []
    for n in (30, 40, 45, 46, 47, 48, 49):
        path = P.RUNS['P2'] / f'Data_{n}.h5'
        with h5py.File(path) as f:
            t = float(f['time'][0])
        checkpoints.append((t, path.stat().st_mtime))
    res['output_interval_cost'] = []
    for (t0, w0), (t1, w1) in zip(checkpoints, checkpoints[1:]):
        wall = w1 - w0
        res['output_interval_cost'].append(dict(start_t=t0, end_t=t1, wall_s=wall,
                                               SU=512 * wall / 3600, SU_per_code_time=512 * wall / 3600 / (t1 - t0)))
    last = res['output_interval_cost'][-1]
    res['P2_finish_cost'] = dict(
        target_t=12., last_interval_rate_SU_per_code_time=last['SU_per_code_time'],
        constant_last_rate_to_t12_SU=(12 - last['end_t']) * last['SU_per_code_time'],
        note='Extrapolation of latest output interval, not a bound: near-wall solver cost may change. Includes writes; original modification times required.')

    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2))
    for depth, ls in ((4, '-'), (8, '--'), (12, ':')):
        for k in data:
            ax[0].plot(zg[k], data[k][3][depth], color=P.COL[k], ls=ls,
                       label=f'{P.LAB[k]}, below {depth} d')
    ax[0].set(xlim=(2, 16.5), xlabel='grain centre depth (d)', ylabel='excess tracer (grain volumes)',
              title='a  Transport at comparable grain positions'); ax[0].legend(fontsize=7)
    for k in data:
        tt, z, d, _ = data[k]; t = np.interp(12.25, grains[k]['z'], grains[k]['t'])
        row = A.at_times(tt, d, [t])[0] / abs(z[1] - z[0]) / A.VG
        ax[1].plot(z, row, color=P.COL[k], label=P.LAB[k])
    ax[1].axvline(12, color=A.INK2, ls=':'); ax[1].set(xlim=(8, 15), ylim=(-.03, .45), xlabel='depth below ice (d)',
        ylabel='excess tracer per depth (grain volumes / d)', title='b  Grain at 12.25 d: deep trail'); ax[1].legend()
    fig.tight_layout(); fig.savefig(args.out / 'F9_p2_transport_audit.png', dpi=160); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2))
    t = np.array([r['start_t'] for r in steps])
    ax[0].semilogy(t, [r['pressure_wall_s'] for r in steps], color=P.COL['P2'])
    ax[0].set(xlabel='t (code units)', ylabel='pressure-solve wall seconds per step', title='a  P2 cost rises near the bottom')
    ax[1].plot(t, [r['max_iterations'] for r in steps], color=P.COL['P2'])
    ax[1].set(xlabel='t (code units)', ylabel='largest HYPRE iteration count per step', title='b  Repeated 2,000-iteration calls')
    fig.tight_layout(); fig.savefig(args.out / 'F10_p2_solver_cost.png', dpi=160); plt.close(fig)
    (args.out / 'followup_audit.json').write_text(json.dumps(res, indent=2) + '\n')
    print(json.dumps(res, indent=2))


if __name__ == '__main__':
    main()
