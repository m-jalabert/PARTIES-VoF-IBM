#!/usr/bin/env python3
"""Read-only repaired-Yang 24/32-cell refinement audit, October 6, 2026.

Each run is subtracted from its own no-grain control. Compare settling and
penetration on a common ice-clear, wall-clear particle-depth window. This is
a combined grid/timestep/interface-width screen, not an order-of-convergence
estimate. --profiles-only produces the inexpensive comparison; a normal run
also samples full physical-cell fields, preserving per-frame audit caches.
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
from make_videos_yang import deck
from compare_p2 import grain
from analyze_yang import files, inventory_and_health

RUNS = {'24': A.ROOT / 'run_p1b_yang_21021157',
        '32': A.ROOT / 'run_p2_yang_short_21093999'}
CONTROLS = {'24': A.ROOT / 'run_strip24_yang_21019101',
            '32': A.ROOT / 'run_strip32_yang_short_21093997'}
DEPTHS = (2, 4, 6, 8, 12)
SAMPLES = (0, .1, .2, .5, .7, 1, 2, 4, 6, 8, 8.3)


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def row_at(t, y, s, key, when, on_y=None):
    row = A.at_times(t, s[key], [when])[0]
    return row if on_y is None else np.interp(on_y, y, row)


def geometry(path):
    """Subcell 50%-ice height in the central slice, excluding sediment."""
    with h5py.File(path) as f:
        k = (f['VOF/C_L'].shape[0] - 1) // 2
        cl, cs = f['VOF/C_L'][k, :-1, :-1], f['VOF/C_S'][k, :-1, :-1]
        y, x = (f['grid/' + q][...].ravel()[:-1] for q in ('yc', 'xc'))
        ice = np.where(cs < .05, np.clip(1 - cl - cs, 0, 1), 0.)
        heights = []
        for i in range(len(x)):
            cross = np.flatnonzero((ice[:-1, i] < .5) & (ice[1:, i] >= .5) & (y[:-1] > 19) & (y[:-1] < 21))
            assert len(cross), (path, i)
            j = cross[-1]
            heights.append(y[j] + (.5 - ice[j, i]) / (ice[j + 1, i] - ice[j, i]) * (y[j + 1] - y[j]))
        heights = np.array(heights)
        return dict(file=path.name, t=float(f['time'][0]),
                    centre_y=float(heights[np.argmin(abs(x - 4))]),
                    min_y=float(heights.min()), far_y=float(heights[np.argmin(abs(x - 1))]),
                    downward_protrusion_d=float(20 - heights.min()),
                    centre_depth_below_far_d=float(heights[np.argmin(abs(x - 1))] - heights.min()))


def extended_health(path):
    row = inventory_and_health(path)
    row.update(tracer_physical_min=np.inf, tracer_negative_volume_d3=0.,
               tracer_negative_cell_count=0, tracer_liquid_negative_volume_d3=0.)
    with h5py.File(path) as f:
        n = np.array(f['Conc/2'].shape) - 1
        coords = [f['grid/' + a][...].ravel()[:-1] for a in ('xc', 'yc', 'zc')]
        dv = float(np.prod([v[1] - v[0] for v in coords]))
        for k in range(0, n[0], 16):
            sl = (slice(k, min(k + 16, n[0])), slice(0, n[1]), slice(0, n[2]))
            cs, cl = f['VOF/C_S'][sl], f['VOF/C_L'][sl]
            physical, liquid = cs < .05, (cs < .05) & (cl > .95)
            c = f['Conc/2'][sl]
            row['tracer_physical_min'] = min(row['tracer_physical_min'], float(c[physical].min()))
            row['tracer_negative_volume_d3'] += float(-np.minimum(c[physical], 0).sum() * dv)
            row['tracer_negative_cell_count'] += int(np.count_nonzero(c[physical] < 0))
            row['tracer_liquid_negative_volume_d3'] += float(-np.minimum(c[liquid], 0).sum() * dv)
            s = f['Conc/1'][sl]
            if liquid.any():
                idx = np.unravel_index(np.where(liquid, s, -np.inf).argmax(), s.shape)
                if 'S_max_location' not in row or float(s[idx]) > row['S_max_location']['value']:
                    kk, jj, ii = idx
                    row['S_max_location'] = dict(value=float(s[idx]),
                        xyz=[float(coords[0][ii]), float(coords[1][jj]), float(coords[2][k + kk])],
                        C_L=float(cl[idx]), C_S=float(cs[idx]))
    return row


def startup_projection(path):
    """Salt capacity lost if initial C_L is zeroed in sediment support.

    This saved-data counterfactual isolates a mask-consistency lead. It is not
    a corrected inventory or evidence that later salt drift has been repaired.
    """
    predicted = 0.; liquid = 0.
    with h5py.File(path) as f:
        nz, ny, nx = np.array(f['Conc/1'].shape) - 1
        dx = float(f['grid/xc'][1] - f['grid/xc'][0]); dv = dx ** 3
        for k in range(0, nz, 16):
            sl = (slice(k, min(k + 16, nz)), slice(0, ny), slice(0, nx))
            cs, cl, s = f['VOF/C_S'][sl], f['VOF/C_L'][sl], f['Conc/1'][sl]
            support = cs >= .05
            predicted += float((s * cl)[support].sum() * dv)
            liquid += float(cl[support].sum() * dv)
    return dict(initial_liquid_volume_in_sediment_support_d3=liquid,
                predicted_salt_capacity_drop_if_CL_zeroed=predicted,
                caveat='Counterfactual mask projection; later evolution and transport are not included.')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--profiles-only', action='store_true')
    args = p.parse_args(); out = args.out; out.mkdir(parents=True, exist_ok=True)
    A.style()
    P = {k: A.profiles(r) for k, r in RUNS.items()}
    C = {k: A.profiles(r) for k, r in CONTROLS.items()}
    G = {k: grain(r) for k, r in RUNS.items()}
    decks = {k: deck(r / 'parties.inp') for k, r in RUNS.items()}
    changed = {q: {k: decks[k].get(q) for k in RUNS} for q in sorted(set(decks['24']) | set(decks['32']))
               if decks['24'].get(q) != decks['32'].get(q)}
    allowed = {'NXM', 'NYM', 'NZM', 'time_max', 'default_dt', 'max_dt', 'resume', 'Cn', 'Pe_CH', 'melt_band_eps'}
    assert set(changed) <= allowed, changed
    assert all(d['yang_salt_transport'] == [1] for d in decks.values())
    hashes = {k: hashlib.sha256((r / 'parties').read_bytes()).hexdigest() for k, r in RUNS.items()}
    assert hashes['24'] == hashes['32']
    scales, E, melt, cmelt = {}, {}, {}, {}
    for k in RUNS:
        d, dc = decks[k], deck(CONTROLS[k] / 'parties.inp')
        scales[k] = (d['xmax'][0] - d['xmin'][0]) * (d['zmax'][0] - d['zmin'][0]) / (
            (dc['xmax'][0] - dc['xmin'][0]) * (dc['zmax'][0] - dc['zmin'][0]))
        t, y, s = P[k]; tc, yc, sc = C[k]
        assert np.allclose(y, yc) and tc[-1] >= min(t[-1], P['32'][0][-1]) - 1e-9
        tt = t[t <= tc[-1] + 1e-9]
        diff = s['tracer_integral'][:len(tt)] - scales[k] * A.at_times(tc, sc['tracer_integral'], tt)
        E[k] = (tt, {depth: diff[:, A.Y_INT - y > depth].sum(1) / A.VG for depth in DEPTHS})
        melt[k] = s['ice_volume'][0].sum() - s['ice_volume'].sum(1)
        cmelt[k] = scales[k] * (sc['ice_volume'][0].sum() - sc['ice_volume'].sum(1))
        np.savetxt(out / f'yang_p2_excess_{k}.csv', np.c_[tt, *[E[k][1][d] for d in DEPTHS]],
                   delimiter=',', header='time,' + ','.join(f'below_{d}d_grain_volumes' for d in DEPTHS), comments='')
    tend = min(E[k][0][-1] for k in E)
    zhi = min(float(g['z'][g['gap'] >= 3].max()) for g in G.values())
    zhi = min(zhi, *[float(np.interp(tend, g['t'], g['z'])) for g in G.values()])
    zq = np.linspace(2, zhi, 1200)
    w = {k: np.interp(zq, g['z'], g['w']) for k, g in G.items()}
    peak = max(float(v.max()) for v in w.values())
    dv = np.abs(w['32'] - w['24'])
    case = json.loads((RUNS['32'] / 'case.json').read_text())
    res = dict(date='2026-10-06', runs={k: str(r) for k, r in RUNS.items()},
               controls={k: dict(run=str(CONTROLS[k]), area_scale=scales[k]) for k in RUNS},
               binary_sha256=hashes, deck_changes=changed, common_end_time=tend,
               caveat='Combined grid/timestep/interface-width refinement; sampled field health, not full convergence.',
               job=dict(id=21093999, state='COMPLETED', exit_code='0:0', cores=640, wall_s=49211,
                        SU=640 * 49211 / 3600, start_Pacific='2026-10-05T19:57:27-07:00',
                        end_Pacific='2026-10-06T09:37:38-07:00'),
               settling=dict(depth_window_d=[2., zhi], criterion=.02,
                    max_difference_over_peak=float(dv.max() / peak), at_depth_d=float(zq[dv.argmax()]),
                    passes=bool(dv.max() / peak <= .02)), grain={}, transport={}, flux={}, budgets={}, net_melt={},
               wake_ice={}, pressure={}, interface={})
    for k, g in G.items():
        t, y, s = P[k]; plateau = (g['t'] > 4) & (g['gap'] > 3) & (g['t'] <= tend)
        res['grain'][k] = dict(final_t=float(g['t'][-1]), final_depth_d=float(g['z'][-1]),
            final_gap_d=float(g['gap'][-1]), terminal_speed_mm_s=float(g['w'][plateau].mean() * case['scaling']['U_ref_m_s'] * 1000),
            contact=bool(np.any(g['gap'] < .05)),
            at_common_end=dict(time=tend, depth_d=float(np.interp(tend, g['t'], g['z'])),
                               gap_d=float(np.interp(tend, g['t'], g['gap']))))
        bp = RUNS[k] / ('budgets_21061279.json' if k == '24' else 'budgets.json')
        res['budgets'][k] = json.loads(bp.read_text())
        res['budgets'][k]['salt_note'] = 'Inherited unweighted integral(S), not Yang conserved salt.'
        res['net_melt'][k] = dict(at_common_end_d3=float(np.interp(tend, t, melt[k])),
            control_at_common_end_d3=float(np.interp(tend, C[k][0], cmelt[k])),
            at_t={str(q): float(np.interp(q, t, melt[k])) for q in (1, 3, 5, 7, 8)})
        res['wake_ice'][k] = dict(max_d3=float(s['ice_volume'][t <= tend, :][:, A.Y_INT - y > .5].sum(1).max()))
        rr = solver_steps(RUNS[k]); rr = [r for r in rr if r['start_t'] <= tend]
        np.savetxt(out / f'yang_p2_pressure_{k}.csv', [[r[q] for q in rr[0]] for r in rr],
                   delimiter=',', header=','.join(rr[0]), comments='')
        hits = [r for r in rr if r['calls_at_2000']]
        res['pressure'][k] = dict(calls_at_2000=sum(r['calls_at_2000'] for r in rr),
            cap_hit_time_range=[hits[0]['start_t'], hits[-1]['start_t']] if hits else None,
            max_divergence=max(r['max_divergence'] for r in rr), max_outer_iteration=max(r['max_outer_iteration'] for r in rr), windows={})
        for lo, hi in ((0, .05), (.05, 1), (1, 4), (4, 6), (6, 8.31)):
            rows = [r for r in rr if lo <= r['start_t'] < hi and r['calls'] == 3]
            if rows:
                res['pressure'][k]['windows'][f'{lo}-{hi}'] = dict(steps=len(rows),
                    median_wall_s=float(np.median([r['pressure_wall_s'] for r in rows])),
                    max_iterations=max(r['max_iterations'] for r in rows),
                    cap_calls=sum(r['calls_at_2000'] for r in rows))
    for d in DEPTHS:
        curves = {k: np.interp(zq, np.interp(E[k][0], G[k]['t'], G[k]['z']), E[k][1][d]) for k in RUNS}
        norm = float(abs(curves['24']).max()); delta = abs(curves['32'] - curves['24'])
        coarsened = np.interp(zq, np.interp(E['32'][0][::2], G['32']['t'], G['32']['z']), E['32'][1][d][::2])
        res['transport'][str(d)] = dict(baseline_peak_grain_volumes=norm, refined_peak_grain_volumes=float(abs(curves['32']).max()),
            max_difference_grain_volumes=float(delta.max()), normalized=float(delta.max() / norm),
            at_grain_depth_d=float(zq[delta.argmax()]), scored=bool(norm >= .1),
            coarsened_sampling_change_normalized=float(abs(coarsened - curves['32']).max() / norm),
            at_depth={str(q): {k: float(np.interp(q, zq, curves[k])) for k in RUNS} for q in (4, 8, 12, 16) if q <= zhi})
        np.savetxt(out / f'yang_p2_matched_below_{d}d.csv', np.c_[zq, curves['24'], curves['32'], coarsened],
                   delimiter=',', header='grain_depth_d,24_grain_volumes,32_grain_volumes,32_coarsened_sampling', comments='')
    scored = [r['normalized'] for r in res['transport'].values() if r['scored']]
    res['transport_verdict'] = dict(criterion=.05, worst_normalized=max(scored), passes=bool(max(scored) <= .05))
    for depth in (4., 8., 12., 16.):
        if depth > zhi: continue
        times = {k: float(np.interp(depth, g['z'], g['t'])) for k, g in G.items()}
        yy = P['32'][1]; sel = (A.Y_INT - yy > 2) & (yy > 3.5)
        entry = dict(times=times, fields={})
        for field in ('flux_vT', 'flux_vS', 'flux_vtracer'):
            v = {k: row_at(*P[k], field, times[k], yy) for k in RUNS}
            mask = sel & np.isfinite(v['24']) & np.isfinite(v['32'])
            assert mask.sum() == sel.sum(), (depth, field, 'invalid liquid flux')
            scale = max(float(abs(v[k][mask]).max()) for k in RUNS)
            delta = abs(v['32'][mask] - v['24'][mask]); j = int(delta.argmax())
            entry['fields'][field] = dict(peak_scale=scale, max_abs_difference=float(delta.max()),
                normalized=float(delta.max() / scale) if scale else None,
                at_depth_d=float((A.Y_INT - yy[mask])[j]))
            np.savetxt(out / f'yang_p2_flux_{field}_depth{depth:g}d.csv', np.c_[A.Y_INT - yy[mask], v['24'][mask], v['32'][mask]],
                       delimiter=',', header='depth_d,24,32', comments='')
        res['flux'][str(depth)] = entry
    scored_flux = [v['normalized'] for r in res['flux'].values() for v in r['fields'].values() if v['normalized'] is not None]
    res['flux_verdict'] = dict(criterion=.05, worst_normalized=max(scored_flux), passes=bool(max(scored_flux) <= .05))
    res['background'] = {}
    for when in (1., 4., 8.):
        yy = C['32'][1]; entry = {}
        for field in ('mean_T', 'mean_S', 'mean_tracer'):
            v = {k: row_at(*C[k], field, when, yy) for k in RUNS}
            dq = v['32'] - v['24']; mask = (A.Y_INT - yy > .3) & np.isfinite(dq)
            entry[field] = dict(max_abs_below_0p3d=float(abs(dq[mask]).max()),
                max_abs_below_2d=float(abs(dq[mask & (A.Y_INT - yy > 2)]).max()))
        res['background'][str(when)] = entry
    # Audit every saved central slice on the common time range, including early bending.
    for k, run in RUNS.items():
        geo = []
        for path in files(run):
            with h5py.File(path) as f: tf = float(f['time'][0])
            if tf <= tend + .01: geo.append(geometry(path))
        save(out / f'yang_p2_interface_{k}.json', geo)
        worst = max(geo, key=lambda r: r['downward_protrusion_d'])
        res['interface'][k] = dict(max_downward_protrusion=worst, final=geo[-1], frame_count=len(geo),
                                   cell_um=200 / int(k), Cn_um=decks[k]['Cn'][0] * 200)
    with h5py.File(RUNS['32'] / 'Resume.h5') as f:
        n = abs(int(f['noutput'][0])); rt = float(f['time'][0])
        res['checkpoint'] = dict(time=rt, step=int(f['ntime'][0]), output=n)
    for stem in ('Data', 'Particle'):
        with h5py.File(RUNS['32'] / f'{stem}_{n}.h5') as f:
            assert abs(float(f['time'][0]) - rt) < 1e-10
    res['checkpoint']['files_match'] = True
    fs = files(RUNS['32']); pts = []
    for path in fs:
        with h5py.File(path) as f: pts.append((float(f['time'][0]), path.stat().st_mtime))
    res['cost_intervals'] = []
    for lo, hi in ((0, 1), (1, 4), (4, 6), (6, 8.3)):
        aa, bb = (min(pts, key=lambda v: abs(v[0] - q)) for q in (lo, hi))
        res['cost_intervals'].append(dict(start_t=aa[0], end_t=bb[0], wall_s=bb[1] - aa[1],
            SU_per_code_time=640 * (bb[1] - aa[1]) / 3600 / (bb[0] - aa[0])))
    # Always write the inexpensive results before full-field sampling.
    save(out / 'yang_p2_summary.json', res)
    print('Profile comparison:', json.dumps({k: res[k] for k in ('settling', 'transport_verdict', 'flux_verdict', 'net_melt', 'interface')}), flush=True)
    if not args.profiles_only:
        res['health'] = {}; res['control_health'] = {}
        for k, run in RUNS.items():
            cachepath = out / f'yang_p2_frames_{k}.json'
            cache = json.loads(cachepath.read_text()) if cachepath.exists() else []
            by_name = {r['file']: r for r in cache}
            fs = files(run); ft = []
            for path in fs:
                with h5py.File(path) as f: ft.append(float(f['time'][0]))
            selected = sorted({int(np.argmin(abs(np.array(ft) - q))) for q in SAMPLES})
            rows = []
            for i in selected:
                name = fs[i].name
                if name not in by_name:
                    by_name[name] = extended_health(fs[i])
                    save(cachepath, list(by_name.values()))
                    print('Full-field audit', k, name, by_name[name]['t'], flush=True)
                rows.append(by_name[name])
            q0 = rows[0]['capacity_salt']; worsts = max(rows, key=lambda v: v['S_liquid_max'])
            res['health'][k] = dict(sampled_times=[r['t'] for r in rows], finite=all(r['finite'] for r in rows),
                capacity_salt_initial=q0, capacity_salt_final=rows[-1]['capacity_salt'],
                max_relative_capacity_salt_drift=max(abs(r['capacity_salt'] / q0 - 1) for r in rows),
                final_salt_absolute_change=rows[-1]['capacity_salt'] - q0,
                liquid_salt_change=rows[-1]['liquid_salt'] - rows[0]['liquid_salt'],
                sediment_salt_change=rows[-1]['sediment_salt'] - rows[0]['sediment_salt'],
                S_liquid_min=min(r['S_liquid_min'] for r in rows), S_liquid_max=worsts['S_liquid_max'],
                S_max_time=worsts['t'], S_max_location=worsts['S_max_location'],
                tracer_liquid_min=min(r['tracer_liquid_min'] for r in rows),
                tracer_physical_min=min(r['tracer_physical_min'] for r in rows),
                max_negative_tracer_volume_d3=max(r['tracer_negative_volume_d3'] for r in rows),
                max_ice_speed_ratio=max(r['ice_speed_ratio'] for r in rows),
                rigidity_criterion=.01,
                rigidity_passes=bool(max(r['ice_speed_ratio'] for r in rows) <= .01),
                rigidity_failure_times=[r['t'] for r in rows if r['ice_speed_ratio'] > .01],
                salt_criterion=1e-8,
                salt_passes=bool(max(abs(r['capacity_salt'] / q0 - 1) for r in rows) <= 1e-8))
            first = rows[1]
            diagnostic = startup_projection(run / 'Data_0.h5')
            diagnostic['first_saved_time'] = first['t']
            diagnostic['observed_salt_capacity_drop'] = q0 - first['capacity_salt']
            diagnostic['predicted_over_observed'] = diagnostic['predicted_salt_capacity_drop_if_CL_zeroed'] / diagnostic['observed_salt_capacity_drop']
            diagnostic['max_relative_change_after_first_saved_frame'] = max(abs(r['capacity_salt'] / first['capacity_salt'] - 1) for r in rows[1:])
            res.setdefault('startup_capacity_projection', {})[k] = diagnostic
            control = []
            for path in files(CONTROLS[k]):
                with h5py.File(path) as f: tf = float(f['time'][0])
                if tf <= tend + .01: control.append(inventory_and_health(path))
            q0c = control[0]['capacity_salt']
            res['control_health'][k] = dict(finite=all(r['finite'] for r in control),
                sampled_times=[r['t'] for r in control],
                max_relative_capacity_salt_drift=max(abs(r['capacity_salt'] / q0c - 1) for r in control),
                final_salt_absolute_change_scaled=(control[-1]['capacity_salt'] - q0c) * scales[k])
            save(out / f'yang_p2_control_frames_{k}.json', control)
        res['full_acceptance'] = False
        res['remaining_work'] = ['Deep tracer and scalar-flux sensitivity exceeds 5%.',
            'Capacity-weighted salt conservation and near-grain salinity bounds remain open.',
            'Startup bulk-ice rigidity exceeds the declared 1% limit.',
            'Startup pressure caps recovered; near-bottom behavior is outside this run.']
        save(out / 'yang_p2_summary.json', res)
    # One figure for the numerical screen, another for interface/health interpretation.
    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    for k, col in (('24', '#2a78d6'), ('32', '#eb6834')):
        g = G[k]; tt, y, s = P[k]; sel = tt <= tend
        ax[0, 0].plot(g['z'], g['w'], color=col, label=f'{k} cells/d')
        for depth, ls in ((4, '-'), (12, '--')):
            et, e = E[k]; ax[0, 1].plot(np.interp(et, g['t'], g['z']), e[depth], color=col, ls=ls, label=f'{k}, below {depth} d')
        ax[1, 0].plot(tt[sel], melt[k][sel], color=col, label=f'{k}, grain')
        tc = C[k][0]; selc = tc <= tend
        ax[1, 0].plot(tc[selc], cmelt[k][selc], color=col, ls='--', label=f'{k}, control')
        rows = solver_steps(RUNS[k]); rows = [r for r in rows if r['start_t'] <= tend and r['calls'] == 3]
        ax[1, 1].semilogy([r['start_t'] for r in rows], [r['pressure_wall_s'] for r in rows], color=col, alpha=.7, lw=.8, label=k)
    ax[0, 0].set(xlim=(2, zhi), xlabel='Grain centre depth (d)', ylabel='Settling speed / Uref', title='Settling refinement')
    ax[0, 1].set(xlim=(2, zhi), xlabel='Grain centre depth (d)', ylabel='Excess tracer (grain volumes)', title='Each grain run minus its own control')
    ax[1, 0].set(xlabel='Time (code units)', ylabel='Net melt (d³)', title='Positive melting at both resolutions')
    ax[1, 1].set(xlabel='Time (code units)', ylabel='Pressure wall time (s/step)', title='Startup pressure cost is distinct from wall approach')
    for a in ax.flat: a.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out / 'F12_yang_refinement.png', dpi=160); plt.close(fig)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for k, col in (('24', '#2a78d6'), ('32', '#eb6834')):
        geo = json.loads((out / f'yang_p2_interface_{k}.json').read_text())
        ax[0].plot([r['t'] * case['scaling']['t_ref_s'] * 1000 for r in geo],
                   [r['downward_protrusion_d'] * 200 for r in geo], color=col, label=f'{k} cells/d')
        if not args.profiles_only:
            health = json.loads((out / f'yang_p2_frames_{k}.json').read_text()); health.sort(key=lambda r: r['t'])
            q0 = health[0]['capacity_salt']
            ax[1].plot([r['t'] for r in health], [(r['capacity_salt'] / q0 - 1) * 1e6 for r in health], color=col, marker='o', ms=3, label=k)
    ax[0].set(xlabel='Physical time (ms)', ylabel='Downward 50%-ice protrusion (µm)', title='Interface bend persists under refinement')
    ax[1].set(xlabel='Time (code units)', ylabel='Capacity-weighted salt change (ppm)', title='Salt conservation remains a separate gate')
    for a in ax: a.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out / 'F13_yang_interface_salt.png', dpi=160); plt.close(fig)
    artifacts = {}
    for path in sorted(out.iterdir()):
        if path.is_file() and path.name not in ('audit.log', 'yang_p2_manifest.json'):
            artifacts[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    save(out / 'yang_p2_manifest.json', dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), artifacts=artifacts))
    print(json.dumps(res, indent=2), flush=True)


if __name__ == '__main__':
    main()
