#!/usr/bin/env python3
"""P2 (32 cells/d, job 21006081) against P1b (24 cells/d, job 20977443): the B.3.5
combined resolution comparison.

Both use the default salt operator and build_v2. P2 reduces dx, Cn and
melt_band_eps by 25%, and halves the timestep cap, so this is a combined space/time/interface-width
refinement, a screening check rather than a convergence proof (roadmap B.3.5).

Acceptance thresholds are the ones B.3.5 declared before either run:
  settling   max |v_P2 - v_P1b| <= 2% of the sampled peak speed on a common
             ice-clear (centre >= 2 d below the ice), wall-clear (bottom gap >= 3 d)
             depth window; no timing-based item
  transport  <= 5% normalized change in tracer penetration at comparable states
             (meltwater excess below a depth, normalized by its P1b peak)
Everything else (approach to the bottom wall, background state, net melt, wake ice,
filament width, cost) is reported, not scored.

Controls: P1b uses the full ice-only control 20977444; P2 uses the 4x4-cell strip
strip32_def (21006851), scaled to P2's 64 d^2 cross-section.  The strip method was
validated at 24/d against 20977444 to <= 1.6e-10 (design record 8.8).
Writes p2_summary.json, p2_frames.json and F8_p2_resolution.png to --out.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import analyze_p1b as A

ROOT = A.ROOT
RUNS = {'P1b': ROOT / 'run_prod_20977443', 'P2': ROOT / 'run_p2_21006081'}
CTRL = {'P1b': (ROOT / 'run_ctrl_20977444', 1.0),
        'P2': (ROOT / 'run_strip32_def_21006851', 64.0 / 0.125 ** 2)}
STRIP24 = (ROOT / 'run_strip24_def_21006850', 64.0 / (1 / 6) ** 2)
CELLS = {'P1b': 192 * 528 * 192, 'P2': 256 * 704 * 256}
CORES_WALL = {'P1b': (128, 23 * 3600 + 30 * 60 + 27), 'P2': (512, 23 * 3600 + 45 * 60 + 31)}   # sacct
COL = {'P1b': A.CAT['P1b'], 'P2': '#eb6834'}
LAB = {'P1b': 'P1b, 24 cells/d', 'P2': 'P2, 32 cells/d'}
DEPTH_MIN, GAP_MIN = 2.0, 3.0                  # ice-clear / wall-clear window (B.3.5)
EXCESS_DEPTHS = (2, 4, 6, 8, 12)


def grain(run):
    m = np.loadtxt(run / 'mobile.dat', delimiter=',')
    t, y, v = m[:, 0], m[:, 3], m[:, 6]
    return dict(t=t, z=A.Y_INT - y, w=-v, gap=y - 0.5, x=m[:, 2], zz=m[:, 4])


def excess(k):
    """Meltwater excess below each depth (grain volumes), run minus its control."""
    t, y, s = A.profiles(RUNS[k])
    run_c, scale = CTRL[k]
    tc, yc, sc = A.profiles(run_c)
    assert np.allclose(y, yc), 'control grid differs'
    tt = t[t <= tc[-1] + 1e-9]
    d = s['tracer_integral'][:len(tt)] - scale * A.at_times(tc, sc['tracer_integral'], tt)
    z = A.Y_INT - y
    return tt, z, d, {zz: d[:, z > zz].sum(axis=1) / A.VG for zz in EXCESS_DEPTHS}


def plane_moments(path, j, ctrl_value, x):
    """Excess tracer on one horizontal plane: integral and radial RMS about the axis."""
    with h5py.File(path) as f:
        c = f['Conc/2'][:-1, j, :-1]
        cs = f['VOF/C_S'][:-1, j, :-1]
    e = np.where(cs < 0.05, c - ctrl_value, 0.0)
    dx = x[1] - x[0]
    X, Z = np.meshgrid(x, x, indexing='ij')
    r2 = (X - 4) ** 2 + (Z - 4) ** 2
    pos = np.clip(e, 0, None)
    line = e[len(x) // 2, :]                     # cut half a cell beside the axis (x = 4 is a cell face)
    half = line.max() / 2
    fwhm_cells = int(np.count_nonzero(line >= half))
    return dict(integral_d2=float(e.sum() * dx * dx), rms_radius_d=float(np.sqrt((pos * r2).sum() / pos.sum())),
                peak=float(e.max()), fwhm_cells=fwhm_cells, fwhm_d=fwhm_cells * float(dx))


def frame_health(path):
    """Same definitions as P1a/P1b: physical C_S<0.05, liquid C_L>0.95, bulk ice>0.95 & C_S<0.001."""
    with h5py.File(path) as f:
        t = float(f['time'][0])
        cs = f['VOF/C_S'][:-1, :-1, :-1]
        cl = f['VOF/C_L'][:-1, :-1, :-1]
        physical = cs < 0.05
        liquid = physical & (cl > 0.95)
        bulk = (np.clip(1 - cs - cl, 0, 1) > 0.95) & (cs < 0.001)
        del cl
        sp2 = np.zeros(cs.shape)
        for key in 'uvw':
            v = f[key][:-1, :-1, :-1]
            assert np.isfinite(v).all(), (path, key)
            sp2 += v * v
        del v
        vmax = float(np.sqrt(sp2.max()))
        imax = float(np.sqrt(sp2[bulk].max())) if bulk.any() else 0.0
        del sp2
        row = dict(t=t, speed_max=vmax, bulk_ice_speed_max=imax, ice_speed_ratio=imax / vmax if vmax > 0 else 0.0)
        for i, name in ((1, 'S'), (2, 'tracer')):
            c = f[f'Conc/{i}'][:-1, :-1, :-1]
            assert np.isfinite(c).all(), (path, i)
            row[f'{name}_liquid_min'] = float(c[liquid].min())
            row[f'{name}_liquid_max'] = float(c[liquid].max())
    return row


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--skip-frames', action='store_true', help='reuse p2_frames.json')
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    A.style()
    res = {'runs': {k: str(v) for k, v in RUNS.items()},
           'controls': {k: dict(run=str(v[0]), area_scale=v[1]) for k, v in CTRL.items()},
           'window': dict(depth_min_d=DEPTH_MIN, bottom_gap_min_d=GAP_MIN)}

    # ------------------------------------------------------------- settling
    G = {k: grain(r) for k, r in RUNS.items()}
    for k, g in G.items():
        plateau = (g['t'] > 4) & (g['gap'] > GAP_MIN)
        land = np.flatnonzero(g['gap'] < 0.05)
        res.setdefault('grain', {})[k] = dict(
            terminal_speed=float(g['w'][plateau].mean()), terminal_speed_std=float(g['w'][plateau].std()),
            peak_speed=float(g['w'].max()), final=dict(t=float(g['t'][-1]), gap=float(g['gap'][-1]), w=float(g['w'][-1])),
            contact_time=float(g['t'][land[0]]) if land.size else None,
            lateral_drift_max=float(np.max(np.hypot(g['x'] - 4, g['zz'] - 4))),
            time_to_depth={f'{d}d': float(np.interp(d, g['z'], g['t'])) for d in (2, 4, 8, 12, 16)})
    zlo = DEPTH_MIN
    zhi = min(float(G[k]['z'][G[k]['gap'] >= GAP_MIN].max()) for k in G)
    zq = np.linspace(zlo, zhi, 400)
    wq = {k: np.interp(zq, g['z'], g['w']) for k, g in G.items()}
    peak = max(float(G[k]['w'][(G[k]['z'] >= zlo) & (G[k]['z'] <= zhi)].max()) for k in G)
    dw = wq['P2'] - wq['P1b']
    i = int(np.argmax(np.abs(dw)))
    res['settling'] = dict(depth_window_d=[zlo, zhi], peak_speed_in_window=peak,
                           max_abs_dv=float(abs(dw[i])), at_depth_d=float(zq[i]),
                           max_abs_dv_over_peak=float(abs(dw[i]) / peak), criterion=0.02,
                           passes=bool(abs(dw[i]) / peak <= 0.02),
                           terminal_ratio_P2_over_P1b=res['grain']['P2']['terminal_speed'] / res['grain']['P1b']['terminal_speed'])
    # informational: near-ice start (inside the window's upper exclusion) and the bottom approach
    zn = np.linspace(float(max(G['P1b']['z'][0], G['P2']['z'][0])) + 0.01, DEPTH_MIN, 200)
    dn = np.interp(zn, G['P2']['z'], G['P2']['w']) - np.interp(zn, G['P1b']['z'], G['P1b']['w'])
    res['near_ice_start'] = dict(depth_range_d=[float(zn[0]), DEPTH_MIN], max_abs_dv_over_peak=float(np.abs(dn).max() / peak))
    gmin = float(G['P2']['gap'].min())
    gq = np.linspace(gmin + 0.01, GAP_MIN, 200)
    wg = {k: np.interp(gq, g['gap'][::-1], g['w'][::-1]) for k, g in G.items()}
    res['bottom_approach'] = dict(gap_range_d=[float(gq[0]), GAP_MIN],
                                  speed_ratio_P2_over_P1b={f'gap_{x:g}d': float(np.interp(x, gq, wg['P2'] / wg['P1b']))
                                                           for x in (2.0, 1.0, 0.75, 0.6) if x >= gq[0]})

    # ------------------------------------------------------------- meltwater transport
    E = {k: excess(k) for k in RUNS}
    tend = min(E['P1b'][0][-1], E['P2'][0][-1])
    tq = E['P2'][0][E['P2'][0] <= tend]
    tr = {}
    for zz in EXCESS_DEPTHS:
        e1 = np.interp(tq, E['P1b'][0], E['P1b'][3][zz])
        e2 = np.interp(tq, E['P2'][0], E['P2'][3][zz])
        norm = float(np.abs(e1).max())
        j = int(np.argmax(np.abs(e2 - e1)))
        # same comparison at matched grain depth (comparable state, removes any timing offset)
        zg1 = np.interp(E['P1b'][0], G['P1b']['t'], G['P1b']['z'])
        zg2 = np.interp(E['P2'][0], G['P2']['t'], G['P2']['z'])
        zgq = np.linspace(1.0, min(zg1.max(), zg2.max(), A.Y_INT - 0.5 - GAP_MIN), 300)
        f1 = np.interp(zgq, zg1, E['P1b'][3][zz])
        f2 = np.interp(zgq, zg2, E['P2'][3][zz])
        jj = int(np.argmax(np.abs(f2 - f1)))
        tr[f'below_{zz}d'] = dict(
            P1b_peak=norm, P2_peak=float(np.abs(e2).max()),
            at_common_time=dict(max_abs_diff=float(abs(e2[j] - e1[j])), at_t=float(tq[j]),
                                normalized=float(abs(e2[j] - e1[j]) / norm) if norm > 0 else None),
            at_matched_grain_depth=dict(max_abs_diff=float(abs(f2[jj] - f1[jj])), at_grain_depth=float(zgq[jj]),
                                        normalized=float(abs(f2[jj] - f1[jj]) / norm) if norm > 0 else None),
            at_t={f'{t:g}': [float(np.interp(t, tq, e1)), float(np.interp(t, tq, e2))] for t in (3, 5, 7, 9.5) if t <= tend})
    scored = [v['at_matched_grain_depth']['normalized'] for v in tr.values() if v['P1b_peak'] >= 0.1]
    res['transport'] = dict(common_end_time=float(tend), by_depth=tr, criterion=0.05,
                            scored_depths=[k for k, v in tr.items() if v['P1b_peak'] >= 0.1],
                            worst_normalized_matched_depth=float(max(scored)),
                            passes=bool(max(scored) <= 0.05),
                            note='scored where the P1b peak is >= 0.1 grain volumes; matched grain depth is the comparable state')
    # excess profile at the common end time
    prof = {}
    for k in RUNS:
        tt, z, d, _ = E[k]
        row = np.array([np.interp(tend, tt, d[:, j]) for j in range(d.shape[1])])
        pos = np.clip(row, 0, None)
        prof[k] = (z, row, (z[1] - z[0]) if z[1] > z[0] else (z[0] - z[1]))
        res.setdefault('excess_profile', {})[k] = dict(
            t=float(tend), centroid_depth_d=float((pos * z).sum() / pos.sum()),
            deficit_top_2d_grain_volumes=float(row[z <= 2].sum() / A.VG), net_grain_volumes=float(row.sum() / A.VG))

    # ------------------------------------------------------------- background, melt, wake ice, dissipation
    bg = {}
    t24, y24, s24 = A.profiles(STRIP24[0])
    t32, y32, s32 = A.profiles(CTRL['P2'][0])
    for t in (1, 3, 7, 9.5):
        m24 = {q: np.array([np.interp(t, t24, s24[q][:, j]) for j in range(len(y24))]) for q in ('mean_T', 'mean_S', 'mean_tracer')}
        m32 = {q: np.array([np.interp(t, t32, s32[q][:, j]) for j in range(len(y32))]) for q in ('mean_T', 'mean_S', 'mean_tracer')}
        zc = A.Y_INT - y32
        row = {}
        for q in m24:
            on32 = np.interp(y32, y24, m24[q])
            dq = m32[q] - on32
            liq = (zc > 0.3) & np.isfinite(dq)
            big = liq & (np.abs(dq) > 0.01)
            row[q] = dict(max_abs_diff_liquid=float(np.nanmax(np.abs(dq[liq]))),
                          at_depth_d=float(zc[liq][np.nanargmax(np.abs(dq[liq]))]),
                          deepest_depth_diff_gt_0p01_d=float(zc[big].max()) if big.any() else 0.0,
                          max_abs_diff_below_2d=float(np.nanmax(np.abs(dq[liq & (zc > 2)]))))
        bg[f't{t:g}'] = row
    res['background_32_minus_24'] = bg

    melt = {}
    for k, run in list(RUNS.items()) + [('ctrl24', STRIP24[0]), ('ctrl32', CTRL['P2'][0])]:
        tt, yy, ss = A.profiles(run)
        sc = STRIP24[1] if k == 'ctrl24' else CTRL['P2'][1] if k == 'ctrl32' else 1.0
        ice = ss['ice_volume'] * sc
        melt[k] = (tt, ice[0].sum() - ice.sum(axis=1), ice[:, (A.Y_INT - yy) > 0.5].sum(axis=1))
    res['net_melt_d3'] = {k: {f't{t:g}': float(np.interp(t, v[0], v[1])) for t in (1, 3, 5, 7, 9.5)} for k, v in melt.items()}
    res['wake_ice_below_0p5d_max_d3'] = {k: float(v[2][v[0] <= tend].max()) for k, v in melt.items()}
    eps = {}
    for k, run in RUNS.items():
        tt, yy, ss = A.profiles(run)
        e = ss['epsilon_integral'].sum(axis=1)
        sel = tt <= tend
        eps[k] = float(np.trapezoid(e[sel], tt[sel]))
    res['dissipation_time_integral_to_common_end'] = eps

    # ------------------------------------------------------------- budgets and cost
    res['budgets'] = {k: json.loads((r / 'budgets.json').read_text()) for k, r in RUNS.items()}
    for k, r in RUNS.items():
        steps = int(np.genfromtxt(r / 'ecco_profiles.csv', delimiter=',', names=True)['step'].max())
        cores, wall = CORES_WALL[k]
        res.setdefault('cost', {})[k] = dict(
            steps=steps, end_time=float(G[k]['t'][-1]), mean_dt=float(G[k]['t'][-1] / steps), cores=cores, wall_s=wall,
            SU=cores * wall / 3600, cell_steps_per_core_second=CELLS[k] * steps / (cores * wall),
            SU_per_code_time=cores * wall / 3600 / float(G[k]['t'][-1]))
    c2 = res['cost']['P2']
    res['cost']['P2_to_t12_full_run_average_extrapolation_SU'] = c2['SU'] / c2['end_time'] * 12.0
    res['cost']['P2_continue_to_t12_full_run_average_extrapolation_SU'] = c2['SU'] / c2['end_time'] * (12.0 - c2['end_time'])
    res['cost']['continuation_planning_note'] = (
        'Full-run averages underestimate late near-wall pressure cost. These are not planning caps. '
        'Use audit_followup.py output_interval_cost and P2_finish_cost, with their uncertainty.')

    # ------------------------------------------------------------- frames: filament width and health
    fj = a.out / 'p2_frames.json'
    if a.skip_frames and fj.exists():
        fr = json.loads(fj.read_text())
    else:
        fr = {'filament': {}, 'health_P2': []}
        for k, run in RUNS.items():
            g = G[k]
            t_at8 = float(np.interp(8.0, g['z'], g['t']))
            path = A.frame(run, t_at8)
            with h5py.File(path) as f:
                tf = float(f['time'][0])
                x = f['grid/xc'][...].ravel()[:-1]
                y = f['grid/yc'][...].ravel()[:-1]
            zg = float(np.interp(tf, g['t'], g['z']))
            run_c, scale = CTRL[k]
            tc, yc, sc = A.profiles(run_c)
            row = {'frame': Path(path).name, 't': tf, 'grain_depth_d': zg}
            for behind in (2.0, 4.0):
                yp = A.Y_INT - (zg - behind)
                j = int(np.argmin(np.abs(y - yp)))
                cval = float(np.interp(tf, tc, sc['mean_tracer'][:, j]))
                row[f'{behind:g}d_behind'] = dict(plane_depth_d=float(A.Y_INT - y[j]), **plane_moments(path, j, cval, x))
            fr['filament'][k] = row
        for n in (0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 49):
            fr['health_P2'].append(frame_health(RUNS['P2'] / f'Data_{n}.h5'))
            print('frame', n, fr['health_P2'][-1], flush=True)
        fj.write_text(json.dumps(fr, indent=2) + '\n')
    res['filament'] = fr['filament']
    h = fr['health_P2'][1:]
    res['health_P2'] = dict(frames=[r['t'] for r in fr['health_P2']],
                            ice_speed_ratio_max=max(r['ice_speed_ratio'] for r in h),
                            ice_speed_ratio_by_t={f"{r['t']:.2f}": r['ice_speed_ratio'] for r in h},
                            bulk_ice_speed_max_m_s=max(r['bulk_ice_speed_max'] for r in h) * 7.30e-3,
                            liquid_tracer_min=min(r['tracer_liquid_min'] for r in fr['health_P2']),
                            liquid_S_max=max(r['S_liquid_max'] for r in fr['health_P2']),
                            all_finite=True)

    # ------------------------------------------------------------- figure
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for k, g in G.items():
        sel = g['gap'] > 0.3
        ax[0].plot(g['z'][sel], g['w'][sel], color=COL[k], label=LAB[k])
    ax[0].axvspan(0, DEPTH_MIN, color='#e9e8e3', zorder=0)
    ax[0].axvspan(A.Y_INT - 0.5 - GAP_MIN, A.Y_INT, color='#e9e8e3', zorder=0)
    ax[0].text(DEPTH_MIN + 0.3, 0.3, 'scored window', color=A.INK2, fontsize=9)
    ax[0].set_xlim(0, A.Y_INT)
    ax[0].set_xlabel('grain centre depth below ice (d)'); ax[0].set_ylabel('settling speed (U_ref)')
    ax[0].set_title(f"a  Settling: max |Δv| = {100 * res['settling']['max_abs_dv_over_peak']:.2f}% of peak", loc='left')
    ax[0].legend(fontsize=8, loc='lower center')
    for zz, ls in ((4, '-'), (8, '--'), (12, ':')):
        for k in RUNS:
            tt, _, _, Ek = E[k]
            sel = tt <= tend
            ax[1].plot(tt[sel], Ek[zz][sel], color=COL[k], ls=ls, label=f'{LAB[k]}' if zz == 4 else None)
        ax[1].text(tend, np.interp(tend, E['P1b'][0], E['P1b'][3][zz]), f' {zz} d', color=A.INK2, va='center', fontsize=9)
    ax[1].set_xlabel('t (code units)'); ax[1].set_ylabel('meltwater carried below depth\n(grain volumes)')
    shallow = max(tr[f'below_{zz}d']['at_matched_grain_depth']['normalized'] for zz in EXCESS_DEPTHS if zz <= 8)
    deep = tr['below_12d']['at_matched_grain_depth']['normalized']
    ax[1].set_title(f'b  Transport change: ≤ {100 * shallow:.1f}% to 8 d, {100 * deep:.0f}% below 12 d', loc='left')
    ax[1].legend(fontsize=8, loc='upper left')
    for k in RUNS:
        tt, mlt, _ = melt[k]
        sel = tt <= tend
        ax[2].plot(tt[sel], mlt[sel], color=COL[k], label=LAB[k])
    for k, ls in (('ctrl24', ':'), ('ctrl32', ':')):
        tt, mlt, _ = melt[k]
        sel = tt <= tend
        ax[2].plot(tt[sel], mlt[sel], color=COL['P1b' if k == 'ctrl24' else 'P2'], ls=ls, lw=1.5,
                   label=f"no-grain control, {'24' if k == 'ctrl24' else '32'} cells/d")
    ax[2].axhline(0, color=A.INK2, lw=1)
    ax[2].set_xlabel('t (code units)'); ax[2].set_ylabel('net melt (d³), negative = net freezing')
    ax[2].set_title('c  Default-kernel net melt vs resolution', loc='left'); ax[2].legend(fontsize=8, loc='lower left')
    fig.tight_layout(); fig.savefig(a.out / 'F8_p2_resolution.png', dpi=160); plt.close(fig)

    (a.out / 'p2_summary.json').write_text(json.dumps(res, indent=2) + '\n')
    print(json.dumps({k: v for k, v in res.items() if k not in ('budgets',)}, indent=1))


if __name__ == '__main__':
    main()
