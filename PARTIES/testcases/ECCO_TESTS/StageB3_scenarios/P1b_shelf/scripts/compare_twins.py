#!/usr/bin/env python3
"""No-ice twins vs P1b: ceiling hindrance, stratification drag, meltwater carried.

twin_lid_uniform (21019098): no-slip lid instead of the ice, uniform T and S, the
P1b meltwater-tracer profile as a passive scalar.  twin_lid_strat (21019097): the
same lid with the P1b sublayer T/S stratification.  Both use build_v3 and the
default operator, with the lid at y = 12 and the grain starting at the P1b gap.
Depth z is measured below the lid (twins) or the initial ice interface (P1b).

The twins have no ice or melt source. Their no-grain tracer
reference is 1-D diffusion (D = 1/Pe_S, no-flux ends) of the init-38
profile; the run's t = 0 mean profile matches that formula to 1e-14 and its
total tracer is conserved to 4e-15.  P1b uses its matched control (20977444).
Writes twins_summary.json and F7_twins.png to --out.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import dct, idct
from scipy.special import erf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import analyze_p1b as A

ROOT = A.ROOT
TWINS = {'uniform': ROOT / 'run_twin_lid_uniform_21019098', 'strat': ROOT / 'run_twin_lid_strat_21019097'}
LID, PE_S, ELL_S, S_I, AREA = 12.0, 56.80941458825751, 3.6399327970822988, 0.6112635057808365, 64.0
COL = {'P1b': A.CAT['P1b'], 'strat': '#eb6834', 'uniform': '#1baf7a'}      # categorical slots 1-3
LAB = {'P1b': 'P1b (default ice kernel, stratified)', 'strat': 'lid twin, stratified',
       'uniform': 'lid twin, uniform T and S'}
DEPTHS = (1, 2, 3, 4, 6, 8)
GAP_MIN = 3.0          # bottom-wall clearance used for the P1b terminal speed (compare_conc4.py)


def diffuse_1d(y, c0, times, D):
    """Exact temporal evolution of the cell-centred no-flux diffusion matrix.

    The DCT diagonalizes the discrete Laplacian; this retains spatial
    discretization error but removes the reference's time-stepping error.
    """
    n, dy = len(y), y[1] - y[0]
    eigenvalues = -4 * D / dy ** 2 * np.sin(np.pi * np.arange(n) / (2 * n)) ** 2
    return idct(dct(c0, norm='ortho')[None, :] *
                np.exp(np.asarray(times)[:, None] * eigenvalues), norm='ortho', axis=1)


def grain(run, y_ref):
    m = np.loadtxt(run / 'mobile.dat', delimiter=',')
    t, yg, vg = m[:, 0], m[:, 3], m[:, 6]
    return t, y_ref - yg, -vg, yg - 0.5


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    A.style()

    # ---- grain kinematics ------------------------------------------------------------
    tP, zP, wP, gapP = grain(A.RUNS['P1b'], A.Y_INT)
    w_term = float(np.mean(wP[(tP > 4) & (gapP > GAP_MIN)]))
    kin = {'P1b': (tP, zP, wP, gapP)}
    for k, run in TWINS.items():
        kin[k] = grain(run, LID)
    res = {'P1b_terminal_speed': w_term, 'gap_min_for_speed': GAP_MIN, 'speed_at_depth': {}}
    for k, (t, z, w, gap) in kin.items():
        ok = gap > GAP_MIN
        res['speed_at_depth'][k] = {f'{d}d': float(np.interp(d, z[ok], w[ok])) for d in DEPTHS if d <= z[ok].max()}
    sd = res['speed_at_depth']
    res['effects_percent'] = {
        f'{d}d': {'uniform_speed_deficit(uniform/terminal-1)': 100 * (sd['uniform'][f'{d}d'] / w_term - 1),
                  'stratification(strat/uniform-1)': 100 * (sd['strat'][f'{d}d'] / sd['uniform'][f'{d}d'] - 1),
                  'ice_kernel_geometry(P1b/strat-1)': 100 * (sd['P1b'][f'{d}d'] / sd['strat'][f'{d}d'] - 1)}
        for d in DEPTHS if f'{d}d' in sd['strat'] and f'{d}d' in sd['uniform']}
    res['twin_final'] = {k: dict(t=float(kin[k][0][-1]), depth=float(kin[k][1][-1]), gap=float(kin[k][3][-1]))
                         for k in TWINS}

    # ---- meltwater carried below depth z, per grain, in grain volumes ------------------
    E = {}
    tC, yC, sC = A.profiles(A.RUNS['ctrl'])
    t, yP, s = A.profiles(A.RUNS['P1b'])
    tc = t[t <= tC[-1]]
    dP = A.at_times(t, s['tracer_integral'], tc) - A.at_times(tC, sC['tracer_integral'], tc)
    zrow = A.Y_INT - yP
    E['P1b'] = (tc, {zz: dP[:, zrow > zz].sum(axis=1) / A.VG for zz in (4, 6, 8)})
    check = {}
    res['reference'] = {'method': 'DCT, exact time evolution of discrete no-flux diffusion',
                        'checks': {}, 'limits': 'No-ice no-grain reference; no claim of pure wall drag or physical melting attribution.'}
    for k, run in TWINS.items():
        t, y, s = A.profiles(run)
        dy = y[1] - y[0]
        c0 = 1 - (S_I + (1 - S_I) * erf(np.maximum(LID - y, 0) / ELL_S))
        ref = diffuse_1d(y, c0, t, 1 / PE_S) * AREA * dy
        res['reference']['checks'][k] = dict(
            initial_mean_max_abs_error=float(np.max(np.abs(s['mean_tracer'][0] - c0))),
            total_tracer_max_relative_drift=float(np.max(np.abs(s['tracer_integral'].sum(axis=1) - s['tracer_integral'][0].sum())) / s['tracer_integral'][0].sum()),
            reference_total_max_absolute_drift=float(np.max(np.abs(ref.sum(axis=1) - ref[0].sum()))),
            initial_integral_minus_reference_d3=float(s['tracer_integral'][0].sum() - ref[0].sum()))
        d = s['tracer_integral'] - ref
        zrow = LID - y
        E[k] = (t, {zz: d[:, zrow > zz].sum(axis=1) / A.VG for zz in (4, 6, 8)})
        # reference check: rows well below the grain, where only diffusion acts
        tg, zg = kin[k][0], kin[k][1]
        errs = []
        for i, ti in enumerate(t):
            zgi = np.interp(ti, tg, zg)
            sel = zrow > zgi + 3
            if sel.any():
                errs.append(np.max(np.abs(d[i, sel])) / (AREA * dy))
        check[k] = float(max(errs))
    res['ref_check_max_abs_mean_tracer_err_3d_below_grain'] = check
    res['excess_grain_volumes'] = {}
    for k, (tt, Ek) in E.items():
        tg, zg = kin[k][0], kin[k][1]
        zt = np.interp(tt, tg, zg)                  # grain depth at each profile time
        row = {}
        np.savetxt(a.out / f'twins_excess_{k}.csv', np.c_[tt, zt, *[Ek[zz] for zz in Ek]],
                   delimiter=',', header='t,grain_depth_d,' + ','.join(f'below_{zz}d_grain_volumes' for zz in Ek), comments='')
        for zgr in (6.0, 8.0):
            if zt.max() >= zgr:
                row[f'grain_at_{zgr:g}d'] = {'t': float(np.interp(zgr, zt, tt)),
                                           **{f'below_{zz}d': float(np.interp(zgr, zt, Ek[zz])) for zz in Ek}}
        res['excess_grain_volumes'][k] = row

    # ---- figure ---------------------------------------------------------------------
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
    for k in ('P1b', 'strat', 'uniform'):
        t, z, w, gap = kin[k]
        sel = (z < 9.5) & (gap > GAP_MIN)
        ax[0].plot(z[sel], w[sel] / w_term, color=COL[k], label=LAB[k])
    ax[0].axhline(1, color=A.INK2, lw=1, ls='--')
    ax[0].set_xlabel('grain centre depth below ice / lid (d)'); ax[0].set_ylabel('settling speed / P1b terminal speed')
    ax[0].set_title('a  Speed vs depth', loc='left'); ax[0].legend(fontsize=8, loc='lower right')
    zz = np.array([float(k[:-1]) for k in res['effects_percent']])
    for key, ls, lab in [('uniform_speed_deficit(uniform/terminal-1)', '-', 'uniform twin vs P1b terminal'),
                         ('stratification(strat/uniform-1)', '--', 'stratification (strat vs uniform twin)'),
                         ('ice_kernel_geometry(P1b/strat-1)', ':', 'ice kernel / geometry (P1b vs strat)')]:
        ax[1].plot(zz, [res['effects_percent'][f'{int(q)}d'][key] for q in zz], color=A.INK2, ls=ls, marker='o',
                   ms=4, label=lab)
    ax[1].axhline(0, color=A.GRID, lw=1)
    ax[1].set_xlabel('grain centre depth (d)'); ax[1].set_ylabel('speed change (%)')
    ax[1].set_title('b  Measured speed differences', loc='left'); ax[1].legend(fontsize=8, loc='lower right')
    for k in ('P1b', 'strat', 'uniform'):
        tt, Ek = E[k]
        tg, zg = kin[k][0], kin[k][1]
        zt = np.interp(tt, tg, zg)
        sel = zt < 9.5
        ax[2].plot(zt[sel], Ek[4][sel], color=COL[k], label=LAB[k])
    ax[2].set_xlabel('grain centre depth (d)'); ax[2].set_ylabel('meltwater below 4 d, per grain\n(grain volumes)')
    ax[2].set_title('c  Meltwater carried below 4 d', loc='left'); ax[2].legend(fontsize=8, loc='upper left')
    fig.tight_layout(); fig.savefig(a.out / 'F7_twins.png', dpi=160); plt.close(fig)
    (a.out / 'twins_summary.json').write_text(json.dumps(res, indent=2) + '\n')
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
