#!/usr/bin/env python3
"""R-c credibility panel (Appendix B): (a) grain speed over R0 n24 at equal depth; (b) M_4 and
(c) M_8 against grain depth; (d) ice-loss enhancement over the control against t*, for R0 n24,
R0 n32, R2 (half dt), R3 (32/d, 24/d Cn) and R6 (H = 30 d). Run d8_run.py first (Sh rows).

    python fig_credibility_1c.py [--plot-only]
"""
import argparse
import json

import numpy as np

from _setup import CASES, D_WALL, ROOT, STEP, metrics, pair

NAME = 'figB1_credibility_1c'
STY = {'R0_24': dict(color='k', ls='-', lw=1.2, label=r'R0, 24/$d$'),
       'R0_32': dict(color='0.55', ls='-', label=r'R0, 32/$d$'),
       'R2': dict(color='#0072B2', ls='--', label=r'R2, $\Delta t/2$'),
       'R3': dict(color='#D55E00', ls='-.', label=r'R3, 32/$d$, 24/$d$ $Cn$'),
       'R6': dict(color='#009E73', ls=':', lw=1.4, label=r'R6, $H = 30d$')}


def sh_rows(case):
    p = (ROOT / 'steps/0_infrastructure/0c_analysis_lib/results' if case.startswith('R0') else STEP / 'results') / f'd8_rows_{case}.json'
    return json.loads(p.read_text())


def make_figdata():
    from jfm_lib import d4_dragdown as d4
    from jfm_lib.d1_settling import speed_vs_depth
    P = {k: pair(k) for k in CASES}
    z = np.linspace(2, 16, 1200)
    w0 = speed_vs_depth(P['R0_24'].run, z)
    out, M = dict(z=z), {}
    for k, p in P.items():
        rows = sh_rows(CASES[k])
        M[k] = {'D16': metrics(p, rows, 16.0)}
        out[f'{k}_wratio'] = speed_vs_depth(p.run, z) / w0
        for D in (2, 4, 8):
            out[f'{k}_M{D}'] = d4.on_depth(p, D, z)
        v = p.t >= .1
        out[f'{k}_t'], out[f'{k}_enh'] = p.t[v], 100 * p.melt_excess[v] / p.melt_control[v]
        out[f'{k}_sh_depth'] = np.array([r['depth'] for r in rows])
        out[f'{k}_sh'] = np.array([r['c_Sh_ex'] for r in rows])
    for k in ('R0_24', 'R6'):           # C7: both truncated at grain depth 12 d
        M[k]['D12'] = metrics(pair(k, D_WALL), sh_rows(CASES[k]), D_WALL)
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)
    (STEP / 'figdata' / 'metrics_1c.json').write_text(json.dumps(M, indent=1) + '\n')


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    fig, ax = J.figure('full', aspect=0.70, nrows=2, ncols=2)
    ax = ax.ravel()
    for k in STY:
        ax[0].plot(f['z'], f[f'{k}_wratio'], **STY[k])
        ax[1].plot(f['z'], f[f'{k}_M4'], **STY[k])
        ax[2].plot(f['z'], f[f'{k}_M8'], **STY[k])
        ax[3].plot(f[f'{k}_t'], f[f'{k}_enh'], **STY[k])
    ax[0].set_ylabel(r'$w/w_{\mathrm{R0},24}$')
    ax[1].set_ylabel(r'$M_4/V_g$')
    ax[2].set_ylabel(r'$M_8/V_g$')
    for a in ax[:3]:
        a.set_xlabel(r'grain depth $/d$')
        a.axvline(D_WALL, color='0.8', lw=.5, zorder=0)
    ax[3].set_xlabel(r'$t^*$')
    ax[3].set_ylabel(r'ice-loss enhancement (%)')
    ax[3].set_ylim(bottom=0)
    ax[1].legend(loc='lower right', fontsize=7)
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
