#!/usr/bin/env python3
"""Fig. 3 (passive twin): (a) excess meltwater below 2, 4 and 8 d against time, R0 (solid)
and R5 (passive scalars, dashed); (b) excess meltwater per unit depth at D16.

    python fig03_passive_twin_1b.py [--plot-only]
"""
import argparse

import numpy as np

from _setup import STEP, pairs

NAME = 'fig03_passive_twin_1b'
COL = {2: '#0072B2', 4: '#D55E00', 8: '#009E73'}


def make_figdata():
    from jfm_lib import d4_dragdown as d4
    P = pairs()
    out = {}
    for k in ('R0', 'R5'):
        p = P[k]
        out[f'{k}_t'] = p.t
        out[f'{k}_depth'] = p.grain_depth
        for D in (2, 4, 8):
            out[f'{k}_M{D}'] = p.penetration[D]
        out[f'{k}_prof_depth'], out[f'{k}_prof'] = d4.final_profile(p)
        out[f'{k}_t_end'] = p.t_end
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for D in (2, 4, 8):
        ax[0].plot(f['R0_t'], f[f'R0_M{D}'], color=COL[D], ls='-', label=rf'$D={D}\,d$')
        ax[0].plot(f['R5_t'], f[f'R5_M{D}'], color=COL[D], ls='--')
    ax[0].plot([], [], color='0.3', ls='-', label='R0')
    ax[0].plot([], [], color='0.3', ls='--', label='R5 (passive)')
    ax[0].set_xlabel(r'$t^*$')
    ax[0].set_ylabel(r'$M_D/V_g$')
    ax[0].legend(loc='upper left', fontsize=7, ncol=2, bbox_to_anchor=(0.08, 1))
    for k, ls in (('R0', '-'), ('R5', '--')):
        ax[1].plot(f[f'{k}_prof'], f[f'{k}_prof_depth'], color='0.15' if k == 'R0' else '#009E73', ls=ls,
                   label=k if k == 'R0' else 'R5 (passive)')
    ax[1].axvline(0, color='0.6', lw=.5)
    ax[1].set_ylim(20, 0)
    ax[1].set_xlabel(r'excess meltwater per depth $/(V_g\,d^{-1})$')
    ax[1].set_ylabel(r'depth below the interface $/d$')
    ax[1].legend(loc='lower right', fontsize=7)
    J.label(ax[:1])
    J.label(ax[1:], start='b', x=0.02, y=0.10)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
