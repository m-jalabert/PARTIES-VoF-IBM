#!/usr/bin/env python3
"""H-a (2a): (a) excess ice loss over time for g = 0.25, 0.35 (R0) and 3 d; (b) excess
meltwater below 4 d against grain depth. Reads figdata/2a_metrics.npz (analyse_2a.py)."""
import numpy as np

from _setup import STEP

NAME = 'figHa_ice_2a'
STY = {'H025': ('#D55E00', r'$g=0.25\,d$'), 'R0': ('0.15', r'$g=0.35\,d$ (R0)'), 'H300': ('#0072B2', r'$g=3\,d$')}


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / '2a_metrics.npz')
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for k, (c, lab) in STY.items():
        ax[0].plot(f[f'{k}_t'], f[f'{k}_excess_gv'], color=c, label=lab)
        ax[1].plot(f[f'{k}_depth'], f[f'{k}_M4'], color=c, label=lab)
    ax[0].set_xlabel(r'$t^*$'); ax[0].set_ylabel(r'$\Delta V_I/V_g$')
    ax[1].set_xlabel(r'grain depth $/d$'); ax[1].set_ylabel(r'$M_4/V_g$')
    ax[0].legend(loc='upper left', fontsize=7, bbox_to_anchor=(0.08, 1))
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    print(plot())
