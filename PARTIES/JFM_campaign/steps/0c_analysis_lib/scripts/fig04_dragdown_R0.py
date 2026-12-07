#!/usr/bin/env python3
"""Candidate Fig. 4: meltwater drag-down M_D/V_g against grain depth, R0, 24/d and 32/d,
(b) normalised 24/32 difference per plane (the planned inset, drawn as a side panel). figdata first, then the figure.

    python fig04_dragdown_R0.py [--plot-only]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
sys.path.insert(0, str(STEP.parents[1] / 'tools'))
NAME = 'fig04_dragdown_R0'


def make_figdata():
    from jfm_lib import Pair
    from jfm_lib import d4_dragdown as d4
    P = [Pair('R0_n24'), Pair('R0_n32')]
    cmp = d4.compare(P)
    out = dict(z=cmp[2]['z'], planes=np.array(sorted(cmp)), end_rule='D16',
               t_end=np.array([p.t_end for p in P]))
    for D, c in cmp.items():
        out[f'M{D}_n24'], out[f'M{D}_n32'] = c['curves']
        out[f'diff_pct_D{D}'] = c['diff_pct']
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    planes = f['planes']
    cols = ['#000000', '#0072B2', '#009E73', '#E69F00', '#CC79A7']
    fig, ax = J.figure('full', aspect=0.42, ncols=2, gridspec_kw=dict(width_ratios=[2.6, 1]))
    for D, c in zip(planes, cols):
        ax[0].plot(f['z'], f[f'M{D}_n24'], color=c, ls='-', label=f'$D={D}d$')
        ax[0].plot(f['z'], f[f'M{D}_n32'], color=c, ls='--', lw=.8)
    ax[0].axhline(0, color='0.6', lw=.5)
    ax[0].set_xlim(2, 16)
    ax[0].set_xlabel(r'grain depth, $D_p/d$')
    ax[0].set_ylabel(r'$M_D/V_g$')
    ax[0].legend(loc='upper left', bbox_to_anchor=(0.0, 0.9))
    d = [float(f[f'diff_pct_D{D}']) for D in planes]
    for D, v, c in zip(planes, d, cols):
        ax[1].plot(D, v, 'o', color=c, ms=4)
    ax[1].plot(planes, d, color='0.5', lw=.6, zorder=0)
    ax[1].set_xticks(planes)
    ax[1].set_xlabel(r'plane depth, $D/d$')
    ax[1].set_ylabel(r'$24$ vs $32$ cells$/d$ (%)')
    ax[1].set_ylim(0, max(d) * 1.2)
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
