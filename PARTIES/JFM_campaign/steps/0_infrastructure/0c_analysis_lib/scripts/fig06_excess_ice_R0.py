#!/usr/bin/env python3
"""Candidate Fig. 6 panels: excess ice loss Delta V_I/V_g and enhancement over the control, R0.

    python fig06_excess_ice_R0.py [--plot-only]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
NAME = 'fig06_excess_ice_R0'


def make_figdata():
    from jfm_lib import Pair, VG
    from jfm_lib import d2_melt as d2
    out = {}
    for n in (24, 32):
        p = Pair(f'R0_n{n}')
        m = d2.melt(p)
        out.update({f't_n{n}': p.t, f'excess_gv_n{n}': p.melt_excess / VG,
                    f'control_gv_n{n}': p.melt_control / VG, f'grain_gv_n{n}': p.melt_grain / VG,
                    f't_enh_n{n}': m['t_enh'], f'enh_pct_n{n}': m['enhancement_pct'],
                    f'mid_n{n}': m['mid'], f'rate_n{n}': m['rate_um_s'], f'rate_c_n{n}': m['rate_control_um_s'],
                    f't_end_n{n}': p.t_end})
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    fig, ax = J.figure('full', aspect=0.36, ncols=2)
    for n in (24, 32):
        J.res_line(ax[0], f[f't_n{n}'], f[f'excess_gv_n{n}'] * 1e3, n)
        J.res_line(ax[1], f[f't_enh_n{n}'], f[f'enh_pct_n{n}'], n)
    ax[0].set_ylabel(r'$10^{3}\,\Delta V_I/V_g$')
    ax[1].set_ylabel(r'$\Delta V_I / V_{I,\mathrm{control}}$ (%)')
    for a in ax:
        a.set_xlabel(r'$t^*$')
        a.set_xlim(0, float(max(f['t_end_n24'], f['t_end_n32'])))
        a.axhline(0, color='0.6', lw=.5)
    ax[0].legend(loc='lower right')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
