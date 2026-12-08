#!/usr/bin/env python3
"""R-a (Fig. 6 long panel): excess ice loss of R1 over 0 <= t* <= 30, with the grain depth;
(b) excess-loss rate in unit-time windows over its value at t* = 8.3 (criterion O1).

    python fig06_excess_ice_R1.py [--plot-only]
"""
import argparse

import numpy as np

from _setup import CASE, STEP, T_END

NAME = 'fig06_excess_ice_R1'


def slope(t, y, a, b):
    k = (t >= a) & (t <= b)
    return float(np.polyfit(t[k], y[k], 1)[0])


def make_figdata():
    from jfm_lib import Pair, VG
    from jfm_lib import d2_melt as d2
    p = Pair(CASE, t_end=T_END)
    m = d2.melt(p, n_intervals=30)
    gt, gz, gw = p.run.grain()
    edges = np.arange(0, T_END + 1e-9, 1.0)
    win = np.array([slope(p.t, p.melt_excess, a, b) for a, b in zip(edges[:-1], edges[1:])])
    out = dict(t=p.t, excess_gv=p.melt_excess / VG, control_gv=p.melt_control / VG, grain_gv=p.melt_grain / VG,
               t_enh=m['t_enh'], enh_pct=m['enhancement_pct'], grain_t=gt, grain_depth=gz, grain_w=gw,
               win_edges=edges, win_rate=win, rate_83=slope(p.t, p.melt_excess, 7.8, 8.8),
               t_d16=float(np.interp(16, gz[gt < 10], gt[gt < 10])), t_end=T_END)
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    fig, ax = J.figure('full', aspect=0.36, ncols=2)
    J.res_line(ax[0], f['t'], f['excess_gv'] * 1e3, 24, label=r'$\Delta V_I/V_g$')
    ax[0].set_ylabel(r'$10^{3}\,\Delta V_I/V_g$')
    tw = ax[0].twinx()
    tw.plot(f['grain_t'], f['grain_depth'], color='0.35', ls='--', lw=.8)
    tw.set_ylabel(r'grain depth $/d$', color='0.35')
    tw.tick_params(axis='y', colors='0.35')
    tw.set_ylim(0, 21)
    tw.invert_yaxis()
    mid = .5 * (f['win_edges'][1:] + f['win_edges'][:-1])
    ax[1].step(mid, f['win_rate'] / f['rate_83'], where='mid', color=J.RES[24]['color'])
    ax[1].axhline(1, color='0.6', lw=.5)
    ax[1].axhline(0.1, **J.CONTROL)
    ax[1].set_ylim(0, 1.15)
    ax[1].set_ylabel(r'$\mathrm{d}\Delta V_I/\mathrm{d}t$ / value at $t^*=8.3$')
    for a in ax:
        a.set_xlabel(r'$t^*$')
        a.set_xlim(0, float(f['t_end']))
        a.axvline(float(f['t_d16']), color='0.6', lw=.5, ls=':')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
