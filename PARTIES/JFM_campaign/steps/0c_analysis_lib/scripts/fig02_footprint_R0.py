#!/usr/bin/env python3
"""Candidate Fig. 2 panel: ice-loss footprint of R0 at D16 (last ice map before D16).
(a) extra loss -delta_h_I over the control's mean thinning, 24/d, with r50;
(b) its azimuthal mean against distance from the release point, 24/d and 32/d.

    python fig02_footprint_R0.py [--plot-only]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
sys.path.insert(0, str(STEP.parents[1] / 'tools'))
NAME = 'fig02_footprint_R0'


def make_figdata():
    from jfm_lib import Pair
    from jfm_lib import d3_footprint as d3
    out = {}
    for n in (24, 32):
        p = Pair(f'R0_n{n}')
        F = d3.footprint(p)
        k = len(F['t']) - 1
        thin_c = -float(d3.control_dh(p, F['t'][k:k + 1], F['t0'])[0])     # control mean thinning (d)
        r, prof = d3.radial(F, k)
        out.update({f'loss_n{n}': F['loss'][k], f'xc_n{n}': F['xc'], f'zc_n{n}': F['zc'],
                    f'r_n{n}': r, f'prof_n{n}': prof, f'thin_c_n{n}': thin_c, f't_n{n}': F['t'][k],
                    f'r50_n{n}': d3.r50(F, k), f'release_n{n}': F['release'],
                    f'r50_uniform': d3.r50_uniform(F)})
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    cmap = LinearSegmentedColormap.from_list('bwv', ['#0072B2', '#FFFFFF', '#D55E00'])
    fig, ax = J.figure('full', aspect=0.42, ncols=2, gridspec_kw=dict(width_ratios=[1, 1.15]))
    n = 24
    E = 100 * f[f'loss_n{n}'] / f[f'thin_c_n{n}']
    im = ax[0].pcolormesh(f[f'xc_n{n}'], f[f'zc_n{n}'], E, cmap=cmap, shading='nearest', rasterized=True,
                          norm=TwoSlopeNorm(0, vmin=min(E.min(), -1), vmax=max(E.max(), 1)))
    X0 = f[f'release_n{n}']
    th = np.linspace(0, 2 * np.pi, 200)
    ax[0].plot(X0[0] + f[f'r50_n{n}'] * np.cos(th), X0[2] + f[f'r50_n{n}'] * np.sin(th), 'k--', lw=.7)
    ax[0].plot(X0[0], X0[2], 'k+', ms=6, mew=.8)
    ax[0].set_aspect('equal')
    ax[0].set_xlabel(r'$x/d$')
    ax[0].set_ylabel(r'$z/d$')
    cb = fig.colorbar(im, ax=ax[0], shrink=.9, pad=.02)
    cb.set_label(r'$-\delta h_I/\Delta h_{I,\mathrm{c}}$ (%)')
    cb.set_ticks([-50, -25, 0, 2, 4])
    for k in (24, 32):
        J.res_line(ax[1], f[f'r_n{k}'], 100 * f[f'prof_n{k}'] / f[f'thin_c_n{k}'], k)
        ax[1].axvline(float(f[f'r50_n{k}']), color=J.RES[k]['color'], ls=J.RES[k]['ls'], lw=.6)
    ax[1].axvline(float(f['r50_uniform']), color='0.45', ls=':', lw=.8)
    ax[1].axhline(0, color='0.6', lw=.5)
    ax[1].set_xlim(0, 4.25)
    ax[1].set_xlabel(r'distance from the release point, $r/d$')
    ax[1].set_ylabel(r'azimuthal mean (%)')
    ax[1].legend(loc='center right')
    J.label(ax, x=0.03, y=0.97, bbox=dict(fc='white', ec='none', pad=1))
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
