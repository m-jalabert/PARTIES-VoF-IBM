#!/usr/bin/env python3
"""D3 footprint of R1 after landing: extra ice loss over the control's mean thinning at
t* = 15 and 30 (maps, with the zero-crossing radius), and the azimuthal mean at
t* = 8.3, 15 and 30 (core = innermost annulus, ring = maximum; 0c definitions).

    python fig02_footprint_R1.py [--plot-only]      (needs tools/jfm_icemap_raw.py R1_n24 first)
"""
import argparse

import numpy as np

from _setup import CASE, STEP, T_END

NAME = 'fig02_footprint_R1'
TIMES = (8.3, 15.0, 30.0)


def stats(p, F, k):
    from jfm_lib import d3_footprint as d3
    thin = -float(d3.control_dh(p, F['t'][k:k + 1], F['t0'])[0])
    r, prof = d3.radial(F, k)
    i0 = int(np.argmax(prof > 0))
    excess = float(np.interp(F['t'][k], p.t, p.melt_excess))
    return dict(t=float(F['t'][k]), thin=thin, r=r, prof=prof, core=100 * prof[0] / thin,
                ring=100 * float(np.nanmax(prof)) / thin, r_ring=float(r[np.nanargmax(prof)]),
                zero=float(np.interp(0, prof[i0 - 1:i0 + 1], r[i0 - 1:i0 + 1])), r50=d3.r50(F, k),
                ident=abs(d3.integral(F, k) - excess) / excess)


def make_figdata():
    from jfm_lib import Pair
    from jfm_lib import d3_footprint as d3
    p = Pair(CASE, t_end=T_END)
    F = d3.footprint(p)
    out = dict(xc=F['xc'], zc=F['zc'], release=F['release'], times=np.array(TIMES), r50_uniform=d3.r50_uniform(F),
               map_t=F['t'])
    for tt in TIMES:
        k = int(np.argmin(abs(F['t'] - tt)))
        assert abs(F['t'][k] - tt) < 0.13, f'no ice map near t* = {tt}'
        s = stats(p, F, k)
        out.update({f'{key}_t{tt:g}': v for key, v in s.items()})
        out[f'loss_t{tt:g}'] = F['loss'][k]
    # time series of core / ring / zero radius at every map
    ser = [stats(p, F, k) for k in range(1, len(F['t']))]
    for key in ('t', 'core', 'ring', 'zero', 'r50', 'ident'):
        out[f'series_{key}'] = np.array([s[key] for s in ser])
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    cmap = LinearSegmentedColormap.from_list('bwv', ['#0072B2', '#FFFFFF', '#D55E00'])
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(J.WIDTH['full'], J.WIDTH['full'] * 0.36))
    gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, .06, .42, 1.15], wspace=.08, left=.07, right=.98, bottom=.2, top=.9)
    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 4])]
    cax = fig.add_subplot(gs[0, 2])
    E = {tt: 100 * f[f'loss_t{tt:g}'] / f[f'thin_t{tt:g}'] for tt in (15, 30)}
    lo = min(e.min() for e in E.values())
    hi = max(e.max() for e in E.values())
    norm = TwoSlopeNorm(0, vmin=min(lo, -1), vmax=max(hi, 1))  # diverging about 0; ticks below mark both sides
    X0 = f['release']
    th = np.linspace(0, 2 * np.pi, 200)
    for a, tt in zip(ax[:2], (15, 30)):
        im = a.pcolormesh(f['xc'], f['zc'], E[tt], cmap=cmap, norm=norm, shading='nearest', rasterized=True)
        z0 = float(f[f'zero_t{tt:g}'])
        a.plot(X0[0] + z0 * np.cos(th), X0[2] + z0 * np.sin(th), 'k--', lw=.6)
        a.set_aspect('equal'); a.set_xlabel(r'$x/d$'); a.set_title(rf'$t^*={tt:g}$', fontsize=9)
    ax[0].set_ylabel(r'$z/d$')
    ax[1].set_yticklabels([])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r'$-\delta h_I/\Delta h_{I,\mathrm{c}}$ (%)', labelpad=1)
    cb.set_ticks([-40, -20, 0, 4])
    for tt, c in zip(f['times'], ('#56B4E9', '#0072B2', '#000000')):
        ax[2].plot(f[f'r_t{tt:g}'], 100 * f[f'prof_t{tt:g}'] / f[f'thin_t{tt:g}'], color=c, label=rf'$t^*={tt:g}$')
    ax[2].axhline(0, color='0.6', lw=.5)
    ax[2].axvline(float(f['r50_uniform']), color='0.45', ls=':', lw=.8)
    ax[2].set_xlim(0, 4.25); ax[2].set_xlabel(r'$r/d$'); ax[2].set_ylabel('azimuthal mean (%)')
    ax[2].legend(loc='lower right')
    J.label(ax, x=0.03, y=0.97, bbox=dict(fc='white', ec='none', pad=1))
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
