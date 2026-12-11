#!/usr/bin/env python3
"""2b figures H-a ... H-f (PLAN §4.1) from figdata/2b_metrics.npz and results/scores.json
(analyse_2b.py). One sequential blue ramp keyed to the gap (dark = near the ice), R0 included.

    python figs_2b.py            -> figures/figH{a,b,c,d,e,f}_*_2b.{pdf,png}
"""
import json

import numpy as np

from _setup import DELTA_S, GAP, ORDER, STEP

# sequential, one hue, dark (g small) -> light (g large); lightest step kept readable on white
RAMP = ['#08306B', '#08519C', '#2171B5', '#4292C6', '#6BAED6', '#9ECAE1']
COL = dict(zip(ORDER, RAMP))
LAB = {k: (rf'$g={GAP[k]:g}\,d$' + (' (R0)' if k == 'R0' else '')) for k in ORDER}


def load():
    return np.load(STEP / 'figdata' / '2b_metrics.npz'), json.loads((STEP / 'results' / 'scores.json').read_text())


def gap_axis(ax):
    sec = ax.secondary_xaxis('top', functions=(lambda g: g / DELTA_S, lambda s: s * DELTA_S))
    sec.set_xlabel(r'$g/\delta_S$')


def fig_a(J, f, s):
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for k in ORDER:
        ax[0].plot(f[f'{k}_t'], f[f'{k}_excess_gv'], color=COL[k], label=LAB[k])
        ax[1].plot(f[f'{k}_depth'], f[f'{k}_M4'], color=COL[k])
    ax[0].set_xlabel(r'$t^*$'); ax[0].set_ylabel(r'$\Delta V_I/V_g$')
    ax[1].set_xlabel(r'grain depth $/d$'); ax[1].set_ylabel(r'$M_4/V_g$')
    ax[0].legend(loc='upper left', fontsize=6.5, bbox_to_anchor=(0.06, 1))
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figHa_ice_2b')


def fig_b(J, f, s):
    fig, ax = J.figure('full', aspect=0.42, ncols=2)
    g = f['gap_d']
    gg = np.geomspace(0.2, 3.5, 200)
    F = s['sweep']['ice_D16']['fits']
    a = ax[0]
    a.plot(g, f['E_D16'], 'o', color=RAMP[1], ms=4.5, label='D16')
    a.plot(g, f['E_teq'], 'o', mfc='none', color=RAMP[3], ms=4.5, label=r'$t^*=7.66$')
    a.plot(gg, F['exp']['A'] * np.exp(-gg / F['exp']['ell_d']), color='0.2', lw=1,
           label=rf"$\exp(-g/\ell)$, $\ell={F['exp']['ell_d']:.2f}\,d$")
    a.plot(gg, F['powerlaw']['A'] * gg ** F['powerlaw']['exponent'], color='0.55', lw=1, ls='--',
           label=rf"$g^{{{F['powerlaw']['exponent']:.2f}}}$")
    a.axhline(0.5, color='0.8', lw=.6, zorder=0)
    a.set_yscale('log'); a.set_ylim(0.02, 2)
    a.set_xlabel(r'$g/d$'); a.set_ylabel(r'$E_H=\Delta V_I/\Delta V_I^{R0}$')
    a.legend(fontsize=6.5, loc='lower left')
    gap_axis(a)
    b = ax[1]
    b.plot(g, f['E_D16'], 'o-', color=RAMP[1], ms=4, lw=1, label='total')
    b.plot(g, f['ratio_core_D16'], 's-', color=RAMP[3], ms=4, lw=1, label=r'core ($r<1.6\,d$)')
    b.plot(g, f['ratio_ring_D16'], '^-', color=RAMP[5], ms=4, lw=1, label='ring')
    b.set_yscale('log'); b.set_ylim(0.02, 2)
    b.set_xlabel(r'$g/d$'); b.set_ylabel(r'ratio to R0 at D16')
    b.legend(fontsize=6.5, loc='lower left')
    gap_axis(b)
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figHb_collapse_2b')


def fig_c(J, f, s):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    keys = ('H025', 'H075', 'H300')
    cmap = LinearSegmentedColormap.from_list('bwv', ['#0072B2', '#F2F2F2', '#D55E00'])
    fig, ax = plt.subplots(2, 3, figsize=(J.WIDTH['full'], J.WIDTH['full'] * 0.66), constrained_layout=True)
    for i, tag in enumerate(('t2', 'D16')):
        E = {k: 100 * f[f'{k}_loss_{tag}'] / f[f'{k}_thin_{tag}'] for k in keys}
        lim = max(np.percentile(np.abs(v), 99.5) for v in E.values())
        norm = TwoSlopeNorm(0, -lim, lim)
        for j, k in enumerate(keys):
            a = ax[i, j]
            im = a.pcolormesh(f[f'{k}_xc'], f[f'{k}_zc'], E[k], cmap=cmap, norm=norm, shading='auto', rasterized=True)
            X0 = f[f'{k}_release']
            a.add_patch(plt.Circle((X0[0], X0[2]), 0.5, fill=False, lw=.6, color='k'))
            a.set_aspect('equal'); a.set_xticks([0, 4, 8]); a.set_yticks([0, 4, 8])
            a.set_title(f"$g={GAP[k]:g}\\,d$, {'$t^*=2$' if tag == 't2' else 'D16'}", fontsize=8)
            if j == 0:
                a.set_ylabel(r'$z/d$')
            if i == 1:
                a.set_xlabel(r'$x/d$')
        fig.colorbar(im, ax=ax[i, :], shrink=.9, label='extra loss / control thinning (%)')
    J.label(ax.ravel())
    return J.save(fig, STEP / 'figures' / 'figHc_footprint_2b')


def fig_d(J, f, s):
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for j, tag in enumerate(('t2', 'D16')):
        for k in ORDER:
            ax[j].plot(f[f'{k}_rad_r_{tag}'], f[f'{k}_rad_{tag}'], color=COL[k], label=LAB[k] if j == 0 else None)
        ax[j].axhline(0, color='0.7', lw=.5); ax[j].axvline(1.6, color='0.8', lw=.5, ls=':')
        ax[j].set_xlabel(r'$r/d$'); ax[j].set_title('$t^*=2$' if tag == 't2' else 'D16', fontsize=8)
    ax[0].set_ylabel('extra loss / control thinning (%)')
    ax[0].legend(fontsize=6.5, loc='lower right')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figHd_radial_2b')


def fig_e(J, f, s):
    fig, ax = J.figure('half', aspect=0.85)
    g = f['gap_d'] / DELTA_S
    for D, c, m in ((2, RAMP[1], 'o'), (4, RAMP[3], 's'), (8, RAMP[5], '^')):
        ax.plot(g, f[f'ratio_M{D}'], marker=m, color=c, ms=4, lw=1, label=rf'$M_{D}$')
    ax.axhline(1, color='0.8', lw=.5); ax.axhline(0, color='0.8', lw=.5)
    ax.set_xlabel(r'$g/\delta_S$'); ax.set_ylabel(r'peak $M_D$ / R0')
    ax.legend(fontsize=6.5)
    return J.save(fig, STEP / 'figures' / 'figHe_dragdown_2b')


def fig_f(J, f, s):
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for k in ORDER:
        t, v = f[f'{k}_suction_t'], f[f'{k}_suction_vmax']
        ax[0].plot(t[t > 0], v[t > 0], color=COL[k], label=LAB[k])
    ax[0].set_yscale('log'); ax[0].set_xlabel(r'$t^*$'); ax[0].set_ylabel(r'max upward $v/U$, ice plane')
    ax[0].set_xlim(0, 2)
    ax[0].legend(fontsize=6, loc='upper right', ncols=2)
    ax[1].plot(f['ratio_suction'], f['E_D16'], 'o', color=RAMP[1], ms=4.5)
    for k, x, y in zip(ORDER, f['ratio_suction'], f['E_D16']):
        ax[1].annotate(f'{GAP[k]:g}', (x, y), xytext=(3, -3), textcoords='offset points', fontsize=6.5)
    ax[1].set_xscale('log'); ax[1].set_yscale('log'); ax[1].set_xlim(0.03, 2.5)
    ax[1].set_xlabel('peak suction / R0'); ax[1].set_ylabel(r'$E_H$ at D16')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figHf_suction_2b')


def main():
    from jfm_lib import jfmfig as J
    f, s = load()
    for fn in (fig_a, fig_b, fig_c, fig_d, fig_e, fig_f):
        print(fn(J, f, s))


if __name__ == '__main__':
    main()
