#!/usr/bin/env python3
"""3a figures C-a ... C-e previews (PLAN §4.3) from figdata/3a_metrics.npz and results/scores.json
(analyse_3a.py). One sequential ramp keyed to the areal density (dark = dense), R0 = C08 included.

    python figs_3a.py            -> figures/figC{a,b,c,d,e,f}_*_3a.{pdf,png}
"""
import json

import numpy as np

from _setup import L, ORDER, STEP

RAMP = {'C04': '#08306B', 'C06': '#2171B5', 'R0': '#6BAED6'}
LAB = {'C04': r'$L=4\,d$', 'C06': r'$L=6\,d$', 'R0': r'$L=8\,d$ (R0)'}
PRED = '#9ECAE1'


def load():
    return np.load(STEP / 'figdata' / '3a_metrics.npz'), json.loads((STEP / 'results' / 'scores.json').read_text())


def fig_a(J, f, s):
    """C-a: settling speed against depth; terminal speed against d/L with the confinement fit."""
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    wsn = float(f['w_sn'])
    for k in ORDER:
        ax[0].plot(f[f'{k}_grain_depth'], f[f'{k}_grain_w'] / wsn, color=RAMP[k], label=LAB[k])
    ax[0].axhline(1, color='0.6', lw=.6, ls='--', label='Schiller–Naumann')
    ax[0].axvline(16, color='0.85', lw=.5, ls=':')
    ax[0].set_xlabel(r'grain depth $/d$'); ax[0].set_ylabel(r'$w/w_{SN}$')
    ax[0].set_ylim(0.6, 1.05); ax[0].legend(fontsize=6.5, loc='lower right')
    b = ax[1]
    H = s['hindered_fit']
    xx = np.linspace(0, 0.27, 200)
    b.plot(xx, H['w_inf_U'] / wsn * (1 - H['a'] * xx ** H['exponent']), color='0.2', lw=1,
           label=rf"$w_\infty[1-{H['a']:.2f}(d/L)^{{{H['exponent']:.2f}}}]$")
    ur = (np.pi / 4) * xx ** 2 / (1 - (np.pi / 4) * xx ** 2)
    b.plot(xx, H['w_inf_U'] / wsn * (1 - ur), color='0.55', lw=1, ls='--', label='return flow only')
    for k in ORDER:
        b.plot(1 / L[k], H['w_terminal_U'][k] / wsn, 'o', color=RAMP[k], ms=5)
    for c, r in H['pred_ratio_R0'].items():
        b.plot(1 / int(c[1:]), r * H['w_terminal_U']['R0'] / wsn, 'o', mfc='none', color=PRED, ms=5)
    b.plot([], [], 'o', mfc='none', color=PRED, ms=5, label='C12, C16 (predicted)')
    b.set_xlabel(r'$d/L$'); b.set_ylabel(r'terminal $w/w_{SN}$'); b.set_xlim(0, 0.27); b.set_ylim(0.7, 1.05)
    b.legend(fontsize=6.2, loc='lower left')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figCa_settling_3a')


def fig_b(J, f, s):
    """C-b: drag-down per grain against depth and peak ratios against n_A d^2."""
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for k in ORDER:
        ax[0].plot(f[f'{k}_depth'], f[f'{k}_M4'], color=RAMP[k], label=LAB[k])
        ax[0].plot(f[f'{k}_depth'], f[f'{k}_M8'], color=RAMP[k], ls='--', lw=.8)
    ax[0].set_xlabel(r'grain depth $/d$'); ax[0].set_ylabel(r'$M_4/V_g$ (solid), $M_8/V_g$ (dashed)')
    ax[0].legend(fontsize=6.5, loc='center right')
    n = f['nA_d2']
    for D, m in ((2, 'o'), (4, 's'), (8, '^')):
        ax[1].plot(n, f[f'ratio_M{D}'], marker=m, color='0.25', ms=4, lw=.8, label=rf'$M_{D}$')
    ax[1].axhspan(0.8, 1.2, color='0.93', zorder=0)
    ax[1].axhline(1, color='0.7', lw=.5)
    ax[1].set_xlabel(r'$n_A d^2$'); ax[1].set_ylabel(r'peak $M_D$ per grain / R0'); ax[1].set_ylim(0, 1.3)
    ax[1].legend(fontsize=6.5, loc='lower left')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figCb_dragdown_3a')


def fig_c(J, f, s):
    """C-c: area-averaged enhancement against n_A d^2; extra ice loss per grain against time; core/ring ratios."""
    fig, ax = J.figure('full', aspect=0.30, ncols=3)
    n = f['nA_d2']
    nn = np.linspace(0, 0.07, 50)
    E0 = f['E_pct'][list(ORDER).index('R0')] / n[list(ORDER).index('R0')]
    ax[0].plot(nn, E0 * nn, color='0.6', lw=.8, ls='--', label='linear through R0')
    for k, x, y in zip(ORDER, n, f['E_pct']):
        ax[0].plot(x, y, 'o', color=RAMP[k], ms=5)
    ax[0].set_xlabel(r'$n_A d^2$'); ax[0].set_ylabel(r'$E=\Delta V_I/V_{I,\mathrm{ctrl}}$ at D16 (%)')
    ax[0].legend(fontsize=6.2, loc='lower right')
    for k in ORDER:
        ax[1].plot(f[f'{k}_t'], f[f'{k}_excess_gv'] * 1e3, color=RAMP[k], label=LAB[k])
        ax[1].plot(f[f'{k}_t'][-1], f[f'{k}_excess_gv'][-1] * 1e3, 'o', color=RAMP[k], ms=3.5)
    ax[1].axvline(s['R0']['t_D16'], color='0.85', lw=.5, ls=':')
    ax[1].set_xlabel(r'$t^*$'); ax[1].set_ylabel(r'$10^3\,\Delta V_I/V_g$ per grain')
    ax[1].legend(fontsize=6.2, loc='lower right')
    for q, m, lab in (('ice_D16', 'o', 'total, D16'), ('ice_teq', 'D', rf"total, $t^*={s['R0']['t_D16']:.2f}$"),
                      ('core_D16', 's', r'core deficit ($r<1.6\,d$)'), ('ring_D16', '^', 'ring excess')):
        ax[2].plot(n, f[f'ratio_{q}'], marker=m, ms=4, lw=.8, color='0.25' if 'ice' in q else '0.6',
                   mfc='none' if q == 'ice_teq' else None, label=lab)
    ax[2].axhspan(0.9, 1.1, color='0.93', zorder=0)
    ax[2].set_xlabel(r'$n_A d^2$'); ax[2].set_ylabel('per grain / R0'); ax[2].set_ylim(0, 1.2)
    ax[2].legend(fontsize=6, loc='lower left')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figCc_melt_3a')


def tile(f, k, tag, W=8.0):
    """Periodic images of a cell's map, cropped to a W x W window centred on a release point."""
    x, z, M = f[f'{k}_xc'], f[f'{k}_zc'], 100 * f[f'{k}_loss_{tag}'] / f[f'{k}_thin_{tag}']
    Lk = L[k]
    reps = int(np.ceil(W / Lk)) + 2
    X = np.concatenate([x + i * Lk for i in range(reps)]) - Lk
    Z = np.concatenate([z + i * Lk for i in range(reps)]) - Lk
    T = np.tile(M, (reps, reps))
    x0, z0 = f[f'{k}_release'][0], f[f'{k}_release'][2]
    sx, sz = (X > x0 - W / 2) & (X < x0 + W / 2), (Z > z0 - W / 2) & (Z < z0 + W / 2)
    centres = [(x0 + i * Lk - x0, z0 + j * Lk - z0) for i in range(-2, 3) for j in range(-2, 3)
               if abs(i * Lk) < W / 2 + .5 and abs(j * Lk) < W / 2 + .5]
    return X[sx] - x0, Z[sz] - z0, T[np.ix_(sz, sx)], centres


def fig_d(J, f, s):
    """C-d: footprint maps on a shared 8 d x 8 d window (periodic images), t* = 2 and D16."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    cmap = LinearSegmentedColormap.from_list('bwv', ['#0072B2', '#F2F2F2', '#D55E00'])
    fig, ax = plt.subplots(2, 3, figsize=(J.WIDTH['full'], J.WIDTH['full'] * 0.66), constrained_layout=True)
    for i, tag in enumerate(('t2', 'D16')):
        T = {k: tile(f, k, tag) for k in ORDER}
        lim = max(np.percentile(np.abs(v[2]), 99.5) for v in T.values())
        norm = TwoSlopeNorm(0, -lim, lim)
        for j, k in enumerate(ORDER):
            a = ax[i, j]
            X, Z, M, cs = T[k]
            im = a.pcolormesh(X, Z, M, cmap=cmap, norm=norm, shading='auto', rasterized=True)
            for (cx, cz) in cs:
                a.add_patch(plt.Circle((cx, cz), 0.5, fill=False, lw=.5, color='k'))
            h = L[k] / 2
            a.add_patch(plt.Rectangle((-h, -h), L[k], L[k], fill=False, lw=.5, ls=':', color='0.3'))
            a.set_xlim(-4, 4); a.set_ylim(-4, 4); a.set_aspect('equal')
            a.set_xticks([-4, 0, 4]); a.set_yticks([-4, 0, 4])
            a.set_title(f"{LAB[k]}, {'$t^*=2$' if tag == 't2' else 'D16'}", fontsize=8)
            if j == 0:
                a.set_ylabel(r'$z/d$')
            if i == 1:
                a.set_xlabel(r'$x/d$')
        fig.colorbar(im, ax=ax[i, :], shrink=.9, label='extra loss / control thinning (%)')
    J.label(ax.ravel())
    return J.save(fig, STEP / 'figures' / 'figCd_footprint_3a')


def fig_e(J, f, s):
    """Radial profiles of the extra loss about the release point (minimum-image distance)."""
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for j, tag in enumerate(('t2', 'D16')):
        for k in ORDER:
            ax[j].plot(f[f'{k}_rad_r_{tag}'], f[f'{k}_rad_{tag}'], color=RAMP[k], label=LAB[k] if j == 0 else None)
            ax[j].axvline(L[k] / 2, color=RAMP[k], lw=.5, ls=':')
        ax[j].axhline(0, color='0.7', lw=.5); ax[j].axvline(1.6, color='0.8', lw=.5, ls='--')
        ax[j].set_xlabel(r'$r/d$'); ax[j].set_title('$t^*=2$' if tag == 't2' else 'D16', fontsize=8)
    ax[0].set_ylabel('extra loss / control thinning (%)')
    ax[0].legend(fontsize=6.5, loc='lower right')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figCe_radial_3a')


def fig_f(J, f, s):
    """O5: peak upward velocity and the cell-mean upwelling at the near-ice plane, t* < 2; upwelling per grain."""
    fig, ax = J.figure('full', aspect=0.38, ncols=2)
    for k in ORDER:
        t = f[f'{k}_suction_t']
        m = t > 0
        ax[0].plot(t[m], f[f'{k}_suction_vmax'][m], color=RAMP[k], label=LAB[k])
        ax[1].plot(t[m], f[f'{k}_suction_vup'][m] * L[k] ** 2, color=RAMP[k], label=LAB[k])
    ax[0].set_yscale('log'); ax[0].set_xlim(0, 2)
    ax[0].set_xlabel(r'$t^*$'); ax[0].set_ylabel(r'max upward $v/U$, ice plane')
    ax[0].legend(fontsize=6.5)
    ax[1].set_xlim(0, 2); ax[1].set_xlabel(r'$t^*$')
    ax[1].set_ylabel(r'upwelling per grain $/(U d^2)$')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / 'figCf_suction_3a')


def main():
    from jfm_lib import jfmfig as J
    f, s = load()
    for fn in (fig_a, fig_b, fig_c, fig_d, fig_e, fig_f):
        print(fn(J, f, s))


if __name__ == '__main__':
    main()
