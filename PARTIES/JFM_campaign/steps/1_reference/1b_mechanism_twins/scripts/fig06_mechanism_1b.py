#!/usr/bin/env python3
"""R-b (Fig. 6 mechanism panel): (a) M_2 and (b) M_4 against grain depth for R0, R4 (melting
off) and R5 (passive scalars); (c) settling speed ratio to R0 against depth; (d) enhancement
over the control: ice loss (R0, R5) and heat conducted into the ice (R4, no melt).

    python fig06_mechanism_1b.py [--plot-only]
"""
import argparse

import numpy as np

from _setup import PLANES, STEP, heat_into_ice, pairs

NAME = 'fig06_mechanism_1b'
STY = {'R0': dict(color='#0072B2', ls='-', label=r'R0 (reference)'),
       'R4': dict(color='#E69F00', ls='--', label=r'R4 (melting off)'),
       'R5': dict(color='#009E73', ls='-.', label=r'R5 (passive scalars)')}


def make_figdata():
    from jfm_lib import VG, interp
    from jfm_lib import d4_dragdown as d4
    from jfm_lib.d1_settling import speed_vs_depth
    P = pairs()
    z = np.linspace(2, min(p.grain_depth[-1] for p in P.values()), 1200)
    out = dict(z=z)
    w0 = speed_vs_depth(P['R0'].run, z)
    for k, p in P.items():
        for D in (2, 4, 6, 8, 12):
            out[f'{k}_M{D}'] = d4.on_depth(p, D, z)
            out[f'{k}_M{D}_t'] = p.penetration[D]
        out[f'{k}_t'], out[f'{k}_depth'] = p.t, p.grain_depth
        out[f'{k}_wratio'] = speed_vs_depth(p.run, z) / w0
        out[f'{k}_t_end'] = p.t_end
        valid = p.t >= .1
        out[f'{k}_t_enh'] = p.t[valid]
        out[f'{k}_enh_ice'] = 100 * p.melt_excess[valid] / p.melt_control[valid] if k != 'R4' else np.zeros(valid.sum())
        out[f'{k}_excess_gv'] = p.melt_excess / VG
    # R4: heat conducted into the ice, grain run - area-scaled control, on the grain run's times
    p = P['R4']
    tg, qg = heat_into_ice(p.run)
    tc, qc = heat_into_ice(p.ctrl)
    t = p.t
    Qg, Qc = interp(tg, qg, t), p.scale * interp(tc, qc, t)
    valid = t >= .1
    out.update(R4_heat_t=t, R4_heat_grain=Qg, R4_heat_ctrl=Qc, R4_heat_excess_gv=(Qg - Qc) / VG,
               R4_t_enh=t[valid], R4_enh_heat=100 * (Qg - Qc)[valid] / Qc[valid])
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    fig, ax = J.figure('full', aspect=0.70, nrows=2, ncols=2)
    ax = ax.ravel()
    for k in ('R0', 'R4', 'R5'):
        for a, D in zip(ax[:2], (2, 4)):
            a.plot(f['z'], f[f'{k}_M{D}'], **STY[k])
        ax[2].plot(f['z'], f[f'{k}_wratio'], **STY[k])
    for a, D in zip(ax[:2], (2, 4)):
        a.set_ylabel(rf'$M_{D}/V_g$')
        a.set_xlabel(r'grain depth $/d$')
    ax[0].legend(loc='lower right', fontsize=7)
    ax[2].set_ylabel(r'$w/w_{\mathrm{R0}}$')
    ax[2].set_xlabel(r'grain depth $/d$')
    ax[3].plot(f['R0_t_enh'], f['R0_enh_ice'], **dict(STY['R0'], label=r'R0, ice loss'))
    ax[3].plot(f['R5_t_enh'], f['R5_enh_ice'], **dict(STY['R5'], label=r'R5, ice loss'))
    ax[3].plot(f['R4_t_enh'], f['R4_enh_heat'], **dict(STY['R4'], label=r'R4, heat into ice'))
    ax[3].axhline(0, color='0.6', lw=.5)
    ax[3].set_xlabel(r'$t^*$')
    ax[3].set_ylabel(r'enhancement over control (\%)')
    ax[3].legend(loc='lower right', fontsize=7)
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
