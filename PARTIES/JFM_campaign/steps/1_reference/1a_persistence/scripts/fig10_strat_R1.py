#!/usr/bin/env python3
"""R-d (Fig. 10 part): grain - control mean S and T anomaly profiles at t* = 8, 15, 30 (D6);
(c) their L1 depth integral against time with the O2 fits; (d) cumulative dissipation (D7).

    python fig10_strat_R1.py [--plot-only]
"""
import argparse

import numpy as np

from _setup import CASE, STEP, T_END

NAME = 'fig10_strat_R1'
TIMES = (8.0, 15.0, 30.0)
T_LAND_FIT = 11.0       # fits start after the landing (t* = 10.97)


def anomaly_series(p, field, scale):
    from jfm_lib.pairing import interp
    G, C = p.run.profiles(), p.ctrl.profiles()
    t = G['t'][G['t'] <= T_END + 1e-9]
    d = (G[field][:len(t)] - interp(C['t'], C[field], t)) * scale
    keep = (p.depth >= .3) & (p.depth <= 20)
    d = np.where(keep[None, :] & np.isfinite(d), d, 0.0)
    return t, np.abs(d).sum(1) * (p.y[1] - p.y[0]), d.sum(1) * (p.y[1] - p.y[0])


def fits(t, L):
    from scipy.optimize import curve_fit
    k = t >= T_LAND_FIT
    a = np.polyfit(t[k], np.log(L[k]), 1)
    (c, b, tau), _ = curve_fit(lambda s, c, b, tau: c + b * np.exp(-(s - T_LAND_FIT) / tau), t[k], L[k],
                               p0=(.5 * L[k][-1], .5 * L[k][0], 20.), maxfev=20000)
    return dict(tau_exp=float(-1 / a[0]), exp_coef=a, tau_asym=float(tau), asym=float(c), amp=float(b),
                exp_rel_resid=float(np.abs(np.exp(np.polyval(a, t[k])) - L[k]).max() / L[k].max()))


def make_figdata():
    from jfm_lib import Pair
    from jfm_lib import d6_strat as d6, d7_dissipation as d7
    out = dict(times=np.array(TIMES), t_land_fit=T_LAND_FIT)
    for tt in TIMES:
        p = Pair(CASE, t_end=tt)
        for f in ('mean_S', 'mean_T'):
            out[f'depth_{f}_t{tt:g}'], out[f'anom_{f}_t{tt:g}'] = d6.anomaly(p, f)
    p = Pair(CASE, t_end=T_END)
    sc = p.run.scales
    for f, s in (('mean_S', sc['S_ref_g_kg']), ('mean_T', sc['DeltaT_K'])):
        t, L1, signed = anomaly_series(p, f, s)
        F = fits(t, L1)
        out.update({f't_{f}': t, f'L1_{f}': L1, f'signed_{f}': signed, f'tau_exp_{f}': F['tau_exp'],
                    f'exp_coef_{f}': F['exp_coef'], f'tau_asym_{f}': F['tau_asym'], f'asym_{f}': F['asym'],
                    f'amp_{f}': F['amp'], f'exp_rel_resid_{f}': F['exp_rel_resid']})
    D = d7.dissipation(p)
    out.update(eps_t=D['t'], eps_cum=D['cumulative'], eps_per_Vg=D['eps_per_Vg'])
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    fig, ax = J.figure('full', aspect=0.72, nrows=2, ncols=2)
    cols = ('#56B4E9', '#0072B2', '#000000')
    for tt, c in zip(f['times'], cols):
        for a, fld in ((ax[0, 0], 'mean_S'), (ax[0, 1], 'mean_T')):
            a.plot(f[f'anom_{fld}_t{tt:g}'], f[f'depth_{fld}_t{tt:g}'], color=c, label=rf'$t^*={tt:g}$')
    for a, lab in ((ax[0, 0], r'$\Delta\langle S\rangle$ (g kg$^{-1}$)'), (ax[0, 1], r'$\Delta\langle T\rangle$ (K)')):
        a.invert_yaxis(); a.set_xlabel(lab); a.set_ylabel(r'depth $/d$'); a.axvline(0, color='0.6', lw=.5)
    ax[0, 0].legend(loc='lower right')
    for fld, ls, lab in (('mean_S', '-', r'$S$'), ('mean_T', '--', r'$T$')):
        t, L = f[f't_{fld}'], f[f'L1_{fld}']
        ax[1, 0].plot(t, L / L.max(), color='k', ls=ls, label=lab)
        k = t >= float(f['t_land_fit'])
        ax[1, 0].plot(t[k], np.exp(np.polyval(f[f'exp_coef_{fld}'], t[k])) / L.max(), color='#D55E00', ls=ls, lw=.7)
    ax[1, 0].set_xlabel(r'$t^*$'); ax[1, 0].set_ylabel(r'$\int|\Delta\langle\cdot\rangle|\,\mathrm{d}y$ / max')
    ax[1, 0].set_xlim(0, T_END); ax[1, 0].set_ylim(0, 1.05); ax[1, 0].legend(loc='lower right')
    ax[1, 1].plot(f['eps_t'], f['eps_cum'], color=J.RES[24]['color'])
    ax[1, 1].set_xlabel(r'$t^*$'); ax[1, 1].set_ylabel(r'$\int_0^{t}\varepsilon\,\mathrm{d}t/V_g$'); ax[1, 1].set_xlim(0, T_END)
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
