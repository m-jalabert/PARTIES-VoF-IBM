#!/usr/bin/env python3
"""QA figures of 0c (PNG, not paper figures): D3 baseline sensitivity, near-ice check of the
suppressed patch, D8 shell time series and budget, drag coefficient. figdata first.

    python qa_figures.py [--plot-only]      (D8 needs scripts/d8_run.py first)
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
FD = STEP / 'figdata'


def make_figdata():
    from jfm_lib import Pair
    from jfm_lib import d1_settling as d1, d3_footprint as d3
    base, near, cd = {}, {}, {}
    for n in (24, 32):
        p = Pair(f'R0_n{n}')
        for t0 in (0.0, 1.0):
            F = d3.footprint(p, t0=t0)
            k = len(F['t']) - 1
            r, prof = d3.radial(F, k)
            thin = -float(d3.control_dh(p, F['t'][k:k + 1], F['t0'])[0])
            tag = f'n{n}_t0{int(t0)}'
            base.update({f'r_{tag}': r, f'prof_{tag}': 100 * prof / thin, f'r50_{tag}': d3.r50(F, k)})
        F = d3.footprint(p)
        N = p.run.near_plane()
        cen, ring = F['r'] < 0.5, (F['r'] > 3) & (F['r'] < 4)
        for q in 'TScv':
            a = N[q].mean(axis=2)                       # [t, z, x], mean of the two rows
            mean = a.mean(axis=(1, 2))
            near[f'{q}_cen_n{n}'] = a[:, cen].mean(1) - (mean if q != 'v' else 0)
            near[f'{q}_ring_n{n}'] = a[:, ring].mean(1) - (mean if q != 'v' else 0)
        near[f't_n{n}'] = N['time']
        s = d1.settling(p.run, p.t_end)
        cd.update({f'Re_n{n}': s['Re_p'], f'CD_n{n}': s['C_D']})
    np.savez_compressed(FD / 'qa_d3_baseline.npz', **base)
    np.savez_compressed(FD / 'qa_near_ice.npz', **near)
    np.savez_compressed(FD / 'qa_drag.npz', **cd)


def plot():
    from jfm_lib import jfmfig as J
    from jfm_lib import d1_settling as d1
    out = {}
    # D3 baseline
    f = np.load(FD / 'qa_d3_baseline.npz')
    fig, ax = J.figure('two_thirds', aspect=0.7)
    for n in (24, 32):
        J.res_line(ax, f[f'r_n{n}_t00'], f[f'prof_n{n}_t00'], n, label=f'{n}/d, $t_0=0$')
        J.res_line(ax, f[f'r_n{n}_t01'], f[f'prof_n{n}_t01'], n, lw=.6, alpha=.7, label=f'{n}/d, $t_0=1$')
    ax.axhline(0, color='0.6', lw=.5)
    ax.set_xlabel('$r/d$'); ax.set_ylabel(r'$-\delta h_I/\Delta h_{I,c}$ (%)')
    ax.legend(); out['qa_d3_baseline'] = J.save(fig, STEP / 'figures' / 'qa_d3_baseline', pdf=False)
    # near-ice
    f = np.load(FD / 'qa_near_ice.npz')
    fig, ax = J.figure('full', aspect=0.5, nrows=2, ncols=2, sharex=True)
    names = dict(T=r"$\theta'$", S=r"$s'$", c=r"$c'$", v=r'$v$')
    for a, q in zip(ax.flat, 'TScv'):
        for n in (24, 32):
            J.res_line(a, f[f't_n{n}'], f[f'{q}_cen_n{n}'], n, label=f'{n}/d, $r<0.5d$')
            J.res_line(a, f[f't_n{n}'], f[f'{q}_ring_n{n}'], n, lw=.6, color='0.4', label=f'{n}/d, $3<r/d<4$')
        a.axhline(0, color='0.6', lw=.5); a.set_ylabel(names[q])
    for a in ax[1]:
        a.set_xlabel('$t^*$')
    ax[0, 0].legend(fontsize=7); J.label(ax, x=.9)
    out['qa_near_ice'] = J.save(fig, STEP / 'figures' / 'qa_near_ice', pdf=False)
    # D8
    rows = {n: json.load(open(STEP / 'results' / f'd8_rows_R0_n{n}.json')) for n in (24, 32)}
    fig, ax = J.figure('full', aspect=0.36, ncols=3)
    for n, R in rows.items():
        R = [r for r in R if r['depth'] >= 1.5]
        z = [r['depth'] for r in R]
        J.res_line(ax[0], z, [r['c_annulus'] for r in R], n)
        J.res_line(ax[1], z, [r['c_net'] for r in R], n)
        J.res_line(ax[2], z, [r['c_Sh_ex'] for r in R], n)
    ax[0].set_ylabel(r'$M_{\mathrm{shell}}/V_g$'); ax[1].set_ylabel(r'$\oint F\cdot n\,dA$')
    ax[2].set_ylabel(r'$Sh_{\mathrm{ex}}$'); ax[0].set_yscale('log'); ax[1].set_yscale('log')
    for a in ax:
        a.set_xlabel('$D_p/d$')
    ax[0].legend(); J.label(ax, x=.82)
    out['qa_d8_exchange'] = J.save(fig, STEP / 'figures' / 'qa_d8_exchange', pdf=False)
    # drag
    f = np.load(FD / 'qa_drag.npz')
    fig, ax = J.figure('half', aspect=0.85)
    re = np.linspace(0.8, 3, 100)
    ax.plot(re, d1.schiller_naumann(re), color='0.3', lw=.8, label='Schiller–Naumann')
    for n in (24, 32):
        ax.plot(f[f'Re_n{n}'], f[f'CD_n{n}'], 'o' if n == 24 else 's', color=J.RES[n]['color'], ms=4, label=f'R0, {n}/d')
    ax.set_xlabel(r'$Re_p$'); ax.set_ylabel(r'$C_D$'); ax.legend()
    out['qa_drag'] = J.save(fig, STEP / 'figures' / 'qa_drag', pdf=False)
    return out


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
