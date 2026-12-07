#!/usr/bin/env python3
"""Figure A1 (Appendix A): validation of the moving cut cells, dev6/dev7 mini box, t <= 2.

(a) uniform tracer: max |c - 1| over cells with alpha >= 0.5 (dev6 U24);
(b) no-ice twin: max |S + c - 1| (dev7 NT24);
(c) tracer (dev6 C24/C32) and salt (dev7 CS24/CS32) held by closed cells;
(d) excess meltwater below 2 d at 24/d and 32/d, build_v4 support against cut cells.

Panels (a)-(c) come from the dev6/dev7 result JSON (P1b record, in git). Panel (d) is
recomputed from the rescued time series in figdata/sources/ (ecco_profiles.csv.gz,
column tracer_fluid_integral, rows whose centre lies more than 2 d below the initial
interface, minus the initial content, over V_g = pi/6), the method of the P1b script
make_cut_pair_figures.series_below. C4: its t = 2 relative differences must reproduce the
dev6 verdict (0.81% cut cells, 2.62% build_v4) to the printed digits.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
sys.path.insert(0, str(STEP.parents[3] / 'tools'))
NAME = 'figA1_cutcell_validation'
P1B = STEP.parents[3] / 'testcases' / 'ECCO_TESTS' / 'StageB3_scenarios' / 'P1b_shelf' / 'results'
SRC = STEP / 'figdata' / 'sources'
ARMS = {'v4_24': 'dev4b_21653656_A4_tau1e-4', 'v4_32': 'dev5a_21682352_M32_A4',
        'cut_24': 'dev6b_21782734_C24', 'cut_32': 'dev6a_21782733_C32'}
VG = np.pi / 6


def profiles(run):
    a = np.genfromtxt(run / 'ecco_profiles.csv.gz', delimiter=',', names=True)
    y = np.unique(a['y'])
    times, blocks = [], []
    for t in np.unique(a['time']):
        b = a[a['time'] == t][-len(y):]
        if len(b) == len(y):
            times.append(t)
            blocks.append(b[np.argsort(b['y'])])
    return np.array(times), y, {k: np.array([b[k] for b in blocks]) for k in a.dtype.names}


def below(run, depth=2.0, column='tracer_fluid_integral'):
    from jfm_lib.io import parse_deck
    d = parse_deck(run / 'parties.inp')
    t, y, s = profiles(run)
    y_int = float(d['ymin']) + float(d['vof_slab_x0']) * (float(d['ymax']) - float(d['ymin']))
    q = s[column][:, (y_int - y) > depth].sum(1)
    return t, (q - q[0]) / VG


def make_figdata():
    j6 = json.loads((P1B / 'dev6_20261028' / 'dev6_full.json').read_text())
    j7 = json.loads((P1B / 'dev7_20261030' / 'dev7_full.json').read_text())
    out = {}

    def series(frames, key, name):
        out[name + '_t'] = np.array([r['t'] for r in frames])
        out[name] = np.array([r[key] for r in frames])

    series(j6['consistency']['U24']['frames'], 'max_dev', 'uniform')
    series(j7['equivalence']['NT24']['frames'], 'max', 'twin')
    for n in ('C24', 'C32'):
        series(j6['retention'][n]['closed_content'], 'gv', f'closed_tracer_{n[1:]}')
    for n in ('CS24', 'CS32'):
        series(j7['salt_closed'][n]['frames'], 'gv', f'closed_salt_{n[2:]}')
    for k, d in ARMS.items():
        out[f'below_{k}_t'], out[f'below_{k}'] = below(SRC / d)
    # C4: final-time 24/32 differences against the dev6 verdict
    chk = {}
    for fam, ref in (('cut', j6['verdict']['T_transport']['cut_rel_diff']),
                     ('v4', j6['verdict']['T_transport']['v4_rel_diff'])):
        e24, e32 = out[f'below_{fam}_24'][-1], out[f'below_{fam}_32'][-1]
        rel = abs(e32 - e24) / abs(e24)
        chk[fam] = dict(e24=e24, e32=e32, rel=rel, ref=ref, printed_equal=f'{100*rel:.2f}' == f'{100*ref:.2f}',
                        rel_vs_ref=abs(rel - ref) / ref)
    out['c4'] = np.array(json.dumps(chk))
    (STEP / 'figdata').mkdir(exist_ok=True)
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)
    (STEP / 'results' / 'c4_figA1.json').write_text(json.dumps(chk, indent=1) + '\n')
    print(json.dumps(chk, indent=1))


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')
    fig, axs = J.figure('full', aspect=0.62, nrows=2, ncols=2)
    ax = axs.ravel()
    lim_kw = dict(color='0.45', lw=0.6, ls=(0, (3, 2)))

    a = ax[0]
    a.semilogy(f['uniform_t'][1:], f['uniform'][1:], color='k', marker='o', ms=2.5)
    a.axhline(1e-2, **lim_kw)
    a.set(ylim=(1e-8, 1e-1), ylabel=r'$\max|c-1|$')
    a = ax[1]
    a.semilogy(f['twin_t'][1:], f['twin'][1:], color='k', marker='o', ms=2.5)
    a.axhline(1e-4, **lim_kw)
    a.set(ylim=(1e-8, 1e-1), ylabel=r'$\max|S+c-1|$')
    a = ax[2]
    for n in (24, 32):
        st = J.RES[n]
        a.semilogy(f[f'closed_tracer_{n}_t'], f[f'closed_tracer_{n}'], color=st['color'], ls=st['ls'],
                   label=rf'$c$, ${n}$ cells$/d$')
        a.semilogy(f[f'closed_salt_{n}_t'], f[f'closed_salt_{n}'], color=st['color'], ls=st['ls'],
                   marker='s', ms=2.2, mfc='none', label=rf'$S$, ${n}$ cells$/d$')
    a.axhline(1e-4, **lim_kw)
    a.set(ylim=(1e-13, 1e-2), ylabel=r'closed-cell content$/V_g$')
    a.legend(loc='center left', bbox_to_anchor=(0.03, 0.5), ncol=2, handlelength=2.2, columnspacing=0.8)
    a = ax[3]
    for n in (24, 32):
        st = J.RES[n]
        a.plot(f[f'below_cut_{n}_t'], f[f'below_cut_{n}'], color=st['color'], ls=st['ls'],
               label=rf'cut cells, ${n}$')
        a.plot(f[f'below_v4_{n}_t'], f[f'below_v4_{n}'], color=st['color'], ls=st['ls'], lw=0.7,
               alpha=0.55, label=rf'support, ${n}$')
    a.axhline(0, color='0.6', lw=0.5)
    a.set(ylabel=r'$M_2/V_g$')
    a.legend(loc='upper left', bbox_to_anchor=(0.0, 0.88), handlelength=2.2)
    for a in ax:
        a.set_xlim(0, 2.05)
    for a in ax[2:]:
        a.set_xlabel(r'$t$')
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--plot-only', action='store_true')
    if not p.parse_args().plot_only:
        make_figdata()
    print(plot())
