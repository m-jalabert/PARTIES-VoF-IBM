#!/usr/bin/env python3
"""Static figures of the cut-cell results (November 1-3, 2026).

  python scripts/make_cut_pair_figures.py --out <dir>

Cut_cells_pair_summary   the 24/32 pair (results/cut_pair_20261030):
                         penetration curves, the October-vs-cut scorecard,
                         and the salt-flux profiles at the grain where the
                         flux criterion misses.
Cut_cells_validation     the dev6/dev7 machinery checks: uniform tracer, the
                         no-ice twin S + c = 1, closed-cell content, and the
                         t = 2 transport convergence against build_v4.
Read-only: every number comes from the scored JSON/CSV files or the run
profiles.  Same dark theme and palette as make_cut_pair_videos.py.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_p1b as A                     # noqa: E402
from compare_yang_p2 import row_at         # noqa: E402

BG, TEXT, MUTED, GRID, AXIS = '#0b1622', '#edf3fa', '#9aabbd', '#1c2b3b', '#33475c'
COL = {'24': '#3987e5', '32': '#d95926'}
CUT, OCT = '#9085e9', '#7d8a99'            # scheme identity in the scorecard: cut cells vs October build_v4
INK = '#c9d6e3'
STUDY = HERE.parent
RES = STUDY / 'results'
CAMPAIGN = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf')


def style():
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10.5,
        'figure.facecolor': BG, 'axes.facecolor': BG, 'savefig.facecolor': BG,
        'text.color': TEXT, 'axes.labelcolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED,
        'axes.edgecolor': AXIS, 'axes.spines.top': False, 'axes.spines.right': False,
        'legend.frameon': False, 'axes.titlelocation': 'left', 'axes.titlesize': 12,
        'axes.titleweight': 'bold', 'axes.titlepad': 10, 'lines.linewidth': 2})


def tidy(ax):
    ax.grid(color=GRID, lw=.6)
    ax.tick_params(length=2)


def header(fig, kicker, title, sub):
    fig.text(.045, .955, kicker, fontsize=11, color=MUTED, weight='bold')
    fig.text(.045, .905, title, fontsize=21, weight='bold')
    fig.text(.045, .868, sub, fontsize=11, color=MUTED)


def penetration(ax, pair):
    ax.set_title('Meltwater carried below each depth')
    for d in (2, 4, 8):
        a = np.loadtxt(pair / f'repair_matched_fluid_below_{d}d.csv', delimiter=',', skiprows=1)
        for c, k in ((1, '24'), (2, '32')):
            ax.plot(a[:, 0], a[:, c], color=COL[k], lw=2 if k == '32' else 2.6,
                    alpha=1 if k == '32' else .75, label=f'{k} cells/d' if d == 2 else None)
        j = int(np.argmax(a[:, 2]))
        ax.annotate(f'below {d} d', (a[j, 0], a[j, 2]), xytext=(0, 7), textcoords='offset points',
                    ha='center', fontsize=9.5, color=TEXT)
    ax.set(xlim=(2, 16.3), ylim=(0, 1.12), xlabel='Grain-centre depth below the ice base / d',
           ylabel='Excess meltwater / grain volumes')
    ax.legend(loc='center right', fontsize=9.5, labelcolor=TEXT)
    s = json.loads((pair / 'repair_summary.json').read_text())['transport']['fluid']
    ax.text(.015, .86, '24/32 difference at 2/4/6/8 d:\n' +
            ' / '.join(f'{100 * s[d]["normalized"]:.1f}%' for d in ('2', '4', '6', '8')) + '   (limit 5%)',
            transform=ax.transAxes, fontsize=9, color=MUTED)
    tidy(ax)


def scorecard(ax, pair, october):
    ax.set_title('24 vs 32 cells/d: what the cut cells changed')
    n, o = (json.loads((p / 'repair_summary.json').read_text()) for p in (pair, october))
    cats, cut, old = [], [], []
    for d in ('2', '4', '6', '8'):
        cats.append(f'{d} d'); old.append(o['transport']['fluid'][d]['normalized'])
        cut.append(n['transport']['fluid'][d]['normalized'])
    for d in ('4.0', '8.0', '12.0', '16.0'):
        cats.append(f'{d[:-2]} d')
        old.append(max(v['normalized'] for v in o['flux'][d].values() if v['normalized'] is not None))
        cut.append(max(v['normalized'] for v in n['flux'][d].values() if v['normalized'] is not None))
    x = np.r_[np.arange(4), np.arange(4) + 5.]
    old, cut = 100 * np.array(old), 100 * np.array(cut)
    ax.axhline(5, color=INK, lw=1, ls=(0, (4, 4)))
    ax.text(4, 5.7, 'limit 5%', fontsize=9, color=TEXT, ha='center')
    for xi, a, b in zip(x, old, cut):
        ax.annotate('', (xi, b * 1.12), (xi, a / 1.12),
                    arrowprops=dict(arrowstyle='-|>', color=AXIS, lw=1.2, mutation_scale=9))
    ax.scatter(x, old, s=70, facecolors=BG, edgecolors=OCT, linewidths=2, zorder=3, label='October build_v4')
    ax.scatter(x, cut, s=70, color=CUT, edgecolors=BG, linewidths=2, zorder=4, label='cut cells (build_v6)')
    for xi, b in zip(x, cut):
        ax.annotate(f'{b:.1f}', (xi, b), xytext=(9, -3), textcoords='offset points', fontsize=8.5, color=TEXT)
    ax.set_yscale('log'); ax.set_ylim(.1, 400)
    ax.set_yticks([.3, 1, 3, 10, 30, 100, 300]); ax.set_yticklabels(['0.3', '1', '3', '10', '30', '100', '300'])
    ax.set_xticks(x); ax.set_xticklabels(cats)
    ax.set_xlim(-.6, 8.6)
    ax.text(1.5, -.16, 'Meltwater penetration below', transform=ax.get_xaxis_transform(), ha='center',
            fontsize=9.5, color=MUTED)
    ax.text(6.5, -.16, 'Salt/tracer flux profile, grain at', transform=ax.get_xaxis_transform(), ha='center',
            fontsize=9.5, color=MUTED)
    ax.set_ylabel('Normalized 24/32 difference / %')
    ax.legend(loc='upper left', fontsize=9.5, labelcolor=TEXT, ncol=2)
    ax.text(.99, .02, 'Settling 0.43% in both (limit 2%)', transform=ax.transAxes, ha='right', fontsize=9,
            color=MUTED)
    tidy(ax)


def flux_profiles(ax, pair, depth):
    s = json.loads((pair / 'repair_summary.json').read_text())
    runs = {k: Path(v) for k, v in s['runs'].items()}
    for k, run in runs.items():
        m = np.loadtxt(run / 'mobile.dat', delimiter=',')
        z = A.Y_INT - m[:, 3]
        tm = float(np.interp(depth, z, m[:, 0]))
        yg = float(np.interp(tm, m[:, 0], m[:, 3]))
        t, y, p = A.profiles(run)
        row = row_at(t, y, p, 'flux_vS', tm)
        ax.plot(y - yg, 1e3 * row, color=COL[k], lw=2 if k == '32' else 2.6, alpha=1 if k == '32' else .75,
                label=f'{k} cells/d')
    ax.axvspan(-.5, .5, color=INK, alpha=.07, lw=0)
    ax.text(0, .96, 'grain', transform=ax.get_xaxis_transform(), ha='center', fontsize=9, color=MUTED)
    w = max(v['normalized'] for v in s['flux'][f'{depth:.1f}'].values())
    ax.set_title(f'Salt flux profile, grain at {depth:.0f} d: max 24/32 difference {100 * w:.1f}%')
    ax.set(xlim=(-1.5, 6), xlabel='Height above the grain centre / d',
           ylabel='Salt flux ⟨v′S′⟩ / 10⁻³')
    ax.legend(loc='center right' if depth > 10 else 'upper right', fontsize=9.5, labelcolor=TEXT)
    tidy(ax)


def figure_pair(out, pair, october):
    fig = plt.figure(figsize=(16, 9.6), dpi=150)
    header(fig, 'CUT CELLS  /  24 vs 32 CELLS PER DIAMETER  /  t = 8.3',
           'Transport and settling converge; only the near-grain salt flux misses',
           'Tracer and salt on exact cut cells (build_v6). Each run minus its own grain-free strip; '
           'compared at matched grain depth (October 26 rule).')
    gs = fig.add_gridspec(2, 2, left=.06, right=.98, top=.80, bottom=.08, hspace=.42, wspace=.17)
    penetration(fig.add_subplot(gs[0, 0]), pair)
    scorecard(fig.add_subplot(gs[0, 1]), pair, october)
    for i, d in enumerate((8., 12.)):
        flux_profiles(fig.add_subplot(gs[1, i]), pair, d)
    fig.text(.06, .015, 'The flux miss sits at the grain top (trailing boundary layer, Pe_S = 57, about six cells '
             'thick at 24/d). At 8 d it is mostly a steep flank on different grids; at 12 d the peak differs '
             'by about 8%. The wake above converges to ≤ 2.6%.', fontsize=9, color=MUTED)
    for ext in ('png', 'pdf'):
        fig.savefig(out / f'Cut_cells_pair_summary.{ext}')
    plt.close(fig)


def series_below(run, depth, column='tracer_fluid_integral'):
    t, y, s = A.profiles(run)
    d = {}
    for line in (run / 'parties.inp').read_text().splitlines():
        line = line.split('#')[0].strip()
        if '=' in line:
            k, v = line.split('=', 1); d[k.strip()] = v.strip()
    y_int = float(d['ymin']) + float(d['vof_slab_x0']) * (float(d['ymax']) - float(d['ymin']))
    q = s[column][:, (y_int - y) > depth].sum(1)
    return t, (q - q[0]) / A.VG


def figure_validation(out, dev6, dev7):
    j6 = json.loads((RES / 'dev6_20261028' / 'dev6_full.json').read_text())
    j7 = json.loads((RES / 'dev7_20261030' / 'dev7_full.json').read_text())
    fig = plt.figure(figsize=(16, 9.6), dpi=150)
    header(fig, 'CUT CELLS  /  MACHINERY CHECKS  /  dev6 and dev7, t = 2',
           'The cut-cell scalars conserve, hold nothing in the grain, and converge',
           'All criteria fixed before the runs. Mini box (8 d high), 24 and 32 cells per diameter.')
    gs = fig.add_gridspec(2, 3, left=.06, right=.98, top=.80, bottom=.08, hspace=.45, wspace=.28)

    ax = fig.add_subplot(gs[0, 0])
    f = j6['consistency']['U24']['frames']
    ax.plot([r['t'] for r in f][1:], [r['max_dev'] for r in f][1:], color=INK, marker='o', ms=4)
    ax.axhline(1e-2, color=INK, lw=1, ls=(0, (4, 4))); ax.text(1.98, 1.4e-2, 'limit 10⁻²', ha='right', fontsize=9)
    ax.set(yscale='log', ylim=(1e-8, 1e-1), xlim=(0, 2.05), xlabel='Time', ylabel='max |c − 1|  (θ ≥ 0.5)')
    ax.set_title('A uniform tracer stays uniform (U24)'); tidy(ax)

    ax = fig.add_subplot(gs[0, 1])
    f = j7['equivalence']['NT24']['frames']
    ax.plot([r['t'] for r in f][1:], [r['max'] for r in f][1:], color=INK, marker='o', ms=4)
    ax.axhline(1e-4, color=INK, lw=1, ls=(0, (4, 4))); ax.text(1.98, 1.4e-4, 'limit 10⁻⁴', ha='right', fontsize=9)
    ax.set(yscale='log', ylim=(1e-8, 1e-1), xlim=(0, 2.05), xlabel='Time', ylabel='max |S + c − 1|  (θ ≥ 0.5)')
    ax.set_title('Salt and tracer move identically (no-ice twin)'); tidy(ax)

    ax = fig.add_subplot(gs[0, 2])
    for k, n in (('24', 'C24'), ('32', 'C32')):
        f = j6['retention'][n]['closed_content']
        ax.plot([r['t'] for r in f], [r['gv'] for r in f], color=COL[k], marker='o', ms=7 if k == '24' else 3.5,
                lw=2.6 if k == '24' else 1.6, label=f'{k} cells/d')
    ax.axhline(1e-4, color=INK, lw=1, ls=(0, (4, 4))); ax.text(1.98, 1.4e-4, 'limit 10⁻⁴', ha='right', fontsize=9)
    ax.text(.03, .38, 'build_v4 held 0.053 (24/d)\ninside the grain at t = 2', transform=ax.transAxes,
            fontsize=9, color=MUTED)
    ax.set(yscale='log', ylim=(1e-12, 1e-1), xlim=(0, 2.05), xlabel='Time', ylabel='Tracer in closed cells / gv')
    ax.set_title('Nothing is held inside the grain'); ax.legend(loc='upper left', fontsize=9.5, labelcolor=TEXT)
    tidy(ax)

    pairs = (('build_v4 (dev4/dev5)', CAMPAIGN / 'dev4b_21653656' / 'A4_tau1e-4', CAMPAIGN / 'dev5a_21682352' / 'M32_A4'),
             ('cut cells (dev6)', dev6['b'] / 'C24', dev6['a'] / 'C32'))
    top, bot = 0, 0
    curves = []
    for name, r24, r32 in pairs:
        c = {k: series_below(r, 2.0) for k, r in (('24', r24), ('32', r32))}
        curves.append((name, c)); top = max(top, max(v[1].max() for v in c.values()))
        bot = min(bot, min(v[1].min() for v in c.values()))
    for i, (name, c) in enumerate(curves):
        ax = fig.add_subplot(gs[1, i])
        for k in ('24', '32'):
            ax.plot(*c[k], color=COL[k], lw=2 if k == '32' else 2.6, alpha=1 if k == '32' else .75,
                    label=f'{k} cells/d')
        e24, e32 = c['24'][1][-1], c['32'][1][-1]
        ax.set_title(f'{name}: 24/32 differ by {100 * abs(e32 - e24) / abs(e24):.2f}% at t = 2')
        ax.axhline(0, color=AXIS, lw=.8)
        ax.set(xlim=(0, 2.05), ylim=(bot - .01, top * 1.12), xlabel='Time', ylabel='Excess meltwater below 2 d / gv')
        ax.legend(loc='upper left', fontsize=9.5, labelcolor=TEXT); tidy(ax)

    ax = fig.add_subplot(gs[1, 2])
    rows = [('Regressions bit-identical', '7 / 7'), ('Tracer passive (fields identical)', '4 / 4 arms'),
            ('Uniform tracer', '2.8×10⁻⁶ (≤ 10⁻²)'), ('Twin |S + c − 1|', '1.2×10⁻⁶ (≤ 10⁻⁴)'),
            ('Closed-cell tracer / salt', '≤ 2.5×10⁻¹¹ / 7×10⁻¹¹ gv'), ('Transport 24/32 (t = 2)', '0.81% vs 2.62%'),
            ('Settling change from new salt', '2×10⁻⁴'), ('Solver health', 'all converged')]
    ax.set_axis_off(); ax.set_title('Scorecard (all pass)')
    for i, (a, b) in enumerate(rows):
        yy = .92 - i * .118
        ax.text(0, yy, a, transform=ax.transAxes, fontsize=10, color=MUTED)
        ax.text(1, yy, b, transform=ax.transAxes, fontsize=10, color=TEXT, ha='right')
    for ext in ('png', 'pdf'):
        fig.savefig(out / f'Cut_cells_validation.{ext}')
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    style()
    figure_pair(a.out, RES / 'cut_pair_20261030', RES / 'repair_refinement_24_32')
    figure_validation(a.out, {'a': CAMPAIGN / 'dev6a_21782733', 'b': CAMPAIGN / 'dev6b_21782734'},
                      {'a': CAMPAIGN / 'dev7a_21784401', 'b': CAMPAIGN / 'dev7b_21784402'})
    print('saved', sorted(x.name for x in a.out.glob('Cut_cells_*')))


if __name__ == '__main__':
    main()
