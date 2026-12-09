#!/usr/bin/env python3
"""1c: scores C1-C7 into results/scores.json and writes ledger.json.
Run d8_run.py and fig_credibility_1c.py first (figdata/metrics_1c.json).

    python build_ledger.py
"""
import csv
import json

from _setup import SCREENS, STEP, diffs
from jfm_lib.ledger import Ledger

S = 'steps/1_reference/1c_credibility/scripts/build_ledger.py'
MJ = 'steps/1_reference/1c_credibility/figdata/metrics_1c.json'
M = json.loads((STEP / 'figdata' / 'metrics_1c.json').read_text())
L = Ledger('1c')
sc = {}
CASES = ('R2_n24', 'R3_n32', 'R6_n24')

health = {c: json.loads((STEP / 'results' / f'health_{c}.json').read_text()).get('verdict')
          for c in CASES + tuple(c + '_ctrl' for c in CASES)}
sc['C1'] = dict(verdict='PASS' if all(v == 'PASS' for v in health.values()) else 'FAIL', detail=health)

comparisons = {  # label: (run, ref, end depth, scored?)
    'R2': ('R2', 'R0_24', 'D16', True),
    'R3.vs_n24': ('R3', 'R0_24', 'D16', True),
    'R3.vs_n32': ('R3', 'R0_32', 'D16', True),
    'R6': ('R6', 'R0_24', 'D12', True),
    'R6.wall_effect.D16': ('R6', 'R0_24', 'D16', False),
    'R0_32.vs_n24': ('R0_32', 'R0_24', 'D16', False),        # baseline, same definitions
    'R3.vs_R2': ('R3', 'R2', 'D16', False),                  # grid at fixed dt (0.0025) and fixed Cn
}
DEF = {'settling': 'mean grain speed over grain depth 4 d..{e}, relative difference',
       'dragdown.D2': 'peak excess meltwater below 2 d (to {e}), relative difference',
       'dragdown.D4': 'peak excess meltwater below 4 d (to {e}), relative difference',
       'dragdown.D8': 'peak excess meltwater below 8 d (to {e}), relative difference',
       'ice_loss': 'excess ice loss Delta V_I at {e}, relative difference',
       'late_enh': 'late melt-rate enhancement (last of ten intervals of [0, t_{e}]), difference in percentage points',
       'sh': 'meltwater exchange Sherwood number Sh_ex on r = 0.75 d, mean over grain depth {w}, relative difference'}
for label, (run, ref, end, scored) in comparisons.items():
    d = diffs(M[run][end], M[ref][end])
    block = {q: dict(value=v, screen=SCREENS[q], pass_=abs(v) <= SCREENS[q]) for q, v in d.items()}
    sc[label] = dict(ref=ref, end=end, scored=scored, items=block)
    key = f'{label}.diff_pct' if not label.startswith('R6.wall') else label
    if label in ('R3.vs_n24', 'R3.vs_n32'):
        key = f'R3.diff_pct.{label.split(".")[1]}'
    if label == 'R3.vs_R2':
        key = '1c.grid_at_fixed_dt.R3_vs_R2'
    if label == 'R0_32.vs_n24':
        key = '1c.baseline.R0_n32_vs_n24'
    w = '12-16 d' if end == 'D16' else '8-12 d'
    for q, v in d.items():
        L.add(f'{key}.{q}', v, unit='pp' if q == 'late_enh' else '%', source=S,
              definition=f'{run} vs {ref}: ' + DEF[q].format(e=end, w=w) + (f'; screen {SCREENS[q]}' if scored else '; reported, not scored'))
for k in ('R2', 'R3', 'R6'):
    L.add(f'{k}.t_D16', M[k]['D16']['t_end'], unit='t*', source=MJ, definition=f'time at which the grain of {k} reaches 16 d')

crit = {'C2': ['settling'], 'C3': ['dragdown.D2', 'dragdown.D4', 'dragdown.D8'], 'C4': ['ice_loss'],
        'C5': ['late_enh'], 'C6': ['sh']}
for c, qs in crit.items():
    sc[c] = {lab: all(sc[lab]['items'][q]['pass_'] for q in qs) for lab in ('R2', 'R3.vs_n24', 'R3.vs_n32', 'R6')}
sc['C7'] = all(it['pass_'] for it in sc['R6']['items'].values())

from jfm_lib import Run  # noqa: E402
from _setup import D_WALL  # noqa: E402
L.add('R6.box_height', float(Run('R6_n24').deck['ymax']), unit='d', source='steps/1_reference/1c_credibility/inputs/R6_n24/parties.inp',
      definition='height H of the R6 box (reference: setup.box.Ly)')
L.add('R6.scored_depth', D_WALL, unit='d', source=S, definition='C7: R6 is scored against R0 down to this grain depth; deeper is the wall effect')
L.add('R2.max_dt', float(Run('R2_n24').deck['max_dt']), unit='d/U', source='steps/1_reference/1c_credibility/inputs/R2_n24/parties.inp',
      definition='upper bound of the timestep in R2 (half that of R0 n24; it binds almost all the time)')
L.add('R0.max_dt.n24', float(Run('R0_n24').deck['max_dt']), unit='d/U', source=S,
      definition='upper bound of the timestep in R0 n24 (the 32/d decks use R2.max_dt)')
rows = list(csv.DictReader(open(STEP / 'runs.csv')))
L.add('1c.su_used', sum(float(r['su_used'] or 0) for r in rows), unit='SU', source='steps/1_reference/1c_credibility/runs.csv',
      definition='SU charged to the 1c runs (R2, R3, R6 and their controls); analysis on the login node, 0 SU')
L.write()
(STEP / 'results' / 'scores.json').write_text(json.dumps(sc, indent=1, default=float) + '\n')
for lab in comparisons:
    print(f'{lab:22s}', '  '.join(f"{q}={sc[lab]['items'][q]['value']:+.2f}{'' if sc[lab]['items'][q]['pass_'] else '!'}" for q in SCREENS))
print({c: sc[c] for c in ('C2', 'C3', 'C4', 'C5', 'C6', 'C7')}, sc['C1']['verdict'])
