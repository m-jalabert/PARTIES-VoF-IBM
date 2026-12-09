#!/usr/bin/env python3
"""1b: scores the declared criteria (C1-C3, O1-O3) into results/scores.json and writes
ledger.json. Reads the RAW runs (see _setup.py). Run after the two fig*_1b.py scripts.

    python build_ledger.py
"""
import csv
import json

import numpy as np

from _setup import MELT_OFF, PASSIVE, PASSIVE_CTRL, PLANES, REF, STEP, pairs
from jfm_lib import VG, Run
from jfm_lib import d1_settling as d1
from jfm_lib import d4_dragdown as d4
from jfm_lib.ledger import Ledger

S = 'steps/1_reference/1b_mechanism_twins/scripts/build_ledger.py'
FD = lambda n: f'steps/1_reference/1b_mechanism_twins/figdata/{n}.npz'  # noqa: E731
ROOT = STEP.parents[2]
L = Ledger('1b')
sc = {}
ref = {k: v['value'] for k, v in json.loads((ROOT / 'steps/0_infrastructure/0c_analysis_lib/ledger.json').read_text()).items()}
ICE_SCREEN_PCT = 2.1     # declared in the 1b plan (R0 24/32 excess-ice-loss difference); 0c ledger: 1.76 at D16

# C1 health
for c in (MELT_OFF, MELT_OFF + '_ctrl', PASSIVE):
    sc[f'C1_{c}'] = json.loads((STEP / 'results' / f'health_{c}.json').read_text()).get('verdict')
sc['C1'] = 'PASS' if all(sc[f'C1_{c}'] == 'PASS' for c in (MELT_OFF, MELT_OFF + '_ctrl', PASSIVE)) else 'FAIL'

# C2 ice volume constant in R4 and its control (<= 1e-12 relative)
c2 = {}
for c in (MELT_OFF, MELT_OFF + '_ctrl'):
    v = Run(c).profiles()['ice_volume'].sum(1)
    c2[c] = float(np.max(np.abs(v - v[0])) / v[0])
sc['C2_detail'] = c2
sc['C2'] = 'PASS' if max(c2.values()) <= 1e-12 else 'FAIL'

P = pairs()
p0, p4, p5 = P['R0'], P['R4'], P['R5']

# C3 R5 terminal speed within 2% of R0 (each at its own D16)
s0, s4, s5 = (d1.settling(p.run, p.t_end) for p in (p0, p4, p5))
w_ratio = s5['final_speed_U'] / s0['final_speed_U']
sc['C3'] = 'PASS' if abs(w_ratio - 1) <= 0.02 else 'FAIL'
f6 = np.load(STEP / 'figdata' / 'fig06_mechanism_1b.npz')
sc['C3_detail'] = dict(w_R0=s0['final_speed_U'], w_R5=s5['final_speed_U'], ratio=w_ratio,
                       max_ratio_over_depth=float(f6['R5_wratio'].max()), w_R4_over_R0=s4['final_speed_U'] / s0['final_speed_U'])

# O1 melt share of drag-down; O2 buoyancy effect on drag-down
dd = {k: d4.dragdown(p) for k, p in P.items()}
o1, o2 = {}, {}
for D in PLANES:
    screen = 3 * ref[f'R0.dragdown.diff_pct.D{D}']
    r4 = dd['R4'][D]['peak_gv'] / dd['R0'][D]['peak_gv']
    r5 = dd['R5'][D]['peak_gv'] / dd['R0'][D]['peak_gv']
    o1[D] = dict(ratio=r4, melt_share=1 - r4, screen_pct=screen, significant=bool(100 * abs(1 - r4) > screen),
                 curve_max_rel_diff=float(np.max(np.abs(f6[f'R4_M{D}'] - f6[f'R0_M{D}'])) / np.max(f6[f'R0_M{D}'])))
    o2[D] = dict(ratio=r5, screen_pct=screen, significant=bool(100 * abs(1 - r5) > screen),
                 t_peak_R0=dd['R0'][D]['t_peak'], t_peak_R5=dd['R5'][D]['t_peak'],
                 R5_peak_at_end=bool(dd['R5'][D]['t_peak'] >= p5.t_end - 1e-9))
sc['O1'] = o1
ice_ratio = p5.melt_excess[-1] / p0.melt_excess[-1]
# supplementary (not scored): R0 at R5's D16 time, i.e. equal time
from jfm_lib import interp  # noqa: E402
e0_eq = float(interp(p0.t, p0.melt_excess, p5.t_end)[0])
o2['ice'] = dict(ratio=ice_ratio, screen_pct=3 * ICE_SCREEN_PCT, significant=bool(100 * abs(1 - ice_ratio) > 3 * ICE_SCREEN_PCT),
                 t_D16_R0=p0.t_end, t_D16_R5=p5.t_end, ratio_equal_time=float(p5.melt_excess[-1] / e0_eq))
o2['settling'] = sc['C3_detail']
sc['O2'] = o2

# O3 heat conducted into the ice, R4 grain - control, at D16
hx = f6['R4_heat_excess_gv'][-1]
henh = f6['R4_enh_heat'][-1]
r0_enh = f6['R0_enh_ice'][-1]
sc['O3'] = dict(excess_heat_gv=float(hx), heat_enhancement_pct=float(henh), R0_ice_enhancement_pct=float(r0_enh),
                ratio_to_R0=float(henh / r0_enh), grain_heat=float(f6['R4_heat_grain'][-1]), ctrl_heat=float(f6['R4_heat_ctrl'][-1]))

# ---- ledger --------------------------------------------------------------------------
for D in PLANES:
    L.add(f'R4.dragdown.peak.D{D}', dd['R4'][D]['peak_gv'], unit='V_g', source=FD('fig06_mechanism_1b'),
          definition=f'peak over grain depth 2 d..D16 of the excess meltwater below {D} d, R4 (melting off, stefan = 0) - its strip control')
    L.add(f'R4.melt_share.D{D}', o1[D]['melt_share'], unit='', source=S,
          definition=f'O1: 1 - peak M_{D}(R4) / peak M_{D}(R0); share of the drag-down that needs melting during the run')
    L.add(f'R5.dragdown.peak.D{D}', dd['R5'][D]['peak_gv'], unit='V_g', source=FD('fig06_mechanism_1b'),
          definition=f'peak over grain depth 2 d..D16 of the excess meltwater below {D} d, R5 (passive scalars) - R1_n24_ctrl')
    L.add(f'R5.dragdown_ratio.D{D}', o2[D]['ratio'], unit='', source=S,
          definition=f'O2: peak M_{D}(R5) / peak M_{D}(R0); significant if |1 - ratio| > 3 x R0.dragdown.diff_pct.D{D}')
L.add('R4.excess_heatflux.D16', float(hx), unit='T d^3 / V_g', source=FD('fig06_mechanism_1b'),
      definition='O3: heat conducted into the ice (sum of T_integral over rows above the initial interface, minus t = 0), '
                 'R4 grain run - area-scaled control, at D16, per grain volume; T = (CT - CT_b)/DeltaT')
L.add('R4.heatflux_enhancement_pct.D16', float(henh), unit='%', source=FD('fig06_mechanism_1b'),
      definition='O3: 100 x R4.excess_heatflux / (area-scaled control heat into the ice) at D16; compare R0 ice-loss enhancement')
L.add('R5.settling_ratio', w_ratio, unit='', source=S,
      definition='C3/O2: grain speed of R5 / grain speed of R0, each at its own D16 (near terminal)')
L.add('R5.settling_ratio.max', sc['C3_detail']['max_ratio_over_depth'], unit='', source=FD('fig06_mechanism_1b'),
      definition='maximum over grain depth 2 d..D16 of w(R5)/w(R0) at equal grain depth')
L.add('R5.excess_ice_loss.D16', float(p5.melt_excess[-1] / VG), unit='V_g', source=S,
      definition='excess ice loss Delta V_I / V_g of R5 (passive scalars) over R1_n24_ctrl, area-scaled, at its D16')
L.add('R5.ice_loss_ratio.D16', ice_ratio, unit='', source=S,
      definition=f'O2: Delta V_I(R5) / Delta V_I(R0), each at its own D16; significant if |1 - ratio| > 3 x {ICE_SCREEN_PCT}%')
L.add('R5.ice_loss_ratio.equal_time', o2['ice']['ratio_equal_time'], unit='', source=S,
      definition="Delta V_I(R5) / Delta V_I(R0) at R5's D16 time (equal time; supplementary, not scored)")
rows = {r_['case']: r_ for r_ in csv.DictReader(open(STEP / 'runs.csv'))}
L.add('1b.su_used', sum(float(rows[c]['su_used'] or 0) for c in rows), unit='SU', source='steps/1_reference/1b_mechanism_twins/runs.csv',
      definition='SU charged to the 1b runs (R4, its control, R5); analysis on the login node, 0 SU')
L.write()
(STEP / 'results' / 'scores.json').write_text(json.dumps(sc, indent=1, default=float) + '\n')
print(json.dumps({k: v for k, v in sc.items() if not k.endswith('detail')}, indent=1, default=float))
