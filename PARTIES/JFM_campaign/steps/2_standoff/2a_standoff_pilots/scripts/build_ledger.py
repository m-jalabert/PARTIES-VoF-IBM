#!/usr/bin/env python3
"""2a: ledger.json from results/scores.json (analyse_2a.py) and the gate results.

    python build_ledger.py
"""
import csv
import json

from _setup import PLANES, STEP, T_EQ
from jfm_lib.ledger import Ledger

S = 'steps/2_standoff/2a_standoff_pilots/scripts/analyse_2a.py'
FD = 'steps/2_standoff/2a_standoff_pilots/figdata/2a_metrics.npz'
sc = json.loads((STEP / 'results' / 'scores.json').read_text())
g1 = json.loads((STEP / 'results' / 'g1_overlap.json').read_text())
L = Ledger('2a')
L.add('H025.gate.slab_ice_at_grain_top', 3.871e-3, unit='', source='steps/2_standoff/2a_standoff_pilots/scripts/g1_overlap.py',
      definition='G1: initial slab ice fraction 1 - C_S - C_L, far column, interpolated to the H025 grain-top height, Data_0 (limit 5e-3)')
L.add('H025.gate.near_grain_ice_t0', g1['H025_n24@0']['near_grain_ice_gv'], unit='V_g', source='steps/2_standoff/2a_standoff_pilots/results/g1_overlap.json',
      definition='G1: ice (jfm_reduce definition) within d/2 + 2h of the grain centre at t = 0, in grain volumes')
for k in ('H025', 'H300'):
    s, r = sc[k], sc[k]['ratio_R0']
    L.add(f'{k}.t_D16', s['t_D16'], unit='d/U', source=S, definition=f'{k}: time at which the grain centre is 16 d below the interface')
    L.add(f'{k}.melt.excess_ice_loss.D16', s['excess_ice_loss_gv_D16'], unit='V_g', source=FD,
          definition=f'{k}: excess ice loss over R1_n24_ctrl (area-scaled), at its D16')
    L.add(f'{k}.melt.excess_ice_loss.t766', s['excess_ice_loss_gv_teq'], unit='V_g', source=S,
          definition=f'{k}: excess ice loss at t* = {T_EQ} (equal time)')
    L.add(f'{k}.melt.enhancement_pct.D16', s['enhancement_pct_D16'], unit='%', source=FD, definition=f'{k}: 100 x excess / control loss at D16')
    L.add(f'{k}.melt.ratio_R0.D16', r['ice_D16'], unit='', source=S, definition=f'O1: excess ice loss {k} / R0, each at its own D16')
    L.add(f'{k}.melt.ratio_R0.t766', r['ice_teq'], unit='', source=S, definition=f'O1: excess ice loss {k} / R0 at t* = {T_EQ}')
    L.add(f'{k}.footprint.core_ratio_R0.D16', r['core_D16'], unit='', source=S,
          definition=f'O1: extra ice loss inside r < 1.6 d of the release point, {k} / R0, at D16')
    L.add(f'{k}.footprint.ring_ratio_R0.D16', r['ring_D16'], unit='', source=S,
          definition=f'O1: extra ice loss outside r = 1.6 d, {k} / R0, at D16')
    for tag in ('t2', 'D16'):
        f = s['footprint'][tag]
        L.add(f'{k}.footprint.core_pct.{tag}', f['core_pct'], unit='%', source=FD,
              definition=f'{k}: innermost-annulus extra loss / control thinning at {tag} (0c definition)')
        L.add(f'{k}.footprint.ring_pct.{tag}', f['ring_pct'], unit='%', source=FD,
              definition=f'{k}: maximum annulus extra loss / control thinning at {tag} (0c definition)')
        L.add(f'{k}.footprint.r50.{tag}', f['r50'], unit='d', source=FD, definition=f'{k}: radius holding 50 % of the box extra loss at {tag}')
    for D in PLANES:
        L.add(f'{k}.dragdown.peak.D{D}', s['dragdown'][str(D)]['peak_gv'], unit='V_g', source=FD,
              definition=f'{k}: peak over the run (to D16) of the excess meltwater below {D} d')
        L.add(f'{k}.dragdown.ratio_R0.D{D}', r[f'M{D}'], unit='', source=S, definition=f'O2: peak M_{D}, {k} / R0')
    L.add(f'{k}.settling_ratio.D16', r['speed_D16'], unit='', source=S, definition=f'O3: grain speed at D16, {k} / R0')
    L.add(f'{k}.suction.peak', s['suction_peak_v'], unit='U', source=FD,
          definition=f'O4: max over t* <= 2 of the max upward v on the near-ice plane (0.25 d below the interface), {k}')
    L.add(f'{k}.suction.ratio_R0', r['suction'], unit='', source=S, definition=f'O4: suction peak {k} / R0')
L.add('R0.suction.peak', sc['R0']['suction_peak_v'], unit='U', source=FD, definition='O4: same as H*.suction.peak, for R0 (cut24)')
L.add('2a.decision', {'GO': 1, 'MIXED': 0.5, 'NO-GO': 0}[sc['go_nogo']['decision']], unit='', source=S,
      definition='go/no-go for 2b: 1 = GO (both ends move beyond the declared bands), 0.5 = MIXED, 0 = NO-GO')
rows = list(csv.DictReader(open(STEP / 'runs.csv')))
L.add('2a.su_used', sum(float(r_['su_used'] or 0) for r_ in rows), unit='SU', source='steps/2_standoff/2a_standoff_pilots/runs.csv',
      definition='SU charged to the 2a runs (H025, H300); gates, reductions and analysis on the login node, 0 SU')
L.write()
print('ledger written')
