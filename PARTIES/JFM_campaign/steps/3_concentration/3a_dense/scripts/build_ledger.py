#!/usr/bin/env python3
"""3a: ledger.json from results/scores.json (analyse_3a.py) and runs.csv.

    python build_ledger.py
"""
import csv
import json

from _setup import NEW, ORDER, PLANES, STEP
from jfm_lib.ledger import Ledger

S = 'steps/3_concentration/3a_dense/scripts/analyse_3a.py'
FD = 'steps/3_concentration/3a_dense/figdata/3a_metrics.npz'
sc = json.loads((STEP / 'results' / 'scores.json').read_text())
H = sc['hindered_fit']
TEQ = sc['R0']['t_D16']
L = Ledger('3a')
for k in NEW:
    s, r = sc[k], sc[k]['ratio_R0']
    L.add(f'{k}.t_D16', s['t_D16'], unit='d/U', source=S, definition=f'{k}: time at which the grain centre is 16 d below the interface')
    L.add(f'{k}.settling.ratio_R0.mean', s['settling']['ratio_mean_6_16'], unit='', source=S,
          definition=f'O1: mean of w/w_R0 at equal grain depth, 6-16 d, {k}')
    L.add(f'{k}.settling.ratio_R0.min', s['settling']['ratio_min_6_16'], unit='', source=S,
          definition=f'O1: minimum of w/w_R0 at equal grain depth, 6-16 d, {k}')
    L.add(f'{k}.settling.slowdown', s['reading']['O1_slowdown'], unit='', source=S,
          definition=f'O1: 1 - mean w/w_R0 (6-16 d), {k}; hindered if > 0.02')
    L.add(f'{k}.settling.return_flow_floor', s['reading']['O1_return_flow_floor'], unit='', source=S,
          definition=f'O1: return-flow estimate of the slowdown relative to R0, u_r({k}) - u_r(R0)')
    L.add(f'{k}.settling.speed_D16_ratio', r['speed_D16'], unit='', source=S, definition=f'{k}: grain speed at D16 / R0')
    L.add(f'{k}.melt.excess_ice_loss.D16', s['excess_ice_loss_gv_D16'], unit='V_g', source=FD,
          definition=f'{k}: excess ice loss per grain over R1_n24_ctrl (area-scaled), at its D16')
    L.add(f'{k}.melt.excess_ice_loss.t818', s['excess_ice_loss_gv_teq'], unit='V_g', source=S,
          definition=f'{k}: excess ice loss per grain at t* = {TEQ:.3f} (R0 D16, equal time; supplementary)')
    L.add(f'{k}.melt.enhancement_pct.D16', s['enhancement_pct_D16'], unit='%', source=FD,
          definition=f'{k}: area-averaged enhancement E = 100 x excess / control loss at D16')
    L.add(f'{k}.melt.ratio_R0.D16', r['ice_D16'], unit='', source=S,
          definition=f'O3: excess ice loss per grain {k} / R0, each at its own D16 (linear if within 0.9-1.1)')
    L.add(f'{k}.melt.ratio_R0.t818', r['ice_teq'], unit='', source=S,
          definition=f'{k}: excess ice loss per grain {k} / R0 at t* = {TEQ:.3f} (equal time; supplementary)')
    for tag in ('t2', 'D16'):
        L.add(f'{k}.footprint.core_ratio_R0.{tag}', r[f'core_{tag}'], unit='', source=S,
              definition=f'O4: extra ice loss inside r < 1.6 d (minimum-image) of the release point, {k} / R0, at {tag}')
        L.add(f'{k}.footprint.ring_ratio_R0.{tag}', r[f'ring_{tag}'], unit='', source=S,
              definition=f'O4: extra ice loss in the rest of the cell (r >= 1.6 d), {k} / R0, at {tag}')
        f = s['footprint'][tag]
        L.add(f'{k}.footprint.edge_pct.{tag}', f['edge_pct'], unit='%', source=FD,
              definition=f'O4: mean extra loss in the outer 0.5 d of the cell (r > L/2 - 0.5 d) / control thinning, {k}, {tag}')
    L.add(f'{k}.footprint.r50', s['footprint']['D16']['r50'], unit='d', source=FD,
          definition=f'{k}: radius holding 50 % of the cell-integrated extra loss at D16 (uniform value sqrt(A/2pi))')
    for D in PLANES:
        L.add(f'{k}.dragdown.per_grain.D{D}', s['dragdown'][str(D)]['peak_gv'], unit='V_g', source=FD,
              definition=f'O2: peak over the run (to D16) of the excess meltwater below {D} d, per grain, {k}')
        L.add(f'{k}.dragdown.ratio_R0.D{D}', r[f'M{D}'], unit='', source=S,
              definition=f'O2: peak M_{D} per grain, {k} / R0 (sub-linear if < 0.8)')
    L.add(f'{k}.suction.ratio_R0', r['suction'], unit='', source=S,
          definition=f'O5: max over t* <= 2 of the max upward v on the near-ice plane, {k} / R0')
    L.add(f'{k}.upwelling.ratio_R0', r['upwelling'], unit='', source=S,
          definition=f'O5: peak (t* <= 2) cell-mean upward part of v on the near-ice plane, {k} / R0')
    L.add(f'{k}.upwelling.per_grain_ratio_R0', r['upwelling_per_grain'], unit='', source=S,
          definition=f'O5: peak upward volume flux per grain (cell-mean upwelling x cell area), {k} / R0')
    L.add(f'{k}.reading.O1', s['reading']['O1'], source=S, definition=f'O1 declared reading, {k}')
    L.add(f'{k}.reading.O2', s['reading']['O2'], source=S, definition=f'O2 declared reading, {k}')
    L.add(f'{k}.reading.O3', s['reading']['O3'], source=S, definition=f'O3 declared reading (at D16), {k}')
for k in ORDER:
    L.add(f'C.return_flow.{k}', sc[k]['return_flow'], unit='', source=S,
          definition=f'cell-mean return velocity / grain speed, (pi/4)(d/L)^2 / (1 - (pi/4)(d/L)^2), {k}')
    L.add(f'C.w_terminal.{k}', H['w_terminal_U'][k], unit='U', source=S, definition=f'mean grain speed at depths 10-16 d, {k}')
L.add('C.hindered.exponent', H['exponent'], unit='', source=S,
      definition='exponent p of w = w_inf [1 - a (d/L)^p], exact through C04, C06, R0 (three parameters, three points)')
L.add('C.hindered.a', H['a'], unit='', source=S, definition='prefactor a of the confinement law')
L.add('C.hindered.w_inf', H['w_inf_U'], unit='U', source=S, definition='w_inf of the confinement law (isolated-grain speed)')
L.add('C.hindered.w_inf_over_SN', H['w_inf_over_SN'], unit='', source=S,
      definition='w_inf / Schiller-Naumann terminal speed (case.json w_s/U_ref); independent check of the fit')
L.add('C.hindered.R0_over_isolated', H['R0_over_isolated'], unit='', source=S,
      definition='terminal speed of R0 (L = 8 d) / w_inf from the confinement law')
for c, v in H['pred_ratio_R0'].items():
    L.add(f'C.hindered.pred_ratio_R0.{c}', v, unit='', source=S,
          definition=f'confinement-law prediction of the {c} terminal speed / R0 (to be tested in 3b)')
L.add('3a.gate.G3_max_rel', sc['G3']['max_rel'], unit='', source=S,
      definition='G3: max relative difference of R0 re-scored by the 3a scripts against the 2b scores (limit 1e-6)')
L.add('3a.decision', sc['decision_3b'], source=S,
      definition='declared 3b rule: C16 only if C04 and C06 are linear in O2 and O3, else C12 + C16')
rows = list(csv.DictReader(open(STEP / 'runs.csv')))
L.add('3a.su_used', sum(float(r_['su_used'] or 0) for r_ in rows), unit='SU', source='steps/3_concentration/3a_dense/runs.csv',
      definition='SU charged to the 3a runs (C04, C06); analysis on the login node, 0 SU')
L.write()
print('ledger written', len(L.data))
