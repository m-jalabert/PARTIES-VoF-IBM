#!/usr/bin/env python3
"""2b: ledger.json from results/scores.json (analyse_2b.py) and runs.csv.

    python build_ledger.py
"""
import csv
import json

from _setup import NEW, PLANES, STEP, T_EQ
from jfm_lib.ledger import Ledger

S = 'steps/2_standoff/2b_standoff_sweep/scripts/analyse_2b.py'
FD = 'steps/2_standoff/2b_standoff_sweep/figdata/2b_metrics.npz'
sc = json.loads((STEP / 'results' / 'scores.json').read_text())
sw = sc['sweep']
L = Ledger('2b')
for k in NEW:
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
    for D in PLANES:
        L.add(f'{k}.dragdown.peak.D{D}', s['dragdown'][str(D)]['peak_gv'], unit='V_g', source=FD,
              definition=f'{k}: peak over the run (to D16) of the excess meltwater below {D} d')
        L.add(f'{k}.dragdown.ratio_R0.D{D}', r[f'M{D}'], unit='', source=S, definition=f'O4: peak M_{D}, {k} / R0')
    L.add(f'{k}.settling_ratio.D16', r['speed_D16'], unit='', source=S, definition=f'{k}: grain speed at D16 / R0')
    L.add(f'{k}.gate.G4_settling_dev', s['G4_max_dev_6_16'], unit='', source=S,
          definition=f'G4: max |w/w_R0 - 1| at equal depth, 6-16 d, {k} (limit 0.02)')
    L.add(f'{k}.suction.peak', s['suction_peak_v'], unit='U', source=FD,
          definition=f'O5: max over t* <= 2 of the max upward v on the near-ice plane (0.25 d below the interface), {k}')
    L.add(f'{k}.suction.ratio_R0', r['suction'], unit='', source=S, definition=f'O5: suction peak {k} / R0')
L.add('H300.gate.G4_settling_dev', sc['H300']['G4_max_dev_6_16'], unit='', source=S,
      definition='G4 (2a O3 re-scored): max |w/w_R0 - 1| at equal depth, 6-16 d, H300 (limit 0.02)')
for tag, lab in (('ice_D16', 'D16'), ('ice_teq', 't766')):
    F = sw[tag]['fits']
    L.add(f'H.fit.powerlaw.exponent.{lab}', F['powerlaw']['exponent'], unit='', source=S,
          definition=f'O3: exponent b of E_H = A (g/d)^b, least squares in ln E over the six gaps ({lab})')
    L.add(f'H.fit.powerlaw.rms.{lab}', F['powerlaw']['rms_logE'], unit='', source=S, definition=f'O3: rms residual in ln E, power law ({lab})')
    L.add(f'H.fit.exp.ell.{lab}', F['exp']['ell_d'], unit='d', source=S,
          definition=f'O3: e-folding gap ell of E_H = A exp(-g/ell), least squares in ln E over the six gaps ({lab})')
    L.add(f'H.fit.exp.ell_over_deltaS.{lab}', F['exp']['ell_over_deltaS'], unit='', source=S, definition=f'O3: ell / delta_S ({lab})')
    L.add(f'H.fit.exp.A.{lab}', F['exp']['A'], unit='', source=S, definition=f'O3: prefactor A of the exponential fit ({lab})')
    L.add(f'H.fit.exp.rms.{lab}', F['exp']['rms_logE'], unit='', source=S, definition=f'O3: rms residual in ln E, exponential ({lab})')
    L.add(f'H.g50.{lab}', F['g50_d'], unit='d', source=S, definition=f'O3: gap at which E_H = 0.5, log-linear interpolation ({lab})')
    L.add(f'H.g50_over_deltaS.{lab}', F['g50_over_deltaS'], unit='', source=S, definition=f'O3: g50 / delta_S ({lab})')
    L.add(f'H.monotonic.{lab}', 1 if sw[tag]['monotonic'] else 0, unit='', source=S,
          definition=f'O2: 1 if E_H decreases strictly with g over the six gaps ({lab})')
L.add('H.suction_rank_corr', sw['suction_spearman_ice_D16'], unit='', source=S,
      definition='O5: Spearman rank correlation of the early suction peak with E_H (D16) over the six gaps')
rows = list(csv.DictReader(open(STEP / 'runs.csv')))
L.add('2b.su_used', sum(float(r_['su_used'] or 0) for r_ in rows), unit='SU', source='steps/2_standoff/2b_standoff_sweep/runs.csv',
      definition='SU charged to the 2b runs (H075, H150, H200); analysis on the login node, 0 SU')
L.write()
print('ledger written')
