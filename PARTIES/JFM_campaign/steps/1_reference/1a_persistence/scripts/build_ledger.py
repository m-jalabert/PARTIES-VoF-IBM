#!/usr/bin/env python3
"""1a: scores the declared criteria (C1, C3-C5, O1, O2; C2 was scored by check_restart_gate.py)
into results/scores.json and writes ledger.json. Reads the RAW R1 runs (see _setup.py).

    python build_ledger.py      (after the three fig*_R1.py scripts)
"""
import csv
import json

import numpy as np

from _setup import CASE, STEP, T_END
from jfm_lib import Pair, Run, VG
from jfm_lib.ledger import Ledger

S = 'steps/1_reference/1a_persistence/scripts/build_ledger.py'
FD = lambda n: f'steps/1_reference/1a_persistence/figdata/{n}.npz'  # noqa: E731
L = Ledger('1a')
sc = {}

# C1 health (jfm_health.py, recorded at the end of the runs)
for c in (CASE, CASE + '_ctrl'):
    sc[f'C1_{c}'] = json.loads((STEP / 'results' / f'health_{c}.json').read_text()).get('verdict')
sc['C2'] = json.loads((STEP / 'results' / 'check_restart_gate.json').read_text()).get('verdict')

# C3 reproduction: rows on common steps byte-identical to cut24 up to its end (t* = 8.3)
r, ref = Run(CASE), Run('cut24')
c3 = {}
for name in ('mobile.dat', 'ecco_profiles.csv'):
    A, B = r.path(name).read_text().splitlines(), ref.path(name).read_text().splitlines()
    if name.endswith('.csv'):
        assert A[0] == B[0], 'profile header differs'
        A, B = A[1:], B[1:]
        key = lambda l: l.split(',')[1]                       # noqa: E731  step column
        a = {}
        for l in A:
            a.setdefault(key(l), []).append(l)
        b = {}
        for l in B:
            b.setdefault(key(l), []).append(l)
        common = [s for s in b if s in a]
        same = all(a[s] == b[s] for s in common)
        c3[name] = dict(common_steps=len(common), rows=sum(len(b[s]) for s in common), identical=same,
                        ref_only_steps=[s for s in b if s not in a])
    else:
        same = A[:len(B)] == B
        c3[name] = dict(rows=len(B), identical=same)
sc['C3'] = 'PASS' if all(v['identical'] for v in c3.values()) else 'FAIL'
sc['C3_detail'] = c3

# C4 control: ice_volume of R1_n24_ctrl bit-identical to R0_n24_ctrl up to t* = 8.3
C1, C0 = Run(CASE + '_ctrl').profiles(), Run('R0_n24_ctrl').profiles()
n0 = len(C0['t'])
k = C1['t'][:n0] <= 8.3 + 1e-9
same = np.array_equal(C1['t'][:n0][k], C0['t'][k]) and np.array_equal(C1['ice_volume'][:n0][k], C0['ice_volume'][k])
sc['C4'] = 'PASS' if same else 'FAIL'
sc['C4_rows'] = int(k.sum() * C0['ice_volume'].shape[1])

# C5 landing
t, depth, wdown = r.grain()
m = r.mobile()
y = m[:, 3]
iland = int(np.argmax((t > 5) & (wdown < 1e-2 * wdown.max())))
log_tail = r.path('run.log').read_text()[-4000:].lower()
failed = any(w in log_tail for w in ('nan', 'diverg', 'abort', 'error'))
land = dict(t=float(t[iland]), y_rest=float(y[-1]), gap_rest=float(y[-1] - 0.5), gap_min=float(y.min() - 0.5),
            depth_rest=float(depth[-1]), x_rest=m[-1, [2, 4]].tolist(), v_stored_after_rest=float(m[-1, 6]),
            rebound=float(y[-1] - y.min()), solver_failure=failed, t_last=float(t[-1]))
sc['C5'] = 'PASS' if land['gap_min'] >= 0 and not failed and land['t_last'] >= T_END - 0.01 else 'FAIL'
sc['C5_detail'] = land

# O1 persistence class
f6 = np.load(STEP / 'figdata' / 'fig06_excess_ice_R1.npz')
p = Pair(CASE, t_end=T_END)
tt, E = p.t, p.melt_excess
fit = lambda a, b: float(np.polyfit(tt[(tt >= a) & (tt <= b)], E[(tt >= a) & (tt <= b)], 1)[0])  # noqa: E731
r83, rlate = fit(7.8, 8.8), fit(25, 30)
ratio = rlate / r83
drop = (E.max() - E[-1]) / E.max()
cls = 'decaying' if drop > 0.021 else 'saturating' if abs(ratio) < 0.10 else 'growing'
sc['O1'] = dict(rate_83=r83, rate_late=rlate, ratio=ratio, drop_from_max=drop, class_=cls,
                enh_peak_pct=float(f6['enh_pct'].max()), enh_peak_t=float(f6['t_enh'][f6['enh_pct'].argmax()]))

# O2 restratification
f10 = np.load(STEP / 'figdata' / 'fig10_strat_R1.npz')
sc['O2'] = {fld: dict(tau_exp=float(f10[f'tau_exp_{fld}']), tau_asym=float(f10[f'tau_asym_{fld}']),
                      asym_fraction=float(f10[f'asym_{fld}'] / (f10[f'asym_{fld}'] + f10[f'amp_{fld}'])),
                      exp_rel_resid=float(f10[f'exp_rel_resid_{fld}'])) for fld in ('mean_S', 'mean_T')}

# D3 footprint
f2 = np.load(STEP / 'figdata' / 'fig02_footprint_R1.npz')
sc['D3_identity_max'] = float(f2['series_ident'].max())

# ---- ledger --------------------------------------------------------------------------
A = 'grain run - area-scaled control (R1_n24_ctrl) at equal time'
for T in (10, 15, 20, 30):
    L.add(f'R1.excess_ice_loss.t{T}', float(np.interp(T, tt, E)) / VG, unit='V_g',
          definition=f'excess ice loss Delta V_I / V_g at t* = {T}, {A}', source=FD('fig06_excess_ice_R1'))
L.add('R1.enhancement_pct.t30', float(np.interp(30, f6['t_enh'], f6['enh_pct'])), unit='%',
      definition=f'100 Delta V_I / V_I,control at t* = 30, {A}', source=FD('fig06_excess_ice_R1'))
L.add('R1.enhancement_pct.peak', sc['O1']['enh_peak_pct'], unit='%', definition='maximum of the enhancement over 0.1 <= t* <= 30',
      source=FD('fig06_excess_ice_R1'))
L.add('R1.enhancement_pct.peak_t', sc['O1']['enh_peak_t'], unit='t*', definition='time of R1.enhancement_pct.peak', source=FD('fig06_excess_ice_R1'))
L.add('R1.late_rate_ratio', ratio, unit='', source=S,
      definition='excess-loss rate d(Delta V_I)/dt, linear fit over 25 <= t* <= 30, over its linear fit over 7.8 <= t* <= 8.8 (criterion O1)')
L.add('R1.class', cls, unit='', source=S,
      definition='O1 class: decaying if Delta V_I(30) is > 2.1% below its maximum; else saturating if |late_rate_ratio| < 0.10; else growing')
for tt_ in (15, 30):
    for key, name, d in (('core', 'core_pct', 'azimuthal-mean extra loss in the innermost annulus (r < 1 cell) over the control mean thinning; negative = less melting than the control'),
                         ('ring', 'ring_pct', 'maximum azimuthal-mean extra loss over the control mean thinning (outer ring)'),
                         ('zero', 'zero_radius', 'radius where the azimuthal-mean extra loss changes sign (d)')):
        L.add(f'R1.footprint.{name}.t{tt_}', float(f2[f'{key}_t{tt_}']), unit='d' if key == 'zero' else '%',
              definition=f'{d}; t0 = 0, ice map nearest t* = {tt_}', source=FD('fig02_footprint_R1'))
for fld, nm in (('mean_S', 'S'), ('mean_T', 'T')):
    o = sc['O2'][fld]
    L.add(f'R1.restrat_timescale.{nm}', o['tau_exp'], unit='t*', source=FD('fig10_strat_R1'),
          definition=f'O2: e-folding time of the L1 depth integral (0.3-20 d) of the grain - control mean {nm} anomaly, '
                     f'log-linear fit over 11 <= t* <= 30 (after landing); longer than the fit window: an extrapolation')
    L.add(f'R1.restrat_timescale_asym.{nm}', o['tau_asym'], unit='t*', source=FD('fig10_strat_R1'),
          definition=f'as R1.restrat_timescale.{nm} but fitted as c + b exp(-(t-11)/tau); the plateau c is {100 * o["asym_fraction"]:.0f}% of the anomaly at t* = 11')
L.add('R1.landing.t', land['t'], unit='t*', source=S, definition='first time the grain downward speed falls below 1% of its maximum')
L.add('R1.landing.gap_d', land['gap_rest'], unit='d', source=S, definition='grain surface to bottom wall gap at rest, y_c - d/2, at t* = 30')
L.add('R1.landing.gap_min_d', land['gap_min'], unit='d', source=S, definition='minimum grain surface to bottom wall gap over the run')
L.add('R1.dissipation.accumulated_t30', float(f10['eps_cum'][-1]), unit='U^2 d^3 / V_g', source=FD('fig10_strat_R1'),
      definition='time integral of the liquid-weighted dissipation of the grain run to t* = 30, per grain volume (D7)')
rows = {r_['case']: r_ for r_ in csv.DictReader(open(STEP / 'runs.csv'))}
su = sum(float(rows[c]['su_used'] or 0) for c in rows)
L.add('1a.su_used', su, unit='SU', source='steps/1_reference/1a_persistence/runs.csv',
      definition='SU charged to the 1a runs (gate, R1, control); analysis jobs < 5 SU not included')
L.write()
(STEP / 'results' / 'scores.json').write_text(json.dumps(sc, indent=1, default=float) + '\n')
print(json.dumps({k: v for k, v in sc.items() if not k.endswith('detail')}, indent=1, default=float))
