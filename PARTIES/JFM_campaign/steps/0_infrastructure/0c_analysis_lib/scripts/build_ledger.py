#!/usr/bin/env python3
"""Writes steps/0_infrastructure/0c_analysis_lib/ledger.json: the first reference numbers of R0 (the cut pair),
at the campaign end state D16 (grain centre 16 d below the interface), from jfm_lib.
Also writes results/scores.json (criteria C1-C7).

    python build_ledger.py      (after tests/test_reference.py, d8_run.py and the figure scripts)
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
TOOLS = STEP.parents[2] / 'tools'
sys.path.insert(0, str(TOOLS))
from jfm_lib import Pair, VG  # noqa: E402
from jfm_lib import d1_settling as d1, d2_melt as d2, d3_footprint as d3, d4_dragdown as d4  # noqa: E402
from jfm_lib import d5_fluxes as d5, d6_strat as d6, d7_dissipation as d7, d8_exchange as d8, salt  # noqa: E402
from jfm_lib.ledger import Ledger  # noqa: E402

L = Ledger('0c')
S = 'steps/0_infrastructure/0c_analysis_lib/scripts/build_ledger.py'
AT = 'at D16 (grain centre 16 d below the initial interface, interpolated in time)'
P = {n: Pair(f'R0_n{n}') for n in (24, 32)}
scores = {}


def both(key, f, unit, definition, src=S):
    v = {n: f(p) for n, p in P.items()}
    for n in v:
        L.add(f'{key}.n{n}', v[n], unit=unit, definition=f'{definition}; {n} cells/d', source=src)
    return v


both('R0.t_D16', lambda p: p.t_end, 't*', 'time at which the grain centre is 16 d below the interface')
# D1
st = {n: d1.settling(p.run, p.t_end) for n, p in P.items()}
both('R0.settling.final_speed', lambda p: st[int(p.run.case[-2:])]['final_speed_mm_s'], 'mm/s', f'grain settling speed {AT}')
both('R0.settling.w_over_wSN', lambda p: st[int(p.run.case[-2:])]['w_over_wSN'], '', f'settling speed over the Schiller-Naumann terminal speed of case.json {AT}')
both('R0.settling.Re_p', lambda p: st[int(p.run.case[-2:])]['Re_p'], '', f'particle Reynolds number w d/nu {AT}')
both('R0.settling.C_D_over_SN', lambda p: st[int(p.run.case[-2:])]['C_D_over_SN'], '',
     f'quasi-steady drag coefficient (4/3)Ga^2/Re_p^2 over Schiller-Naumann at the same Re_p {AT}')
L.add('R0.settling.diff_pct', d1.speed_difference_percent([P[24], P[32]]), unit='%', source=S,
      definition='max |w24 - w32| over grain depth 2 d..D16, over max speed (P1b definition)')
# D2
m = {n: d2.melt(p) for n, p in P.items()}
both('R0.melt.excess_ice_loss', lambda p: float(p.melt_excess[-1]), 'd^3', f'grain - area-scaled control ice-volume loss {AT}')
both('R0.melt.excess_ice_loss_gv', lambda p: float(p.melt_excess[-1] / VG), 'V_g', f'excess ice loss in grain volumes {AT}')
both('R0.melt.enhancement_pct', lambda p: m[int(p.run.case[-2:])]['enhancement_percent'], '%', f'excess ice loss over the control loss {AT}')
both('R0.melt.late_rate_enh_pct', lambda p: m[int(p.run.case[-2:])]['late_rate_enhancement_pct'], '%',
     'melt-rate enhancement over the control in the last of ten equal intervals of [0, t_D16]')
L.add('R0.melt.excess_ice_loss.diff_pct', 100 * abs(P[24].melt_excess[-1] - P[32].melt_excess[-1]) / P[32].melt_excess[-1],
      unit='%', source=S, definition=f'|24/d - 32/d| / 32/d excess ice loss {AT}')
# D4
cmp = d4.compare([P[24], P[32]])
for D, c in cmp.items():
    for i, n in enumerate((24, 32)):
        L.add(f'R0.dragdown.peak.D{D}.n{n}', c['peaks'][i], unit='V_g', source='figdata/fig04_dragdown_R0.npz',
              definition=f'peak over grain depth 2 d..D16 of the excess meltwater below {D} d; {n} cells/d')
    L.add(f'R0.dragdown.diff_pct.D{D}', c['diff_pct'], unit='%', source='figdata/fig04_dragdown_R0.npz',
          definition=f'max |M24 - M32| / max |M24| on the common grain-depth axis, plane {D} d')
# D5
L.add('R0.flux.worst_diff_pct', d5.worst_difference([P[24].run, P[32].run])[0], unit='%', source=S,
      definition='worst normalised 24/32 difference of <v\'T\'>, <v\'S\'>, <v\'c\'> profiles at grain depths 4, 8, 12, 16 d (P1b definition)')
for dep in (4, 8, 12):
    both(f'R0.flux.wake_vc.D{dep}', lambda p: d5.wake_integral(p.run, 'flux_vtracer', dep), 'U d',
         f'integral of <v\'c\'> over (y - y_p)/d in [-1.5, 6] when the grain is {dep} d deep')
# D6, D7, salt
both('R0.strat.max_dS', lambda p: d6.max_abs_change(p, 'mean_S'), 'g/kg', f'max |mean S grain - control| over depth 0.3..20 d {AT}')
both('R0.strat.max_dT', lambda p: d6.max_abs_change(p, 'mean_T'), 'K', f'max |mean T grain - control| over depth 0.3..20 d {AT}')
both('R0.dissipation.cumulative', lambda p: d7.dissipation(p)['accumulated'], 'dimensionless', f'time integral of the dissipation integral per V_g, 0..D16')
both('R0.salt.max_drift', lambda p: salt.drift(p)['max_relative_drift'], '', 'max |Q_s(t)/Q_s(0) - 1| of the grain run, 0..D16')
# D3
fp = {}
for n, p in P.items():
    F = d3.footprint(p)
    k = len(F['t']) - 1
    thin = -float(d3.control_dh(p, F['t'][k:k + 1], F['t0'])[0])
    r, prof = d3.radial(F, k)
    rr, ta, tb = d3.local_rate_ratio(p, 1.0, F['t'][k])
    i0 = int(np.argmax(prof > 0))
    fp[n] = dict(t=float(F['t'][k]), r50=d3.r50(F, k), r50u=d3.r50_uniform(F), centre=100 * prof[0] / thin,
                 zero=float(np.interp(0, prof[i0 - 1:i0 + 1], r[i0 - 1:i0 + 1])), rate=rr,
                 ident=abs(d3.integral(F, k) - float(np.interp(F['t'][k], p.t, p.melt_excess))) / float(np.interp(F['t'][k], p.t, p.melt_excess)),
                 ring=100 * float(np.nanmax(prof)) / thin)
src3 = 'figdata/fig02_footprint_R0.npz'
both('R0.footprint.r50', lambda p: fp[int(p.run.case[-2:])]['r50'], 'd',
     'radius about the release point holding 50% of the box-integrated extra ice loss, last ice map before D16 (t0 = 0)')
L.add('R0.footprint.r50_uniform', fp[24]['r50u'], unit='d', source=S, definition='r50 of a uniform extra loss in the 8 x 8 d box, sqrt(A/2pi)')
both('R0.footprint.centre_pct', lambda p: fp[int(p.run.case[-2:])]['centre'], '%',
     'azimuthal-mean extra loss in the innermost annulus (r < 1 cell) over the control mean thinning, last map before D16; negative = less melting than the control')
both('R0.footprint.ring_pct', lambda p: fp[int(p.run.case[-2:])]['ring'], '%', 'maximum azimuthal-mean extra loss over the control mean thinning (outer ring)')
both('R0.footprint.zero_radius', lambda p: fp[int(p.run.case[-2:])]['zero'], 'd', 'radius where the azimuthal-mean extra loss changes sign')
both('R0.footprint.centre_rate_ratio', lambda p: fp[int(p.run.case[-2:])]['rate'], '',
     'ice thinning within 0.5 d of the release point over the box-mean thinning, grain run, t* = 1 to the last map before D16')
# D8
d8r = {n: json.load(open(STEP / 'results' / f'd8_rows_R0_n{n}.json')) for n in (24, 32)}
for n, R in d8r.items():
    ok = [r for r in R if r['depth'] >= 1.5]
    b = d8.budget(R)
    dM = np.array([x['dM'] for x in b]); mf = np.array([x['minus_flux'] for x in b])
    late = [r['c_Sh_ex'] for r in ok if r['depth'] >= 12]
    srcd = f'steps/0_infrastructure/0c_analysis_lib/results/d8_rows_R0_n{n}.json'
    L.add(f'R0.exchange.shell_content_peak.n{n}', max(r['c_annulus'] for r in ok), unit='V_g', source=srcd,
          definition=f'max over grain depth >= 1.5 d of the meltwater in the annulus 0.5 < r < 0.75 d about the grain; {n} cells/d')
    L.add(f'R0.exchange.Sh_ex_late.n{n}', float(np.mean(late)), uncertainty=float(np.std(late)), unit='', source=srcd,
          definition=f'mean (std) over grain depths 12 d..D16 of the meltwater exchange Sherwood number F+ Pe_c / (A |c_shell - c_far|) on r = 0.75 d; {n} cells/d')
    L.add(f'R0.exchange.budget_rel.n{n}', float(np.abs(dM - mf).max() / np.abs(dM).max()), unit='', source=srcd,
          definition=f'max over 0.2-intervals (grain depth >= 1.5 d) of |dM + int N dt| / max |dM| (criterion C5); {n} cells/d')
    scores[f'C5_n{n}'] = L.data[f'R0.exchange.budget_rel.n{n}']['value']
L.add('0c.su_used', 0.0, unit='SU', source=S, definition='SU used by 0c (all analysis on the login node)')
c1 = json.load(open(STEP / 'results' / 'c1_c2_reference.json'))
L.add('0c.c1.scalars_reproduced', c1['matched'], unit='', source='steps/0_infrastructure/0c_analysis_lib/results/c1_c2_reference.json',
      definition=f"publication_summary.json scalars reproduced by jfm_lib (of {c1['scalars']}), t* = 8.3")
L.add('0c.c1.worst_relative_difference', c1['worst_relative'], unit='', source='steps/0_infrastructure/0c_analysis_lib/results/c1_c2_reference.json',
      definition='worst relative difference jfm_lib vs publication_summary.json')
L.write()
scores.update(C1=c1['C1_pass'], C2=c1['C2_pass'],
              C3=dict(w_over_wSN={n: st[n]['w_over_wSN'] for n in st}, CD_over_SN={n: st[n]['C_D_over_SN'] for n in st},
                      final_speed={n: st[n]['final_speed_mm_s'] for n in st}),
              C4=dict(identity_rel={n: fp[n]['ident'] for n in fp},
                      r50_diff_pct=100 * abs(fp[24]['r50'] - fp[32]['r50']) / fp[32]['r50']))
r = subprocess.run([sys.executable, str(TOOLS / 'jfm_lib' / 'ledger.py'), '--check'], capture_output=True, text=True)
scores['C7_ledger_check'] = r.stdout.strip().splitlines()[-1]
(STEP / 'results' / 'scores.json').write_text(json.dumps(scores, indent=1, default=float))
print(json.dumps(scores, indent=1, default=float))
