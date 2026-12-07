#!/usr/bin/env python3
"""0c criteria C1 + C2: jfm_lib reproduces the P1b publication summary from the
reduced products alone.

    python tools/jfm_lib/tests/test_reference.py [--json out.json]

C1: every scalar of publication_summary.json (cut pair, t* = 8.3) rebuilt by
jfm_lib, relative difference <= 1e-10 (absolute 1e-15 for exact zeros).
C2: an audit hook refuses any file opened under a raw run folder or named
Data_*.h5 / Particle_*.h5 outside a reduced product; the test fails if one is.
Rerun after any change to jfm_lib.
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2]))
PKG = HERE.parents[4] / 'testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/media/cut_pair_24_32'
RAW = re.compile(r'(/raw/|/P1b_shelf/run_|/runs/)')
OPENED, BLOCKED = [], []


def audit(event, args):
    if event == 'open' and args and isinstance(args[0], (str, bytes, Path)):
        p = str(args[0] if not isinstance(args[0], bytes) else args[0].decode())
        if p.endswith('.h5') or p.endswith('.csv') or p.endswith('.dat') or p.endswith('.inp') or p.endswith('.json'):
            OPENED.append(p)
        if RAW.search(p) and '/reduced/' not in p:
            BLOCKED.append(p)
            raise PermissionError(f'C2: raw file opened: {p}')


def rebuild(t_end=8.3):
    from jfm_lib import Pair
    from jfm_lib import d1_settling as d1, d2_melt as d2, d4_dragdown as d4, d5_fluxes as d5
    from jfm_lib import d6_strat as d6, d7_dissipation as d7, salt
    P = {'24': Pair('R0_n24', t_end=t_end), '32': Pair('R0_n32', t_end=t_end)}
    s = {'end_time_star': t_end, 'end_time_ms': t_end * P['24'].run.scales['t_s'] * 1000}
    keys = ('net_ice_loss_d3', 'control_loss_d3', 'additional_loss_d3', 'additional_loss_grain_volumes',
            'enhancement_percent', 'equivalent_retreat_um', 'additional_retreat_nm',
            'interval_mean_rate_first_um_s', 'interval_mean_rate_last_um_s')
    s['melting'] = {k: {q: v for q, v in d2.melt(p).items() if q in keys} for k, p in P.items()}
    cmp = d4.compare([P['24'], P['32']])
    s['transport'] = {str(D): {'peak24_grain_volumes': c['peaks'][0], 'peak32_grain_volumes': c['peaks'][1],
                               'normalized_difference_percent': c['diff_pct']} for D, c in cmp.items()}
    runs = [P['24'].run, P['32'].run]
    s['flux_profiles'] = {f'{f}_at_{dep}d': d5.compare_publication(runs, f, dep)
                          for dep in (4, 8, 12) for f in ('flux_vS', 'flux_vtracer')}
    s['stratification'] = {f'{k}_{f}_max_abs_change': d6.max_abs_change(p, f)
                           for f in ('mean_S', 'mean_T') for k, p in P.items()}
    s['dynamics'] = {}
    for k, p in P.items():
        a, e = d1.settling(p.run, t_end), d7.dissipation(p)
        s['dynamics'][k] = dict(final_depth_mm=a['final_depth_mm'], final_speed_mm_s=a['final_speed_mm_s'],
                                max_speed_mm_s=a['max_speed_mm_s'],
                                accumulated_viscous_dissipation_per_Vg=e['accumulated'],
                                control_peak_dissipation_per_Vg=e['control_peak'])
    s['settling_difference_percent'] = d1.speed_difference_percent([P['24'], P['32']])
    s['salt'] = {k: salt.drift(p) for k, p in P.items()}
    s['worst_flux_difference_percent'] = d5.worst_difference(runs)[0]
    return s


def flat(d, p=''):
    for k, v in d.items():
        if isinstance(v, dict):
            yield from flat(v, p + k + '.')
        else:
            yield p + k, v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--json', type=Path)
    a = ap.parse_args()
    ref = dict(flat(json.loads((PKG / 'publication_summary.json').read_text())))
    sys.addaudithook(audit)
    new = dict(flat(rebuild()))
    rows, worst = [], 0.0
    for k, v in ref.items():
        if k not in new:
            rows.append((k, v, None, None, 'MISSING'))
            continue
        w = new[k]
        rel = abs(w - v) / abs(v) if v else abs(w - v)
        ok = rel <= 1e-10 if v else abs(w - v) <= 1e-15
        worst = max(worst, rel)
        rows.append((k, v, w, rel, 'ok' if ok else 'DIFF'))
    extra = sorted(set(new) - set(ref))
    bad = [r for r in rows if r[4] != 'ok']
    rep = dict(criterion='C1+C2', scalars=len(ref), matched=len(rows) - len(bad), worst_relative=worst,
               failures=[r[0] for r in bad], extra_keys=extra, raw_files_opened=BLOCKED,
               files_opened=sorted(set(OPENED)),
               rows=[dict(key=r[0], publication=r[1], jfm_lib=r[2], rel=r[3], status=r[4]) for r in rows])
    rep['C1_pass'] = not bad
    rep['C2_pass'] = not BLOCKED and all('/reduced/' in f or '/JFM_campaign/' in f or '/P1b_shelf/media/' in f
                                         for f in rep['files_opened'])
    for r in rows:
        print(f'{r[4]:7s} {r[0]:55s} {r[1]!s:>24} {"" if r[3] is None else f"{r[3]:.1e}"}')
    print(f"C1 {'PASS' if rep['C1_pass'] else 'FAIL'}: {rep['matched']}/{rep['scalars']} scalars, worst rel {worst:.2e}")
    print(f"C2 {'PASS' if rep['C2_pass'] else 'FAIL'}: {len(rep['files_opened'])} files opened, raw opened: {len(BLOCKED)}")
    if a.json:
        a.json.write_text(json.dumps(rep, indent=1, default=float))
    sys.exit(0 if rep['C1_pass'] and rep['C2_pass'] else 1)


if __name__ == '__main__':
    main()
