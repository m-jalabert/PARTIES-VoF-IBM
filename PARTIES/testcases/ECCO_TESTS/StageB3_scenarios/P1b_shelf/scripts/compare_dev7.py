#!/usr/bin/env python3
"""Read-only scoring of dev7 (October 30, 2026): the cut-cell Yang salt (build_v6).

  python scripts/compare_dev7.py --dev7 <dev7 output dir> [--dev7b <second dir>] --out <file.json>

The two dev7 jobs write separate directories (dev7a_<id>, dev7b_<id>); pass
both.  Criteria are those written to plan.json by make_dev7.py before the runs.
Cell fluid fractions theta come from the solver's own geometry (see
compare_dev6.py).  S is the normalised liquid salinity (far water 1) and c the
meltwater tracer, so in the no-ice twin NT24 the tracer starts as exactly 1 - S.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

import analyze_p1b as A
from compare_dev4 import frames, identical
from compare_dev6 import A_y_int, geometry_lib, log_health, theta_field

R = 0.5


def frame_fields(lib, run, path, m):
    """theta at the output position, S, c and the cell centres of one output."""
    with h5py.File(path) as f:
        t = float(f['time'][0])
        X = m[int(np.argmin(np.abs(m[:, 0] - t))), 2:5]
        th = theta_field(lib, f, X, R)
        S, c = f['Conc/1'][:-1, :-1, :-1], f['Conc/2'][:-1, :-1, :-1]
        cl, cs = f['VOF/C_L'][:-1, :-1, :-1], f['VOF/C_S'][:-1, :-1, :-1]
        fin = all(bool(np.isfinite(f[q][...]).all()) for q in ('Conc/0', 'Conc/1', 'Conc/2', 'u', 'v', 'w'))
        xc, yc, zc = (f['grid/' + q][...].ravel()[:-1] for q in ('xc', 'yc', 'zc'))
    return dict(t=t, X=X, th=th, S=S, c=c, cl=cl, cs=cs, finite=fin, yc=yc, dv=float(xc[1] - xc[0]) ** 3)


def y_ref(run):
    """Depth reference: the profile anchor sublayer_y0 when set (no-ice twin), else the interface."""
    d = {}
    for line in (run / 'parties.inp').read_text().splitlines():
        line = line.split('#')[0].strip()
        if '=' in line:
            k, v = line.split('=', 1); d[k.strip()] = v.strip()
    y0 = float(d.get('sublayer_y0', '-1e30'))
    return y0 if y0 > float(d['ymin']) else A_y_int(run)


def profile_column_below(run, column, depth):
    """Profile column summed over y more than depth below the reference (time series)."""
    t, y, s = A.profiles(run)
    sel = (y_ref(run) - y) > depth if depth is not None else np.ones_like(y, bool)
    return t, s[column][:, sel].sum(1)


def transport(run):
    """Reported settling and transport of one run (tracer, salt inventory below 2 d, drift)."""
    m = np.loadtxt(run / 'mobile.dat', delimiter=',')
    r = dict(y_end=float(m[-1, 3]), v_end=float(m[-1, 6]), t_end=float(m[-1, 0]))
    ts, tr_below = profile_column_below(run, 'tracer_fluid_integral', 2.0)
    r['tracer_excess_below_2d_gv'] = float((tr_below[-1] - tr_below[0]) / A.VG)
    ts, s_below = profile_column_below(run, 'salt_inventory', 2.0)
    r['salt_change_below_2d_gv'] = float((s_below[-1] - s_below[0]) / A.VG)
    ts, s_tot = profile_column_below(run, 'salt_inventory', None)
    r['salt_inventory_rel_drift'] = float(np.abs(s_tot / s_tot[0] - 1).max())
    return r


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--dev7', type=Path, required=True)
    p.add_argument('--dev7b', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    plan = json.loads((a.dev7 / 'plan.json').read_text())
    dirs = [a.dev7] + ([a.dev7b] if a.dev7b else [])
    arms = {n: d / n for d in dirs for n in plan['arms'] if (d / n).is_dir()}
    ref = {n: Path(r) for n, r in plan['references'].items()}
    res = dict(plan=plan, regression={}, equivalence={}, salt_closed={}, health={}, reported={})
    for n in ('R6_A4', 'R7_C24', 'NI_v6', 'SA_v6'):
        if n in arms:
            res['regression'][n] = identical(arms[n], ref[n]) if ref[n].exists() else dict(identical=False,
                                                                                          missing_reference=str(ref[n]))
    lib = geometry_lib()
    for n in ('CS24', 'CS32', 'NT24'):
        if n not in arms:
            continue
        run = arms[n]
        m = np.loadtxt(run / 'mobile.dat', delimiter=',')
        y_int = y_ref(run)
        h = log_health(run)
        fin, smin, smax, cmin, closed, phi, phi_deep = True, [], [], [], [], [], []
        for path in frames(run):
            F = frame_fields(lib, run, path, m)
            fin = fin and F['finite']
            liq = (F['cl'] > .95) & (F['cs'] < .05)
            smin.append(float(F['S'][liq].min())); smax.append(float(F['S'][liq].max()))
            cmin.append(float(F['c'][liq].min()))
            cap = np.maximum(F['th'], 1e-10)
            closed.append(dict(t=F['t'], gv=float((cap * F['S'])[F['th'] <= 1e-9].sum() * F['dv'] / A.VG)))
            sel = F['th'] >= 0.5
            d = np.abs(F['S'] + F['c'] - 1.0)
            phi.append(dict(t=F['t'], max=float(d[sel].max()),
                            near_body=float(d[sel & (F['th'] < 1)].max()) if (sel & (F['th'] < 1)).any() else 0.0))
            deep = sel & ((y_int - F['yc'])[None, :, None] > 1.0)
            phi_deep.append(dict(t=F['t'], max=float(d[deep].max()) if deep.any() else 0.0))
        h.update(finite=fin, liquid_salt_min=min(smin), liquid_salt_max=max(smax), liquid_tracer_min=min(cmin))
        res['health'][n] = h
        if n == 'NT24':
            res['equivalence'][n] = dict(frames=phi, max=max(r['max'] for r in phi))
        else:
            res['salt_closed'][n] = dict(frames=closed, max_gv=max(abs(r['gv']) for r in closed))
            res['reported'].setdefault('phi_more_than_1d_below', {})[n] = max(r['max'] for r in phi_deep)
        # settling and transport, reported
        res['reported'][n] = transport(run)
    # references for the reported comparison: dev6 (old sealed salt) and build_v4
    for n, key in (('CS24', 'dev6_C24'), ('CS32', 'dev6_C32')):
        rr = ref.get(n)
        if rr is None or not rr.exists():
            continue
        res['reported'][key] = transport(rr)
    for key, n in (('A4_v4', 'CS24'), ('M32_v4', 'CS32')):
        rr = Path(plan['arms'][n]['source']) if n in plan['arms'] else None
        if rr is not None and (rr / 'ecco_profiles.csv').exists():
            ts, s_below = profile_column_below(rr, 'salt_inventory', 2.0)
            res['reported'][key] = dict(salt_change_below_2d_gv=float((s_below[-1] - s_below[0]) / A.VG))
    rep = res['reported']
    if all(k in rep for k in ('CS24', 'CS32', 'A4_v4', 'M32_v4')):
        rel = lambda x, y: abs(x - y) / abs(y) if y else float('inf')
        rep['salt_below_2d_24_32'] = dict(
            cut=rel(rep['CS32']['salt_change_below_2d_gv'], rep['CS24']['salt_change_below_2d_gv']),
            v4=rel(rep['M32_v4']['salt_change_below_2d_gv'], rep['A4_v4']['salt_change_below_2d_gv']))
    V = dict(R_bit_identical={n: r['identical'] for n, r in res['regression'].items()})
    if 'NT24' in res['equivalence']:
        e = res['equivalence']['NT24']['max']
        V['E_equivalence'] = dict(max_abs_S_plus_c_minus_1=e, passes=bool(e <= 1e-4))
    if res['salt_closed']:
        K = {n: r['max_gv'] for n, r in res['salt_closed'].items()}
        V['K_salt_closed'] = dict(max_gv=K, passes=bool(all(v <= 1e-4 for v in K.values())))
    V['H_health'] = {n: dict(finite=h['finite'], cg_max_iterations=h['cg_max_iterations'],
                             cg_failures=h['cg_failures'], proj_max_rel=h['proj_max_rel'],
                             scc_mask_lines=h['scc_mask_lines'], scc_merge_lines=h['scc_merge_lines'],
                             liquid_salt_min=h['liquid_salt_min'], liquid_salt_max=h['liquid_salt_max'],
                             liquid_tracer_min=h['liquid_tracer_min'],
                             passes=bool(h['finite'] and h['cg_failures'] == 0 and h['scc_merge_lines'] == 0 and
                                         (h['proj_max_rel'] is None or h['proj_max_rel'] <= 1e-10) and
                                         h['liquid_salt_min'] >= -1e-3 and h['liquid_salt_max'] <= 1 + 1e-3 and
                                         h['liquid_tracer_min'] >= -1e-3))
                     for n, h in res['health'].items()}
    res['verdict'] = V
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, default=float) + '\n')
    print(json.dumps(V, indent=1, default=float))


if __name__ == '__main__':
    main()
