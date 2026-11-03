#!/usr/bin/env python3
"""Read-only scoring of the dev4 repair tests against plan.json (October 25, 2026).

  python scripts/compare_dev4.py --runs <dev4a dir> <dev4b dir> --out <new dir>

Bit identity compares every dataset of every saved Data/Particle file. Salt
inventories use the capacity each arm's solver conserves: C_L + C_S for build_v3
and keys-off arms, 1 inside the support when yang_support_capacity = 1.
Physical-cell slabs exclude the duplicated high planes.
"""
import argparse
import glob
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / 'StageB2_closure' / 'B2_closure'))
from analyze_profiles import analyze as budgets  # noqa: E402

CUT = 0.05
VG = np.pi / 6
DELTA = 1e-6


def deck(path):
    d = {}
    for line in path.read_text().splitlines():
        line = line.split('#')[0].strip()
        if '=' in line:
            k, v = line.split('=', 1)
            d[k.strip()] = v.strip()
    return d


def frames(run, prefix='Data'):
    files = glob.glob(str(run / f'{prefix}_*.h5'))
    return sorted(files, key=lambda p: int(re.findall(r'_(\d+)\.h5$', p)[0]))


def identical(run, ref):
    """Max |difference| over every dataset of every common Data/Particle file."""
    out = dict(files=0, max_abs_diff=0.0, differing=[])
    for prefix in ('Data', 'Particle'):
        a, b = frames(run, prefix), frames(ref, prefix)
        names = sorted(set(Path(p).name for p in a) & set(Path(p).name for p in b),
                       key=lambda n: int(re.findall(r'_(\d+)\.h5$', n)[0]))
        out[f'{prefix}_common'] = len(names)
        out[f'{prefix}_only_run'] = len(a) - len(names)
        for n in names:
            with h5py.File(run / n) as fa, h5py.File(ref / n) as fb:
                keys = []
                fa.visit(lambda k: keys.append(k) if isinstance(fa[k], h5py.Dataset) else None)
                for k in keys:
                    if k not in fb:
                        out['differing'].append(f'{n}:{k} missing')
                        continue
                    x, y = fa[k][...], fb[k][...]
                    if x.shape != y.shape:
                        out['differing'].append(f'{n}:{k} shape')
                        continue
                    if x.dtype.kind in 'fiu':
                        dmax = float(np.nanmax(np.abs(x.astype(float) - y.astype(float)))) if x.size else 0.0
                        if not (np.array_equal(np.isnan(x), np.isnan(y))):
                            dmax = np.inf
                    else:
                        dmax = 0.0 if np.array_equal(x, y) else np.inf
                    if dmax > 0:
                        out['differing'].append(f'{n}:{k} {dmax:.3e}')
                    out['max_abs_diff'] = max(out['max_abs_diff'], dmax)
            out['files'] += 1
    ma, mb = run / 'mobile.dat', ref / 'mobile.dat'
    if ma.exists() and mb.exists():
        out['mobile_identical'] = ma.read_bytes() == mb.read_bytes()
    out['identical'] = out['max_abs_diff'] == 0.0 and not out['differing'] and out['files'] > 0
    out['differing'] = out['differing'][:20]
    return out


def field_audit(path, support_one, y_int, cells_per_d):
    with h5py.File(path) as f:
        t = float(f['time'][0])
        cl = f['VOF/C_L'][:-1, :-1, :-1]
        cs = f['VOF/C_S'][:-1, :-1, :-1]
        S = f['Conc/1'][:-1, :-1, :-1]
        tr = f['Conc/2'][:-1, :-1, :-1]
        u, v, w = (f[q][:-1, :-1, :-1] for q in ('u', 'v', 'w'))
        xc, yc = (f['grid/' + q][...].ravel()[:-1] for q in ('xc', 'yc'))
    dv = float((xc[1] - xc[0]) ** 3)
    support = cs >= CUT
    cap = np.clip(cl + cs, 0, 1)
    if support_one:
        cap = np.where(support, 1.0, cap)
    ice = np.where(support, 0.0, np.clip(1 - cl - cs, 0, 1))
    liquid = (~support) & (cl > .95)
    bulk = (np.clip(1 - cs - cl, 0, 1) > .95) & (cs < .001)
    speed = np.sqrt(u * u + v * v + w * w)
    row = dict(t=t, Q=float(((cap + DELTA) * S).sum() * dv),
               Q_support=float(((cap + DELTA) * S)[support].sum() * dv),
               S_liquid_max=float(S[liquid].max()), S_liquid_min=float(S[liquid].min()),
               tracer_support_grain_volumes=float(tr[support].sum() * dv / VG),
               tracer_liquid_min=float(tr[liquid].min()),
               speed_max=float(speed.max()),
               bulk_ice_speed_max=float(speed[bulk].max()) if bulk.any() else 0.0,
               ice_below_half_d=float(ice[:, yc < y_int - .5, :].sum() * dv),
               ice_total=float(ice.sum() * dv),
               finite=bool(all(np.isfinite(a).all() for a in (cl, cs, S, tr, u, v, w))))
    row['ice_speed_ratio'] = row['bulk_ice_speed_max'] / row['speed_max'] if row['speed_max'] else 0.0
    # central-slice 50%-ice contour (sub-cell), sediment excluded
    k = cl.shape[0] // 2
    sl = ice[k]
    heights = []
    for i in range(sl.shape[1]):
        col = sl[:, i]
        cross = np.flatnonzero((col[:-1] < .5) & (col[1:] >= .5) & (yc[:-1] > y_int - 1) & (yc[:-1] < y_int + 1))
        if len(cross):
            j = cross[-1]
            heights.append(yc[j] + (.5 - col[j]) / (col[j + 1] - col[j]) * (yc[j + 1] - yc[j]))
    if heights:
        row['contour_min_y'] = float(min(heights))
        row['protrusion_cells'] = float((y_int - min(heights)) * cells_per_d)
    return row


def salt_audit_lines(run):
    rows = []
    for line in (run / 'run.log').read_text(errors='replace').splitlines():
        line = line.strip()   # the solver prints the per-step lines with a leading space
        if line.startswith('SALT_AUDIT ntime='):
            rows.append({k: float(v) for k, v in re.findall(r'(\w+)=([-+0-9.eE]+)', line)})
        elif line.startswith('SALT_AUDIT start'):
            rows.append({'start': 1.0, **{k: float(v) for k, v in re.findall(r'(\w+)=([-+0-9.eE]+)', line)}})
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--runs', type=Path, nargs='+', required=True)
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    plan = json.loads((args.runs[0] / 'plan.json').read_text())
    arm_dir = {}
    for r in args.runs:
        for name in plan['arms']:
            if (r / name).is_dir():
                arm_dir[name] = r / name
    res = dict(plan=plan, arms={}, regression={}, verdict={})
    status = {}
    for r in args.runs:
        if (r / 'status.txt').exists():
            for line in (r / 'status.txt').read_text().splitlines():
                if ' ' in line and not line.startswith('all'):
                    n, s = line.split(' ', 1)
                    status[n] = s
    res['status'] = status
    # regression
    for name, ref in plan['references'].items():
        if name not in arm_dir:
            continue
        ref_dir = arm_dir.get(ref, Path(ref))
        res['regression'][name] = identical(arm_dir[name], ref_dir)
        res['regression'][name]['reference'] = str(ref_dir)
    # physics arms (mini box)
    for name, a in plan['arms'].items():
        if name not in arm_dir or not name.startswith('A'):
            continue
        run = arm_dir[name]
        d = deck(run / 'parties.inp')
        y_int = float(d['ymin']) + float(d['vof_slab_x0']) * (float(d['ymax']) - float(d['ymin']))
        cpd = float(d['NXM']) / (float(d['xmax']) - float(d['xmin']))
        support_one = int(d.get('yang_support_capacity', '0')) == 1
        rows = [field_audit(Path(f), support_one, y_int, cpd) for f in frames(run)]
        q0 = rows[0]['Q']
        entry = dict(frames=rows, support_one=support_one,
                     startup_rel=abs(rows[1]['Q'] - q0) / q0 if len(rows) > 1 else None,
                     drift_max_rel=max(abs(r['Q'] - q0) / q0 for r in rows),
                     S_liquid_max=max(r['S_liquid_max'] for r in rows),
                     tracer_support_max=max(abs(r['tracer_support_grain_volumes']) for r in rows),
                     ice_ratio_max=max(r['ice_speed_ratio'] for r in rows),
                     ice_ratio_early_max=max(r['ice_speed_ratio'] for r in rows if r['t'] <= .7 + 1e-9),
                     protrusion_cells_max=max(r.get('protrusion_cells', 0.0) for r in rows),
                     wake_ice_max=max(r['ice_below_half_d'] for r in rows),
                     finite=all(r['finite'] for r in rows))
        m = np.loadtxt(run / 'mobile.dat', delimiter=',')
        entry['grain'] = dict(t=m[:, 0].tolist()[::20], depth=(y_int - m[:, 3]).tolist()[::20],
                              w=(-m[:, 6]).tolist()[::20], final_depth=float(y_int - m[-1, 3]),
                              final_t=float(m[-1, 0]))
        entry['salt_audit'] = salt_audit_lines(run)
        try:
            entry['budgets'] = budgets(run)[0]
        except Exception as e:  # report, do not hide
            entry['budgets'] = dict(error=repr(e))
        res['arms'][name] = entry
    # settling vs A0 at matched depth >= 1 d
    if 'A0_v3' in arm_dir:
        def track(run, y_int):
            m = np.loadtxt(run / 'mobile.dat', delimiter=',')
            return y_int - m[:, 3], -m[:, 6]
        d0 = deck(arm_dir['A0_v3'] / 'parties.inp')
        y_int = float(d0['ymin']) + float(d0['vof_slab_x0']) * (float(d0['ymax']) - float(d0['ymin']))
        z0, w0 = track(arm_dir['A0_v3'], y_int)
        for name in res['arms']:
            z, w = track(arm_dir[name], y_int)
            hi = min(z.max(), z0.max())
            zq = np.linspace(1.0, hi, 400)
            dw = np.abs(np.interp(zq, z, w) - np.interp(zq, z0, w0))
            res['arms'][name]['settling_vs_A0_max_rel'] = float(dw.max() / np.abs(w0).max())
    # verdicts
    V = res['verdict']
    V['R_bit_identical'] = {n: r['identical'] for n, r in res['regression'].items()}
    for name, e in res['arms'].items():
        if name in ('A0_v3', 'A1_v4_off', 'A5_auditonly'):
            continue
        v = dict(E1=e['startup_rel'] is not None and e['startup_rel'] <= 1e-7,
                 E2=e['drift_max_rel'] <= 1e-6,
                 E3=e['S_liquid_max'] <= 1 + 1e-6,
                 E4=e['tracer_support_max'] <= 1e-3,
                 E7=e.get('settling_vs_A0_max_rel', np.inf) <= .01,
                 finite=e['finite'])
        if name.startswith(('A3', 'A4')):
            v['E6'] = e['protrusion_cells_max'] <= .1
            v['E9'] = e['wake_ice_max'] <= 1e-5
        if name.startswith('A4'):
            v['E5'] = e['ice_ratio_max'] <= .01
        V[name] = v
    (args.out / 'dev4_summary.json').write_text(json.dumps(res, indent=2, default=float) + '\n')
    brief = {n: {k: e[k] for k in ('startup_rel', 'drift_max_rel', 'S_liquid_max', 'tracer_support_max',
                                    'ice_ratio_early_max', 'ice_ratio_max', 'protrusion_cells_max',
                                    'wake_ice_max', 'settling_vs_A0_max_rel') if k in e}
             for n, e in res['arms'].items()}
    print(json.dumps(dict(status=status, regression={n: (r['identical'], r['max_abs_diff'], r['files'])
                                                     for n, r in res['regression'].items()},
                          arms=brief, verdict=V), indent=1, default=float))


if __name__ == '__main__':
    main()
