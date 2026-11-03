#!/usr/bin/env python3
"""Read-only scoring of dev6 (October 28, 2026): the exact cut-cell meltwater tracer.

  python scripts/compare_dev6.py --dev6 <dev6 output dir> [--dev6b <second dir>] --out <file.json>

The full round runs as two jobs with separate directories (dev6a_<id>,
dev6b_<id>); pass both.

Criteria are those written to plan.json by make_dev6.py before the runs.
Cell fluid fractions theta are evaluated with the solver's own geometry: the
standalone src/Eulerian/SedimentCutCell.c is compiled into a shared library
(-DSCC_STANDALONE) and called through ctypes.  In build_v5b the tracer at an
output belongs to the predicted end of the last RK stage, which matches the
particle position in mobile.dat at the output to O(a dt^2), so theta is taken
at that position.  A smoke stage (plan "smoke") is shorter than the references:
mobile.dat is then compared as a prefix.  C24_v5b (build_v5b, C_L face weight)
is scored for passivity and health like the other arms but enters the verdicts
only as the reported comparison W_rim_weight against C24 (build_v5c).
"""
import argparse
import ctypes
import json
import re
import subprocess
import tempfile
from pathlib import Path

import h5py
import numpy as np

import analyze_p1b as A
from compare_dev4 import frames, identical

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[4] / 'src' / 'Eulerian'


def geometry_lib():
    tmp = Path(tempfile.mkdtemp(prefix='scc_'))
    so = tmp / 'libscc.so'
    subprocess.run(['gcc', '-O2', '-shared', '-fPIC', '-DSCC_STANDALONE', f'-I{SRC / "Include"}',
                    str(SRC / 'SedimentCutCell.c'), '-lm', '-o', str(so)], check=True)
    lib = ctypes.CDLL(str(so))
    lib.scc_box_sphere_volume.restype = ctypes.c_double
    lib.scc_box_sphere_volume.argtypes = [ctypes.c_double] * 7
    return lib


def theta_field(lib, f, X, R):
    """Cell fluid fractions of the physical cells (shape of Conc/2[:-1,:-1,:-1])."""
    xc, yc, zc = (f['grid/' + q][...].ravel()[:-1] for q in ('xc', 'yc', 'zc'))
    h = float(xc[1] - xc[0])
    th = np.ones((len(zc), len(yc), len(xc)))
    near = lambda a, c: np.flatnonzero(np.abs(a - c) < R + h)
    for k in near(zc, X[2]):
        for j in near(yc, X[1]):
            for i in near(xc, X[0]):
                rx, ry, rz = xc[i] - X[0], yc[j] - X[1], zc[k] - X[2]
                v = lib.scc_box_sphere_volume(rx - h / 2, rx + h / 2, ry - h / 2, ry + h / 2,
                                              rz - h / 2, rz + h / 2, R)
                th[k, j, i] = 1.0 - v / h ** 3
    return th


def identical_except(run, ref, skip=('Conc/2',)):
    """identical() with some datasets excluded (the passive tracer)."""
    out = dict(files=0, max_abs_diff=0.0, differing=[])
    for prefix in ('Data', 'Particle'):
        names = sorted({Path(p).name for p in frames(run, prefix)} & {Path(p).name for p in frames(ref, prefix)},
                       key=lambda n: int(re.findall(r'_(\d+)\.h5$', n)[0]))
        for n in names:
            with h5py.File(run / n) as fa, h5py.File(ref / n) as fb:
                keys = []
                fa.visit(lambda k: keys.append(k) if isinstance(fa[k], h5py.Dataset) else None)
                for k in keys:
                    if k in skip:
                        continue
                    x, y = fa[k][...], fb[k][...]
                    if x.shape != y.shape:
                        out['differing'].append(f'{n}:{k} shape'); continue
                    d = float(np.nanmax(np.abs(x.astype(float) - y.astype(float)))) if x.size and x.dtype.kind in 'fiu' \
                        else (0.0 if np.array_equal(x, y) else np.inf)
                    if d > 0:
                        out['differing'].append(f'{n}:{k} {d:.3e}')
                    out['max_abs_diff'] = max(out['max_abs_diff'], d)
            out['files'] += 1
    ma, mb = run / 'mobile.dat', ref / 'mobile.dat'
    if ma.exists() and mb.exists():
        la, lb = ma.read_text().splitlines(), mb.read_text().splitlines()
        out['mobile_rows'] = len(la)
        out['mobile_identical'] = len(la) > 0 and len(la) <= len(lb) and la == lb[:len(la)]
    else:
        out['mobile_identical'] = False
    out['identical'] = out['max_abs_diff'] == 0.0 and not out['differing'] and out['files'] > 0 and out['mobile_identical']
    out['differing'] = out['differing'][:20]
    return out


def content_series(run, depth=None):
    """Total tracer content (tracer_fluid_integral, theta c) and the support column."""
    t, y, s = A.profiles(run)
    sel = np.ones_like(y, bool) if depth is None else (A_y_int(run) - y > depth)
    return t, s['tracer_fluid_integral'][:, sel].sum(1), s['tracer_support_integral'].sum(1)


def A_y_int(run):
    d = {}
    for line in (run / 'parties.inp').read_text().splitlines():
        line = line.split('#')[0].strip()
        if '=' in line:
            k, v = line.split('=', 1); d[k.strip()] = v.strip()
    return float(d['ymin']) + float(d['vof_slab_x0']) * (float(d['ymax']) - float(d['ymin']))


def log_health(run, maxit=2500):
    text = (run / 'run.log').read_text(errors='replace')
    iters = [int(m) for m in re.findall(r'Concentration converged to \S+ after (\d+) iterations', text)]
    proj = [(int(a), float(b), float(c)) for a, b, c in
            re.findall(r'SCC_PROJ stage \d+ it (\d+) rel (\S+) smax (\S+)', text)]
    mask = [int(m) for m in re.findall(r'SCC_MASK (\d+) closed faces', text)]
    return dict(cg_max_iterations=max(iters) if iters else None,
                cg_failures=sum(i >= maxit for i in iters),
                proj_lines=len(proj), proj_max_it=max((a for a, _, _ in proj), default=None),
                proj_max_rel=max((b for _, b, _ in proj), default=None),
                proj_max_smax=max((c for _, _, c in proj), default=None),
                scc_mask_lines=len(mask), scc_mask_max=max(mask, default=0),
                scc_merge_lines=len(re.findall(r'SCC_MERGE', text)),
                nan_lines=len(re.findall(r'\bnan\b', text, re.I)))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--dev6', type=Path, required=True)
    p.add_argument('--dev6b', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    plan = json.loads((a.dev6 / 'plan.json').read_text())
    dirs = [a.dev6] + ([a.dev6b] if a.dev6b else [])
    arms = {n: d / n for d in dirs for n in plan['arms'] if (d / n).is_dir()}
    ref = {n: Path(r) for n, r in plan['references'].items()}
    res = dict(plan=plan, regression={}, passive={}, consistency={}, retention={}, transport={}, health={})
    for n in ('R0_v5_A4', 'NI_v5_off', 'SA_v5'):
        if n in arms:
            res['regression'][n] = identical(arms[n], ref[n])
    lib = geometry_lib()
    for n in ('C24', 'U24', 'C32', 'C24_v5b'):
        if n in arms:
            res['passive'][n] = identical_except(arms[n], ref[n])
            res['health'][n] = log_health(arms[n])
    if 'U24' in arms:
        run = arms['U24']
        m = np.loadtxt(run / 'mobile.dat', delimiter=',')
        rows = []
        for path in frames(run):
            with h5py.File(path) as f:
                t = float(f['time'][0]); c = f['Conc/2'][:-1, :-1, :-1]
                k1 = int(np.argmin(np.abs(m[:, 0] - t)))
                X1 = m[k1, 2:5]
                R = 0.5
                th = theta_field(lib, f, X1, R)
                sel = th >= 0.5
                rows.append(dict(t=t, max_dev=float(np.abs(c[sel] - 1).max()),
                                 near_body_max_dev=float(np.abs(c[sel & (th < 1)] - 1).max()) if (sel & (th < 1)).any() else 0.0))
        tt, tot, _ = content_series(run)
        res['consistency']['U24'] = dict(frames=rows, max_dev=max(r['max_dev'] for r in rows),
                                         content_rel_drift=float(np.abs(tot / tot[0] - 1).max()),
                                         passes=bool(max(r['max_dev'] for r in rows) <= 1e-2 and
                                                     np.abs(tot / tot[0] - 1).max() <= 1e-6))
    for n in ('C24', 'U24', 'C32', 'C24_v5b'):
        # finiteness and liquid minimum for every key-on arm (NaN counts as failure)
        if n not in arms:
            continue
        fin, mins = True, []
        for path in frames(arms[n]):
            with h5py.File(path) as f:
                cl, cs, tr = (f[q][:-1, :-1, :-1] for q in ('VOF/C_L', 'VOF/C_S', 'Conc/2'))
                fin = fin and bool(np.isfinite(tr).all())
                v = tr[(cl > .95) & (cs < .05)]
                mins.append(float(v.min()) if np.isfinite(v).all() else -np.inf)
        res['health'][n]['finite'] = fin
        res['health'][n]['liquid_tracer_min'] = float(np.min(mins))
    for n in ('C24', 'C32', 'C24_v5b'):
        if n not in arms:
            continue
        run = arms[n]
        t, tot, sup = content_series(run)
        tb, below, _ = content_series(run, depth=2.0)
        res['retention'][n] = dict(t_end=float(t[-1]), support_content_gv=float(sup[-1] / A.VG),
                                   support_content_max_gv=float(np.abs(sup).max() / A.VG),
                                   total_content_rel_drift=float(np.abs(tot / tot[0] - 1).max()))
        res['transport'][n] = dict(excess_below_2d_gv=float((below[-1] - below[0]) / A.VG))
        # closed-cell content and near-grain fluid content at every output
        closed, shell = [], []
        m = np.loadtxt(run / 'mobile.dat', delimiter=',')
        for path in frames(run):
            with h5py.File(path) as f:
                t_out = float(f['time'][0])
                tr = f['Conc/2'][:-1, :-1, :-1]
                X1 = m[int(np.argmin(np.abs(m[:, 0] - t_out))), 2:5]
                th = theta_field(lib, f, X1, 0.5)
                xc, yc, zc = (f['grid/' + q][...].ravel()[:-1] for q in ('xc', 'yc', 'zc'))
                dv = float(xc[1] - xc[0]) ** 3
                cap = np.maximum(th, 1e-10)
                closed.append(dict(t=t_out, gv=float((cap * tr)[th <= 1e-9].sum() * dv / A.VG)))
                Z, Y, Xg = np.meshgrid(zc - X1[2], yc - X1[1], xc - X1[0], indexing='ij')
                near = np.sqrt(Xg ** 2 + Y ** 2 + Z ** 2) <= 0.5 + 0.1
                shell.append(dict(t=t_out, gv=float((th * tr)[near].sum() * dv / A.VG)))
        res['retention'][n]['closed_content'] = closed
        gv = np.array([r['gv'] for r in closed])
        res['retention'][n]['closed_content_max_gv'] = float(np.abs(gv).max()) if np.isfinite(gv).all() else np.inf
        res['retention'][n]['near_grain_fluid'] = shell
    # build_v4 references for the transport comparison (fluid-only columns)
    for n, r in (('A4_24_v4', ref.get('C24')), ('M32_A4_v4', ref.get('C32'))):
        if r is not None and r.exists():
            tb, below, _ = content_series(r, depth=2.0)
            t, _, sup = content_series(r)
            res['transport'][n] = dict(excess_below_2d_gv=float((below[-1] - below[0]) / A.VG))
            res['retention'][n] = dict(support_content_gv=float(sup[-1] / A.VG))
    V = {}
    V['R_bit_identical'] = {n: r['identical'] for n, r in res['regression'].items()}
    V['P_passive'] = {n: r['identical'] for n, r in res['passive'].items()}
    if 'U24' in res['consistency']:
        V['U_consistency'] = res['consistency']['U24']['passes']
    K = {n: res['retention'][n]['closed_content_max_gv'] for n in ('C24', 'C32') if n in res['retention']}
    if K:
        V['K_retention'] = dict(closed_content_max_gv=K, passes=bool(all(v <= 1e-4 for v in K.values())),
                                near_grain_fluid_end_gv={n: res['retention'][n]['near_grain_fluid'][-1]['gv']
                                                         for n in K})
    T = res['transport']
    if all(k in T for k in ('C24', 'C32', 'A4_24_v4', 'M32_A4_v4')):
        cut = abs(T['C32']['excess_below_2d_gv'] - T['C24']['excess_below_2d_gv']) / abs(T['C24']['excess_below_2d_gv'])
        old = abs(T['M32_A4_v4']['excess_below_2d_gv'] - T['A4_24_v4']['excess_below_2d_gv']) / abs(T['A4_24_v4']['excess_below_2d_gv'])
        V['T_transport'] = dict(cut_rel_diff=cut, v4_rel_diff=old, passes=bool(cut < old))
    if 'C24' in res['retention'] and 'C24_v5b' in res['retention']:
        ra, rb = res['retention']['C24'], res['retention']['C24_v5b']
        ta, tb = res['transport']['C24'], res['transport']['C24_v5b']
        V['W_rim_weight'] = dict(
            near_grain_fluid_gv={'C24': [r['gv'] for r in ra['near_grain_fluid']],
                                 'C24_v5b': [r['gv'] for r in rb['near_grain_fluid']]},
            excess_below_2d_gv={'C24': ta['excess_below_2d_gv'], 'C24_v5b': tb['excess_below_2d_gv']},
            excess_rel_diff=abs(ta['excess_below_2d_gv'] - tb['excess_below_2d_gv']) / abs(tb['excess_below_2d_gv']))
    V['H_health'] = {n: dict(liquid_tracer_min=h.get('liquid_tracer_min'), finite=h.get('finite'),
                             cg_max_iterations=h['cg_max_iterations'], cg_failures=h['cg_failures'],
                             proj_max_it=h['proj_max_it'], proj_max_rel=h['proj_max_rel'],
                             scc_mask_lines=h['scc_mask_lines'], scc_merge_lines=h['scc_merge_lines'],
                             passes=bool(h['cg_failures'] == 0 and h['scc_merge_lines'] == 0 and
                                         (h['proj_max_rel'] is None or h['proj_max_rel'] <= 1e-10) and
                                         h.get('finite', True) is not False and
                                         (h.get('liquid_tracer_min') is None or h['liquid_tracer_min'] >= -1e-3)))
                     for n, h in res['health'].items() if n != 'C24_v5b'}
    res['verdict'] = V
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, default=float) + '\n')
    print(json.dumps(V, indent=1, default=float))


if __name__ == '__main__':
    main()
