#!/usr/bin/env python3
"""Health checks D9 for one JFM run directory (sub-step 0a).

    python jfm_health.py <run dir> [--closed last|all|none] [--jobid N] [--json out.json]

Reads ecco_profiles.csv, mobile.dat, dthistory.dat, run.log and parties.inp;
with --closed it also reads the tracer (Conc/2) of Data_*.h5 and evaluates the
exact cut-cell fractions with SedimentCutCell.c compiled from the frozen
build's source tarball (as P1b compare_dev6.py did).

Thresholds (FAIL / WARN).  They are physical tolerances; the cut-pair values
measured on 2026-12-06 are given for scale (cut24):
  H1 run reached time_max (else INCOMPLETE; a running job is not a failure)
  H2 finite profiles where liquid_volume > 0, finite integrals, finite mobile.dat
  H3 liquid tracer: min mean_tracer >= -1e-6 (FAIL)            cut24 -5.1e-8
  H4 salt inventory drift: |S/S0 - 1| <= 1e-5 WARN, 1e-3 FAIL   cut24  2.2e-7
  H5 meltwater budget: |d(tracer_fluid)/d(ice loss) - 1| <= 1e-3 once the
     ice loss exceeds 1e-3 d^3 (FAIL)                           cut24  1.4e-5
  H6 timestep: after t* = 0.5, dt >= 0.1 max_dt (WARN)
  H7 grain: finite, falls, no lateral drift > 0.5 d (WARN)
  H8 rigid ice: max |mean_v| in rows > 0.5 d above the interface
     <= 1% of max |v_grain| (FAIL)                              cut24  1.1e-5
  H9 cut-cell projection: max rel <= 1e-9 (FAIL)                cut24  1.0e-10
  H10 closed-cell tracer content <= 1e-9 grain volumes (FAIL)   cut pair <= 2.5e-11
  H11 SU used (sacct; reported)
"""
import argparse
import ctypes
import json
import math
import re
import subprocess
import tarfile
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

BUILD = Path('/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/builds/build_jfm_v6')
VG = math.pi / 6


def deck(run):
    out = {}
    for l in (run / 'parties.inp').read_text().splitlines():
        if '=' in l and not l.startswith('#'):
            k, v = [x.strip() for x in l.split('=', 1)]
            out[k] = v
    return out


def geometry_lib():
    tmp = Path(tempfile.mkdtemp(prefix='jfm_scc_'))
    with tarfile.open(BUILD / 'src_build_v6.tar.gz') as t:
        t.extractall(tmp, filter='data')
    src = tmp / 'src' / 'Eulerian'
    so = tmp / 'libscc.so'
    subprocess.run(['gcc', '-O2', '-shared', '-fPIC', '-DSCC_STANDALONE', f'-I{src / "Include"}',
                    str(src / 'SedimentCutCell.c'), '-lm', '-o', str(so)], check=True)
    lib = ctypes.CDLL(str(so))
    lib.scc_box_sphere_volume.restype = ctypes.c_double
    lib.scc_box_sphere_volume.argtypes = [ctypes.c_double] * 7
    return lib


def closed_content(lib, path, mob, R=0.5):
    import h5py
    with h5py.File(path) as f:
        t_out = float(f['time'][0])
        tr = f['Conc/2'][:-1, :-1, :-1]
        xc, yc, zc = (f['grid/' + q][...].ravel()[:-1] for q in ('xc', 'yc', 'zc'))
    X = mob[int(np.argmin(np.abs(mob[:, 0] - t_out))), 2:5]
    h = float(xc[1] - xc[0])
    th = np.ones_like(tr)
    near = lambda a, c: np.flatnonzero(np.abs(a - c) < R + h)
    for k in near(zc, X[2]):
        for j in near(yc, X[1]):
            for i in near(xc, X[0]):
                rx, ry, rz = xc[i] - X[0], yc[j] - X[1], zc[k] - X[2]
                v = lib.scc_box_sphere_volume(rx - h / 2, rx + h / 2, ry - h / 2, ry + h / 2,
                                              rz - h / 2, rz + h / 2, R)
                th[k, j, i] = 1.0 - v / h ** 3
    cap = np.maximum(th, 1e-10)
    return t_out, float((cap * tr)[th <= 1e-9].sum() * h ** 3 / VG)


def check(run, closed='last', jobid=None):
    run = Path(run)
    D = deck(run)
    t_max, max_dt = float(D['time_max']), float(D['max_dt'])
    y_int = float(D['vof_slab_x0']) * float(D['ymax'])
    res, verdict = {}, {}

    def put(name, status, **kw):
        res[name] = dict(status=status, **kw)

    d = pd.read_csv(run / 'ecco_profiles.csv')
    tot = d.groupby('time')[['salt_inventory', 'tracer_fluid_integral', 'ice_volume']].sum()
    t_last = float(tot.index[-1])
    put('H1_complete', 'PASS' if t_last >= t_max - 0.06 else 'INCOMPLETE', t_last=t_last, time_max=t_max)

    liquid = d.liquid_volume > 0
    means = [c for c in d.columns if c.startswith(('mean_', 'flux_'))]
    integ = [c for c in d.columns if c not in means]
    fin = bool(np.isfinite(d.loc[liquid, means]).all().all() and np.isfinite(d[integ]).all().all())
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        mob = np.loadtxt(run / 'mobile.dat', delimiter=',', ndmin=2)
    has_grain = mob.size > 0 and mob.shape[1] >= 8
    fin_m = bool(np.isfinite(mob).all()) if has_grain else True
    put('H2_finite', 'PASS' if fin and fin_m else 'FAIL', profiles=fin, mobile=fin_m)

    mt = float(d.loc[liquid, 'mean_tracer'].min())
    put('H3_liquid_tracer', 'PASS' if mt >= -1e-6 else 'FAIL', min_mean_tracer=mt)

    s = tot.salt_inventory
    drift = float(np.abs(s / s.iloc[0] - 1).max())
    put('H4_salt_drift', 'FAIL' if drift > 1e-3 else 'WARN' if drift > 1e-5 else 'PASS', max_rel_drift=drift)

    loss = -(tot.ice_volume - tot.ice_volume.iloc[0])
    gain = tot.tracer_fluid_integral - tot.tracer_fluid_integral.iloc[0]
    sig = loss > 1e-3
    if sig.any():
        err = float(np.abs(gain[sig] / loss[sig] - 1).max())
        put('H5_meltwater_budget', 'PASS' if err <= 1e-3 else 'FAIL', max_rel_error=err,
            ice_loss_end_d3=float(loss.iloc[-1]), tracer_gain_end_d3=float(gain.iloc[-1]))
    else:
        put('H5_meltwater_budget', 'PASS', note='ice loss below 1e-3 d^3: not scored',
            ice_loss_end_d3=float(loss.iloc[-1]), tracer_gain_end_d3=float(gain.iloc[-1]))

    dth = np.loadtxt(run / 'dthistory.dat', ndmin=2)
    late = dth[dth[:, 0] > 0.5, 1]
    dtmin = float(late.min()) if late.size else float('nan')
    put('H6_timestep', 'WARN' if late.size and dtmin < 0.1 * max_dt else 'PASS',
        dt_min_after_0p5=dtmin, max_dt=max_dt, steps=int(len(dth)))

    vmax = None
    if has_grain:
        y0, y1 = mob[0, 3], mob[-1, 3]
        lat = float(np.hypot(mob[-1, 2] - mob[0, 2], mob[-1, 4] - mob[0, 4]))
        vmax = float(np.abs(mob[:, 6]).max())
        ok = fin_m and y1 <= y0 and lat <= 0.5
        put('H7_grain', 'PASS' if ok else 'WARN', y_start=float(y0), y_end=float(y1),
            depth_end_d=float(y_int - y1), v_end=float(mob[-1, 6]), lateral_drift_d=lat)
    else:
        put('H7_grain', 'PASS', note='no grain (control)')

    ice = d[d.y > y_int + 0.5]
    vice = float(np.nanmax(np.abs(ice.mean_v))) if len(ice) else 0.0
    if vmax:
        put('H8_rigid_ice', 'PASS' if vice <= 0.01 * vmax else 'FAIL', max_ice_row_v=vice, ratio=vice / vmax)
    else:
        put('H8_rigid_ice', 'PASS', max_ice_row_v=vice, note='no grain: absolute value reported')

    log = (run / 'run.log').read_text(errors='replace') if (run / 'run.log').exists() else ''
    proj = [(int(i), float(r)) for i, r in re.findall(r'SCC_PROJ stage \d+ it (\d+) rel (\S+)', log)]
    if proj:
        mr = max(r for _, r in proj)
        put('H9_cutcell_projection', 'PASS' if mr <= 1e-9 else 'FAIL', max_rel=mr,
            max_iterations=max(i for i, _ in proj), lines=len(proj))
    else:
        put('H9_cutcell_projection', 'PASS', note='no SCC_PROJ lines (no grain or cut cells off)')

    frames = sorted(run.glob('Data_*.h5'), key=lambda p: int(re.findall(r'_(\d+)\.h5$', p.name)[0]))
    if closed != 'none' and has_grain and frames:
        lib = geometry_lib()
        sel = frames if closed == 'all' else frames[-1:]
        vals = [closed_content(lib, p, mob) for p in sel]
        worst = max(abs(v) for _, v in vals)
        put('H10_closed_content', 'PASS' if worst <= 1e-9 else 'FAIL', max_abs_gv=worst,
            outputs=[dict(t=t, gv=v) for t, v in vals])
    else:
        put('H10_closed_content', 'SKIPPED', note=f'closed={closed}, frames={len(frames)}')

    jid = jobid or (re.findall(r'_(\d+)$', run.name) or [None])[0]
    if jid:
        q = subprocess.run(['sacct', '-j', str(jid), '-X', '-n', '-P', '--format=State,Elapsed,NNodes,NCPUS,Partition'],
                           capture_output=True, text=True).stdout.strip().splitlines()
        if q:
            state, el, nn, nc, part = q[0].split('|')
            dd, _, hms = el.rpartition('-')
            h, m, s = (int(x) for x in hms.split(':'))
            hours = (int(dd) if dd else 0) * 24 + h + m / 60 + s / 3600
            cores = int(nn) * 128 if part in ('wholenode', 'wide') else int(nc)
            put('H11_su', 'INFO', state=state, elapsed_h=hours, su_used=round(hours * cores, 1), partition=part)
    order = {'FAIL': 3, 'WARN': 2, 'INCOMPLETE': 1}
    worst = max((order.get(v['status'], 0) for v in res.values()), default=0)
    verdict = {3: 'FAIL', 2: 'WARN', 1: 'INCOMPLETE', 0: 'PASS'}[worst]
    return dict(run=str(run), verdict=verdict, checks=res)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('run')
    p.add_argument('--closed', default='last', choices=['last', 'all', 'none'])
    p.add_argument('--jobid', default=None)
    p.add_argument('--json', default=None)
    a = p.parse_args()
    out = check(a.run, a.closed, a.jobid)
    print(f"{out['verdict']}  {out['run']}")
    for k, v in out['checks'].items():
        extra = {kk: (f'{vv:.3g}' if isinstance(vv, float) else vv) for kk, vv in v.items()
                 if kk not in ('status', 'outputs')}
        print(f'  {v["status"]:10s} {k}: {extra}')
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=2) + '\n')
