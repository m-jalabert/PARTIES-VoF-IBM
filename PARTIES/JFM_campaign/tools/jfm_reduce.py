#!/usr/bin/env python3
"""Reduce a finished PARTIES run to the JFM reduced product (plan §6.5; sub-step 0b).

    python jfm_reduce.py RUN_DIR OUT_DIR [--workers 8] [--outputs 0,41,83] [--resume-copy]
    python jfm_reduce.py --verify RUN_DIR OUT_DIR      # C2 + C3, then writes REDUCED_OK
    python jfm_reduce.py --strip RUN_DIR OUT_DIR       # strip control: byte copy + ice map

RUN_DIR is only ever read. OUT_DIR must not exist (a run is reduced again into
a new folder). Lengths are in grain diameters d, times in d/U (the solver units).

Field meaning (frozen build_jfm_v6): Conc/0 = T, Conc/1 = S, Conc/2 = c
(meltwater tracer), VOF/C_S = grain solid fraction, VOF/C_L = liquid,
vfc = cut-cell fluid fraction. The ice fraction is the solver's own profile
definition (post_processing.c, ECCO_PROFILES):
    ice = max(0, 1 - C_S - C_L) where C_S < 0.05, else 0.
Arrays are [z, y, x] with one trailing ghost layer, dropped here. x and z are
periodic; y points up, the ice is at the top.

Products (float32 unless stated; extracted values are float32(raw) exactly):
  provenance/      every non-field file of the run (decks, case.json, logs, ...)
  timeseries/      byte copies of ecco_profiles.csv, mobile.dat, dthistory.dat, ...
  ice_thickness.h5 h_I(t, z, x) = sum_y ice dy, float64, every output
  near_ice_plane.h5 T S c v on the two cell rows bracketing y_int0 - 0.25 d
  midplanes.h5     x = x_p and z = z_p cell planes, 10 fields, every output
  grain_crop.h5    4 x 10 x 4 d box (3 d below to 7 d above the grain), 9 fields,
                   every even output (every 0.2); outside the domain = NaN
  snapshots/       full box at t = 0 and at the outputs nearest depths 4, 8, 16 d
  MANIFEST.json    sha256 + size of every product file; raw sources + their sha256
  REDUCED_OK       written by --verify only
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import h5py
import numpy as np

CUTOFF = 0.05                      # DIFFUSE_SOLID_MASS_CUTOFF, VOF_DIFFUSE.h
NAMES = {'T': 'Conc/0', 'S': 'Conc/1', 'c': 'Conc/2', 'u': 'u', 'v': 'v', 'w': 'w',
         'p': 'p', 'C_S': 'VOF/C_S', 'C_L': 'VOF/C_L', 'vfc': 'vfc'}
PLANE_F = ['T', 'S', 'c', 'u', 'v', 'w', 'p', 'C_S', 'C_L', 'vfc']
CROP_F = ['T', 'S', 'c', 'u', 'v', 'w', 'C_S', 'C_L', 'vfc']
SNAP_F = ['T', 'S', 'c', 'u', 'v', 'w', 'C_S', 'C_L']
NEAR_F = ['T', 'S', 'c', 'v']
NEAR_BELOW = 0.25                  # d below the initial interface
CROP_BOX = (4.0, 3.0, 7.0, 4.0)    # x width, below, above, z width (d)
SNAP_DEPTHS = (4.0, 8.0, 16.0)
TS_FILES = ['ecco_profiles.csv', 'mobile.dat', 'dthistory.dat', 'timesteps.dat', 'dpdx_history.dat']
FIELD_RE = re.compile(r'^(Data|Particle|Resume)_\d+\.h5$')
H5 = dict(compression='gzip', compression_opts=1, shuffle=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def outputs(run):
    return sorted(int(p.stem.split('_')[1]) for p in run.glob('Data_*.h5'))


def grid(run):
    with h5py.File(run / 'Data_0.h5', 'r') as f:
        g = {k: f['grid/' + k][:-1] for k in ('xc', 'xu', 'yc', 'yv', 'zc', 'zw')}
    g['dx'] = float(np.diff(g['xu'])[0]); g['dy'] = float(np.diff(g['yv'])[0]); g['dz'] = float(np.diff(g['zw'])[0])
    for a, d in (('xu', 'dx'), ('yv', 'dy'), ('zw', 'dz')):
        assert np.allclose(np.diff(g[a]), g[d], rtol=1e-10), 'uniform grid assumed'
    g['ymax'] = float(g['yv'][-1] + g['dy'])
    return g


def ice(cs, cl):
    return np.where(cs < CUTOFF, np.maximum(0.0, 1.0 - cs - cl), 0.0)


def read(f, name):
    return f[NAMES[name]][:-1, :-1, :-1]


def grain_pos(run, n):
    with h5py.File(run / f'Particle_{n}.h5', 'r') as f:
        return f['mobile/X'][0].astype(float), float(f['time'][0])


def plan_geometry(run, g, outs):
    """Grain positions per output, interface, plane rows and snapshot outputs."""
    with h5py.File(run / 'Data_0.h5', 'r') as f:
        h0 = (ice(read(f, 'C_S'), read(f, 'C_L')).sum(axis=1) * g['dy']).mean()
    yint0 = g['ymax'] - h0
    ytarget = yint0 - NEAR_BELOW
    j_hi = int(np.searchsorted(g['yc'], ytarget))
    rows = [j_hi - 1, j_hi] if not np.isclose(g['yc'][j_hi], ytarget) else [j_hi]
    pos = {n: grain_pos(run, n) for n in outs}
    depth = {n: yint0 - pos[n][0][1] for n in outs}
    snaps = {'t0': outs[0]}
    for D in SNAP_DEPTHS:
        reached = [n for n in outs if depth[n] >= D - 0.5]
        if reached:
            snaps[f'D{int(D):02d}'] = min(outs, key=lambda n: abs(depth[n] - D))
    return dict(yint0=float(yint0), h0=float(h0), near_rows=rows, pos=pos, depth=depth, snaps=snaps)


def crop_index(g, xp):
    """Integer index windows (wrapped in x, z; clipped in y) of the grain-following box."""
    nx, ny, nz = len(g['xc']), len(g['yc']), len(g['zc'])
    wx, below, above, wz = CROP_BOX
    mx, mz = int(round(wx / g['dx'])), int(round(wz / g['dz']))
    my0, my1 = int(round(below / g['dy'])), int(round(above / g['dy']))
    ic, jc, kc = (int(np.floor(xp[0] / g['dx'])), int(np.floor(xp[1] / g['dy'])), int(np.floor(xp[2] / g['dz'])))
    ix = (np.arange(ic - mx // 2, ic - mx // 2 + mx)) % nx
    iz = (np.arange(kc - mz // 2, kc - mz // 2 + mz)) % nz
    jy = np.arange(jc - my0, jc + my1)
    return ix, jy, iz, (jy >= 0) & (jy < ny)


def cut_crop(a, ix, jy, iz, inside):
    out = np.full((len(iz), len(jy), len(ix)), np.nan, np.float32)
    sub = a[np.ix_(iz, jy[inside], ix)]
    out[:, inside, :] = sub.astype(np.float32)
    return out


def work(args):
    run, outdir, n, geo, g, do_crop, snap_tag = args
    t0 = time.time()
    xp, tp = geo['pos'][n]
    i_p, k_p = int(np.floor(xp[0] / g['dx'])), int(np.floor(xp[2] / g['dz']))
    res = dict(n=n, i_p=i_p, k_p=k_p, xp=xp)
    if do_crop:
        ix, jy, iz, inside = crop_index(g, xp)
        res.update(crop_ix=ix, crop_jy=jy, crop_iz=iz)
    snap = None
    if snap_tag:
        snap = h5py.File(outdir / 'snapshots' / f'snap_{snap_tag}_Data_{n}.h5', 'w')
    with h5py.File(run / f'Data_{n}.h5', 'r') as f:
        res['time'] = float(f['time'][0])
        assert abs(res['time'] - tp) < 1e-9, f'Particle_{n} time differs from Data_{n}'
        cs = read(f, 'C_S')
        cl = read(f, 'C_L')
        res['h_ice'] = ice(cs, cl).sum(axis=1) * g['dy']           # float64 (z, x)
        for name in PLANE_F:
            a = cs if name == 'C_S' else cl if name == 'C_L' else read(f, name)
            res['xplane_' + name] = a[:, :, i_p].astype(np.float32)  # (z, y) at x = x_p
            res['zplane_' + name] = a[k_p, :, :].astype(np.float32)  # (y, x) at z = z_p
            if name in NEAR_F:
                res['near_' + name] = a[:, geo['near_rows'], :].astype(np.float32)  # (z, row, x)
            if do_crop and name in CROP_F:
                res['crop_' + name] = cut_crop(a, ix, jy, iz, inside)
            if snap is not None and name in SNAP_F:
                snap.create_dataset(name, data=a.astype(np.float32), **H5)
            del a
    if snap is not None:
        snap.attrs.update(time=res['time'], output=n, grain_x=xp, depth_d=geo['depth'][n], layout='[z,y,x] cells')
        snap.close()
    res['seconds'] = time.time() - t0
    return res


def attach_grid(h, g):
    gg = h.require_group('grid')
    for k in ('xc', 'yc', 'zc'):
        gg.create_dataset(k, data=g[k])


def reduce_run(run, out, workers, only=None, resume_copy=False):
    run, out = run.resolve(), out.resolve()
    out.mkdir(parents=True)                                     # refuses an existing folder
    for sub in ('provenance', 'timeseries', 'snapshots'):
        (out / sub).mkdir()
    for p in sorted(run.iterdir()):
        if p.is_file() and not p.is_symlink() and not FIELD_RE.match(p.name):
            shutil.copy2(p, out / ('timeseries' if p.name in TS_FILES else 'provenance') / p.name)
    outs = outputs(run)
    g = grid(run)
    geo = plan_geometry(run, g, outs)
    todo = outs if only is None else [n for n in outs if n in only]
    snap_of = {n: tag for tag, n in geo['snaps'].items()}
    jobs = [(run, out, n, geo, g, n % 2 == 0, snap_of.get(n)) for n in todo]
    print(f'{run.name}: {len(todo)} outputs, y_int0 = {geo["yint0"]:.6f}, near rows {geo["near_rows"]}, '
          f'snapshots {geo["snaps"]}', flush=True)
    res = {}
    with Pool(workers) as pool:
        for r in pool.imap_unordered(work, jobs):
            res[r['n']] = r
            print(f'  Data_{r["n"]}: t = {r["time"]:.4f}, {r["seconds"]:.0f} s', flush=True)
    ns = sorted(res)
    t = np.array([res[n]['time'] for n in ns])
    common = dict(output=np.array(ns), time=t, grain_x=np.array([res[n]['xp'] for n in ns]))
    with h5py.File(out / 'ice_thickness.h5', 'w') as h:
        h.create_dataset('h_ice', data=np.stack([res[n]['h_ice'] for n in ns]), **H5)
        for k, v in common.items():
            h.create_dataset(k, data=v)
        attach_grid(h, g)
        h.attrs.update(definition='sum_y max(0,1-C_S-C_L)[C_S<0.05] dy, float64, layout [t,z,x], units d',
                       y_int0=geo['yint0'], h0=geo['h0'], dx=g['dx'], dz=g['dz'])
    with h5py.File(out / 'near_ice_plane.h5', 'w') as h:
        for name in NEAR_F:
            h.create_dataset(name, data=np.stack([res[n]['near_' + name] for n in ns]), **H5)
        for k, v in common.items():
            h.create_dataset(k, data=v)
        h.create_dataset('rows_j', data=np.array(geo['near_rows'])); h.create_dataset('rows_y', data=g['yc'][geo['near_rows']])
        attach_grid(h, g)
        h.attrs.update(layout='[t,z,row,x]; the cell rows bracketing y_int0 - 0.25 d; raw values, no interpolation',
                       y_target=geo['yint0'] - NEAR_BELOW)
    with h5py.File(out / 'midplanes.h5', 'w') as h:
        for name in PLANE_F:
            h.create_dataset('xplane/' + name, data=np.stack([res[n]['xplane_' + name] for n in ns]), **H5)
            h.create_dataset('zplane/' + name, data=np.stack([res[n]['zplane_' + name] for n in ns]), **H5)
        h.create_dataset('i_p', data=np.array([res[n]['i_p'] for n in ns]))
        h.create_dataset('k_p', data=np.array([res[n]['k_p'] for n in ns]))
        for k, v in common.items():
            h.create_dataset(k, data=v)
        attach_grid(h, g)
        h.attrs.update(layout='xplane [t,z,y] at x cell i_p; zplane [t,y,x] at z cell k_p; staggered u,v,w as stored')
    cn = [n for n in ns if 'crop_T' in res[n]]
    with h5py.File(out / 'grain_crop.h5', 'w') as h:
        for name in CROP_F:
            h.create_dataset(name, data=np.stack([res[n]['crop_' + name] for n in cn]), chunks=(1,) + res[cn[0]]['crop_T'].shape, **H5)
        for k in ('crop_ix', 'crop_jy', 'crop_iz'):
            h.create_dataset(k[5:], data=np.stack([res[n][k] for n in cn]))
        h.create_dataset('output', data=np.array(cn)); h.create_dataset('time', data=np.array([res[n]['time'] for n in cn]))
        h.create_dataset('grain_x', data=np.array([res[n]['xp'] for n in cn]))
        attach_grid(h, g)
        h.attrs.update(layout='[t,z,y,x]; indices ix,jy,iz into the cell grid (x,z wrapped); NaN outside the domain',
                       box_d=CROP_BOX)
    if resume_copy:
        last = max(int(p.stem.split('_')[1]) for p in run.glob('Resume_*.h5'))
        shutil.copy2(run / f'Resume_{last}.h5', out / f'Resume_{last}.h5')
    geo_json = dict(yint0=geo['yint0'], h0=geo['h0'], near_rows=geo['near_rows'], snaps=geo['snaps'],
                    depth={str(n): geo['depth'][n] for n in outs}, grid=dict(dx=g['dx'], dy=g['dy'], dz=g['dz'], ymax=g['ymax']))
    (out / 'geometry.json').write_text(json.dumps(geo_json, indent=1))
    write_manifest(run, out, ns)


def raw_sha_table(run):
    """sha256 of raw files from an archive SHA256SUMS that covers this run, if any."""
    table = {}
    for sums in [run.parent.parent / 'archive_control' / 'SHA256SUMS',
                 Path('/anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/archive_control/SHA256SUMS')]:
        if not sums.exists():
            continue
        base = sums.parent.parent
        for line in sums.read_text().splitlines():
            h, rel = line.split(None, 1)
            p = (base / rel.strip()).resolve()
            if p.parent == run:
                table[p.name] = (h, str(sums))
    # campaign runs: the Granite archive's SHA256SUMS (tools/jfm_archive.py), trusted only once
    # ARCHIVED_OK (checksums verified on Granite) sits next to the reduced product
    arch = Path('/anvil/scratch/x-mjalabert/JFM_campaign/steps/0_infrastructure/0d_granite_archive/work/archive') / run.name
    if out_ok(run) and (arch / 'SHA256SUMS').exists():
        for line in (arch / 'SHA256SUMS').read_text().splitlines():
            h, rel = line.split(None, 1)
            if '/' not in rel and rel != 'small.tar':
                table.setdefault(rel, (h, str(arch / 'SHA256SUMS')))
    return table


def out_ok(run):
    """ARCHIVED_OK of a raw run: <step>/reduced/<run name>/ARCHIVED_OK."""
    return (run.parent.parent / 'reduced' / run.name / 'ARCHIVED_OK').exists()


def write_manifest(run, out, ns):
    raw = raw_sha_table(run)
    files = {}
    for p in sorted(out.rglob('*')):
        if p.is_file() and p.name not in ('MANIFEST.json', 'REDUCED_OK'):
            files[str(p.relative_to(out))] = dict(bytes=p.stat().st_size, sha256=sha256(p))
    sources = {}
    for p in sorted(run.iterdir()):
        if p.is_file() and not p.is_symlink():
            sources[p.name] = dict(bytes=p.stat().st_size, sha256=raw.get(p.name, (None,))[0],
                                   sha256_from=raw.get(p.name, (None, None))[1])
    m = dict(tool='JFM_campaign/tools/jfm_reduce.py', tool_sha256=sha256(Path(__file__)),
             created_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), raw_dir=str(run),
             outputs=ns, files=files, raw_sources=sources)
    (out / 'MANIFEST.json').write_text(json.dumps(m, indent=1))
    with open(out / 'SHA256SUMS', 'w') as f:
        for k, v in files.items():
            f.write(f"{v['sha256']}  {k}\n")
    print(f'manifest: {len(files)} files, {sum(v["bytes"] for v in files.values()) / 1e9:.2f} GB', flush=True)


def strip_run(run, out):
    run, out = run.resolve(), out.resolve()
    shutil.copytree(run, out / 'run', symlinks=True)
    g = grid(run)
    outs = outputs(run)
    with h5py.File(out / 'ice_thickness.h5', 'w') as h:
        hs, ts = [], []
        for n in outs:
            with h5py.File(run / f'Data_{n}.h5', 'r') as f:
                hs.append(ice(read(f, 'C_S'), read(f, 'C_L')).sum(axis=1) * g['dy']); ts.append(float(f['time'][0]))
        h.create_dataset('h_ice', data=np.stack(hs)); h.create_dataset('time', data=np.array(ts))
        h.create_dataset('output', data=np.array(outs)); attach_grid(h, g)
        h.attrs.update(definition='as jfm_reduce.ice, float64, layout [t,z,x]')
    write_manifest(run, out, outs)


def verify(run, out, sample=None):
    """C2 (checksums) + C3 (exact float32 equality on sampled outputs). Writes REDUCED_OK on success."""
    run, out = run.resolve(), out.resolve()
    m = json.loads((out / 'MANIFEST.json').read_text())
    bad = [k for k, v in m['files'].items() if sha256(out / k) != v['sha256']]
    ts_dir = out / 'timeseries' if (out / 'timeseries').exists() else out / 'run'
    for p in ts_dir.iterdir():
        if p.is_file() and not FIELD_RE.match(p.name) and not p.is_symlink():
            if sha256(p) != sha256(run / p.name):
                bad.append('copy differs from raw: ' + p.name)
    late = raw_sha_table(run)      # sha256 archived after the reduction (Granite, ARCHIVED_OK)
    for name, s in m['raw_sources'].items():
        if s['sha256'] is None and name in late:
            continue
        if s['sha256'] is None and not name.endswith('.h5'):
            continue
        if s['sha256'] is None:
            bad.append('raw source without archived sha256: ' + name)
    checked = 0
    if (out / 'midplanes.h5').exists():
        ns = m['outputs']
        sample = sample or sorted({ns[0], ns[len(ns) // 2], ns[-1]})
        geo = json.loads((out / 'geometry.json').read_text())
        g = grid(run)
        H = {k: h5py.File(out / f'{k}.h5', 'r') for k in ('midplanes', 'near_ice_plane', 'grain_crop', 'ice_thickness')}
        for n in sample:
            it = ns.index(n)
            with h5py.File(run / f'Data_{n}.h5', 'r') as f:
                cs, cl = read(f, 'C_S'), read(f, 'C_L')
                if not np.array_equal(H['ice_thickness']['h_ice'][it], ice(cs, cl).sum(axis=1) * g['dy']):
                    bad.append(f'ice map Data_{n}')
                i_p, k_p = int(H['midplanes']['i_p'][it]), int(H['midplanes']['k_p'][it])
                cn = list(H['grain_crop']['output'][:])
                for name in PLANE_F:
                    a = (cs if name == 'C_S' else cl if name == 'C_L' else read(f, name)).astype(np.float32)
                    checks = [('xplane', H['midplanes']['xplane/' + name][it], a[:, :, i_p]),
                              ('zplane', H['midplanes']['zplane/' + name][it], a[k_p])]
                    if name in NEAR_F:
                        checks.append(('near', H['near_ice_plane'][name][it], a[:, geo['near_rows'], :]))
                    if name in CROP_F and n in cn:
                        ic = cn.index(n)
                        ix, jy, iz = (H['grain_crop'][k][ic] for k in ('ix', 'jy', 'iz'))
                        ins = (jy >= 0) & (jy < a.shape[1])
                        c = H['grain_crop'][name][ic]
                        checks.append(('crop', c[:, ins, :], a[np.ix_(iz, jy[ins], ix)]))
                        if np.isfinite(c[:, ~ins, :]).any():
                            bad.append(f'crop outside not NaN Data_{n}')
                    for tag, got, ref in checks:
                        checked += ref.size
                        if not np.array_equal(got, ref):
                            bad.append(f'{tag} {name} Data_{n}')
        for p in (out / 'snapshots').glob('*.h5'):
            n = int(p.stem.split('_Data_')[1])
            with h5py.File(p, 'r') as s, h5py.File(run / f'Data_{n}.h5', 'r') as f:
                for name in SNAP_F:
                    ref = read(f, name).astype(np.float32); checked += ref.size
                    if not np.array_equal(s[name][:], ref):
                        bad.append(f'snapshot {name} Data_{n}')
        for h in H.values():
            h.close()
    rep = dict(ok=not bad, problems=bad, values_compared=checked, sample=sample,
               verified_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    print(json.dumps(rep, indent=1))
    if not bad:
        (out / 'REDUCED_OK').write_text(json.dumps(rep, indent=1))
    return not bad


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('run', type=Path); p.add_argument('out', type=Path)
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('--outputs', help='comma list of output numbers (tests only)')
    p.add_argument('--resume-copy', action='store_true', help='also copy the last numbered Resume file')
    p.add_argument('--strip', action='store_true'); p.add_argument('--verify', action='store_true')
    a = p.parse_args()
    if a.verify:
        sys.exit(0 if verify(a.run, a.out) else 1)
    if a.strip:
        strip_run(a.run, a.out)
    else:
        reduce_run(a.run, a.out, a.workers, [int(x) for x in a.outputs.split(',')] if a.outputs else None, a.resume_copy)


if __name__ == '__main__':
    main()
