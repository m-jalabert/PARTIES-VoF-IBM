#!/usr/bin/env python3
"""Check the repaired no-grain strip controls against the October strips (read-only).

  python scripts/check_strip_controls.py --out <file.json>

The repair keys act only on support cells (none without a grain), on the ice
advection velocity and on the Darcy damping.  The strip is quiescent (u = 0),
so every key is inert there and the build_v4 strips must reproduce the build_v3
strips exactly over their common history.  Also records each strip's
SALT_AUDIT drift per unit area, the quiescent baseline of the Yang band.
"""
import argparse
import glob
import json
import re
from pathlib import Path

import h5py
import numpy as np

import analyze_p1b as A
from salt_advection_budget import audit

ROOT = A.ROOT
PAIRS = {'24': ('run_strip24_yang_21019101', 'run_strip24r_21682448'),
         '32': ('run_strip32_yang_short_21093997', 'run_strip32r_21682449')}
FIELDS = ('VOF/C_L', 'VOF/C_S', 'Conc/0', 'Conc/1', 'Conc/2', 'u', 'v', 'w', 'p')


def data_files(run):
    return sorted(glob.glob(str(run / 'Data_*.h5')), key=lambda p: int(re.findall(r'_(\d+)\.h5', p)[0]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    res = {}
    for k, (old, new) in PAIRS.items():
        ro, rn = ROOT / old, ROOT / new
        to, _, so = A.profiles(ro); tn, _, sn = A.profiles(rn)
        key = lambda t: np.round(t, 9)
        common = np.intersect1d(key(to), key(tn))
        io, jn = np.searchsorted(key(to), common), np.searchsorted(key(tn), common)
        prof = max(float(np.nanmax(np.abs(so[c][io] - sn[c][jn]))) for c in so if c in sn)
        snaps = []
        for pn in data_files(rn):
            with h5py.File(pn) as g:
                t = float(g['time'][0])
                po = min(data_files(ro), key=lambda q: abs(float(h5py.File(q)['time'][0]) - t))
                with h5py.File(po) as f:
                    diff = max(float(np.max(np.abs(f[q][...] - g[q][...]))) for q in FIELDS)
                    speed = max(float(np.max(np.abs(g[q][...]))) for q in ('u', 'v', 'w'))
                    snaps.append(dict(t=t, t_old=float(f['time'][0]), max_abs_field_diff=diff, max_speed=speed))
        nx =int(np.array(h5py.File(data_files(rn)[0])['Conc/1'].shape)[2]) - 1
        dx = float(np.diff(h5py.File(data_files(rn)[0])['grid/xc'][:2].ravel())[0])
        area = (nx * dx) ** 2
        au = audit(rn)
        drift = {f'{t:.2f}': float(np.interp(t, au['t'], au['dq']) / area) for t in (1., 2., 4., 8.)
                 if t <= au['t'][-1] + .2}
        res[k] = dict(old=old, new=new, matched_profile_blocks=int(len(common)), new_profile_blocks=int(len(tn)),
                      new_only_times=[float(t) for t in np.setdiff1d(key(tn), common)],
                      profile_max_abs_diff=prof, snapshots=snaps,
                      bit_identical=bool(prof == 0 and all(s['max_abs_field_diff'] == 0 for s in snaps)),
                      strip_area_d2=area, audit_q0=au['q0'], audit_rel_final=float(au['dq'][-1] / au['q0']),
                      audit_t_final=float(au['t'][-1]), audit_dq_per_d2=drift,
                      phase_per_d2_final=float(au['phase'][-1] / area))
        print(f"{k}: bit-identical={res[k]['bit_identical']} ({len(common)}/{len(tn)} blocks matched; "
              f"new-only {res[k]['new_only_times']}); drift/d2 {drift}; rel final {res[k]['audit_rel_final']:.2e}")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    main()
