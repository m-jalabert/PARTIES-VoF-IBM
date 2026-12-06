#!/usr/bin/env python3
"""Sub-step 0a, criterion C3: the smoke run is bit-identical to cut24 up to t* = 0.5.

    python check_smoke.py --smoke <run dir> --json <out>

* Data_k.h5 and Particle_k.h5, k = 0..5: h5diff (exact, no tolerance) must exit 0,
  and both files must hold the same dataset names.
* mobile.dat: every smoke row equals the cut24 row at the same position (text).
* ecco_profiles.csv: every smoke row with time <= 0.5 equals cut24's (text).
If only the last output differs, it is reported separately (time_max clipping).
"""
import argparse
import json
import subprocess
from pathlib import Path

import h5py

REF = Path('/anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/run_cut24_21795499')


def names(path):
    out = []
    with h5py.File(path) as f:
        f.visit(lambda k: out.append(k) if isinstance(f[k], h5py.Dataset) else None)
    return sorted(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--smoke', required=True, type=Path)
    p.add_argument('--json', required=True)
    a = p.parse_args()
    res = dict(files={}, mobile={}, profiles={})
    for prefix in ('Data', 'Particle'):
        for k in range(6):
            n = f'{prefix}_{k}.h5'
            s, r = a.smoke / n, REF / n
            if not s.exists():
                res['files'][n] = dict(identical=False, note='missing in smoke run')
                continue
            same_names = names(s) == names(r)
            q = subprocess.run(['h5diff', '-q', str(s), str(r)], capture_output=True, text=True)
            res['files'][n] = dict(identical=same_names and q.returncode == 0, h5diff_exit=q.returncode,
                                   same_dataset_names=same_names)
    sm = (a.smoke / 'mobile.dat').read_text().splitlines()
    rf = (REF / 'mobile.dat').read_text().splitlines()
    first_diff = next((i for i, (x, y) in enumerate(zip(sm, rf)) if x != y), None)
    res['mobile'] = dict(rows=len(sm), identical=first_diff is None, first_differing_row=first_diff,
                         last_time=sm[-1].split(',')[0].strip() if sm else None)
    sp = (a.smoke / 'ecco_profiles.csv').read_text().splitlines()
    rp = (REF / 'ecco_profiles.csv').read_text().splitlines()
    keep = [l for l in sp[1:] if float(l.split(',')[0]) <= 0.5 + 1e-12]
    rkeep = rp[1:1 + len(keep)]
    first_p = next((i for i, (x, y) in enumerate(zip(keep, rkeep)) if x != y), None)
    res['profiles'] = dict(rows_compared=len(keep), header_equal=sp[0] == rp[0],
                           identical=first_p is None and sp[0] == rp[0], first_differing_row=first_p)
    files_ok = all(v['identical'] for v in res['files'].values())
    last_only = (not files_ok and all(v['identical'] for n, v in res['files'].items() if not n.endswith('_5.h5')))
    res['C3'] = dict(passed=files_ok and res['mobile']['identical'] and res['profiles']['identical'],
                     only_last_output_differs=last_only)
    Path(a.json).write_text(json.dumps(res, indent=2) + '\n')
    print(json.dumps(res['C3']))
    for n, v in res['files'].items():
        print(f'  {n}: {"identical" if v["identical"] else "DIFFERS"} {v}')
    print('  mobile.dat:', res['mobile'])
    print('  ecco_profiles.csv:', res['profiles'])


if __name__ == '__main__':
    main()
