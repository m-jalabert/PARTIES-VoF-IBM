"""Sub-step 1a, criterion C2: restart gate.

R1gate_n24 resumes cut24 from output 82 and runs to t* = 8.3. Its Data_83.h5 and
Particle_83.h5 must be bit-identical to the archived cut24 files (every dataset),
and its last mobile.dat row must equal cut24's row at the same step.

    python check_restart_gate.py --json ../results/check_restart_gate.json
"""
import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np

STEP = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
import registry  # noqa: E402


def datasets(f):
    out = {}
    f.visititems(lambda n, o: out.__setitem__(n, o) if isinstance(o, h5py.Dataset) else None)
    return out


def compare(a, b):
    res = {}
    with h5py.File(a, 'r') as fa, h5py.File(b, 'r') as fb:
        da, db = datasets(fa), datasets(fb)
        for n in sorted(set(da) | set(db)):
            if n not in da or n not in db:
                res[n] = 'missing in ' + ('gate' if n not in da else 'archive')
                continue
            x, y = da[n][()], db[n][()]
            if x.shape != y.shape:
                res[n] = f'shape {x.shape} vs {y.shape}'
            elif np.array_equal(x, y, equal_nan=True) if x.dtype.kind == 'f' else np.array_equal(x, y):
                res[n] = 'identical'
            else:
                d = np.abs(x.astype(float) - y.astype(float))
                s = max(np.nanmax(np.abs(y.astype(float))), 1e-300)
                res[n] = f'max abs {np.nanmax(d):.3e}, rel {np.nanmax(d) / s:.3e}'
    return res


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--json', required=True)
    a = p.parse_args()
    gate = Path(registry.find('R1gate_n24')[0]['paths']['scratch'])
    ref = Path(registry.find('R0_n24')[0]['paths']['scratch'])   # raw cut24 (archived on project)
    out = dict(gate=str(gate), reference=str(ref))
    for name in ('Data_83.h5', 'Particle_83.h5'):
        out[name] = compare(gate / name, ref / name)
    rows = lambda p: [l.strip() for l in p.read_text().splitlines() if l.strip() and not l.startswith('#')]
    r = {l.split(',')[0]: l for l in rows(ref / 'mobile.dat')}       # csv: time first
    last = rows(gate / 'mobile.dat')[-1]
    key = last.split(',')[0]
    out['mobile_last_row'] = dict(gate=last, reference=r.get(key), identical=r.get(key) == last)
    bad = [f'{f}:{n}' for f in ('Data_83.h5', 'Particle_83.h5') for n, v in out[f].items() if v != 'identical']
    out['verdict'] = 'PASS' if not bad and out['mobile_last_row']['identical'] else 'FAIL'
    out['not_identical'] = bad
    Path(a.json).write_text(json.dumps(out, indent=1) + '\n')
    print(out['verdict'], len(bad), 'datasets differ;', 'mobile row identical:', out['mobile_last_row']['identical'])


if __name__ == '__main__':
    main()
