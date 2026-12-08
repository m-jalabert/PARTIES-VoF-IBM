#!/usr/bin/env python3
"""C1: the P1b publication numbers, rebuilt from the REDUCED products only.

Copies plot_publication_curves.py (unchanged) into a scratch folder, gives it
an "archive" made of symlinks to the reduced time series and decks, runs it
with --refresh, and compares byte for byte every publication_*.csv and
publication_summary.json with the accepted package, plus every array of the
rebuilt cache with the accepted publication_data.npz.

    python check_publication.py --work <scratch dir> [--out results/check_publication.json]
"""
import argparse
import filecmp
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4] / 'tools'))
from registry import find  # noqa: E402

PKG = HERE.parents[4] / 'testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/media/cut_pair_24_32'
RUNS = {'run_cut24_21795499': 'R0_n24', 'run_cut32_21795500': 'R0_n32',
        'run_strip24c_21795501': 'R0_n24_ctrl', 'run_strip32c_21795502': 'R0_n32_ctrl'}
PY = '/apps/anvil/external/apps/anaconda/2025.06/bin/python3'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--work', type=Path, required=True)
    p.add_argument('--out', type=Path, default=HERE.parent / 'results' / 'check_publication.json')
    a = p.parse_args()
    w = a.work.resolve()
    w.mkdir(parents=True)
    arch, code, out = w / 'archive', w / 'code', w / 'out'
    for d in (arch, code, out):
        d.mkdir()
    shutil.copy2(PKG / 'plot_publication_curves.py', code)
    sources = {}
    for name, case in RUNS.items():
        red = Path(find(case)[0]['paths']['reduced'])
        assert (red / 'REDUCED_OK').exists(), f'{case}: no REDUCED_OK'
        d = arch / name
        d.mkdir()
        for f in ('ecco_profiles.csv', 'mobile.dat', 'parties.inp'):
            cand = [red / 'timeseries' / f, red / 'provenance' / f, red / 'run' / f]
            src = next(c for c in cand if c.exists())
            (d / f).symlink_to(src)
            sources[f'{case}/{f}'] = str(src)
    r = subprocess.run([PY, str(code / 'plot_publication_curves.py'), '--refresh', '--archive', str(arch),
                        '--out', str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    ref = sorted(PKG.glob('publication_*.csv')) + [PKG / 'publication_summary.json']
    files = {f.name: filecmp.cmp(f, out / f.name, shallow=False) if (out / f.name).exists() else False for f in ref}
    new = sorted(x.name for x in out.glob('publication_*.csv'))
    extra = sorted(set(new) - set(files))
    with np.load(PKG / 'publication_data.npz') as z0, np.load(code / 'publication_data.npz') as z1:
        keys = sorted(set(z0.files) | set(z1.files) - {'metadata'})
        # equal_nan: the mean/flux profiles are NaN in the rows inside the ice
        arrays = {k: bool(k in z0.files and k in z1.files and np.array_equal(z0[k], z1[k], equal_nan=True))
                  for k in keys if k != 'metadata'}
    summary = json.loads((out / 'publication_summary.json').read_text())
    rep = dict(criterion='C1', identical_files=sum(files.values()), files=len(files),
               differing_files=[k for k, v in files.items() if not v], unexpected_new_files=extra,
               identical_cache_arrays=sum(arrays.values()), cache_arrays=len(arrays),
               differing_arrays=[k for k, v in arrays.items() if not v],
               key_numbers=dict(excess_ice_loss_d3={k: summary['melting'][k]['additional_loss_d3'] for k in ('24', '32')},
                                enhancement_percent={k: summary['melting'][k]['enhancement_percent'] for k in ('24', '32')},
                                meltwater_peak_4d_gv={k: summary['transport']['4'][f'peak{k}_grain_volumes'] for k in ('24', '32')}),
               sources=sources, work=str(w))
    rep['pass'] = (rep['identical_files'] == rep['files'] and not extra and rep['identical_cache_arrays'] == rep['cache_arrays'])
    a.out.write_text(json.dumps(rep, indent=1))
    print(json.dumps({k: v for k, v in rep.items() if k != 'sources'}, indent=1))
    sys.exit(0 if rep['pass'] else 1)


if __name__ == '__main__':
    main()
