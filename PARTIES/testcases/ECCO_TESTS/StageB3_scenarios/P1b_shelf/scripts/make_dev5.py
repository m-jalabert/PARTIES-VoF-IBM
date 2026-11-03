#!/usr/bin/env python3
"""Stage dev5 (October 26, 2026): do the residual grain-support exchanges converge?

dev4 removed the O(1) artifacts. Two smaller effects remain at the moving
staircase boundary: the support picks up tracer as cells cross r = R
(0.052 grain volumes by t = 2 at 24/d), and the sealed salinity plug exchanges
about 10% of its deficit per 2 time units.  This round repeats the dev4 A4 arm
at 32 cells/d (same refinement rules as the production P2: Cn, band width and
max_dt scaled by 3/4 and 1/2, Pe_CH = 0.9/Cn) and adds a 24/d arm with the
seal off, to attribute what the seal does.  Nothing is submitted.
"""
import argparse
import json
import shutil
from pathlib import Path

from make_dev4 import set_key

HERE = Path(__file__).resolve().parent
DEV4_A4 = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/dev4b_21653656/A4_tau1e-4')
ARMS = {
    # name: (build, {section: {key: value}}, ranks)
    'M32_A4': ('build_v4', {'grid': {'NXM': '128', 'NYM': '416', 'NZM': '128'},
                            'vof': {'Cn': '0.0234375', 'Pe_CH': '38.4'},
                            'phase_change': {'melt_band_eps': '0.046875'},
                            'simulation': {'max_dt': '0.0025', 'default_dt': '0.00025'}}, 192),
    'A6_noseal': ('build_v4', {'phase_change': {'sediment_scalar_seal': '0'}}, 64),
}
CRITERIA = {
    'scaling': 'report support tracer, support salt exchange, salt drift, rigidity, interface, '
               'wake ice and settling at 32/d against dev4 A4 (24/d); a residual that falls by '
               'at least the cell-size ratio (3/4) is treated as a discretization error',
    'seal': 'A6_noseal vs A4: support tracer and support salt exchange with and without the seal',
}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    out = p.parse_args().out
    out.mkdir(parents=True, exist_ok=False)
    base = (DEV4_A4 / 'parties.inp').read_text()
    plan = dict(date='2026-10-26', base=str(DEV4_A4 / 'parties.inp'), criteria=CRITERIA,
                references={'M32_A4': str(DEV4_A4), 'A6_noseal': str(DEV4_A4)}, arms={})
    rows = []
    for name, (build, changes, ranks) in ARMS.items():
        text = base.replace('# dev4 A4_tau1e-4:', f'# dev5 {name} (from dev4 A4):', 1)
        for section, kv in changes.items():
            for k, v in kv.items():
                text = set_key(text, section, k, v)
        d = out / 'decks' / name
        d.mkdir(parents=True)
        (d / 'parties.inp').write_text(text)
        for f in ('p_mobile.inp', 'p_fixed.inp', 'stop.inp'):
            shutil.copy2(DEV4_A4 / f, d / f)
        plan['arms'][name] = dict(build=build, changes=changes, ranks=ranks)
        rows.append(f'{name} {build} {ranks}')
    (out / 'plan.json').write_text(json.dumps(plan, indent=2) + '\n')
    (out / 'arms_a.txt').write_text('\n'.join(rows) + '\n')
    shutil.copy2(__file__, out / Path(__file__).name)
    shutil.copy2(HERE / 'make_dev4.py', out / 'make_dev4.py')
    print(out)


if __name__ == '__main__':
    main()
