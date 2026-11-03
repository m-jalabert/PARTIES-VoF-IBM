#!/usr/bin/env python3
"""Stage the repaired 24/32 P1b pair and matched strip controls (October 2026).

Decks start from the exact snapshots of the completed October 5/6 Yang pair
(inputs/completed_runs).  Only these change: the run starts fresh to t = 8.3,
the repair keys are set, and optionally darcy_tau.  Grain, physics, grids,
Cn, band width, Pe_CH and timestep caps stay as recorded, so the comparison
with October 6 isolates the repair.  Nothing is submitted.

  python scripts/make_repair_pair.py --out <new stage> --keys '{"yang_support_capacity": 1, ...}' \
      [--darcy-tau 1e-4] [--build <campaign build dir name>] [--tag repair|cut] [--wall-scale 1.0]

--tag names the cases <tag>24, <tag>32, strip24<t>, strip32<t> (t its first
letter): "repair" reproduces the October 26 names, "cut" is the cut-cell pair
(build_v6, sediment_cut_cell = 2).  --wall-scale multiplies the wall hours.
"""
import argparse
import json
import re
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
SNAP = HERE.parent / 'inputs' / 'completed_runs'
CAMPAIGN = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf')
CASES = {  # name: (snapshot, ranks, wall hours)
    'repair24': ('yang_24', 640, 4.0),
    'repair32': ('yang_32', 640, 18.0),
    'strip24r': ('control_yang_24', 8, 0.25),
    'strip32r': ('control_yang_32', 8, 0.25),
}


def set_key(text, section, key, value):
    lines = text.splitlines()
    start = next(i for i, l in enumerate(lines) if l.strip() == f'[{section}]')
    end = next((i for i in range(start + 1, len(lines)) if lines[i].startswith('[')), len(lines))
    for i in range(start + 1, end):
        if re.match(rf'\s*{re.escape(key)}\s*=', lines[i]):
            lines[i] = f'{key} = {value}'
            break
    else:
        while end > start + 1 and not lines[end - 1].strip():
            end -= 1
        lines.insert(end, f'{key} = {value}')
    return '\n'.join(lines) + '\n'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--keys', required=True, help='JSON dict of [phase_change] repair keys')
    p.add_argument('--darcy-tau', default=None)
    p.add_argument('--build', default='build_v4')
    p.add_argument('--tag', default='repair')
    p.add_argument('--wall-scale', type=float, default=1.0)
    a = p.parse_args()
    keys = json.loads(a.keys)
    a.out.mkdir(parents=True, exist_ok=False)
    binary = CAMPAIGN / a.build / 'parties'
    shutil.copy2(binary, a.out / 'parties')
    shutil.copy2(CAMPAIGN / a.build / 'manifest.json', a.out / 'build_manifest.json') \
        if (CAMPAIGN / a.build / 'manifest.json').exists() else None
    plan = dict(keys=keys, darcy_tau=a.darcy_tau, build=str(binary), tag=a.tag, cases={})
    rename = {'repair24': f'{a.tag}24', 'repair32': f'{a.tag}32',
              'strip24r': f'strip24{a.tag[0]}', 'strip32r': f'strip32{a.tag[0]}'}
    for case, (snap, ranks, hours) in CASES.items():
        name = rename[case]
        hours = round(hours * a.wall_scale, 2)
        d = a.out / 'variants' / name
        d.mkdir(parents=True)
        text = (SNAP / snap / 'parties.inp').read_text()
        what = ('no-grain strip control for the grain-support repair' if name.startswith('strip')
                else 'P1b with the grain-support repair')
        text = re.sub(r'^# .*\n', f'# {name}: {what} ({a.build}), t = 8.3.\n', text, count=1)
        text = set_key(text, 'simulation', 'time_max', '8.3')
        text = set_key(text, 'simulation', 'resume', '0')
        if a.darcy_tau is not None:
            text = set_key(text, 'vof', 'darcy_tau', a.darcy_tau)
        for k, v in keys.items():
            text = set_key(text, 'phase_change', k, v)
        (d / 'parties.inp').write_text(text)
        shutil.copy2(SNAP / snap / 'p_mobile.inp', d / 'p_mobile.inp')
        plan['cases'][name] = dict(snapshot=snap, ranks=ranks, wall_hours=hours,
                                   su_cap=round(ranks * hours, 1))
    for f in ('p_fixed.inp', 'stop.inp', 'case.json'):
        shutil.copy2(SNAP / 'yang_32' / f, a.out / f)
    shutil.copy2(CAMPAIGN / a.build / 'src' / 'Include' / 'Boundary.h', a.out / 'Boundary.scenario.h')
    (a.out / 'plan.json').write_text(json.dumps(plan, indent=2) + '\n')
    shutil.copy2(__file__, a.out / Path(__file__).name)
    print(json.dumps(plan, indent=1))


if __name__ == '__main__':
    main()
