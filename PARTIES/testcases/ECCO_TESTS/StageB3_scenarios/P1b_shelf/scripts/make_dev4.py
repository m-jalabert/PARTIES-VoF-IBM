#!/usr/bin/env python3
"""Stage the dev4 repair tests (October 25, 2026) into a new directory.

Mini box = the dev3 Yang deck (4 x 13 x 4 d, 24 cells/d, grain 0.35 d below the
ice), run to t = 2 with fields every 0.1.  Arms differ only in the build and
the [phase_change]/[vof] keys listed in ARMS.  Regression decks reuse the
recorded dev3 gate/non-invasiveness decks and the B.2 Stage-A deck unchanged
apart from the keys shown.  Acceptance criteria are written to plan.json
before any run.  Nothing is submitted.
"""
import argparse
import json
import re
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
INPUTS = STUDY / 'inputs'
STAGEA = STUDY.parents[1] / 'StageB2_closure' / 'B2_closure' / 'stagea_final'
CAMPAIGN = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf')

REPAIR = dict(yang_support_capacity=1, sediment_scalar_seal=1,
              sediment_tracer_init_zero=1, sediment_salt_audit=10)
ARMS = {
    # name: (deck source, build, phase_change keys, vof keys, ranks, job)
    'A0_v3':        ('mini', 'build_v3', {}, {}, 64, 'a'),
    'A1_v4_off':    ('mini', 'build_v4', {}, {}, 64, 'a'),
    'A2_repair':    ('mini', 'build_v4', REPAIR, {}, 64, 'a'),
    'A3_noadv':     ('mini', 'build_v4', dict(REPAIR, ice_phase_advection=0), {}, 64, 'a'),
    'A4_tau1e-4':   ('mini', 'build_v4', dict(REPAIR, ice_phase_advection=0), {'darcy_tau': '0.0001'}, 64, 'b'),
    'A5_auditonly': ('mini', 'build_v4', {'sediment_salt_audit': 10}, {}, 64, 'b'),
    'G2_v4_all':    ('gate', 'build_v4', dict(REPAIR, ice_phase_advection=0), {}, 8, 'b'),
    'NI_v4_off':    ('noninv', 'build_v4', {}, {}, 12, 'b'),
    'SA_v4':        ('stagea', 'build_stagea_v4', {}, {}, 16, 'b'),
}
SOURCES = {
    'mini': INPUTS / 'dev3' / 'yang',
    'gate': INPUTS / 'gate' / 'G2_yang_n24',
    'noninv': INPUTS / 'dev3' / 'noninv',
    'stagea': STAGEA,
}
REFERENCES = {
    'A1_v4_off': 'A0_v3',
    'A5_auditonly': 'A0_v3',
    'G2_v4_all': str(CAMPAIGN / 'dev3_21006068' / 'G2r'),
    'NI_v4_off': str(CAMPAIGN / 'dev3_21006068' / 'NI_v3'),
    'SA_v4': '/anvil/scratch/x-mjalabert/ECCO_StageB/B2closure_stagea_final_20487628',
}
CRITERIA = {
    'R_bit_identical': 'A1, A5 vs A0; G2_v4_all vs dev3 G2r; NI_v4_off vs dev3 NI_v3; SA_v4 vs '
                       'job 20487628: every saved field identical (max |diff| = 0); mobile.dat identical',
    'E1_startup_salt': 'repair arms: |Q(first output)-Q(0)|/Q(0) <= 1e-7, Q = int (F+delta) S with the '
                       'solver capacity (A0 reference with C_L+C_S)',
    'E2_salt_drift': 'repair arms: max |Q(t)-Q(0)|/Q(0) <= 1e-6 through t = 2',
    'E3_overshoot': 'repair arms: max liquid S (C_S < 0.05, C_L > 0.95) <= 1 + 1e-6',
    'E4_interior_tracer': 'repair arms: tracer in the support <= 1e-3 grain volumes at every output',
    'E5_rigidity': 'A4: bulk-ice/domain speed ratio <= 1% at every output including t <= 0.7 '
                   '(audit definition: ice > 0.95, C_S < 0.001)',
    'E6_interface': 'A3/A4: central 50%-ice contour moves down by <= 0.1 cell; report A0/A2',
    'E7_settling': 'repair arms: grain speed within 1% of A0 at matched depth, depth >= 1 d',
    'E8_budgets': 'tracer/net-melt mismatch and heat error reported with the B.2 normalization',
    'E9_wake_ice': 'A3/A4: ice below 0.5 d <= 1e-5 d^3; report A0/A2',
}


def set_key(text, section, key, value):
    """Set key in [section], replacing an existing line or appending to the section."""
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


def deck(name, source, pc, vof):
    text = (SOURCES[source] / 'parties.inp').read_text()
    if source == 'mini':
        text = re.sub(r'^# .*\n', f'# dev4 {name}: B.3 P1b repair test (mini box, t = 2).\n', text, count=1)
        for k, v in (('time_max', '2.0'), ('output_time_interval', '0.1'), ('output_time_interval_2d', '0.1')):
            text = set_key(text, 'simulation', k, v)
    for k, v in vof.items():
        text = set_key(text, 'vof', k, v)
    for k, v in pc.items():
        text = set_key(text, 'phase_change', k, v)
    return text


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True, help='new stage directory')
    out = p.parse_args().out
    out.mkdir(parents=True, exist_ok=False)
    plan = dict(date='2026-10-25', criteria=CRITERIA, references=REFERENCES, arms={})
    for name, (source, build, pc, vof, ranks, job) in ARMS.items():
        d = out / 'decks' / name
        d.mkdir(parents=True)
        (d / 'parties.inp').write_text(deck(name, source, pc, vof))
        mob = SOURCES[source] / 'p_mobile.inp'
        (d / 'p_mobile.inp').write_text(mob.read_text() if mob.exists() else '0\n')
        (d / 'p_fixed.inp').write_text('0\n')
        (d / 'stop.inp').write_text('0\n')
        plan['arms'][name] = dict(source=str(SOURCES[source]), build=build, phase_change=pc,
                                  vof=vof, ranks=ranks, job=job)
    (out / 'plan.json').write_text(json.dumps(plan, indent=2) + '\n')
    for job in ('a', 'b'):
        rows = [f'{n} {a[1]} {a[4]}' for n, a in ARMS.items() if a[5] == job]
        (out / f'arms_{job}.txt').write_text('\n'.join(rows) + '\n')
    shutil.copy2(__file__, out / Path(__file__).name)
    print(out)


if __name__ == '__main__':
    main()
