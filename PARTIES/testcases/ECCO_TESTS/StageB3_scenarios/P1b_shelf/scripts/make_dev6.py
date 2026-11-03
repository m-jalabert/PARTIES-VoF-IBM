#!/usr/bin/env python3
"""Stage dev6 (October 28-29, 2026): the exact cut-cell meltwater tracer (build_v5c).

  python scripts/make_dev6.py --out <new stage dir> [--smoke]

build_v5b adds the key [phase_change] sediment_cut_cell (scheme S6 of the offline
prototype, with the solver adaptations of report section 6: predicted stage
path, faces closed for the whole step, tracer-velocity projection, Jacobi PCG,
two-hop merging).  build_v5c (October 29, before the full round) weights the
tracer's face diffusivity with the non-ice fraction instead of C_L, which
counted the grain a second time on top of the openings (mean weight 0.70 on
the cut faces of smoke 2).  The criteria are unchanged; C24_v5b repeats C24
with build_v5b to measure that change and is reported only.  The tracer is
passive, so with the key on every field except Conc/2 must stay bit-identical
to the build_v4 run with the same keys.  Arms
reuse the exact decks of dev4 A4_tau1e-4 (24/d) and dev5 M32_A4 (32/d), and the
recorded regression decks.  --smoke stages C24 and U24 only, to t = 0.5 with the
reference output interval (0.1), to catch failures before the full round.
Acceptance criteria are written to plan.json before any run.  Nothing is
submitted.

build_v5 (first smoke, job 21735719) diverged: faces between R - 2h and R
stayed open, the non-rigid IBM interior velocity and the one-stage lag of the
grain geometry pushed content into cells of zero capacity, and the plain CG
stalled.  The retention criterion was also redefined before any scored run:
the support column (cells with centre inside R) holds the real fluid of the
inner half of the cut cells, about 0.03 grain volumes per unit tracer.
"""
import argparse
import json
import re
import shutil
from pathlib import Path

from make_dev4 import set_key

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
CAMPAIGN = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf')
STAGEA = STUDY.parents[1] / 'StageB2_closure' / 'B2_closure' / 'stagea_final'
DEV4_A4 = CAMPAIGN / 'dev4b_21653656' / 'A4_tau1e-4'
DEV5_M32 = CAMPAIGN / 'dev5a_21682352' / 'M32_A4'
SOURCES = {'a4': DEV4_A4, 'm32': DEV5_M32, 'noninv': STUDY / 'inputs' / 'dev3' / 'noninv', 'stagea': STAGEA}
CUT = {'phase_change': {'sediment_cut_cell': '1'}}
UNIFORM = {'phase_change': {'sediment_cut_cell': '1', 'meltwater_tracer': '0'},
           'conc': {'conc_init_type': '{36, 37, 10}'}}
ARMS = {
    # name: (deck source, build, {section: {key: value}}, ranks)
    'R0_v5_A4': ('a4', 'build_v5c', {}, 64),
    'C24': ('a4', 'build_v5c', CUT, 64),
    'U24': ('a4', 'build_v5c', UNIFORM, 64),
    'C32': ('m32', 'build_v5c', CUT, 192),
    'NI_v5_off': ('noninv', 'build_v5c', {}, 12),
    'SA_v5': ('stagea', 'build_stagea_v5c', {}, 16),
    'C24_v5b': ('a4', 'build_v5b', CUT, 64),      # reported only: the C_L face weight
}
SMOKE = ('C24', 'U24')
# two 2-node jobs (256 cores each): ARMS=a 220 ranks, ARMS=b 256 ranks
GROUPS = {'a': ('C32', 'NI_v5_off', 'SA_v5'), 'b': ('R0_v5_A4', 'C24', 'U24', 'C24_v5b')}
REFERENCES = {
    'R0_v5_A4': str(DEV4_A4), 'C24': str(DEV4_A4), 'U24': str(DEV4_A4), 'C32': str(DEV5_M32),
    'C24_v5b': str(DEV4_A4),
    'NI_v5_off': str(CAMPAIGN / 'dev3_21006068' / 'NI_v3'),
    'SA_v5': '/anvil/scratch/x-mjalabert/ECCO_StageB/B2closure_stagea_final_20487628',
}
CRITERIA = {
    'R_bit_identical': 'R0_v5_A4 vs dev4 A4, NI_v5_off vs dev3 NI_v3, SA_v5 vs job 20487628: every saved '
                       'dataset identical (max |diff| = 0); mobile.dat identical',
    'P_passive': 'C24, U24 vs dev4 A4 and C32 vs dev5 M32_A4: every saved dataset except Conc/2 identical; '
                 'mobile.dat identical (the tracer does not feed back)',
    'U_consistency': 'U24: max |c - 1| <= 1e-2 over cells with theta >= 0.5 at every output, and the content '
                     'sum theta c over the box stays within 1e-6 (relative) of sum theta',
    'K_retention': 'C24 and C32: tracer content held by closed cells (theta <= 1e-9 at the output position) '
                   '<= 1e-4 grain volumes at every output (build_v4 A4 kept 0.0529 inside r <= R at t = 2). '
                   'Reported, not scored: fluid content within r <= R + 0.1 d at t = 2, C24 vs C32 '
                   '(redefined 2026-10-28 before any scored run; module docstring)',
    'T_transport': 'fluid tracer content below 2 d at t = 2 (excess over the initial profile): '
                   '|C32 - C24| / C24 smaller than the build_v4 fluid-only |M32_A4 - A4| / A4; reported',
    'H_health': 'C24/C32/U24: liquid tracer >= -1e-3 at every output; all fields finite; no tracer CG '
                'failure (< CG_MAXIT iterations); every SCC_PROJ solve converged (rel <= 1e-10); no '
                'SCC_MERGE unmerged cells; report SCC_MASK counts and conservation of the total content',
    'W_rim_weight': 'reported, not scored (added 2026-10-29 with build_v5c): C24 vs C24_v5b (C_L face weight), '
                    'near-grain fluid content and fluid excess below 2 d at every output',
}


def deck(name, source, build, changes, smoke):
    text = (SOURCES[source] / 'parties.inp').read_text()
    text = re.sub(r'^# .*\n', f'# dev6 {name}: cut-cell meltwater tracer test ({build}).\n', text, count=1)
    for section, kv in changes.items():
        for k, v in kv.items():
            text = set_key(text, section, k, v)
    if smoke:
        text = set_key(text, 'simulation', 'time_max', '0.5')
    return text


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--smoke', action='store_true')
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    arms = {n: v for n, v in ARMS.items() if not a.smoke or n in SMOKE}
    plan = dict(date='2026-10-29', smoke=a.smoke, criteria=CRITERIA, references=REFERENCES, arms={})
    rows = {'a': [], 'b': []}
    for name, (source, build, changes, ranks) in arms.items():
        d = a.out / 'decks' / name
        d.mkdir(parents=True)
        (d / 'parties.inp').write_text(deck(name, source, build, changes, a.smoke))
        mob = SOURCES[source] / 'p_mobile.inp'
        (d / 'p_mobile.inp').write_text(mob.read_text() if mob.exists() else '0\n')
        (d / 'p_fixed.inp').write_text('0\n')          # as in dev4, so the regressions stay valid
        (d / 'stop.inp').write_text('0\n')
        plan['arms'][name] = dict(source=str(SOURCES[source]), build=build, changes=changes, ranks=ranks)
        group = 'a' if a.smoke else next(g for g, names in GROUPS.items() if name in names)
        rows[group].append(f'{name} {build} {ranks}')
    (a.out / 'plan.json').write_text(json.dumps(plan, indent=2) + '\n')
    for group, lines in rows.items():
        if lines:
            (a.out / f'arms_{group}.txt').write_text('\n'.join(lines) + '\n')
    for f in (Path(__file__), HERE / 'make_dev4.py'):
        shutil.copy2(f, a.out / f.name)
    print(a.out)


if __name__ == '__main__':
    main()
