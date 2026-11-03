#!/usr/bin/env python3
"""Stage dev7 (October 30, 2026): the cut-cell Yang salt (build_v6).

  python scripts/make_dev7.py --out <new stage dir> [--smoke]

build_v6 adds sediment_cut_cell = 2: the Yang salt (conc 1) uses the tracer's
cut-cell geometry, openings, projected face velocity and merging, with its
capacity F + delta kept as the operator weight (report section 6, "Salinity in
cut-cell form").  Next to the grain F + delta = 1 + delta, so there the salt
scheme is the dev6 tracer scheme; away from it nothing changes.  Unlike the
tracer, salt feeds the buoyancy, so the salt arms are not compared bit for bit
with any earlier run.

The decisive test is NT24, a no-ice twin of the A4 deck (interface moved
above the box, the sublayer profiles anchored at the A4 interface height):
there is no band and no melt source, the tracer starts as exactly 1 - S, and
S and the tracer obey the same discrete equations, so S + c must stay 1 to
solver precision.  sediment_cut_cell = 1 on build_v6 must reproduce dev6 C24
(build_v5c) bit for bit.  --smoke stages CS24 and NT24 to t = 0.5.
Acceptance criteria are written to plan.json before any run.  Nothing is
submitted.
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
DEV6_C24 = CAMPAIGN / 'dev6b_21782734' / 'C24'
DEV6_C32 = CAMPAIGN / 'dev6a_21782733' / 'C32'
SOURCES = {'a4': DEV4_A4, 'm32': DEV5_M32, 'noninv': STUDY / 'inputs' / 'dev3' / 'noninv', 'stagea': STAGEA}
CUT1 = {'phase_change': {'sediment_cut_cell': '1'}}
CUT2 = {'phase_change': {'sediment_cut_cell': '2'}}
TWIN = 'twin'      # CUT2 plus the no-ice changes, built from the deck in deck()
ARMS = {
    # name: (deck source, build, changes, ranks)
    'R6_A4': ('a4', 'build_v6', {}, 64),
    'R7_C24': ('a4', 'build_v6', CUT1, 64),
    'CS24': ('a4', 'build_v6', CUT2, 64),
    'NT24': ('a4', 'build_v6', TWIN, 64),
    'CS32': ('m32', 'build_v6', CUT2, 192),
    'NI_v6': ('noninv', 'build_v6', {}, 12),
    'SA_v6': ('stagea', 'build_stagea_v6', {}, 16),
}
SMOKE = ('CS24', 'NT24')
# two 2-node jobs (256 cores each): ARMS=a 220 ranks, ARMS=b 256 ranks
GROUPS = {'a': ('CS32', 'NI_v6', 'SA_v6'), 'b': ('R6_A4', 'R7_C24', 'CS24', 'NT24')}
REFERENCES = {
    'R6_A4': str(DEV4_A4), 'R7_C24': str(DEV6_C24), 'CS24': str(DEV6_C24), 'CS32': str(DEV6_C32),
    'NI_v6': str(CAMPAIGN / 'dev3_21006068' / 'NI_v3'),
    'SA_v6': '/anvil/scratch/x-mjalabert/ECCO_StageB/B2closure_stagea_final_20487628',
}
CRITERIA = {
    'R_bit_identical': 'R6_A4 vs dev4 A4, R7_C24 (sediment_cut_cell = 1) vs dev6 C24 (build_v5c, every dataset '
                       'including Conc/2), NI_v6 vs dev3 NI_v3, SA_v6 vs job 20487628: every saved dataset '
                       'identical (max |diff| = 0); mobile.dat identical',
    'E_equivalence': 'NT24 (no-ice twin: no band, no melt source, the same discrete operator for S and the '
                     'tracer): max |S + c - 1| <= 1e-4 over cells with theta >= 0.5 at every output '
                     '(S + c = 1 at t = 0 to round-off; dev6 U24 keeps a uniform tracer to ~1e-6)',
    'K_salt_closed': 'CS24 and CS32: salt content held by closed cells (theta <= 1e-9 at the output position) '
                     '<= 1e-4 grain volumes (normalised salinity x volume) at every output',
    'H_health': 'CS24, CS32, NT24: all saved fields finite; no salt or tracer CG failure (< CG_MAXIT '
                'iterations); every SCC_PROJ solve converged (rel <= 1e-10); no SCC_MERGE unmerged cells; '
                'liquid salinity within [-1e-3, 1 + 1e-3] and liquid tracer >= -1e-3 at every output',
    'reported': 'not scored: CS24/CS32 vs dev6 C24/C32 (old sealed salt): grain path and settling, tracer and '
                'salt content below 2 d at t = 2; the conserved salt inventory sum theta (F + delta) S over '
                'time vs dev6 C24 sum (F + delta) S; max |S + c - 1| more than 1 d below the interface; 24/32 '
                'salt content below 2 d vs build_v4; NT24 settling vs CS24',
}


def deck(name, source, build, changes, smoke):
    text = (SOURCES[source] / 'parties.inp').read_text()
    text = re.sub(r'^# .*\n', f'# dev7 {name}: cut-cell Yang salt test ({build}).\n', text, count=1)
    if changes == TWIN:
        # no-ice twin: interface above the box, profiles anchored where the A4 interface was
        kv = dict(re.findall(r'^\s*(\w+)\s*=\s*([^\s#]+)', text, re.M))
        y_int = float(kv['ymin']) + float(kv['vof_slab_x0']) * (float(kv['ymax']) - float(kv['ymin']))
        text = re.sub(r'^# .*\n', f'# dev7 {name}: cut-cell Yang salt, no-ice twin of A4 '
                                  f'(profiles anchored at y = {y_int!r}) ({build}).\n', text, count=1)
        changes = {**CUT2, 'vof': {'vof_slab_x0': '2.0'}, 'conc': {'sublayer_y0': repr(y_int)}}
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
    plan = dict(date='2026-10-30', smoke=a.smoke, criteria=CRITERIA, references=REFERENCES, arms={})
    rows = {'a': [], 'b': []}
    for name, (source, build, changes, ranks) in arms.items():
        d = a.out / 'decks' / name
        d.mkdir(parents=True)
        (d / 'parties.inp').write_text(deck(name, source, build, changes, a.smoke))
        mob = SOURCES[source] / 'p_mobile.inp'
        (d / 'p_mobile.inp').write_text(mob.read_text() if mob.exists() else '0\n')
        (d / 'p_fixed.inp').write_text('0\n')          # as in dev4, so the regressions stay valid
        (d / 'stop.inp').write_text('0\n')
        plan['arms'][name] = dict(source=str(SOURCES[source]), build=build,
                                  changes='no-ice twin + sediment_cut_cell = 2' if changes == TWIN else changes,
                                  ranks=ranks)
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
