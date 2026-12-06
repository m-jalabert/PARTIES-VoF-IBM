#!/usr/bin/env python3
"""Sub-step 0a, criteria C1 (deck regression) and C6 (parametrisation sanity).

    python check_decks.py --work <scratch dir> --json <result json>
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

COMMON = Path(__file__).resolve().parents[3] / 'common'
BASE = COMMON / 'base_cut24'
ALLOWED = {'time_max'}                      # C1: may differ (the D16 rule recomputes it)
NUM_TOL = 1e-12


def keys(path):
    out, sec = {}, None
    for l in Path(path).read_text().splitlines():
        if l.startswith('#') or not l.strip():
            continue
        m = re.match(r'\[(\w+)\]', l.strip())
        if m:
            sec = m.group(1)
            continue
        k, v = [x.strip() for x in l.split('=', 1)]
        out[(sec, k)] = v
    return out


def nums(v):
    return [float(x) for x in re.findall(r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?', v)]


def compare(a, b):
    """Return (identical text keys, numerically equal keys with worst rel diff, differing keys)."""
    ka, kb = keys(a), keys(b)
    same, close, diff = [], {}, {}
    for k in sorted(set(ka) | set(kb)):
        va, vb = ka.get(k), kb.get(k)
        if va == vb:
            same.append(k)
            continue
        if va is not None and vb is not None:
            na, nb = nums(va), nums(vb)
            if len(na) == len(nb) and na:
                rel = max(abs(x - y) / max(abs(y), 1e-300) for x, y in zip(na, nb))
                if rel <= NUM_TOL:
                    close['.'.join(k)] = rel
                    continue
        diff['.'.join(k)] = [va, vb]
    return same, close, diff


def run_case(work, case, *args):
    out = Path(work) / case
    cmd = [sys.executable, str(COMMON / 'jfm_case.py'), '--case', case, '--out', str(out), *args]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(r.stderr)
    return out, json.loads((out / 'case.json').read_text()), r.stdout.strip()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--work', required=True)
    p.add_argument('--json', required=True)
    a = p.parse_args()
    res = {}

    # ---------------- C1: defaults reproduce cut24 (and its strip control)
    out, rec, line = run_case(a.work, 'R0check_n24', '--t-end', '8.3')
    same, close, diff = compare(out / 'parties.inp', BASE / 'parties.inp')
    s_same, s_close, s_diff = compare(out / 'strip' / 'parties.inp', BASE / 'strip24c_parties.inp')
    files_equal = {f: (out / f).read_bytes() == (BASE / f).read_bytes()
                   for f in ('p_mobile.inp', 'p_fixed.inp', 'stop.inp', 'Boundary.scenario.h')}
    c1 = (not set(diff) - {'simulation.time_max'} and not set(s_diff) - {'simulation.time_max'}
          and all(files_equal.values()))
    res['C1'] = dict(passed=c1, identical_keys=len(same), numerically_equal_keys=close,
                     differing_keys=diff, strip_identical_keys=len(s_same), strip_numerically_equal=s_close,
                     strip_differing=s_diff, files_byte_identical=files_equal, builder_line=line)
    # D16 rule with defaults, reported (the regression deck pins --t-end 8.3)
    _, rec_d16, _ = run_case(a.work, 'R0d16_n24', '--no-strip')
    res['C1']['d16_t_end_default'] = rec_d16['parameters']['t_end']

    # ---------------- C6: one case per group, against plan §2
    plan = {  # case: (args, expected groups from plan §2, keys that may change)
        'H075_n24': (['--group', 'H', '--gap', '0.75'], dict(Ga=6.17, Re_p=1.73, w_s_over_Uref=2.14,
                     delta_S_over_d=3.23, Ri_L=0.27), {'time_max'}),
        'C12_n24': (['--group', 'C', '--L', '12'], dict(Ga=6.17, Re_p=1.73, delta_S_over_d=3.23, Ri_L=0.27),
                    {'xmax', 'zmax', 'NXM', 'NZM', 'time_max'}),
        'D030_n24': (['--group', 'D', '--d', '0.3'], dict(Ga=11.3, Re_p=4.92, w_s_over_Uref=3.30,
                     delta_S_over_d=2.15, Ri_L=0.076),
                     {'Re', 'Pe', 'sublayer_ell_T', 'sublayer_ell_S', 'grav', 'time_max'}),
        'FU100_n24': (['--group', 'F', '--ustar', '1.0'], dict(Ga=6.17, delta_S_over_d=1.61, Ri_L=0.135),
                      {'sublayer_ell_T', 'sublayer_ell_S', 'time_max'}),
        'S140_n24': (['--group', 'S', '--sc', '140'], dict(Ga=6.17, Pe_S=113.6), {'Pe', 'time_max'}),
    }
    c6 = {}
    for case, (args, expect, may) in plan.items():
        out, rec, line = run_case(a.work, case, *args, '--no-strip')
        g = rec['groups']
        errs = {k: abs(g[k] / v - 1) for k, v in expect.items()}
        _, cl, df = compare(out / 'parties.inp', BASE / 'parties.inp')
        changed = {k.split('.', 1)[1] for k in df} | {k.split('.', 1)[1] for k in cl}
        # the §2 table was rounded to 3 significant figures: allow 1% + rounding
        ok_groups = all(e <= 0.012 for e in errs.values())
        ok_keys = changed <= may
        c6[case] = dict(passed=ok_groups and ok_keys, rel_errors=errs, changed_keys=sorted(changed),
                        unexpected_keys=sorted(changed - may), line=line)
    res['C6'] = dict(passed=all(v['passed'] for v in c6.values()), cases=c6)
    Path(a.json).write_text(json.dumps(res, indent=2, default=str) + '\n')
    print(json.dumps({k: v['passed'] for k, v in res.items()}))
    for k in ('C1',):
        print('C1 differing:', res['C1']['differing_keys'], '| strip differing:', res['C1']['strip_differing'])
        print('C1 numerically equal (<=1e-12):', res['C1']['numerically_equal_keys'])
        print('C1 files byte-identical:', res['C1']['files_byte_identical'], '| D16 default t_end:',
              res['C1']['d16_t_end_default'])
    for c, v in c6.items():
        print(c, v['passed'], {k: f'{e:.2%}' for k, e in v['rel_errors'].items()}, 'unexpected:', v['unexpected_keys'])
        print('   ', v['line'])


if __name__ == '__main__':
    main()
