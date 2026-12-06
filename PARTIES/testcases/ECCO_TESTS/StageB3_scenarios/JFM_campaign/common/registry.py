#!/usr/bin/env python3
"""Read-only merged view of every steps/*/runs.csv (sub-step 0a).

    python registry.py                 # table of all runs
    python registry.py --status queued running
    python registry.py --refresh       # also show live Slurm state (does not edit any file)
    python registry.py --csv out.csv   # write the merged view

Each sub-step owns its runs.csv and is the only writer of its rows (plan §6.3).
"""
import argparse
import csv
import subprocess
from pathlib import Path

STEPS = Path(__file__).resolve().parent.parent / 'steps'
SHOW = ['substep', 'case', 'jobid', 'status', 'nodes', 'wall_hours', 'su_estimate', 'su_used', 'health', 'run_dir']


def rows():
    out = []
    for f in sorted(STEPS.glob('*/runs.csv')):
        with open(f) as fh:
            out += list(csv.DictReader(fh))
    return out


def slurm_states(ids):
    if not ids:
        return {}
    q = subprocess.run(['sacct', '-X', '-n', '-P', '-j', ','.join(ids), '--format=JobID,State'],
                       capture_output=True, text=True).stdout
    return dict(l.split('|')[:2] for l in q.strip().splitlines() if '|' in l)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--status', nargs='*')
    p.add_argument('--refresh', action='store_true')
    p.add_argument('--csv')
    a = p.parse_args()
    rs = rows()
    if a.status:
        rs = [r for r in rs if r['status'] in a.status]
    cols = SHOW + (['slurm'] if a.refresh else [])
    if a.refresh:
        st = slurm_states([r['jobid'] for r in rs if r['jobid']])
        for r in rs:
            r['slurm'] = st.get(r['jobid'], '?')
    if a.csv:
        with open(a.csv, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rs[0]) if rs else cols)
            w.writeheader()
            w.writerows(rs)
    width = {c: max([len(c)] + [len(str(r.get(c, ''))) for r in rs]) for c in cols}
    print('  '.join(c.ljust(width[c]) for c in cols))
    for r in rs:
        print('  '.join(str(r.get(c, '')).ljust(width[c]) for c in cols))
    su = sum(float(r['su_used'] or 0) for r in rs)
    print(f'{len(rs)} runs, {su:.0f} SU used (recorded)')


if __name__ == '__main__':
    main()
