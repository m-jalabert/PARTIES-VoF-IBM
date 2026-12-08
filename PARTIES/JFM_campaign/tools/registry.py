#!/usr/bin/env python3
"""Read-only merged view of every steps/*/*/runs.csv (sub-step 0a).

    python registry.py                 # table of all runs
    python registry.py --status queued running
    python registry.py --refresh       # also show live Slurm state (does not edit any file)
    python registry.py --csv out.csv   # write the merged view
    python registry.py --find cut24    # every tier's path for a case (latest run first)

In Python: `from registry import find; find('H075_n24')` returns the rows,
each with `paths` = {scratch, reduced, granite}; `scratch` is the run's raw directory
(run_dir), which for the 0b reference runs is on project. Analysis scripts locate runs
this way and never hard-code a path. Every tier uses the same relative path
(plan §6.1): steps/<N>_<step>/<id>_<slug>/{runs|reduced|raw}/<case>_<jobid>/.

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
    for f in sorted(STEPS.glob('*/*/runs.csv')):
        with open(f) as fh:
            out += list(csv.DictReader(fh))
    return out


SCRATCH = '/anvil/scratch/x-mjalabert/JFM_campaign'
PROJECT = '/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign'
GRANITE = '/nsf/access/bkhy/mjalabert/JFM_campaign'   # Globus collection "NCSA Granite" a6444820-30dd-4cf0-bb6b-4b2acc0bf62d (0d)


def aliases(r):
    """Other names of a run, given in its notes as `aka=<name>` (e.g. aka=cut24, sub-step 0b)."""
    return [w[4:].strip(';,') for w in r.get('notes', '').split() if w.startswith('aka=')]


def find(case):
    """All registered runs of a case (or alias), latest first, with their path on each tier."""
    out = []
    for r in rows():
        if r['case'] != case and case not in aliases(r):
            continue
        sub = next(STEPS.glob(f"*/{r['substep']}_*")).relative_to(STEPS)
        rel = f"steps/{sub}"
        name = f"{r['case']}_{r['jobid']}"
        r['paths'] = dict(scratch=r.get('run_dir') or f'{SCRATCH}/{rel}/runs/{name}',
                          # reduced products: on scratch next to the raw run (user, 2026-12-08: no project
                          # space for JFM any more); 0b's reference products keep their recorded project_dir.
                          reduced=r.get('project_dir') or f'{SCRATCH}/{rel}/reduced/{name}',
                          granite=r.get('granite_path') or f'{GRANITE}/{rel}/raw/{name}')
        out.append(r)
    return sorted(out, key=lambda r: r['submitted_utc'], reverse=True)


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
    p.add_argument('--find')
    a = p.parse_args()
    if a.find:
        for r in find(a.find):
            print(f"{r['case']} job {r['jobid']} ({r['substep']}, {r['status']})")
            for tier, path in r['paths'].items():
                print(f'  {tier:8s} {path}')
        return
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
