#!/usr/bin/env python3
"""Stage and submit one JFM case built by jfm_case.py (sub-step 0a).

    python jfm_submit.py --case-dir <jfm_case.py output> --substep 0a \
        --nodes 5 --hours 0.67 [--partition wholenode] [--dry-run] [--control]

* Copies the decks and the frozen build (sha256-checked against
  builds/build_jfm_v6/SHA256SUMS) into a new stage directory.
* Renders tools/job_template.sh, submits with sbatch from the stage.
* Scratch layout (same relative path on every tier, plan §6.1):
  /anvil/scratch/x-mjalabert/JFM_campaign/steps/<N>_<step>/<id>_<slug>/
      stage/<case>_<UTC stamp>/   runs/<case>_<jobid>/   logs/<case>_<jobid>.out|.err
* Appends a row to steps/*/<substep>_*/runs.csv.
* Refuses a case whose earlier run is not reduced (status != reduced/archived/
  raw-deleted/failed), unless --force-new "<reason>".
--control submits <case-dir>/strip instead (case name <case>_ctrl, 1 node, 8 ranks).
--dry-run stages and renders but does not call sbatch.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = HERE.parent / 'steps'
SCRATCH = Path('/anvil/scratch/x-mjalabert/JFM_campaign')
BUILD = Path('/anvil/projects/x-phy250167/NASA-JPL/JFM_campaign/builds/build_jfm_v6')
COLUMNS = ['case', 'group', 'substep', 'jobid', 'status', 'submitted_utc', 'partition', 'nodes', 'ranks',
           'wall_hours', 'su_estimate', 'su_used', 'build_sha256', 'stage_dir', 'run_dir', 'project_dir',
           'granite_path', 'globus_task', 'tar_parts', 'archived_bytes', 'health', 'params_json', 'notes']
DONE = {'reduced', 'archived', 'raw-deleted', 'failed', 'smoke-deleted'}


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def substep_dir(substep):
    hits = sorted(STEPS.glob(f'*/{substep}_*'))
    if len(hits) != 1:
        raise SystemExit(f'expected one steps/*/{substep}_* folder, found {hits}')
    return hits[0]


def all_rows():
    rows = []
    for f in STEPS.glob('*/*/runs.csv'):
        with open(f) as fh:
            rows += list(csv.DictReader(fh))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--case-dir', required=True, type=Path)
    p.add_argument('--substep', required=True)
    p.add_argument('--nodes', type=int, default=5)
    p.add_argument('--hours', type=float, required=True)
    p.add_argument('--partition', default='wholenode')
    p.add_argument('--control', action='store_true')
    p.add_argument('--force-new', default=None)
    p.add_argument('--dry-run', action='store_true')
    p.add_argument('--notes', default='')
    a = p.parse_args()

    rec = json.loads((a.case_dir / 'case.json').read_text())
    case, group = rec['case'], rec['group']
    src = a.case_dir
    nodes, ranks = a.nodes, 128 * a.nodes
    if a.control:
        case, src, nodes, ranks = case + '_ctrl', a.case_dir / 'strip', 1, 8
        if a.partition == 'wholenode':
            a.partition = 'shared'
    open_runs = [r for r in all_rows() if r['case'] == case and r['status'] not in DONE]
    if open_runs and not a.force_new:
        raise SystemExit(f'{case} already has an unreduced run {open_runs[0]["jobid"]}; use --force-new "<reason>"')

    sums = dict(reversed(l.split()) for l in (BUILD / 'SHA256SUMS').read_text().splitlines())
    if sha256(BUILD / 'parties') != sums['parties']:
        raise SystemExit('build_jfm_v6/parties does not match its SHA256SUMS')
    stamp = dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    sdir = SCRATCH / substep_dir(a.substep).relative_to(STEPS.parent)
    stage = sdir / 'stage' / f'{case}_{stamp}'
    stage.mkdir(parents=True)
    for f in ('parties.inp', 'p_mobile.inp', 'p_fixed.inp', 'stop.inp', 'Boundary.scenario.h'):
        shutil.copy2(src / f, stage / f)
    shutil.copy2(a.case_dir / 'case.json', stage / 'case.json')
    if (src / 'resume.list').exists():                  # R1-type continuation: the job copies these
        shutil.copy2(src / 'resume.list', stage / 'resume.list')
    shutil.copy2(BUILD / 'parties', stage / 'parties')
    su_est = rec['cost']['SU_estimate'] if not a.control else 0.5
    plan = dict(case=case, group=group, substep=a.substep, build=str(BUILD), build_sha256=sums['parties'],
                partition=a.partition, nodes=nodes, ranks=ranks, wall_hours=a.hours,
                su_cap=round(nodes * 128 * a.hours, 1) if a.partition in ('wholenode', 'wide') else round(ranks * a.hours, 1),
                su_estimate=su_est, staged_utc=stamp, force_new=a.force_new)
    (stage / 'plan.json').write_text(json.dumps(plan, indent=2) + '\n')
    log_dir = sdir / 'logs'
    log_dir.mkdir(parents=True, exist_ok=True)
    run_root = sdir / 'runs'
    job = (HERE / 'job_template.sh').read_text()
    for k, v in dict(CASE=case, GROUP=group, SUBSTEP=a.substep, LOG_DIR=log_dir, RUN_ROOT=run_root).items():
        job = job.replace(f'@{k}@', str(v))
    assert '@' not in job.replace('@anvil', ''), 'unrendered placeholder'
    (stage / 'job.sh').write_text(job)
    (stage / 'job.sh').chmod(0o755)

    h, m = int(a.hours), int(round((a.hours % 1) * 60))
    if h >= 24 or (h == 0 and m == 0):
        raise SystemExit('wall time must be between 1 min and 24 h')
    cmd = ['sbatch', '--parsable', f'--partition={a.partition}', f'--nodes={nodes}', f'--ntasks={ranks}',
           f'--time={h:02d}:{m:02d}:00', f'--job-name=jfm_{case}', f'--chdir={stage}', str(stage / 'job.sh')]
    if a.dry_run:
        print('DRY RUN, not submitted:', ' '.join(cmd))
        return
    jobid = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.strip().split(';')[0]
    row = dict.fromkeys(COLUMNS, '')
    row.update(case=case, group=group, substep=a.substep, jobid=jobid, status='queued', submitted_utc=stamp,
               partition=a.partition, nodes=nodes, ranks=ranks, wall_hours=a.hours, su_estimate=round(su_est),
               build_sha256=sums['parties'][:16], stage_dir=str(stage), run_dir=str(run_root / f'{case}_{jobid}'),
               params_json=json.dumps(rec['parameters'], separators=(',', ':')), notes=a.notes)
    f = substep_dir(a.substep) / 'runs.csv'
    new = not f.exists()
    with open(f, 'a', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        if new:
            w.writeheader()
        w.writerow(row)
    print(f'submitted {case} as job {jobid}; run dir {row["run_dir"]}')


if __name__ == '__main__':
    main()
