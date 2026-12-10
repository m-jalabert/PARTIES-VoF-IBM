#!/usr/bin/env python3
"""Stage one bottle side-study case (3D_PROOF_OF_CONCEPT.md).

    python make_bottle_case.py CASE [--build rho|base] [--ranks N] [--hours H]
                               [--partition debug] [--resume-from RUN_DIR --resume-index K]

Writes $SCRATCH/SIDE_Study_Bottle/stage/<CASE>/ with parties.inp, p_mobile.inp,
p_fixed.inp, stop.inp, case.json and job.sh; submit with `sbatch job.sh` from
that folder. The job runs in runs/<CASE>_<jobid>/ (job-id-unique; the job never
deletes anything) and copies the executable it ran.

Cases
  Small box 2 x 4 x 2, 64 x 128 x 64 (dx = 1/32), 1 sphere R=0.5 + 6 spheres R=0.25:
    T0_legacy_base   4-column rows, global rho_s = 0.9, BASE build (unmodified source)
    T0_legacy_rho    same deck, patched build: must equal T0_legacy_base bit for bit
    T0_5col_rho      5-column rows all 0.9, patched build: must equal T0_legacy_base
    T1_mixed         5-column rows, sphere 0.9 + 6 neutral 1.0, global rho_s = 1.0, to t = 2
    T1_mixed_resume  resume T1_mixed (--resume-from/--resume-index) to t = 1.3
    T1_legacy_resume patched build resumes T0_legacy_base (no rho_s in the file)
    D_heavy/D_neutral/D_light/D_none  one sphere rho 2.0/1.0/0.9 or none, t = 0.05, dense output
  Full box 4 x 8 x 4, 128 x 256 x 128 (dx = 1/32), seed 20261209:
    P2_neutral       all 201 spheres at rho 1.0 (quiescent control)
    P3_single        only the 0.9 sphere
    P4_full_short    the proof-of-concept case, short
    POC_3D_01        the proof-of-concept case, t = 30
    S1_rho09/05/02   one D=0.5 sphere alone at rho 0.9/0.5/0.2, t = 3
    R_test           POC case, releases (rho 0.2) at t = 1, 2, to t = 3
    POC_3D_02        POC case, a release (rho 0.2) every 6, to t = 60
"""
import argparse
import hashlib
import json
import math
import os
import random
import shutil
from pathlib import Path

SCR = Path('/anvil/scratch/x-mjalabert/SIDE_Study_Bottle')
MODULES = 'gcc/11.2.0 openmpi/4.1.6 hdf5/1.10.7 fftw/3.3.8'


def full_rows():
    """The 201 spheres of 3D_PROOF_OF_CONCEPT.md, exactly as constructed there."""
    rng = random.Random(20261209)
    box = (4.0, 8.0, 4.0)
    gap = 2.0 / 32.0
    rows = [(2.0, 1.0, 2.0, 0.5, 0.9)]
    for attempt in range(100000):
        if len(rows) == 201:
            break
        radius = 0.25
        xyz = tuple(rng.uniform(radius + gap, L - radius - gap) for L in box)
        if all(math.dist(xyz, p[:3]) >= radius + p[3] + gap for p in rows):
            rows.append((*xyz, radius, 1.0))
    assert len(rows) == 201
    assert all(min(p[d] - p[3], box[d] - p[d] - p[3]) >= gap
               for p in rows for d in range(3))
    assert all(math.dist(p[:3], q[:3]) >= p[3] + q[3] + gap
               for i, p in enumerate(rows) for q in rows[i + 1:])
    return rows


def small_rows():
    """1 sphere R=0.5 near a rank boundary + 6 R=0.25 spheres, box 2 x 4 x 2, gaps >= 2 dx."""
    rng = random.Random(7)
    box = (2.0, 4.0, 2.0)
    gap = 2.0 / 32.0 * 2  # 2 dx of the old 1/16 grid; kept so the rows do not change
    rows = [(1.0, 1.8, 1.0, 0.5, 0.9)]
    while len(rows) < 7:
        r = 0.25
        xyz = tuple(rng.uniform(r + gap, L - r - gap) for L in box)
        if all(math.dist(xyz, p[:3]) >= r + p[3] + gap for p in rows):
            rows.append((*xyz, r, 1.0))
    return rows


BASE = dict(
    geometry=dict(xmin=0, xmax=4, ymin=0, ymax=8, zmin=0, zmax=4),
    grid=dict(NXM=128, NYM=256, NZM=128, ImportGridFromFile=0),
    simulation=dict(time_max=30, output_time_interval=0.1, default_dt=0.001, max_dt=0.001,
                    constant_dt=0, cfl=0.3, ghost_nodes=3, resume=0, freeze_velocity=0),
    flow=dict(Re=50, dp_dx=0, vel_init_type=0, startup_time=0, startup_velocity='{0,0,0}',
              startup_init=0),
    particle=dict(rho_s=1.0, grav='{0,-10,0}', F_release=-1, e_dry_wall=0.97,
                  e_dry_particles=0.97, Ndt_coll=10, mu_k=0.15, mu_s=0.8, PoissonsRatio=0.22,
                  roughness=0.003, lub_range=2.0, N_forcing_loops=3, N_heating_loops=0,
                  N_impheating_loops=0, D50=0.5, Co=0),
    lsolve=dict(P_CG_ETOL=1e-7, P_CG_MAXIT=300, CG_ETOL=1e-9, CG_MAXIT=120),
    output=dict(output_vfu=0, output_vfv=0, output_vfw=0, output_vfc=1),
)


def case_setup(case):
    """Return (deck overrides, rows, columns, build)."""
    # dx = 1/32 as in the full case: at dx = 1/16 (8 cells per small-sphere diameter) the
    # neutral R=0.25 spheres' rotation is explicitly unstable and blows up in ~20 steps.
    small = dict(geometry=dict(xmax=2, ymax=4, zmax=2), grid=dict(NXM=64, NYM=128, NZM=64))
    if case in ('T0_legacy_base', 'T0_legacy_rho', 'T0_5col_rho', 'T1_legacy_resume'):
        rows = [r[:4] + (0.9,) for r in small_rows()]
        ov = dict(small, simulation=dict(time_max=0.02, output_time_interval=0.01),
                  particle=dict(rho_s=0.9))
        cols = 5 if case == 'T0_5col_rho' else 4
        build = 'base' if case == 'T0_legacy_base' else 'rho'
        if case == 'T1_legacy_resume':
            ov['simulation'] = dict(time_max=0.03, output_time_interval=0.01)
        return ov, rows, cols, build
    if case.startswith('D_'):  # instability diagnostics: one sphere, dense output
        rho = {'D_heavy': 2.0, 'D_neutral': 1.0, 'D_light': 0.9, 'D_none': None}[case]
        rows = [] if rho is None else [(1.0, 1.8, 1.0, 0.5, rho)]
        ov = dict(small, simulation=dict(time_max=0.05, output_time_interval=0.002),
                  particle=dict(rho_s=1.0))
        return ov, rows, 5, 'rho'
    if case in ('T1_mixed', 'T1_mixed_resume'):
        ov = dict(small, simulation=dict(time_max=2.0 if case == 'T1_mixed' else 1.3,
                                         output_time_interval=0.1),
                  particle=dict(rho_s=1.0))
        return ov, small_rows(), 5, 'rho'
    rows = full_rows()
    if case == 'P2_neutral':
        return dict(simulation=dict(time_max=1.0)), [r[:4] + (1.0,) for r in rows], 5, 'rho'
    if case == 'P3_single':
        return dict(simulation=dict(time_max=2.0)), rows[:1], 5, 'rho'
    if case == 'P4_full_short':
        return dict(simulation=dict(time_max=1.0)), rows, 5, 'rho'
    if case == 'POC_3D_01':
        return dict(), rows, 5, 'rho'
    if case.startswith('S1_rho'):  # one D=0.5 sphere rising alone: stability and rise speed
        rho = {'S1_rho09': 0.9, 'S1_rho08': 0.8, 'S1_rho07': 0.7, 'S1_rho06': 0.6,
               'S1_rho05': 0.5, 'S1_rho02': 0.2}[case]
        return (dict(simulation=dict(time_max=3.0)), [(2.0, 1.0, 2.0, 0.25, rho)], 5, 'rho')
    if case in RELEASE:  # periodic release: time_max is set per segment by job.sh
        out = 0.1 if case == 'R_test' else 0.2
        return dict(simulation=dict(output_time_interval=out)), rows, 5, 'rho'
    raise SystemExit(f'unknown case {case}')


# Periodic-release cases (Eckart, 2026-12-10): every `period` time units the neutral
# sphere closest to the bottom centre gets rho_s = `rho` (tools/bottle_release.py).
# rho = 0.2 gives a D = 0.5 sphere the same net buoyant force as the D = 1, 0.9 sphere.
RELEASE = {
    'R_test': dict(period=1.0, t_end=3.0, rho=0.2),
    'POC_3D_02': dict(period=6.0, t_end=60.0, rho=0.2),
}
PYTHON = '/apps/anvil/external/apps/anaconda/2025.06/bin/python3'
TOOLS = Path(__file__).resolve().parent

RELEASE_LOOP = """cp {tools}/bottle_release.py "$run/"
period={period}; t_end={t_end}; rho={rho}
seg=$period
while :; do
  sed -i "s/^time_max = .*/time_max = $seg/" parties.inp
  echo "=== segment to t = $seg at $(date -u +%FT%TZ)" >> run.log
  srun --kill-on-bad-exit=1 ./parties >> run.log 2>&1
  grep -q '^1' stop.inp && {{ echo "stopped by watchdog" >> run.log; break; }}
  awk -v a="$seg" -v b="$t_end" 'BEGIN{{exit !(a+1e-9 >= b)}}' && break
  {python} ./bottle_release.py . --rho "$rho" --expect-time "$seg" >> run.log 2>&1
  sed -i "s/^resume = .*/resume = 1/" parties.inp
  seg=$(awk -v a="$seg" -v p="$period" 'BEGIN{{print a+p}}')
done
echo "exit 0 at $(date -u +%FT%TZ)" >> run.log
"""


def deck_text(ov):
    out = []
    for sec, kv in BASE.items():
        kv = dict(kv, **ov.get(sec, {}))
        out.append(f'[{sec}]')
        out += [f'{k} = {v}' for k, v in kv.items()]
        out.append('')
    return '\n'.join(out)


JOB = """#!/bin/bash -l
# Bottle side study, case {case}. Rendered by docs/SIDE_Study_Bottle/tools/make_bottle_case.py.
#SBATCH --account=phy250167
#SBATCH --job-name=bottle_{case}
#SBATCH --partition={partition}
#SBATCH --nodes={nodes}
#SBATCH --ntasks={ranks}
#SBATCH --time={walltime}
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output={scr}/logs/{case}_%j.out
#SBATCH --error={scr}/logs/{case}_%j.err
set -euo pipefail
module purge
module load {modules}
export OMP_NUM_THREADS=1
stage={stage}
run={scr}/runs/{case}_${{SLURM_JOB_ID}}
mkdir -p {scr}/runs
mkdir "$run"
cp "$stage"/{{parties.inp,p_mobile.inp,p_fixed.inp,stop.inp,case.json,job.sh}} "$run/"
cp {exe} "$run/parties"
cp {build}/Boundary.scenario.h {build}/SOURCE_REVISION_and_patch.diff "$run/"
{resume_copy}cd "$run"
sha256sum parties Boundary.scenario.h *.inp > run.sha256
scontrol show job "$SLURM_JOB_ID" > slurm_start.txt
limit=$(squeue -h -j "$SLURM_JOB_ID" -o %L | awk -F'[-:]' '{{n=NF; s=$n+60*$(n-1)+3600*$(n-2); if(n==4) s+=86400*$1; print s}}')
( sleep $(( limit > 1500 ? limit - 900 : limit / 2 )); printf '1\\n' > stop.inp ) &
watchdog=$!
trap 'kill "$watchdog" 2>/dev/null || true' EXIT
{run_cmd}"""

SINGLE_RUN = """srun --kill-on-bad-exit=1 ./parties > run.log 2>&1
echo "exit $? at $(date -u +%FT%TZ)" >> run.log
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case')
    ap.add_argument('--ranks', type=int, default=8)
    ap.add_argument('--hours', type=float, default=0.5)
    ap.add_argument('--partition', default='debug')
    ap.add_argument('--resume-from', type=Path)
    ap.add_argument('--resume-index', type=int)
    a = ap.parse_args()

    ov, rows, cols, build = case_setup(a.case)
    resume_copy = ''
    if a.resume_from:
        k = a.resume_index
        src = a.resume_from.resolve()
        need = [f'Data_{k}.h5', f'Particle_{k}.h5', f'Resume_{k}.h5']
        for f in need:
            if not (src / f).exists():
                raise SystemExit(f'missing {src / f}')
        ov.setdefault('simulation', {})['resume'] = 1
        resume_copy = ''.join(f'cp {src / f} "$run/"\n' for f in need)
        resume_copy += f'ln -s Resume_{k}.h5 "$run/Resume.h5"\n'

    stage = SCR / 'stage' / a.case
    if stage.exists():
        shutil.rmtree(stage)  # stage folders are regenerable; runs/ is never touched
    stage.mkdir(parents=True)
    (SCR / 'logs').mkdir(exist_ok=True)
    (stage / 'parties.inp').write_text(deck_text(ov))
    lines = [str(len(rows))]
    for r in rows:
        vals = r[:4] if cols == 4 else r[:5]
        lines.append(' '.join(repr(float(v)) for v in vals))
    (stage / 'p_mobile.inp').write_text('\n'.join(lines) + '\n')
    (stage / 'p_fixed.inp').write_text('0\n')
    (stage / 'stop.inp').write_text('0\n')

    bdir = SCR / 'builds' / f'build_{build}'
    exe = bdir / 'parties'
    nodes = max(1, math.ceil(a.ranks / 128))
    h = int(a.hours)
    m = int(round((a.hours - h) * 60))
    meta = dict(case=a.case, build=str(bdir),
                exe_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                ranks=a.ranks, nodes=nodes, partition=a.partition, hours=a.hours,
                n_particles=len(rows), columns=cols,
                resume_from=str(a.resume_from) if a.resume_from else None,
                resume_index=a.resume_index, release=RELEASE.get(a.case),
                p_mobile_sha256=hashlib.sha256((stage / 'p_mobile.inp').read_bytes()).hexdigest())
    (stage / 'case.json').write_text(json.dumps(meta, indent=1) + '\n')
    (stage / 'job.sh').write_text(JOB.format(
        case=a.case, partition=a.partition, nodes=nodes, ranks=a.ranks,
        walltime=f'{h:02d}:{m:02d}:00', scr=SCR, modules=MODULES, stage=stage, exe=exe,
        build=bdir, resume_copy=resume_copy,
        run_cmd=(RELEASE_LOOP.format(tools=TOOLS, python=PYTHON, **RELEASE[a.case])
                 if a.case in RELEASE else SINGLE_RUN)))
    print(stage)


if __name__ == '__main__':
    main()
