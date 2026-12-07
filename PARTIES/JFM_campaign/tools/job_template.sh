#!/bin/bash -l
# JFM campaign job, rendered by tools/jfm_submit.py from tools/job_template.sh.
# Case @CASE@ (group @GROUP@, sub-step @SUBSTEP@). Submit from the stage directory.
# Rules: job-id-unique run directory, plain mkdir (the job never deletes anything), one simulation
# per directory (flock), stop-file watchdog before the wall limit, no requeue.
#SBATCH --account=phy250167
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output=@LOG_DIR@/@CASE@_%j.out
#SBATCH --error=@LOG_DIR@/@CASE@_%j.err
set -euo pipefail
module purge
module load gcc/11.2.0 openmpi/4.1.6 hdf5/1.10.7 fftw/3.3.8
export OMP_NUM_THREADS=1
stage_dir=$PWD
[[ -f "$stage_dir/plan.json" && -f "$stage_dir/parties.inp" ]] || { echo "not a JFM stage" >&2; exit 2; }
run_dir=@RUN_ROOT@/@CASE@_${SLURM_JOB_ID}
mkdir -p "$(dirname "$run_dir")"
mkdir "$run_dir"
cp "$stage_dir"/{parties.inp,p_mobile.inp,p_fixed.inp,stop.inp,Boundary.scenario.h,case.json,plan.json,parties} "$run_dir/"
cp "$0" "$run_dir/job_${SLURM_JOB_ID}.sh"
if [[ -f "$stage_dir/resume.list" ]]; then          # continuation: copy the restart files (source is read only)
  cp "$stage_dir/resume.list" "$run_dir/"
  while read -r src dst; do cp "$src" "$run_dir/$dst"; done < "$stage_dir/resume.list"
fi
cd "$run_dir"
exec 9> .simulation.lock
flock -n 9 || { echo "another simulation holds $run_dir" >&2; exit 2; }
printf '%s %s\n' "@CASE@" "$(sha256sum parties | cut -c1-16)" > case_label.txt
sha256sum parties *.inp Boundary.scenario.h case.json plan.json > run.sha256
if [[ "${JFM_DRYRUN:-0}" == 1 ]]; then echo "dry run: staged $run_dir"; exit 0; fi
scontrol show job "$SLURM_JOB_ID" > slurm_start.txt
limit=$(squeue -h -j "$SLURM_JOB_ID" -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1)+3600*$(n-2); if(n==4) s+=86400*$1; print s}')
[[ "$limit" =~ ^[0-9]+$ ]] || { echo "Cannot read remaining wall time" >&2; exit 2; }
( sleep $(( limit > 1500 ? limit - 1200 : limit / 2 )); printf '1\n' > stop.inp ) &
watchdog=$!
trap 'kill "$watchdog" 2>/dev/null || true' EXIT
srun --kill-on-bad-exit=1 ./parties > run.log 2>&1
