#!/bin/bash -l
# Repaired P1b pair and strip controls, staged by scripts/make_repair_pair.py
# (October 26: repair24/32 on build_v4; October 30: cut24/32 on build_v6).
# Submit from the stage with --chdir and --export=ALL,VARIANT=<case>.
# Resources per case are in the stage plan.json; the caller sets nodes/time.
# No automatic continuation or requeue. Completed outputs are never reused.
#SBATCH --account=phy250167
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/repair_%j.out
#SBATCH --error=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/repair_%j.err
set -euo pipefail
: "${VARIANT:?set VARIANT}"
case "$VARIANT" in repair24|repair32|strip24r|strip32r|cut24|cut32|strip24c|strip32c) ;; *) exit 2 ;; esac
module purge
module load gcc/11.2.0 openmpi/4.1.6 hdf5/1.10.7 fftw/3.3.8
export OMP_NUM_THREADS=1
campaign_root=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf
stage_dir=$PWD
[[ -f "$stage_dir/plan.json" && -d "$stage_dir/variants/$VARIANT" ]] || { echo "not a repair stage" >&2; exit 2; }
run_dir=$campaign_root/run_${VARIANT}_${SLURM_JOB_ID}
mkdir "$run_dir"
cp "$stage_dir/variants/$VARIANT/parties.inp" "$stage_dir/variants/$VARIANT/p_mobile.inp" \
   "$stage_dir/p_fixed.inp" "$stage_dir/stop.inp" "$stage_dir/case.json" \
   "$stage_dir/Boundary.scenario.h" "$stage_dir/plan.json" "$run_dir/"
cp "$stage_dir/parties" "$run_dir/"
cp "$0" "$run_dir/job_${SLURM_JOB_ID}.sh"
cd "$run_dir"
exec 9> .simulation.lock
flock -n 9 || exit 2
printf '%s %s\n' "$VARIANT" "$(grep -o '"build": "[^"]*"' plan.json)" > case_label.txt
sha256sum parties *.inp Boundary.scenario.h case.json plan.json > run.sha256
scontrol show job "$SLURM_JOB_ID" > slurm_start.txt
limit=$(squeue -h -j "$SLURM_JOB_ID" -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1)+3600*$(n-2); if(n==4) s+=86400*$1; print s}')
[[ "$limit" =~ ^[0-9]+$ ]] || { echo "Cannot read remaining wall time" >&2; exit 2; }
( sleep $(( limit > 1500 ? limit - 1200 : limit / 2 )); printf '1\n' > stop.inp ) &
watchdog=$!
trap 'kill "$watchdog" 2>/dev/null || true' EXIT
srun --kill-on-bad-exit=1 ./parties > run.log 2>&1
