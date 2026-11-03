#!/bin/bash -l
# Staged bounded Yang P2/control. Submit with --chdir pointing at the stage.
# Whole-node P2: 5 nodes, 640 ranks, 18 h => 11,520 SU cap.
# Strip control: shared, 1 node, 8 ranks, 15 min => 2 SU cap.
# No automatic continuation or requeue. Completed outputs are never reused.
#SBATCH --account=phy250167
#SBATCH --cpus-per-task=1
#SBATCH --output=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/yang_bounded_%j.out
#SBATCH --error=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/yang_bounded_%j.err
set -euo pipefail
: "${VARIANT:?set VARIANT}"
case "$VARIANT" in p2_yang_short|strip32_yang_short) ;; *) exit 2 ;; esac
module purge
module load gcc/11.2.0 openmpi/4.1.6 hdf5/1.10.7 fftw/3.3.8
export OMP_NUM_THREADS=1
campaign_root=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf
stage_dir=$campaign_root/submit_yang_p2_20261005
[[ "$PWD" == "$stage_dir" ]] || { echo "Unexpected batch working directory" >&2; exit 2; }
run_dir=$campaign_root/run_${VARIANT}_${SLURM_JOB_ID}
mkdir "$run_dir"
cp "$stage_dir/variants/$VARIANT/parties.inp" "$stage_dir/variants/$VARIANT/p_mobile.inp" \
   "$stage_dir/p_fixed.inp" "$stage_dir/stop.inp" "$stage_dir/case.json" \
   "$stage_dir/Boundary.scenario.h" "$stage_dir/plan.json" "$stage_dir/analyze_profiles.py" "$run_dir/"
cp "$stage_dir/parties" "$stage_dir/manifest.json" "$run_dir/"
cp "$0" "$run_dir/job_${SLURM_JOB_ID}.sh"
cd "$run_dir"
exec 9> .simulation.lock
flock -n 9 || exit 2
printf '%s build_v3\n' "$VARIANT" > case_label.txt
sha256sum parties *.inp Boundary.scenario.h case.json plan.json > run.sha256
scontrol show job "$SLURM_JOB_ID" > slurm_start.txt
limit=$(squeue -h -j "$SLURM_JOB_ID" -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1)+3600*$(n-2); if(n==4) s+=86400*$1; print s}')
[[ "$limit" =~ ^[0-9]+$ ]] || { echo "Cannot read remaining wall time" >&2; exit 2; }
( sleep $(( limit > 1500 ? limit - 1200 : limit / 2 )); printf '1\n' > stop.inp ) &
watchdog=$!
trap 'kill "$watchdog" 2>/dev/null || true' EXIT
srun --kill-on-bad-exit=1 ./parties > run.log 2>&1
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 analyze_profiles.py . --output budgets > budget_stdout.json
# The old profile audit integrates S without phase weighting. Keep it as a
# raw-field diagnostic and explicitly mark it; analyze_yang.py audits capacity.
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 - <<'PY'
import json
from pathlib import Path
p = Path('budgets.json')
b = json.loads(p.read_text())
b['salt_note'] = 'Unweighted integral(S), not Yang conserved salt; audit (C_L+C_S+delta)*S from fields.'
p.write_text(json.dumps(b, indent=2) + '\n')
PY
