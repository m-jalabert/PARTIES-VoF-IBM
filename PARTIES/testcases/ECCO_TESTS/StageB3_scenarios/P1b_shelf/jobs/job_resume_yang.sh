#!/bin/bash -l
#SBATCH --job-name=P1b_yang_resume
#SBATCH --account=phy250167
#SBATCH --partition=wholenode
#SBATCH --nodes=5
#SBATCH --ntasks=640
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --mem=240000M
#SBATCH --time=07:30:00
#SBATCH --time-min=05:00:00
#SBATCH --output=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/resume_%j.out
#SBATCH --error=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/resume_%j.err
set -euo pipefail
module purge
module load gcc/11.2.0 openmpi/4.1.6 hdf5/1.10.7 fftw/3.3.8
export OMP_NUM_THREADS=1
run_dir=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/run_p1b_yang_21021157
cd "$run_dir"
exec 9> .continuation.lock
flock -n 9 || { echo "Another continuation owns this run directory" >&2; exit 1; }
# The submission depends on the first segment exiting successfully. Verify the
# complete checkpoint and matching data/particle state before touching the deck.
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 - <<'CHECKPOINT'
from pathlib import Path
import h5py
with h5py.File('Resume.h5', 'r') as f:
    t = float(f['time'][0])
    n = abs(int(f['noutput'][0]))
    if not 0 < t < 20.5:
        raise RuntimeError(f'Expected a partial Yang checkpoint, got t={t}')
    step = int(f['ntime'][0])
for name in (f'Data_{n}.h5', f'Particle_{n}.h5'):
    with h5py.File(name, 'r') as f:
        tf = float(f['time'][0])
        if abs(tf - t) > 1e-10:
            raise RuntimeError(f'{name}: time {tf} does not match checkpoint {t}')
print(f'Resuming t={t}, step={step}, checkpoint index={n}')
p = Path('parties.inp')
old = p.read_text()
Path(f'parties_before_resume_{__import__("os").environ["SLURM_JOB_ID"]}.inp').write_text(old)
import re
new, count = re.subn(r'^resume\s*=\s*[01]\s*$', 'resume = 1', old, flags=re.M)
if count != 1:
    raise RuntimeError('Expected exactly one resume setting')
p.write_text(new)
CHECKPOINT
printf '0\n' > stop.inp
scontrol show job "$SLURM_JOB_ID" > "slurm_resume_${SLURM_JOB_ID}.txt"
cp "$0" "job_resume_${SLURM_JOB_ID}.sh"  # $0 is the spooled copy of this exact script
sha256sum parties parties.inp > "resume_${SLURM_JOB_ID}.sha256"
# Use the scheduler's actual time limit (backfill can shorten --time-min jobs).
limit=$(squeue -h -j "$SLURM_JOB_ID" -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1)+3600*$(n-2); if(n==4) s+=86400*$1; print s}')
[[ "$limit" =~ ^[0-9]+$ ]] || { echo "Cannot read remaining wall time" >&2; exit 1; }
( sleep $(( limit > 1500 ? limit - 1200 : limit / 2 )); printf '1\n' > stop.inp ) &
watchdog=$!
trap 'kill "$watchdog" 2>/dev/null || true' EXIT
if [[ -f run.log && ! -L run.log ]]; then mv run.log run_21021157.log; fi
ln -sfn "run_resume_${SLURM_JOB_ID}.log" run.log
srun ./parties > "run_resume_${SLURM_JOB_ID}.log" 2>&1
/apps/anvil/external/apps/anaconda/2025.06/bin/python3 analyze_profiles.py . --output "budgets_${SLURM_JOB_ID}" > "budget_stdout_${SLURM_JOB_ID}.json" || true
