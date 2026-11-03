#!/bin/bash -l
# dev4-dev7 (October 25-30, 2026): B.3 P1b grain-support repair tests, staged
# by scripts/make_dev4.py, make_dev5.py, make_dev6.py or make_dev7.py.  Submit
# from the stage with --chdir and
# --export=ALL,ARMS=a|b[,TAG=dev5|dev6|dev6s|dev7|dev7s] (TAG defaults to dev4;
# dev6s and dev7s are the smoke stages).
# Each arm runs in its own directory under <TAG><ARMS>_<jobid>; nothing is
# reused or deleted.  No continuation or requeue.
#SBATCH --account=phy250167
#SBATCH --nodes=2
#SBATCH --ntasks=256
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/dev4_%j.out
#SBATCH --error=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/logs/dev4_%j.err
set -uo pipefail
: "${ARMS:?set ARMS=a or ARMS=b}"
TAG=${TAG:-dev4}
case "$ARMS" in a|b) ;; *) exit 2 ;; esac
case "$TAG" in dev4|dev5|dev6|dev6s|dev7|dev7s) ;; *) exit 2 ;; esac
module purge
module load gcc/11.2.0 openmpi/4.1.6 hdf5/1.10.7 fftw/3.3.8
export OMP_NUM_THREADS=1
ROOT=/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf
STAGE=$PWD
[[ -f "$STAGE/plan.json" && -f "$STAGE/arms_$ARMS.txt" ]] || { echo "not a $TAG stage" >&2; exit 2; }
OUT=$ROOT/${TAG}${ARMS}_${SLURM_JOB_ID}
mkdir "$OUT"
cp "$STAGE/plan.json" "$STAGE/arms_$ARMS.txt" "$STAGE"/*.py "$OUT/"
cp "$0" "$OUT/job_${SLURM_JOB_ID}.sh"
while read -r name build ranks; do
    [[ -n "$name" ]] || continue
    d=$OUT/$name
    mkdir "$d"
    cp "$STAGE/decks/$name"/*.inp "$d/"
    cp "$ROOT/$build/parties" "$d/parties"
    sha256sum "$d/parties" "$d"/*.inp > "$d/run.sha256"
    ( cd "$d" && if srun --exact -n "$ranks" ./parties > run.log 2>&1; then echo "$name ok"; else echo "$name FAILED"; fi >> "$OUT/status.txt" ) &
done < "$STAGE/arms_$ARMS.txt"
wait
echo "all arms finished" >> "$OUT/status.txt"
