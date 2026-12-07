#!/bin/bash
# 0b: reduce one run with tools/jfm_reduce.py, then verify it (C2, C3).
# sbatch --partition=shared --ntasks=1 --cpus-per-task=16 --mem=32G --time=6:00:00 \
#        --job-name=red_<case> --output=<logs>/red_<case>_%j.out reduce_job.sh RUN_DIR OUT_DIR [extra jfm_reduce args]
#SBATCH --account=phy250167
#SBATCH --no-requeue
set -euo pipefail
PY=/apps/anvil/external/apps/anaconda/2025.06/bin/python3
TOOL=$HOME/PARTIES/PARTIES/JFM_campaign/tools/jfm_reduce.py
RUN=$1; OUT=$2; shift 2
export OMP_NUM_THREADS=1 HDF5_USE_FILE_LOCKING=FALSE
echo "start $(date -u +%FT%TZ) on $(hostname): $RUN -> $OUT"
$PY $TOOL "$RUN" "$OUT" --workers ${SLURM_CPUS_PER_TASK:-8} "$@"
echo "reduced $(date -u +%FT%TZ)"
$PY $TOOL --verify "$RUN" "$OUT"
echo "verified $(date -u +%FT%TZ)"
