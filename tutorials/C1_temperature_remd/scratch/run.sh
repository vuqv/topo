#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT        # edit for your cluster
#SBATCH --partition=YOUR_PARTITION    # edit for your cluster
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=14gb
#SBATCH --time=14-00:00:00
#SBATCH --job-name=remd_1JO8
#SBATCH --output=remd_1JO8_%j.out
# Scratch REMD for 1JO8: 10 replicas (1 core each, threads), 280-400 K geometric ladder,
# 3000-step exchange interval, 100000 cycles. Usage: sbatch run.sh [restart]
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
# Activate the Python environment that has TOPO, e.g.:  conda activate topo
export OPENMM_CPU_THREADS=1
export PYTHONUNBUFFERED=1
CYCLES=${CYCLES:-100000}
RESTART=""; [ "${1:-}" = "restart" ] && RESTART="--restart"

python ../code/remd_scratch.py -f ../setup/md.ini \
    --tmin 280 --tmax 400 --nreplicas 10 --exchange-interval 3000 \
    --cycles $CYCLES --seed 1 --checkpoint-every 500 --max-hours 330 $RESTART \
    | tee "seg_${SLURM_JOB_ID}.log"

# Not finished (stopped by --max-hours)? resubmit to continue from the checkpoint.
if cat "seg_${SLURM_JOB_ID}.log" | grep -q "Resubmit with --restart"; then
    sbatch run.sh restart
fi
