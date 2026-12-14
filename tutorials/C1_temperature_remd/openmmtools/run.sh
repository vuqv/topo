#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT        # edit for your cluster
#SBATCH --partition=YOUR_PARTITION    # edit for your cluster
#SBATCH --nodes=1
#SBATCH --ntasks=10
#SBATCH --cpus-per-task=1
#SBATCH --mem=14gb
#SBATCH --time=14-00:00:00
#SBATCH --job-name=remd_1JO8_omt
#SBATCH --output=remd_1JO8_omt_%j.out
# openmmtools parallel tempering for 1JO8: 10 replicas (1 MPI rank each), 280-400 K
# geometric ladder, 3000-step iterations, 100000 iterations. Usage: sbatch run.sh [restart]
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
# Activate the Python environment that has TOPO, e.g.:  conda activate topo
export OPENMM_CPU_THREADS=1
export PYTHONUNBUFFERED=1
CYCLES=${CYCLES:-100000}
RESTART=""; [ "${1:-}" = "restart" ] && RESTART="--restart"

mpirun -np $SLURM_NTASKS \
    python ../code/remd_openmmtools.py -f ../setup/md.ini \
    --tmin 280 --tmax 400 --nreplicas 10 --exchange-interval 3000 \
    --cycles $CYCLES --checkpoint-interval 100 --max-hours 330 $RESTART \
    2>&1 | grep --line-buffered -vE "help message|orte_base_help" | tee "seg_${SLURM_JOB_ID}.log"

if cat "seg_${SLURM_JOB_ID}.log" | grep -q "Resubmit with --restart"; then
    sbatch run.sh restart
    exit 0
fi

# Finished: demux to per-temperature DCDs + energies table (same format as scratch).
if cat "seg_${SLURM_JOB_ID}.log" | grep -q "^Done. NetCDF"; then
    python ../code/export_openmmtools.py out/remd_remd.nc --psf out/remd.psf -o out/demux
fi
