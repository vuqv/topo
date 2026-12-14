#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT        # edit for your cluster
#SBATCH --partition=YOUR_PARTITION    # edit for your cluster
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=12:00:00
#SBATCH --job-name=ana_omt
#SBATCH --output=analyze_%j.out
# Cv(T), Tm (Cv peak) and P(Q) at Tm for 1JO8 (openmmtools run), MBAR reweighting.
# Run after run.sh has finished. Usage: sbatch analyze.sh
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
# Activate the Python environment that has TOPO, e.g.:  conda activate topo
export JAX_PLATFORMS=cpu   # pymbar uses JAX; avoid CUDA plugin probing on CPU nodes
python ../code/analyze_remd.py --data out/demux --psf out/remd.psf \
    --ref ../setup/1JO8.pdb --domain ../setup/1JO8_domain_topo.yaml \
    --out analysis --equil-frac 0.1

# Folding stability dG(T) -> analysis/stability.csv
python ../code/stability_mbar.py --data out/demux --analysis analysis --temps 298 310
