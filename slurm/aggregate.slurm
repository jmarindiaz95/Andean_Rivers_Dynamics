#!/bin/bash
# Aggregate per-pixel tile results to any unit layer.  sbatch slurm/aggregate.slurm UNITS.shp FIELD OUTDIR   (run from the repository root)
#SBATCH -J s1agg
#SBATCH -p public
#SBATCH -q public
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 0-08:00
#SBATCH -o logs/%x_%j.out
module load mamba/latest
source activate s1env || true
# use the environment's Python directly (activation can silently fail in batch jobs)
export PATH="${S1ENV:-$HOME/.conda/envs/s1env}/bin:$PATH"
python3 -c "import geopandas, rasterio, pystac_client" || { echo "s1env not found: set S1ENV=/path/to/env"; exit 1; }
python3 pipeline/aggregate_units.py "$1" "$2" "${ROOT:-/scratch/$USER/s1_tiles}" "$3"
