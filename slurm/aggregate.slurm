#!/bin/bash
# Aggregate per-pixel tile results to any unit layer.  sbatch slurm/aggregate.slurm UNITS.shp FIELD OUTDIR   (run from the repository root)
#SBATCH -J s1agg
#SBATCH -p general
#SBATCH -q public
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 0-08:00
#SBATCH -o logs/%x_%j.out
module load mamba/latest
source activate s1env
python3 pipeline/aggregate_units.py "$1" "$2" "${ROOT:-/scratch/$USER/s1_tiles}" "$3"
