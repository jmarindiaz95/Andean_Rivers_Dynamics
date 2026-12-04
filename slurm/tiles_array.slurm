#!/bin/bash
# One Sentinel-1 corridor tile per array task.  Submit with:  sbatch --array=1-141%20 slurm/tiles_array.slurm tiles/tiles_ucayali.gpkg   (run from the repository root)
#SBATCH -J s1tiles
#SBATCH -p general
#SBATCH -q public
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -t 0-06:00
#SBATCH -o logs/%x_%A_%a.out
set -euo pipefail
TILES=${1:-tiles/tiles_ucayali.gpkg}
ROOT=${ROOT:-/scratch/$USER/s1_tiles}
KEEP_RAW=${KEEP_RAW:-1}
module load mamba/latest
source activate s1env
TILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${TILES%.gpkg}.txt")
echo "task $SLURM_ARRAY_TASK_ID -> $TILE"
bash pipeline/run_tile.sh "$TILES" "$TILE" "$ROOT" 8 "$KEEP_RAW"
