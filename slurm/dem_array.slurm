#!/bin/bash
# Copernicus DEM GLO-30 on each tile's 20 m radar grid (needs the tile's events raster).  From the repository root:
#   cat tiles/tiles_all.txt tiles/tiles_ucayali.txt > /scratch/$USER/s1_tiles/all_tile_ids.txt
#   N=$(wc -l < /scratch/$USER/s1_tiles/all_tile_ids.txt); sbatch --array=1-$N%60 slurm/dem_array.slurm
#SBATCH -J dem
#SBATCH -p htc
#SBATCH -q public
#SBATCH -c 1
#SBATCH --mem=6G
#SBATCH -t 0-00:30
#SBATCH -o logs/%x_%A_%a.out
set -euo pipefail
module load mamba/latest
source activate s1env || true
export PATH="${S1ENV:-$HOME/.conda/envs/s1env}/bin:$PATH"
ROOT=${ROOT:-/scratch/$USER/s1_tiles}
TILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${TILE_LIST:-$ROOT/all_tile_ids.txt}")
[ -z "$TILE" ] && exit 0
python3 pipeline/dem_tile.py "$ROOT/$TILE" "$TILE"
