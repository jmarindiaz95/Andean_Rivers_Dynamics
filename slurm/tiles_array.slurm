#!/bin/bash
# One Sentinel-1 corridor tile per array task. TILE_LIST=file.txt runs a subset (ids from TILES).
# Reprocess finished tiles from raw clips: FORCE=1 POOLED_CORRECTION=... REBUILD_FROM=202504 TILE_LIST=... sbatch ...
# Submit with:  sbatch --array=1-141%20 slurm/tiles_array.slurm tiles/tiles_ucayali.gpkg   (run from the repository root)
#SBATCH -J s1tiles
#SBATCH -p public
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
source activate s1env || true
# use the environment's Python directly (activation can silently fail in batch jobs)
export PATH="${S1ENV:-$HOME/.conda/envs/s1env}/bin:$PATH"
python3 -c "import geopandas, rasterio, pystac_client" || { echo "s1env not found: set S1ENV=/path/to/env"; exit 1; }
LINE=$((SLURM_ARRAY_TASK_ID + ${OFFSET:-0}))
TILE=$(sed -n "${LINE}p" "${TILE_LIST:-${TILES%.gpkg}.txt}")
[ -z "$TILE" ] && { echo "no tile on line $LINE"; exit 0; }
echo "task $SLURM_ARRAY_TASK_ID (line $LINE) -> $TILE"
bash pipeline/run_tile.sh "$TILES" "$TILE" "$ROOT" 8 "$KEEP_RAW"
