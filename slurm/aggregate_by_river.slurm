#!/bin/bash
# Aggregate one river per array task.  From the repository root:
#   sbatch --array=1-16 slurm/aggregate_by_river.slurm UNITS.shp UNIT_FIELD RIVER_FIELD OUTDIR
# Rivers are read from RIVER_FIELD in the unit layer (sorted); results go to OUTDIR/<river>/unit_metrics.csv.
# Combine afterwards with:  python3 -c "import pandas as pd,glob; pd.concat([pd.read_csv(f).assign(river=f.split('/')[-2]) for f in glob.glob('OUTDIR/*/unit_metrics.csv')]).to_csv('OUTDIR/all_unit_metrics.csv',index=False)"
#SBATCH -J s1aggr
#SBATCH -p public
#SBATCH -q public
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 0-12:00
#SBATCH -o logs/%x_%A_%a.out
set -euo pipefail
UNITS=$1; FIELD=$2; RFIELD=$3; OUT=$4
module load mamba/latest
source activate s1env || true
# use the environment's Python directly (activation can silently fail in batch jobs)
export PATH="${S1ENV:-$HOME/.conda/envs/s1env}/bin:$PATH"
python3 -c "import geopandas, rasterio, pystac_client" || { echo "s1env not found: set S1ENV=/path/to/env"; exit 1; }
RIVER=$(python3 -c "
import geopandas as gpd; r=sorted(gpd.read_file('$UNITS')['$RFIELD'].dropna().astype(str).unique())
i=$SLURM_ARRAY_TASK_ID-1; print(r[i] if i < len(r) else '')")
[ -z "$RIVER" ] && { echo "no river for task $SLURM_ARRAY_TASK_ID"; exit 0; }
echo "task $SLURM_ARRAY_TASK_ID -> $RIVER"
UNIT_FILTER="$RFIELD=$RIVER" python3 pipeline/aggregate_units.py "$UNITS" "$FIELD" "${ROOT:-/scratch/$USER/s1_tiles}" "$OUT/$RIVER"
