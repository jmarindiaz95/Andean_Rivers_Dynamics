#!/bin/bash
# Download GloFAS v5 daily discharge, 2015-01 to 2026-11, over all river corridors (resumable; resubmit if it times out).
#   sbatch slurm/glofas.slurm            (from the repository root; needs ~/.cdsapirc)
# Copernicus queues each request, so a month can wait minutes; 143 months may need more than one 4-hour run.
#SBATCH -J glofas
#SBATCH -p htc
#SBATCH -q public
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 0-04:00
#SBATCH -o logs/%x_%j.out
set -euo pipefail
module load mamba/latest
source activate s1env || true
export PATH="${S1ENV:-$HOME/.conda/envs/s1env}/bin:$PATH"
python3 -c "import cdsapi, geopandas" || { echo "s1env not found or cdsapi missing"; exit 1; }
python3 pipeline/glofas_download.py "${GLOFAS_DIR:-/scratch/$USER/ancillary/glofas}" "${START:-2015-01}" "${END:-2026-11}" tiles/tiles_all.gpkg
