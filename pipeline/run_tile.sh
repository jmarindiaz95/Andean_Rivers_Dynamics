#!/bin/bash
# Process one corridor tile end to end: polygon -> Sentinel-1 download -> composites, classes, events.
# Usage: bash run_tile.sh TILES_GPKG TILE_ID OUTROOT [THREADS] [KEEP_RAW=1|0]
# FORCE=1: reprocess a finished tile from its raw clips (no download), e.g. with POOLED_CORRECTION and REBUILD_FROM set.
# Output: OUTROOT/TILE_ID/out_TILE_ID/{classes_oNNN_monthly.tif, events_oNNN.tif, monthly_oNNN/, summary.json, ...}
set -euo pipefail
TILES=$(readlink -f "$1"); TILE=$2; ROOT=$(readlink -f "$3"); THREADS=${4:-8}; KEEP_RAW=${5:-1}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$ROOT/$TILE" && cd "$ROOT/$TILE"
if [ "${FORCE:-0}" = "1" ]; then
  [ -d "s1_$TILE" ] || { echo "$TILE: FORCE needs raw clips in s1_$TILE"; exit 1; }
  python3 "$HERE/s1_window_pipeline.py" "$TILE" none > pipeline_reprocess.log 2>&1
  touch DONE; echo "$TILE reprocessed"; exit 0
fi
[ -f DONE ] && { echo "$TILE already done"; exit 0; }
python3 -c "
import geopandas as gpd, sys
t=gpd.read_file('$TILES'); s=t[t.tile_id=='$TILE']
assert len(s)==1, 'tile not found'
if 'epsg' in s.columns: s=s.to_crs(int(s.epsg.iloc[0]))
s.to_file('pilot_$TILE.gpkg')"
# download (resumable; second pass retries failures)
python3 "$HERE/s1_window_download.py" "$THREADS" "$TILE" > download.log 2>&1 || true
python3 "$HERE/s1_window_download.py" 4 "$TILE" >> download.log 2>&1 || true
if ! grep -q "FINISHED" download.log; then echo "$TILE download failed"; exit 1; fi
if grep -q "^0 items" download.log; then echo "$TILE has no Sentinel-1 items"; touch DONE; exit 0; fi
python3 "$HERE/s1_window_pipeline.py" "$TILE" none > pipeline.log 2>&1
[ "$KEEP_RAW" = "0" ] && rm -rf "s1_$TILE"
touch DONE
echo "$TILE done"
