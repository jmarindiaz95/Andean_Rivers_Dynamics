"""Make corridor tiles for one river: union of its valley polygons + buffer, cut into a fixed 20 km grid (EPSG:32718).
Usage: python3 make_tiles.py VALLEYS.shp RIVER_FIELD RIVER_NAME PREFIX [BUFFER_KM=5] [TILE_KM=20]
Writes tiles_<prefix>.gpkg (tile_id, river, corr_km2) and tiles_<prefix>.txt (one tile_id per line, for the Slurm array).
The tile grid is fixed in space, so tiles do not move when valley units are redrawn: only the corridor edge changes."""
import sys, os, numpy as np, geopandas as gpd
from shapely.geometry import box
os.environ.setdefault("SHAPE_RESTORE_SHX", "YES")
V, FIELD, NAME, PREFIX = sys.argv[1:5]; BUF = float(sys.argv[5]) if len(sys.argv) > 5 else 5; S = (float(sys.argv[6]) if len(sys.argv) > 6 else 20) * 1000
g = gpd.read_file(V).to_crs(32718); corr = g[g[FIELD] == NAME].union_all().buffer(BUF * 1000)
xmin, ymin, xmax, ymax = corr.bounds; rows = []
for x in np.arange(np.floor(xmin / S) * S, xmax, S):
    for y in np.arange(np.floor(ymin / S) * S, ymax, S):
        part = box(x, y, x + S, y + S).intersection(corr)
        if part.area > 1e6: rows.append(dict(tile_id=f"{PREFIX.upper()}_{int(x/1000)}_{int(y/1000)}", river=NAME, corr_km2=round(part.area / 1e6, 1), geometry=part))
t = gpd.GeoDataFrame(rows, crs=32718); t.to_file(f"tiles_{PREFIX.lower()}.gpkg")
open(f"tiles_{PREFIX.lower()}.txt", "w").write("\n".join(t.tile_id) + "\n")
print(f"{len(t)} tiles, corridor {t.corr_km2.sum():.0f} km2 -> tiles_{PREFIX.lower()}.gpkg / .txt")
