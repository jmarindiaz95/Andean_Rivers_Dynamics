"""One non-overlapping tile grid for ALL rivers, so every km2 is downloaded once.
Usage: python3 make_tiles_global.py AREAS.gpkg LAYER RIVER_FIELD OUT_PREFIX [TILE_KM=20] [EXISTING_TILES.gpkg ...]
- Dissolves all river download areas (overlaps at confluences count once), splits the union into 6-degree UTM zone
  bands, and cuts each band into a fixed 20 km grid in that zone's UTM South CRS (EPSG 327zz; also used slightly north
  of the equator, which is valid for UTM South).
- tile_id = Z<zone>_<x_km>_<y_km>; columns: epsg, rivers (all rivers the tile touches), main_river, area_km2, order.
- EXISTING_TILES: earlier tile sets (e.g. tiles_ucayali.gpkg, EPSG:32718 20 km lattice). A new cell whose area lies
  inside an existing tile is dropped (already processed); a cell that extends beyond it is kept (whole cell processed).
- Tiles are ordered river by river, smallest river first, then along the river, so whole rivers finish progressively.
Writes OUT_PREFIX.gpkg (geometry stored in EPSG:4326 with the epsg column) and OUT_PREFIX.txt (tile ids in run order)."""
import sys, os, numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import box
from shapely.ops import unary_union
AREAS, LAYER, FIELD, OUT = sys.argv[1:5]
S = (float(sys.argv[5]) if len(sys.argv) > 5 else 20) * 1000; EXIST = sys.argv[6:]
g = gpd.read_file(AREAS, layer=LAYER).to_crs(4326); g = g[g.geometry.notna() & ~g.geometry.is_empty]
g["geometry"] = g.geometry.make_valid()
union = unary_union(g.geometry)
old = []
for f in EXIST:
    e = gpd.read_file(f)
    old.append(e.to_crs(4326) if e.crs else e)
old = pd.concat(old) if old else None
rows = []
xmin, ymin, xmax, ymax = union.bounds
for z in range(int((xmin + 180) // 6) + 1, int((xmax + 180) // 6) + 2):
    band = box(-180 + (z - 1) * 6, -90, -180 + z * 6, 90).intersection(union)
    if band.is_empty: continue
    epsg = 32700 + z
    bz = gpd.GeoSeries([band], crs=4326).to_crs(epsg).iloc[0]
    rz = g.to_crs(epsg)
    oz = old.to_crs(epsg) if old is not None else None
    bx0, by0, bx1, by1 = bz.bounds
    for x in np.arange(np.floor(bx0 / S) * S, bx1, S):
        for y in np.arange(np.floor(by0 / S) * S, by1, S):
            cell = box(x, y, x + S, y + S); part = cell.intersection(bz)
            if part.is_empty or part.area < 1e6: continue
            if oz is not None:
                cov = oz[oz.intersects(part)]
                if len(cov) and unary_union(cov.geometry).buffer(50).contains(part): continue
            hit = rz[rz.intersects(part)]
            share = hit.geometry.intersection(part).area
            rows.append(dict(tile_id=f"Z{z}_{int(x/1000)}_{int(y/1000)}", epsg=epsg, rivers=",".join(sorted(hit[FIELD].astype(str))),
                             main_river=str(hit[FIELD].values[int(np.argmax(share.values))]), area_km2=round(part.area / 1e6, 1),
                             geometry=gpd.GeoSeries([part], crs=epsg).to_crs(4326).iloc[0]))
t = gpd.GeoDataFrame(rows, crs=4326)
size = t.groupby("main_river").area_km2.sum().sort_values()
c = t.geometry.representative_point()
t["_r"] = t.main_river.map({r: i for i, r in enumerate(size.index)}); t["_s"] = c.y * 1000 + c.x
t = t.sort_values(["_r", "_s"]).drop(columns=["_r", "_s"]).reset_index(drop=True); t["order"] = np.arange(1, len(t) + 1)
t.to_file(f"{OUT}.gpkg"); open(f"{OUT}.txt", "w").write("\n".join(t.tile_id) + "\n")
print(f"{len(t)} tiles, {t.area_km2.sum():,.0f} km2, zones {sorted(t.epsg.unique() - 32700)}")
print(t.groupby("main_river", sort=False).agg(tiles=("tile_id", "size"), km2=("area_km2", "sum")).to_string())
