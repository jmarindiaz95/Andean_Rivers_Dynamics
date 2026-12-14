"""Copernicus DEM GLO-30 for one tile, on the tile's 20 m radar grid (Planetary Computer, no account needed).
Usage: python3 pipeline/dem_tile.py TILE_DIR TILE_ID
Reads the tile grid from TILE_DIR/out_TILE_ID/events_*.tif (same CRS, transform, shape), mosaics the 1-degree
Copernicus DEM tiles covering it with bilinear resampling and writes TILE_DIR/dem_cop30_20m.tif (float32 m, nodata -9999).
Copernicus DEM is a surface model (includes canopy height in forest); valley metrics use relative heights along the floodplain."""
import sys, os, glob, numpy as np, rasterio, pystac_client, planetary_computer as pc
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
from rasterio.warp import transform_bounds
D, T = sys.argv[1:3]; out = os.path.join(D, "dem_cop30_20m.tif")
if os.path.exists(out): print(T, "dem exists"); sys.exit(0)
ref = glob.glob(os.path.join(D, f"out_{T}", "events_o*.tif"))
if not ref: sys.exit(f"{T}: no events raster yet")
r = rasterio.open(ref[0]); b4326 = transform_bounds(r.crs, "EPSG:4326", *r.bounds, densify_pts=21)
cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
items = list(cat.search(collections=["cop-dem-glo-30"], bbox=b4326).items())
if not items: sys.exit(f"{T}: no DEM items")
acc = np.zeros((r.height, r.width), np.float64); cnt = np.zeros_like(acc)
for it in items:
    with rasterio.open(it.assets["data"].href) as s, WarpedVRT(s, crs=r.crs, transform=r.transform, width=r.width, height=r.height,
                                                              resampling=Resampling.bilinear, src_nodata=s.nodata, nodata=np.nan) as v:
        a = v.read(1).astype("float64"); ok = np.isfinite(a); acc[ok] += a[ok]; cnt[ok] += 1
dem = np.where(cnt > 0, acc / np.maximum(cnt, 1), -9999).astype("float32")
p = r.profile.copy(); p.update(count=1, dtype="float32", nodata=-9999, compress="deflate", predictor=3)
with rasterio.open(out + ".part", "w", **p) as d: d.write(dem, 1)
os.replace(out + ".part", out); print(T, "dem ok", len(items), "source tiles", f"{(cnt > 0).mean():.0%} covered")
