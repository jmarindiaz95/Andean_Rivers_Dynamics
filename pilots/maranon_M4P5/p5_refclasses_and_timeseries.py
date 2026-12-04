"""Pilot helper: reference classes from J. Marin's Landsat water masks and Sentinel-1 class time series
for Maranon M4 part 5 (radar pilot, Dec 2026).

Inputs (paths relative to this folder or edit below):
  pilot_M4_part5.gpkg               part 5 polygon (EPSG:32718)
  masks/MOS_MARANON_{1986,2018,2022,2026}.tif   binary water masks (1 = water, 30 m, custom TM), from
      Shared drives/Amazon rivers/Images/JMarin/MOSAICS
  s1_p5/S1RTC_M4P5_<date>_o<orbit>.tif           Sentinel-1 RTC clips (band1 VV, band2 VH, int16 dB*100, nodata -32768)
Outputs:
  p5_refclasses_20m.tif             uint8 class raster on the 20 m radar grid
  s1_p5_inventory_classmedians.csv  per-acquisition median VV/VH per class

Reference classes (codes in p5_refclasses_20m.tif):
  0 outside polygon or excluded mask artifact
  1 permanent water: water in 2018, 2022 and 2026, eroded by 2 pixels
  2 new land 2018-2026 (bars): water 2018, land 2026, eroded by 1 pixel
  3 new water 2018-2026 (eroded bank): land 2018, water 2026, eroded by 1 pixel
  4 floodplain >2 km from channel: never water in 1986/2018/2022/2026 and >2 km from any of those water pixels
  5 other valid pixels inside the polygon (not used as reference)
Masks are regridded to the 20 m radar grid by nearest neighbour. A rectangular mask artifact (straight-edged
'water' block in 1986/2018/2022 near 74.81W 4.50S; mask-grid rows 120-245, cols 2840-3070 of the M4 window)
was excluded. Its approximate footprint is given below in EPSG:32718 via the M4 window transform.
"""
import glob, os, numpy as np, pandas as pd, geopandas as gpd, rasterio, rasterio.features
from rasterio.warp import reproject
from rasterio.enums import Resampling
from affine import Affine
from scipy import ndimage

RES = 20
P5 = gpd.read_file("pilot_M4_part5.gpkg").to_crs(32718)
xmin, ymin, xmax, ymax = P5.total_bounds
xmin = np.floor(xmin / RES) * RES; ymax = np.ceil(ymax / RES) * RES
NX = int(np.ceil((xmax - xmin) / RES)); NY = int(np.ceil((ymax - ymin) / RES))
GT = Affine(RES, 0, xmin, 0, -RES, ymax)
mask5 = rasterio.features.geometry_mask([P5.geometry.iloc[0]], out_shape=(NY, NX), transform=GT, invert=True)

def to_grid(year):
    dst = np.zeros((NY, NX), np.uint8)
    with rasterio.open(f"masks/MOS_MARANON_{year}.tif") as s:
        reproject(rasterio.band(s, 1), dst, dst_transform=GT, dst_crs="EPSG:32718", resampling=Resampling.nearest)
    return dst.astype(bool)

def build_classes(artifact_mask=None):
    yrs = [1986, 2018, 2022, 2026]; G = {y: to_grid(y) for y in yrs}
    valid = mask5 & (~artifact_mask if artifact_mask is not None else True)
    allw = G[2018] & G[2022] & G[2026]
    anyw = G[1986] | G[2018] | G[2022] | G[2026]
    dist_w = ndimage.distance_transform_edt(~anyw) * RES
    ref = {
        "permanent water": valid & ndimage.binary_erosion(allw, iterations=2),
        "new land 2018-2026 (bars)": valid & ndimage.binary_erosion(G[2018] & ~G[2026], iterations=1),
        "new water 2018-2026 (eroded bank)": valid & ndimage.binary_erosion(~G[2018] & G[2026], iterations=1),
        "floodplain >2 km from channel": valid & ~anyw & (dist_w > 2000),
    }
    return ref, valid

def class_medians(ref, files):
    recs = []
    for f in files:
        with rasterio.open(f) as s:
            a = s.read().astype(np.float32); tg = s.tags()
        a[a == -32768] = np.nan; a /= 100
        r = dict(file=os.path.basename(f), date=pd.to_datetime(tg["date"]), orbit=int(tg["relative_orbit"]),
                 platform=tg["platform"], orbit_state=tg["orbit_state"],
                 valid_vv=float(np.isfinite(a[0][mask5]).mean()), valid_vh=float(np.isfinite(a[1][mask5]).mean()),
                 size_MB=round(os.path.getsize(f) / 1e6, 2))
        for k, m in ref.items():
            r[f"VV|{k}"] = float(np.nanmedian(a[0][m])) if np.isfinite(a[0][m]).any() else np.nan
            r[f"VH|{k}"] = float(np.nanmedian(a[1][m])) if np.isfinite(a[1][m]).any() else np.nan
        recs.append(r)
    return pd.DataFrame(recs).sort_values("date")

if __name__ == "__main__":
    # Reuse the stored class raster (includes the artifact exclusion) when present
    if os.path.exists("p5_refclasses_20m.tif"):
        with rasterio.open("p5_refclasses_20m.tif") as s: C = s.read(1)
        names = ["permanent water", "new land 2018-2026 (bars)", "new water 2018-2026 (eroded bank)", "floodplain >2 km from channel"]
        ref = {n: C == i + 1 for i, n in enumerate(names)}
    else:
        ref, _ = build_classes()
    TS = class_medians(ref, sorted(glob.glob("s1_p5/S1RTC_M4P5_*.tif")))
    TS.to_csv("s1_p5_inventory_classmedians.csv", index=False)
    print(len(TS), "acquisitions processed")
