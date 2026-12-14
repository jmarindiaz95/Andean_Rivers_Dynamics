"""Download GloFAS v5 daily river discharge (CEMS EWDS) over all river corridors, one NetCDF per month. Resumable.
Usage: python3 pipeline/glofas_download.py OUTDIR [START=2015-01] [END=2026-11] [TILES=tiles/tiles_all.gpkg]
Needs ~/.cdsapirc (EWDS url + token) and the GloFAS licence accepted on the EWDS website.
Area = bounding box of the tile grid + 0.2 deg. Each month is requested as 'consolidated' first and, if the server
rejects it (recent months not yet consolidated), as 'intermediate'. The product used is recorded in OUTDIR/manifest.csv.
2015 is included as antecedent conditions for the 2016-2026 radar record."""
import sys, os, time, csv, pandas as pd, geopandas as gpd, cdsapi
OUT = sys.argv[1]; START = sys.argv[2] if len(sys.argv) > 2 else "2015-01"; END = sys.argv[3] if len(sys.argv) > 3 else "2026-11"
TILES = sys.argv[4] if len(sys.argv) > 4 else "tiles/tiles_all.gpkg"
os.makedirs(OUT, exist_ok=True)
b = gpd.read_file(TILES).to_crs(4326).total_bounds
area = [round(b[3] + .2, 2), round(b[0] - .2, 2), round(b[1] - .2, 2), round(b[2] + .2, 2)]   # N, W, S, E
print("area N,W,S,E:", area, flush=True)
c = cdsapi.Client(quiet=True); man = os.path.join(OUT, "manifest.csv")
done = {r["month"]: r for r in csv.DictReader(open(man))} if os.path.exists(man) else {}
for p in pd.period_range(START, END, freq="M"):
    ym = p.strftime("%Y%m"); f = os.path.join(OUT, f"glofas_{ym}.nc")
    if ym in done and os.path.exists(f) and os.path.getsize(f) > 1000: continue
    req = {"system_version": ["version_5_0"], "hydrological_model": ["lisflood"], "timespan": ["time_mean"],
           "variable": ["average_river_discharge_in_the_last_24_hours"], "year": [str(p.year)], "month": [f"{p.month:02d}"],
           "day": [f"{d:02d}" for d in range(1, p.days_in_month + 1)], "data_format": "netcdf", "download_format": "unarchived", "area": area}
    for prod in ["consolidated", "intermediate"]:
        try:
            t0 = time.time(); c.retrieve("cems-glofas-historical", {**req, "product_type": [prod]}, f + ".part"); os.replace(f + ".part", f)
            new = not os.path.exists(man)
            with open(man, "a", newline="") as h:
                w = csv.writer(h); new and w.writerow(["month", "product", "bytes", "seconds"]); w.writerow([ym, prod, os.path.getsize(f), round(time.time() - t0)])
            print(ym, prod, "ok", flush=True); break
        except Exception as e:
            print(ym, prod, "rejected:", str(e).splitlines()[0][:160], flush=True)
    else:
        print(ym, "FAILED (both products)", flush=True)
print("FINISHED", flush=True)
