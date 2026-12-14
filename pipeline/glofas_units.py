"""Daily discharge per unit from the GloFAS monthly files, plus hydrological metrics.
Usage: python3 pipeline/glofas_units.py GLOFAS_DIR UNITS(.gpkg|.shp) FIELD OUTDIR
For each unit, the GloFAS cell (0.05 deg) inside the polygon with the largest mean discharge is taken as the main channel
(the trunk river, not a tributary); its daily series is written to OUTDIR/daily_discharge.csv (one column per unit).
OUTDIR/unit_hydro_metrics.csv, per unit, 2016-2026:
  Q_mean, Q_cv (daily), mean annual max and min, pulse_ratio (mean annual max / min), pulse_amplitude_log10,
  low_water_days_per_yr (days below the unit's 2016-2026 25th percentile), rise_days (mean days from annual min to max),
  Q_min_2016, Q_min_2023, Q_min_2024 relative to the mean annual minimum (drought severity), cell lon/lat and its distance
  to the unit (0 = inside).
OUTDIR/monthly_discharge.csv: monthly mean Q per unit, to pair with the monthly radar classes."""
import sys, os, glob, numpy as np, pandas as pd, geopandas as gpd, xarray as xr
from shapely.geometry import Point
GD, UNITS, FIELD, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
files = sorted(glob.glob(os.path.join(GD, "glofas_*.nc")))
if not files: sys.exit("no glofas_*.nc in " + GD)
ds = xr.open_mfdataset(files, combine="by_coords") if len(files) > 1 else xr.open_dataset(files[0])
var = [v for v in ds.data_vars if ds[v].ndim >= 3][0]; da = ds[var]
tdim = [d for d in da.dims if "time" in d][0]; latn = [d for d in da.dims if d.startswith("lat")][0]; lonn = [d for d in da.dims if d.startswith("lon")][0]
da = da.sortby(tdim); qmean = da.mean(tdim).load()
lat, lon = da[latn].values, da[lonn].values; LON, LAT = np.meshgrid(lon, lat)
units = gpd.read_file(UNITS).to_crs(4326)
series, rows = {}, []
for _, u in units.iterrows():
    name = str(u[FIELD]); g = u.geometry
    xmin, ymin, xmax, ymax = g.bounds
    box_ = (LON >= xmin - .05) & (LON <= xmax + .05) & (LAT >= ymin - .05) & (LAT <= ymax + .05)
    cand = [(i, j) for i, j in zip(*np.nonzero(box_)) if g.contains(Point(LON[i, j], LAT[i, j]))]
    dist = 0.0
    if not cand:                           # very narrow unit: nearest cells to it
        ii, jj = np.nonzero(box_); dd = [g.distance(Point(LON[i, j], LAT[i, j])) for i, j in zip(ii, jj)]
        cand = [(ii[k], jj[k]) for k in np.argsort(dd)[:9]]; dist = float(min(dd)) if dd else np.nan
    if not cand: rows.append(dict(unit=name, note="no GloFAS cell")); continue
    qm = np.array([float(qmean.values[i, j]) for i, j in cand]); i, j = cand[int(np.nanargmax(qm))]
    s = da.isel({latn: i, lonn: j}).to_series(); s.index = pd.to_datetime(s.index); s = s[~s.index.duplicated()]
    series[name] = s
    q = s.loc["2016":"2026"]; yr = q.groupby(q.index.year)
    amax, amin = yr.max(), yr.min(); p25 = q.quantile(.25)
    rise = []
    for y, g_ in yr:
        tmin, tmax = g_.idxmin(), g_.idxmax(); rise.append((tmax - tmin).days % 365)
    r = dict(unit=name, cell_lon=round(float(LON[i, j]), 3), cell_lat=round(float(LAT[i, j]), 3), cell_dist_deg=round(dist, 3),
             Q_mean=round(q.mean(), 1), Q_cv=round(q.std() / q.mean(), 3), Q_annual_max=round(amax.mean(), 1), Q_annual_min=round(amin.mean(), 1),
             pulse_ratio=round(amax.mean() / max(amin.mean(), 1e-6), 2), pulse_amplitude_log10=round(np.log10(amax.mean() / max(amin.mean(), 1e-6)), 3),
             low_water_days_per_yr=round((q < p25).groupby(q.index.year).sum().mean(), 1), rise_days=round(float(np.mean(rise)), 0))
    for y in (2016, 2023, 2024):
        if y in amin.index: r[f"Qmin_{y}_rel"] = round(amin.loc[y] / amin.mean(), 3)
    rows.append(r); print(name, "ok", flush=True)
pd.DataFrame(series).to_csv(os.path.join(OUT, "daily_discharge.csv"))
pd.DataFrame(series).resample("MS").mean().to_csv(os.path.join(OUT, "monthly_discharge.csv"))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "unit_hydro_metrics.csv"), index=False)
print("wrote", OUT)
