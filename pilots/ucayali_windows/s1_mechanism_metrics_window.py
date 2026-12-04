"""Mechanism metrics for a cloud-pipeline window (same definitions as s1_mechanism_metrics.py on the Mac).
Usage: python3 s1_mechanism_metrics_window.py NAME"""
import sys, json, glob, numpy as np, pandas as pd, rasterio
from scipy import ndimage as ndi
NAME = sys.argv[1]; O = f"out_{NAME}"; a = 4e-4
ev = rasterio.open(glob.glob(f"{O}/events_o*.tif")[0]).read(); cat, exp_, pio, clo, ero = ev[:5]
X = rasterio.open(glob.glob(f"{O}/classes_o*_monthly.tif")[0]).read()
axis = pd.period_range("2016-01", "2026-11", freq="M")
wat = np.zeros(cat.shape, bool)
for y in range(2016, 2027):
    sel = np.flatnonzero((axis.year == y) & (axis.month >= 6) & (axis.month <= 11))
    cnt = np.stack([(X[sel] == k).sum(0) for k in range(1, 5)]); m = cnt.argmax(0) + 1; m[cnt.sum(0) == 0] = 0
    wat |= m == 1
belt = ndi.distance_transform_edt(~wat) <= 50
belt_land = belt & (cat != 1) & (cat > 0)
er = pd.Series(np.bincount(ero[ero < 255].ravel(), minlength=len(axis)) * a, index=axis)
yr = er.groupby(er.index.year).sum().loc[2017:2024]
m = (exp_ < 255) & (clo < 255) & (clo >= exp_); stab = float(np.median(clo[m].astype(int) - exp_[m])) if m.sum() else np.nan
m1 = (exp_ < 255) & (pio < 255) & (pio >= exp_); stab_p = float(np.median(pio[m1].astype(int) - exp_[m1])) if m1.sum() else np.nan
xs = pd.Series(np.bincount(exp_[exp_ < 255].ravel(), minlength=len(axis)) * a, index=axis)
s = pd.DataFrame(dict(ero=er, acc=xs)).iloc[12:-12]; d = s - s.groupby(s.index.month).transform("mean")
def ccf(x, y): return np.array([np.corrcoef(x[k:], y[:len(y) - k])[0, 1] if k else np.corrcoef(x, y)[0, 1] for k in range(13)])
e_, x_ = d.ero.values, d.acc.values; c = ccf(e_, x_); obs = np.nanmax(np.abs(c)); kb = int(np.nanargmax(np.abs(c)))
rng = np.random.default_rng(0); null = [np.nanmax(np.abs(ccf(e_, np.roll(x_, rng.integers(12, len(x_) - 12))))) for _ in range(2000)]
p = float((np.sum(np.array(null) >= obs) + 1) / 2001)
out = dict(window=NAME, belt_km2=round(float(belt.sum() * a), 1), belt_land_km2=round(float(belt_land.sum() * a), 1),
           mean_annual_erosion_km2=round(float(yr.mean()), 3), stabilization_months_exposure_to_closed=stab,
           median_months_exposure_to_pioneer=stab_p, ccf_best_lag_months=kb, ccf_best_r=round(float(c[kb]), 2), ccf_perm_p=round(p, 4))
out["reworking_years_belt_land"] = round(out["belt_land_km2"] / max(out["mean_annual_erosion_km2"], 1e-6), 1)
out["ratio_reworking_to_stabilization"] = round(out["reworking_years_belt_land"] / (stab / 12), 1) if np.isfinite(stab) else None
json.dump(out, open(f"{O}/mechanism_metrics.json", "w"), indent=1); print(json.dumps(out, indent=1))
