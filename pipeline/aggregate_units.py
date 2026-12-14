"""Aggregate per-pixel tile results to ANY set of units (valleys, sub-units, windows).
Usage: python3 aggregate_units.py UNITS(.shp|.gpkg) FIELD TILEROOT OUTDIR [BELT_M=1000]
- UNITS: polygon layer (any CRS); FIELD: unit name column.
- TILEROOT/<tile>/out_<tile>/ must hold classes_oNNN_monthly.tif and events_oNNN.tif (from run_tile.sh).
  Tiles may be in different UTM zones: for each unit, tiles are mosaicked zone by zone on their own 20 m grid,
  pixels are collected per zone and pooled; where tiles of the same zone overlap the first (alphabetical) wins.
Per unit, from pixels inside the unit only:
  category areas; exposure->pioneer and ->closed lags; Kaplan-Meier P(colonized); colonized-within-24-months by first-year
  exposure (<=3, 3-4, 4-7, >7 months); annual dry-season transition matrix and P(-> water) per class inside the active belt
  (pixels within BELT_M of dry-season water in any year, distance computed on the zone mosaic); eroded area per year;
  belt-land reworking time; reworking/stabilization ratio; exposure->erosion CCF with permutation p.
Columns unit_km2 (polygon area), area_km2 (area with radar data) and coverage (their ratio) flag units only partly inside the tiles.
Outputs OUTDIR/unit_metrics.csv and OUTDIR/km_curves.csv."""
import sys, os, glob, numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.merge import merge
from rasterio.features import geometry_mask
from scipy import ndimage as ndi
from scipy.stats import spearmanr
from shapely.geometry import box
UNITS, FIELD, ROOT, OUT = sys.argv[1:5]; BELT = float(sys.argv[5]) if len(sys.argv) > 5 else 1000.0
os.makedirs(OUT, exist_ok=True); R = 20.0; a = R * R / 1e6
axis = pd.period_range("2016-01", "2026-11", freq="M"); T = len(axis)
recs = []
for f in sorted(glob.glob(f"{ROOT}/*/out_*/classes_o*_monthly.tif")):
    e = glob.glob(os.path.join(os.path.dirname(f), "events_o*.tif"))
    if not e: continue
    with rasterio.open(f) as s: recs.append(dict(cls=f, ev=e[0], crs=s.crs.to_string(), geometry=box(*s.bounds)))
if not recs: sys.exit("no tile outputs found under " + ROOT)
tiles = pd.DataFrame(recs)
groups = {c: gpd.GeoDataFrame(t, geometry="geometry", crs=c) for c, t in tiles.groupby("crs")}
units = gpd.read_file(UNITS)
if os.environ.get("UNIT_FILTER"):   # e.g. UNIT_FILTER="river=Amazon": aggregate only those units (one river per job)
    fk, fv = os.environ["UNIT_FILTER"].split("=", 1); units = units[units[fk].astype(str) == fv]
    print(f"{len(units)} units with {fk} = {fv}")
CELL = 20000.0
def collect(g, geom):
    """Pixels of geom from one zone's tiles, cell by cell (20 km lattice): memory stays per cell, overlapping tiles count once."""
    hit = g[g.intersects(geom)]
    if hit.empty: return None
    cells = sorted({(cx, cy) for b in hit.geometry.bounds.values
                    for cx in np.arange(np.floor(b[0] / CELL) * CELL, b[2], CELL)
                    for cy in np.arange(np.floor(b[1] / CELL) * CELL, b[3], CELL)})
    out = []
    for cx, cy in cells:
        core = box(cx, cy, cx + CELL, cy + CELL).intersection(geom)
        if core.is_empty: continue
        r_ = collect_cell(g, geom, core.bounds)
        if r_ is not None: out.append(r_)
    if not out: return None
    res_ = {k: np.concatenate([o[k] for o in out]) for k in ["cat", "exp", "pio", "clo", "ero", "dur"]}
    res_.update(M=sum(o["M"] for o in out), belt=sum(o["belt"] for o in out), belt_land=sum(o["belt_land"] for o in out),
                n_in=sum(o["n_in"] for o in out), n_valid=sum(o["n_valid"] for o in out), month_sum=sum(o["month_sum"] for o in out), n_tiles=len(hit))
    return res_
def collect_cell(g, geom, cb):
    pad = BELT + 2 * R
    bounds = (np.floor((cb[0] - pad) / R) * R, np.floor((cb[1] - pad) / R) * R, np.ceil((cb[2] + pad) / R) * R, np.ceil((cb[3] + pad) / R) * R)
    near = g[g.intersects(box(*bounds))]
    if near.empty: return None
    X, tr = merge(list(near.cls), bounds=bounds, res=R, nodata=0, method="first")
    E, _ = merge(list(near.ev), bounds=bounds, res=R, nodata=255, method="first"); E[0][E[0] == 255] = 0
    rows_, cols_ = np.indices(X.shape[1:]); xc = tr.c + (cols_ + .5) * R; yc = tr.f - (rows_ + .5) * R
    COREM = (xc >= cb[0]) & (xc < cb[2]) & (yc >= cb[1]) & (yc < cb[3])
    IN = geometry_mask([geom], X.shape[1:], tr, invert=True) & COREM
    if not IN.any(): return None
    A = []
    for y in range(2016, 2027):
        sel = np.flatnonzero((axis.year == y) & (axis.month >= 6) & (axis.month <= 11))
        cnt = np.stack([(X[sel] == k).sum(0) for k in range(1, 5)]); m = cnt.argmax(0) + 1; m[cnt.sum(0) == 0] = 0; A.append(m)
    A = np.stack(A)
    belt_full = ndi.distance_transform_edt(~(A == 1).any(0)) * R <= BELT
    belt = belt_full & IN
    M = np.zeros((4, 4))
    for i in range(10):
        p, q = A[i][belt], A[i + 1][belt]; ok = (p > 0) & (q > 0)
        M += np.histogram2d(p[ok], q[ok], bins=[np.arange(.5, 5), np.arange(.5, 5)])[0]
    valid = X[:, IN].any(0)
    cat = np.where(valid, E[0][IN], 0); exp_, pio, clo, ero = (E[i][IN] for i in range(1, 5))
    e = exp_ < 255; Xe = X[:, IN][:, e]; dur = np.full(e.sum(), np.nan)
    for j, t0 in enumerate(exp_[e].astype(int)):
        w = Xe[t0:t0 + 12, j]; w = w[w > 0]
        if w.size >= 6: dur[j] = (w >= 2).mean() * 12
    return dict(cat=cat, exp=exp_, pio=pio, clo=clo, ero=ero, dur=dur, M=M, belt=int(belt.sum()),
                belt_land=int((belt[IN] & (cat != 1) & (cat > 0)).sum()), n_in=int(IN.sum()), n_valid=int(valid.sum()), month_sum=int((X[:, IN][:, valid] > 0).sum()))
rows, kms = [], []
for _, u in units.iterrows():
    name = str(u[FIELD]); parts = []
    for c, g in groups.items():
        geom = gpd.GeoSeries([u.geometry], crs=units.crs).to_crs(c).iloc[0]
        r_ = collect(g, geom)
        if r_ is not None: parts.append(r_)
    if not parts: rows.append(dict(unit=name, note="no tiles")); continue
    cat, exp_, pio, clo, ero, dur = (np.concatenate([p[k] for p in parts]) for k in ["cat", "exp", "pio", "clo", "ero", "dur"])
    M = sum(p["M"] for p in parts)
    n_unit = int(round(gpd.GeoSeries([u.geometry], crs=units.crs).to_crs(6933).area.iloc[0] / (R * R)))   # equal-area pixel count
    r = dict(unit=name, unit_km2=round(n_unit * a, 1), area_km2=round(sum(p["n_valid"] for p in parts) * a, 1),
             coverage=round(sum(p["n_valid"] for p in parts) / max(n_unit, 1), 3),
             mean_months_with_data=round(sum(p["month_sum"] for p in parts) / max(sum(p["n_valid"] for p in parts), 1), 1), n_tiles=sum(p["n_tiles"] for p in parts),
             n_zones=len(parts), belt_km2=round(sum(p["belt"] for p in parts) * a, 1))
    for i, k in enumerate(["stable_water", "stable_veg", "colonized", "eroded", "other_active"], 1): r[f"{k}_km2"] = round(float((cat == i).sum() * a), 2)
    m = (exp_ < 255) & (pio < 255) & (pio >= exp_); m2 = m & (clo < 255) & (clo >= pio); m3 = (exp_ < 255) & (clo < 255) & (clo >= exp_)
    r["median_months_exposure_to_pioneer"] = float(np.median(pio[m].astype(int) - exp_[m])) if m.sum() else np.nan
    r["median_months_pioneer_to_closed"] = float(np.median(clo[m2].astype(int) - pio[m2])) if m2.sum() else np.nan
    r["median_months_exposure_to_closed"] = stab = float(np.median(clo[m3].astype(int) - exp_[m3])) if m3.sum() else np.nan
    e = exp_ < 255; t_ev = np.where(pio[e] < 255, pio[e].astype(int) - exp_[e], T - 1 - exp_[e]).clip(0); evn = (pio[e] < 255) & (pio[e] >= exp_[e])
    S = 1.0; P = []
    for t in range(121):
        risk = (t_ev >= t).sum(); d = ((t_ev == t) & evn).sum(); S *= (1 - d / risk) if risk else 1; P.append(1 - S)
    kms.append(pd.Series(P, name=name)); r["P_colonized_24m"] = round(P[24], 3); r["P_colonized_60m"] = round(P[60], 3)
    r["exposed_km2"] = round(float(e.sum() * a), 2)
    if e.sum() > 100:
        mm = evn & np.isfinite(dur)
        r["spearman_exposure_vs_lag"] = round(float(spearmanr(dur[mm], t_ev[mm]).statistic), 2) if mm.sum() > 30 else np.nan
        fu = (T - 1 - exp_[e]) >= 24; ok = np.isfinite(dur) & fu; c24 = evn & (t_ev <= 24)
        for lab, lo, hi in [("le3", -1, 3), ("3to4", 3, 4), ("4to7", 4, 7), ("gt7", 7, 12.01)]:
            sel = ok & (dur > lo) & (dur <= hi); r[f"colonized24_exposure_{lab}"] = round(float(c24[sel].mean()), 3) if sel.sum() >= 50 else np.nan
    Pm = M / np.maximum(M.sum(1, keepdims=True), 1)
    for i, k in enumerate(["bare", "pioneer", "closed"], 1): r[f"P_to_water_{k}"] = round(float(Pm[i, 0]), 4)
    er = pd.Series(np.bincount(ero[ero < 255], minlength=T)[:T] * a, index=axis); yr = er.groupby(er.index.year).sum().loc[2017:2024]
    r["erosion_km2_per_yr"] = round(float(yr.mean()), 3)
    r["belt_land_km2"] = round(sum(p["belt_land"] for p in parts) * a, 1)
    r["reworking_years"] = round(r["belt_land_km2"] / r["erosion_km2_per_yr"], 1) if r["erosion_km2_per_yr"] > 0 else np.nan
    r["ratio_reworking_to_stabilization"] = round(r["reworking_years"] / (stab / 12), 1) if np.isfinite(stab) and stab > 0 and np.isfinite(r["reworking_years"]) else np.nan
    xs = pd.Series(np.bincount(exp_[exp_ < 255], minlength=T)[:T] * a, index=axis)
    s = pd.DataFrame(dict(ero=er, acc=xs)).iloc[12:-12]; dd = s - s.groupby(s.index.month).transform("mean")
    def ccf(x, y): return np.array([np.corrcoef(x[k:], y[:len(y) - k])[0, 1] if k else np.corrcoef(x, y)[0, 1] for k in range(13)])
    if dd.ero.std() > 0 and dd.acc.std() > 0:
        c = ccf(dd.ero.values, dd.acc.values); kb = int(np.nanargmax(np.abs(c))); obs = np.nanmax(np.abs(c)); rng = np.random.default_rng(0)
        null = [np.nanmax(np.abs(ccf(dd.ero.values, np.roll(dd.acc.values, rng.integers(12, len(dd) - 12))))) for _ in range(1000)]
        r.update(ccf_lag_months=kb, ccf_r=round(float(c[kb]), 2), ccf_perm_p=round(float((np.sum(np.array(null) >= obs) + 1) / 1001), 4))
    rows.append(r); print(name, "done", flush=True)
pd.DataFrame(rows).to_csv(f"{OUT}/unit_metrics.csv", index=False)
if kms: pd.concat(kms, axis=1).rename_axis("months_since_exposure").to_csv(f"{OUT}/km_curves.csv")
print("wrote", f"{OUT}/unit_metrics.csv")
