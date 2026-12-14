"""Sentinel-1 dynamics pipeline for one pilot window (same methods as the Maranon M4 part 5 pilot).
Usage: python3 s1_window_pipeline.py NAME MASK2026.tif
Inputs: s1_NAME/ clips and s1_NAME_inventory.csv (from s1_window_download.py), pilot_NAME.gpkg.
Steps: 1 Sentinel-1C/1D -> 1A quantile mapping (fit on the orbit with most paired dates, within 6 days)
       2 monthly per-orbit median composites; main orbit = most months
       3 classes: water VV<-16 & VH<-20; bare VH<-20 & VV>=-16; pioneer -20<=VH<-15; closed VH>=-15 (3x3 median first)
       4 water check against the 2026 Landsat mask (Jun-Nov 2026)
       5 event dating, Kaplan-Meier, exposure-duration effect, annual transitions, erodibility, islands
Outputs in out_NAME/."""
import os, sys, json, numpy as np, pandas as pd, rasterio, geopandas as gpd, warnings
from rasterio.features import geometry_mask
from rasterio.warp import reproject, Resampling
from scipy import ndimage as ndi
from scipy.stats import spearmanr
warnings.simplefilter("ignore")
NAME, MASK = sys.argv[1], sys.argv[2]; ND = -32768
WVV = float(os.environ.get("WATER_VV", -16)); WVH = float(os.environ.get("WATER_VH", -20)); TAG = os.environ.get("TAG", "")
O = f"out_{NAME}{TAG}"; os.makedirs(O, exist_ok=True); CO = f"out_{NAME}"
rng = np.random.default_rng(0); res = {}
inv = pd.read_csv(f"s1_{NAME}_inventory.csv", dtype={"date": str})
inv = inv[inv.status.isin(["ok", "exists"])].copy()
inv["date"] = pd.to_datetime(inv.date, format="%Y%m%d"); inv["plat"] = inv.platform.str[-2:]
f0 = rasterio.open(inv.file.iloc[0]); prof0 = f0.profile; SH = (f0.height, f0.width)
poly = gpd.read_file(f"pilot_{NAME}.gpkg").to_crs(f0.crs).geometry.iloc[0]
IN = geometry_mask([poly], SH, f0.transform, invert=True)
def load(f):
    with rasterio.open(f) as s: a = s.read().astype("float32")
    a[a == ND] = np.nan; a /= 100; a[:, ~IN] = np.nan; return a
# ---------- 1. correction ----------
Q = np.r_[0.5:100:0.5]; fit = {}
for p in ["1C", "1D"]:
    best = None
    for orb, o in inv.groupby("orbit"):
        A = o[o.plat == "1A"]; Cc = o[o.plat == p]
        pairs = [(A.loc[(A.date - r.date).abs().idxmin(), "file"], r.file) for _, r in Cc.iterrows()
                 if len(A) and (A.date - r.date).abs().min() <= pd.Timedelta(days=6)]
        if best is None or len(pairs) > len(best[1]): best = (orb, pairs)
    if not best or not best[1]: continue
    xs = {0: [], 1: []}; ys = {0: [], 1: []}; used = 0
    for fa, fc in best[1]:
        a = load(fa); c = load(fc)
        oks = [np.flatnonzero((np.isfinite(a[b]) & np.isfinite(c[b])).ravel()) for b in (0, 1)]
        if min(o.size for o in oks) < 1000: continue          # pair images cover different parts of the tile
        used += 1
        for b in (0, 1):
            ok = rng.choice(oks[b], min(150000, oks[b].size), replace=False)
            xs[b].append(c[b].ravel()[ok]); ys[b].append(a[b].ravel()[ok])
    if used == 0 or min(sum(x.size for x in xs[b]) for b in (0, 1)) < 10000: continue   # too little overlap: no own fit
    fit[p] = {b: (np.percentile(np.concatenate(xs[b]), Q), np.percentile(np.concatenate(ys[b]), Q)) for b in (0, 1)}
    fit[p]["n"] = used; fit[p]["orbit"] = int(best[0])
# tiles without enough own pairs use the pooled (multi-tile) mapping, if one is given: POOLED_CORRECTION=path.npz
POOL = os.environ.get("POOLED_CORRECTION"); MINP = int(os.environ.get("MIN_PAIRS", 5)); src = {}
has = {p: bool((inv.plat == p).any()) for p in ["1C", "1D"]}
if POOL and os.path.exists(POOL):
    pz = np.load(POOL)
    for p in ["1C", "1D"]:
        if has[p] and (p not in fit or fit[p]["n"] < MINP) and f"{p}_0_qx" in pz.files:
            fit[p] = {b: (pz[f"{p}_{b}_qx"], pz[f"{p}_{b}_qy"]) for b in (0, 1)}; fit[p]["n"] = 0; fit[p]["orbit"] = -1; src[p] = "pooled"
if "1D" in fit and src.get("1D") != "pooled" and fit["1D"]["n"] < 3 and "1C" in fit:
    fit["1D"] = {**fit["1C"], "n": fit["1D"]["n"], "note": "1C mapping"}; src["1D"] = "1C mapping"
for p in ["1C", "1D"]: src.setdefault(p, "own" if p in fit else ("MISSING" if has[p] else "not needed"))
res["correction_pairs"] = {k: (v["n"], v["orbit"]) for k, v in fit.items()}; res["correction_source"] = src
np.savez(f"{CO}/correction_fit.npz", **{f"{p}_{b}_{k}": fit[p][b][i] for p in fit for b in (0, 1) for i, k in enumerate(["qx", "qy"])},
         **{f"{p}_n": fit[p]["n"] for p in fit})
def correct(a, p):
    if p not in fit: return a
    for b in (0, 1):
        qx, qy = fit[p][b]; v = a[b]; ok = np.isfinite(v); x = v[ok]; y = np.interp(x, qx, qy)
        y[x < qx[0]] = x[x < qx[0]] + qy[0] - qx[0]; y[x > qx[-1]] = x[x > qx[-1]] + qy[-1] - qx[-1]; v[ok] = y
    return a
# ---------- 2. composites ----------
inv["ym"] = inv.date.dt.strftime("%Y%m")
months_by_orbit = inv.groupby("orbit").ym.nunique(); MAIN = int(months_by_orbit.idxmax())
res["months_by_orbit"] = months_by_orbit.to_dict(); res["main_orbit"] = MAIN
axis = pd.period_range("2016-01", "2026-11", freq="M"); T = len(axis); AX = list(axis.strftime("%Y%m"))
S = np.full((T, 2) + SH, np.nan, np.float16)
REB = os.environ.get("REBUILD_FROM", "")   # e.g. 202504: recompute composites from that month on (after a correction change)
for orb, go in inv.groupby("orbit"):
    os.makedirs(f"{CO}/monthly_o{orb:03d}", exist_ok=True)
    for ym, g in go.groupby("ym"):
        cf = f"{CO}/monthly_o{orb:03d}/S1_{NAME}_o{orb:03d}_{ym}.tif"
        if os.path.exists(cf) and not (REB and ym >= REB):
            if orb == MAIN and ym in AX:
                c_ = rasterio.open(cf).read([1, 2]).astype("float32"); c_[c_ == ND] = np.nan; S[AX.index(ym)] = c_ / 100
            continue
        stk = np.stack([correct(load(r.file), r.plat) for _, r in g.iterrows()])
        med = np.nanmedian(stk, 0); n = np.isfinite(stk[:, 1]).sum(0).astype("int16")
        out = np.where(np.isfinite(med), np.round(med * 100), ND).astype("int16")
        p = dict(prof0); p.update(count=3, dtype="int16", nodata=ND, compress="deflate", predictor=2)
        with rasterio.open(cf, "w", **p) as d: d.write(np.stack([out[0], out[1], n]))
        if orb == MAIN and ym in AX: S[AX.index(ym)] = med
# ---------- 3. classes ----------
X = np.zeros((T,) + SH, np.uint8)
for t in range(T):
    vv, vh = S[t].astype(np.float32)
    if np.isfinite(vv).sum() == 0: continue
    bad = ~np.isfinite(vv) | ~np.isfinite(vh) | ~IN
    vv = ndi.median_filter(np.where(bad, -30, vv), 3); vh = ndi.median_filter(np.where(bad, -30, vh), 3)
    c = np.where(vh >= -15, 4, np.where(vh >= WVH, 3, np.where(vv < WVV, 1, 2))).astype(np.uint8); c[bad] = 0; X[t] = c
del S
p = dict(prof0); p.update(count=T, dtype="uint8", nodata=0, compress="deflate")
with rasterio.open(f"{O}/classes_o{MAIN:03d}_monthly.tif", "w", **p) as d: d.write(X)
res["months_with_data"] = int((X.reshape(T, -1) > 0).any(1).sum())
# ---------- 4. water check vs a Landsat mask (optional; MASK = none to skip) ----------
if MASK.lower() != "none":
    L = np.zeros(SH, np.uint8)
    with rasterio.open(MASK) as s: reproject(rasterio.band(s, 1), L, dst_transform=f0.transform, dst_crs=f0.crs, resampling=Resampling.nearest)
    L = (L == 1) & IN; chk = {}
    for t in [i for i, m in enumerate(AX) if m[:4] == "2026" and 6 <= int(m[4:]) <= 11]:
        ok = IN & (X[t] > 0)
        if ok.sum() == 0: continue
        R = X[t] == 1; tp = (R & L & ok).sum(); fp = (R & ~L & ok).sum(); fn = (~R & L & ok).sum(); tn = (~R & ~L & ok).sum()
        chk[AX[t]] = dict(agree=round((tp + tn) / ok.sum(), 3), F1=round(2 * tp / (2 * tp + fp + fn), 3), radar_km2=round(R[ok].sum() * 4e-4, 1), landsat_km2=round(L.sum() * 4e-4, 1))
    res["water_check_2026"] = chk
# ---------- 5. events ----------
idx = np.flatnonzero(IN.ravel()); N = idx.size; Xp = X.reshape(T, -1)[:, idx]; del X
def fwd(x, k):
    c = np.vstack([np.zeros((1, x.shape[1]), np.int16), np.cumsum(x, 0, dtype=np.int16)]); t = np.arange(T)
    return (c[np.minimum(t + k, T)] - c[t]).astype(np.int16)
def first(cond): return np.where(cond.any(0), cond.argmax(0), 255).astype(np.uint8)
def run(Xc):
    n = Xc.shape[1]; val = Xc > 0; water = Xc == 1; land = Xc >= 2; veg = Xc >= 3; closed = Xc == 4; nv = val.sum(0)
    vk = fwd(val, 12); ok = vk >= 6; d = np.maximum(vk, 1)
    fw_w = fwd(water, 12) / d; fw_v = fwd(veg, 12) / d; fw_c = fwd(closed, 12) / d
    order = np.cumsum(val, 0); last = nv - order + val; s_ = (order <= 12) & val; e_ = (last <= 12) & val
    sw = (water & s_).sum(0) / np.maximum(s_.sum(0), 1); sl = (land & s_).sum(0) / np.maximum(s_.sum(0), 1)
    ew = (water & e_).sum(0) / np.maximum(e_.sum(0), 1); ev = (veg & e_).sum(0) / np.maximum(e_.sum(0), 1)
    fw = water.sum(0) / np.maximum(nv, 1); fv = veg.sum(0) / np.maximum(nv, 1)
    cat = np.full(n, 5, np.uint8); cat[(sw >= .5) & (ev >= .75)] = 3; cat[(sl >= .75) & (ew >= .75)] = 4; cat[fw >= .9] = 1; cat[fv >= .9] = 2
    exp_ = first((fwd(land, 3) >= 2) & (fwd(val, 3) >= 2)); pio = first((fw_v >= .75) & ok); clo = first((fw_c >= .75) & ok); ero = first((fw_w >= .75) & ok)
    pre = np.zeros(n, np.uint8)
    for j in np.flatnonzero((cat == 4) & (ero < 255)):
        h = Xc[max(0, ero[j] - 12):ero[j], j]; h = h[h >= 2]; pre[j] = np.bincount(h, minlength=5).argmax() if h.size else 0
    ero = np.where(cat == 4, ero, 255).astype(np.uint8)
    pio = np.where(np.isin(cat, [3, 5]), pio, 255).astype(np.uint8); clo = np.where(np.isin(cat, [3, 5]), clo, 255).astype(np.uint8)
    exp_ = np.where(np.isin(cat, [3, 5]) & (sw >= .5), exp_, 255).astype(np.uint8)
    return cat, exp_, pio, clo, ero, pre
Rr = [np.zeros(N, np.uint8) for _ in range(6)]
for k in range(0, N, 100000):
    for r, v in zip(Rr, run(Xp[:, k:k + 100000])): r[k:k + 100000] = v
cat, exp_, pio, clo, ero, pre = Rr; a = 4e-4
outE = np.zeros((6,) + SH, np.uint8); outE[1:5] = 255
for b, arr in enumerate(Rr): outE[b].ravel()[idx] = arr
p = dict(prof0); p.update(count=6, dtype="uint8", nodata=None, compress="deflate")
with rasterio.open(f"{O}/events_o{MAIN:03d}.tif", "w", **p) as d: d.write(outE)
res["category_km2"] = {k: round(float((cat == i).sum() * a), 2) for i, k in enumerate(["", "stable water", "stable veg", "colonized", "eroded", "other active"]) if i}
m = (exp_ < 255) & (pio < 255) & (pio >= exp_); lag = pio[m].astype(int) - exp_[m]
m2 = m & (clo < 255) & (clo >= pio); lag2 = clo[m2].astype(int) - pio[m2]
res["exposed_km2"] = round(float((exp_ < 255).sum() * a), 2); res["colonized_after_exposure_km2"] = round(float(m.sum() * a), 2)
if m.sum(): res["lag_exposure_to_pioneer_p10_25_50_75_90"] = np.percentile(lag, [10, 25, 50, 75, 90]).tolist()
if m2.sum(): res["lag_pioneer_to_closed_p10_25_50_75_90"] = np.percentile(lag2, [10, 25, 50, 75, 90]).tolist()
e = exp_ < 255; t_ev = np.where(pio[e] < 255, pio[e].astype(int) - exp_[e], T - 1 - exp_[e]).clip(0); ev = (pio[e] < 255) & (pio[e] >= exp_[e])
Sv = 1.0; km = []
for t in range(121):
    risk = (t_ev >= t).sum(); dd = ((t_ev == t) & ev).sum(); Sv *= (1 - dd / risk) if risk else 1; km.append((t, risk, dd, 1 - Sv))
km = pd.DataFrame(km, columns=["months", "at_risk", "events", "P_colonized"]); km.to_csv(f"{O}/km_time_to_pioneer.csv", index=False)
res["KM_P_colonized_6_12_24_36_60"] = km.set_index("months").P_colonized.loc[[6, 12, 24, 36, 60]].round(3).tolist()
ex = Xp[:, np.flatnonzero(e)]
dur = []
for j, t0 in enumerate(exp_[e].astype(int)):
    w = ex[t0:t0 + 12, j]; w = w[w > 0]; dur.append((w >= 2).mean() * 12 if w.size >= 6 else np.nan)
dur = np.array(dur)
fu = (T - 1 - exp_[e]) >= 24
if e.sum() > 100:
    mm = ev & np.isfinite(dur); r = spearmanr(dur[mm], t_ev[mm]); res["spearman_exposure_vs_lag"] = [round(float(r.statistic), 2), int(mm.sum())]
    bins = [0, 3, 4, 7, 12.01]; ok = np.isfinite(dur) & fu
    tab = pd.DataFrame(dict(b=pd.cut(dur[ok], bins, include_lowest=True), c=(ev & (t_ev <= 24))[ok])).groupby("b", observed=True).c.agg(["mean", "size"])
    tab.to_csv(f"{O}/colonized24_by_exposure.csv"); res["colonized24_by_exposure_<=3,3-4,4-7,>7"] = [[round(float(x), 3), int(n)] for x, n in zip(tab["mean"], tab["size"])]
pc_ = pd.Series(pre[(cat == 4) & (ero < 255)]).map({0: "unknown", 2: "bare", 3: "pioneer", 4: "closed veg"}).value_counts() * a
res["eroded_land_type_km2"] = pc_.round(2).to_dict()
# annual dry-season classes, belt, transitions, islands
def grid(v):
    g = np.zeros(SH[0] * SH[1], v.dtype); g[idx] = v; return g.reshape(SH)
yrs = range(2016, 2027); A = {}
for y in yrs:
    sel = np.flatnonzero((axis.year == y) & (axis.month >= 6) & (axis.month <= 11))
    cnt = np.stack([(Xp[sel] == k).sum(0) for k in range(1, 5)]); mm_ = cnt.argmax(0) + 1; mm_[cnt.sum(0) == 0] = 0; A[y] = grid(mm_.astype(np.uint8))
belt = ndi.distance_transform_edt(~np.any([A[y] == 1 for y in yrs], 0)) <= 50
res["belt_km2"] = round(float(belt.sum() * a), 1)
M = np.zeros((4, 4))
for y in range(2016, 2026):
    pp = A[y][belt]; qq = A[y + 1][belt]; ok = (pp > 0) & (qq > 0)
    M += np.histogram2d(pp[ok], qq[ok], bins=[np.arange(.5, 5), np.arange(.5, 5)])[0]
P = M / np.maximum(M.sum(1, keepdims=True), 1); names = ["water", "bare", "pioneer", "closed veg"]
pd.DataFrame(P, index=names, columns=names).to_csv(f"{O}/transition_matrix_annual.csv")
res["P_to_water_per_year_bare_pioneer_closed"] = P[1:, 0].round(4).tolist()
res["residence_years"] = dict(zip(names, (1 / np.maximum(1 - np.diag(P), 1e-6)).round(1).tolist()))
rows = []; prev = None
for y in yrs:
    land = belt & (A[y] >= 2); lab, n = ndi.label(land); sz = np.bincount(lab.ravel()); sz[0] = 0
    isl = (lab > 0) & (lab != sz.argmax()); L2, ni = ndi.label(isl); s = np.bincount(L2.ravel())[1:] * a; keep = s >= 0.0036
    born = (ndi.maximum(prev, L2, np.arange(1, ni + 1)) == 0) & keep if (prev is not None and ni) else np.zeros(ni, bool)
    rows.append(dict(year=y, n_patches=int(keep.sum()), area_km2=round(float(s[keep].sum()), 2), n_new=int(born.sum()), new_area_km2=round(float(s[born].sum()), 3))); prev = isl
pd.DataFrame(rows).to_csv(f"{O}/island_patches_annual.csv", index=False)
wa = pd.Series([(Xp[t][belt.ravel()[idx]] == 1).sum() * a if (Xp[t] > 0).mean() > .9 else np.nan for t in range(T)], index=axis.to_timestamp())
wa.to_csv(f"{O}/water_area_monthly.csv", header=["belt_water_km2"])
res["min_water_km2_by_year"] = wa.groupby(wa.index.year).min().round(1).to_dict()
ann = pd.DataFrame({"pioneer_onset_km2": pd.Series(axis[pio[pio < 255].astype(int)].year).value_counts() * a,
                    "erosion_km2": pd.Series(axis[ero[ero < 255].astype(int)].year).value_counts() * a}).sort_index().fillna(0)
ann.to_csv(f"{O}/annual_event_areas.csv")
res["thresholds"] = dict(water_vv=WVV, water_vh=WVH)
json.dump(res, open(f"{O}/summary.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
