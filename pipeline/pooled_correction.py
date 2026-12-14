"""Pooled Sentinel-1C (and 1D) -> Sentinel-1A quantile mapping from many tiles, for tiles with no 1A/1C pairs of their own.
Usage: python3 pipeline/pooled_correction.py ROOT OUT.npz [MAX_TILES=80]
For up to MAX_TILES processed tiles that have >= 10 own 1C pairs (random, seed 0), pairs are rebuilt from the raw clips
exactly as in s1_window_pipeline.py (same orbit, 1A date within 6 days), 20,000 pixels are sampled per pair and band,
and the samples are pooled into one 0.5-99.5% quantile mapping per sensor and band.
Also writes OUT.csv: each tile's own VV/VH shift (1A - 1C) at the 5th, 50th and 95th percentiles, to judge how much
the bias varies between tiles and orbits before the pooled mapping is applied."""
import sys, os, glob, json, numpy as np, pandas as pd, rasterio
ROOT, OUT = sys.argv[1], sys.argv[2]; MAXT = int(sys.argv[3]) if len(sys.argv) > 3 else 80
ND = -32768; Q = np.r_[0.5:100:0.5]; rng = np.random.default_rng(0)
cand = []
for s in glob.glob(f"{ROOT}/*/out_*/summary.json"):
    j = json.load(open(s)); n = (j.get("correction_pairs", {}).get("1C") or [0])[0]
    if n and n >= 10 and j.get("correction_source", {}).get("1C", "own") == "own": cand.append(os.path.dirname(os.path.dirname(s)))
rng.shuffle(cand); cand = cand[:MAXT]; print(len(cand), "tiles with own 1C pairs used", flush=True)
pool = {p: {0: ([], []), 1: ([], [])} for p in ["1C", "1D"]}; rows = []
def load(f):
    with rasterio.open(f) as s: a = s.read().astype("float32")
    a[a == ND] = np.nan; return a / 100
for d in cand:
    t = os.path.basename(d); inv = pd.read_csv(f"{d}/s1_{t}_inventory.csv", dtype={"date": str})
    inv = inv[inv.status.isin(["ok", "exists"])].copy(); inv["date"] = pd.to_datetime(inv.date, format="%Y%m%d"); inv["plat"] = inv.platform.str[-2:]
    inv["file"] = inv.file.map(lambda f: f if os.path.isabs(f) else os.path.join(d, f))
    for p in ["1C", "1D"]:
        best = None
        for orb, o in inv.groupby("orbit"):
            A = o[o.plat == "1A"]; Cc = o[o.plat == p]
            pairs = [(A.loc[(A.date - r.date).abs().idxmin(), "file"], r.file) for _, r in Cc.iterrows()
                     if len(A) and (A.date - r.date).abs().min() <= pd.Timedelta(days=6)]
            if best is None or len(pairs) > len(best[1]): best = (orb, pairs)
        if not best or not best[1]: continue
        own = {0: ([], []), 1: ([], [])}
        for fa, fc in best[1]:
            if not (os.path.exists(fa) and os.path.exists(fc)): continue
            a = load(fa); c = load(fc)
            for b in (0, 1):
                ok = np.flatnonzero((np.isfinite(a[b]) & np.isfinite(c[b])).ravel())
                if ok.size == 0: continue
                ok = rng.choice(ok, min(20000, ok.size), replace=False)
                for dst in (own[b], pool[p][b]): dst[0].append(c[b].ravel()[ok]); dst[1].append(a[b].ravel()[ok])
        for b, bn in ((0, "VV"), (1, "VH")):
            if own[b][0]:
                x = np.concatenate(own[b][0]); y = np.concatenate(own[b][1])
                qx, qy = np.percentile(x, [5, 50, 95]), np.percentile(y, [5, 50, 95])
                rows.append(dict(tile=t, sensor=p, band=bn, orbit=int(best[0]), pairs=len(best[1]),
                                 shift_p05=round(qy[0] - qx[0], 2), shift_p50=round(qy[1] - qx[1], 2), shift_p95=round(qy[2] - qx[2], 2)))
    print(t, "ok", flush=True)
out = {}
for p in ["1C", "1D"]:
    for b in (0, 1):
        if pool[p][b][0]:
            out[f"{p}_{b}_qx"] = np.percentile(np.concatenate(pool[p][b][0]), Q); out[f"{p}_{b}_qy"] = np.percentile(np.concatenate(pool[p][b][1]), Q)
np.savez(OUT, **out); df = pd.DataFrame(rows); df.to_csv(OUT.replace(".npz", ".csv"), index=False)
print("wrote", OUT, sorted(out))
if len(df):
    print("per-tile shift (dB, 1A - 1C), median [p10, p90] across tiles:")
    for (s, b), g in df.groupby(["sensor", "band"]):
        print(f"  {s} {b}: low end {g.shift_p05.median():+.2f} [{g.shift_p05.quantile(.1):+.2f}, {g.shift_p05.quantile(.9):+.2f}]"
              f"  median {g.shift_p50.median():+.2f}  high end {g.shift_p95.median():+.2f}  (n={len(g)})")
