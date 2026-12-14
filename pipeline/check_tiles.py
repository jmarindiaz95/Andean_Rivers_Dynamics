"""Quality check of all processed tiles before aggregation.
Usage: python3 pipeline/check_tiles.py ROOT TILELIST.txt [TILELIST2.txt ...]
Writes ROOT/tile_qc.csv (one row per expected tile) and prints a summary:
  missing tiles (no DONE), tiles with no Sentinel-1 items, download errors, few months of data,
  Sentinel-1C correction fitted or not, and the main orbit chosen."""
import sys, os, json, re, glob, pandas as pd
ROOT = sys.argv[1]; expected = []
for f in sys.argv[2:]: expected += [l.strip() for l in open(f) if l.strip()]
rows = []
for t in dict.fromkeys(expected):
    d = os.path.join(ROOT, t); r = dict(tile=t, done=os.path.exists(os.path.join(d, "DONE")))
    dl = os.path.join(d, "download.log")
    if os.path.exists(dl):
        txt = open(dl).read()
        m = re.findall(r"(\d+)/(\d+) done, errors=(\d+)", txt)
        if m: r.update(acq_done=int(m[-1][0]), acq_total=int(m[-1][1]), dl_errors=int(m[-1][2]))
        r["no_items"] = bool(re.search(r"^0 items", txt, re.M))
    iv = os.path.join(d, f"s1_{t}_inventory.csv")
    if os.path.exists(iv):
        ivd = pd.read_csv(iv, usecols=lambda c: c in ("platform", "status"))
        ivd = ivd[ivd.status.isin(["ok", "exists"])] if "status" in ivd else ivd
        r["n_1C"] = int((ivd.platform == "SENTINEL-1C").sum()); r["n_1D"] = int((ivd.platform == "SENTINEL-1D").sum())
    s = glob.glob(os.path.join(d, f"out_{t}", "summary.json"))
    if s:
        j = json.load(open(s[0]))
        r.update(main_orbit=j.get("main_orbit"), months_with_data=j.get("months_with_data"),
                 s1c_pairs=(j.get("correction_pairs", {}).get("1C") or [None])[0],
                 water_km2=j.get("category_km2", {}).get("stable water"), exposed_km2=j.get("exposed_km2"),
                 corr_1C=j.get("correction_source", {}).get("1C", "own" if (j.get("correction_pairs", {}).get("1C")) else "none"))
    rows.append(r)
q = pd.DataFrame(rows); q.to_csv(os.path.join(ROOT, "tile_qc.csv"), index=False)
n = len(q); done = int(q.done.sum())
print(f"expected {n} tiles, DONE {done}, missing {n - done}")
if n - done: print("  missing:", " ".join(q.loc[~q.done, "tile"].head(40)), "..." if n - done > 40 else "")
if "no_items" in q: print(f"tiles with no Sentinel-1 items: {int(q.no_items.fillna(False).sum())}")
if "dl_errors" in q:
    e = q[q.dl_errors.fillna(0) > 0]; print(f"tiles with download errors left: {len(e)}", " ".join(e.tile.head(20)))
if "months_with_data" in q:
    few = q[q.months_with_data.notna() & (q.months_with_data < 100)]
    print(f"tiles with < 100 of 131 months: {len(few)}", " ".join(few.tile.head(20)))
    print("months with data, median / min:", q.months_with_data.median(), q.months_with_data.min())
if "n_1C" in q and "corr_1C" in q:
    need = q.done & (q.n_1C.fillna(0) > 0) & q.corr_1C.isin(["none", "MISSING"])
    print(f"tiles WITH Sentinel-1C data but no correction: {int(need.sum())}  (tiles with no 1C data need none: {int((q.done & (q.n_1C.fillna(0) == 0)).sum())})")
    q.loc[need, "tile"].to_csv(os.path.join(ROOT, "tiles_need_1C_correction.txt"), index=False, header=False)
    print("  list written to", os.path.join(ROOT, "tiles_need_1C_correction.txt"))
if "main_orbit" in q: print("main orbit counts:", q.main_orbit.value_counts().head(12).to_dict())
print("wrote", os.path.join(ROOT, "tile_qc.csv"))
