"""Fixed-length along-valley segments for each river: unit-free units for downstream profiles.
Usage: python3 pipeline/make_segments.py AREAS.gpkg AREA_LAYER RIVERS_LAYER OUT.gpkg [SEG_KM=20] [SMOOTH_KM=20]
- The channel centerline (RIVERS_LAYER, field 'river') is densified every 500 m and smoothed with a moving average over
  SMOOTH_KM to get a valley axis, so segment length is valley length, independent of channel sinuosity.
- Direction: the downstream end is the endpoint nearest to the receiving river (Amazon: the eastern end).
- The axis is cut every SEG_KM from the upstream end; each point of the river's area (AREA_LAYER, field 'river') goes to
  the nearest axis segment (Voronoi), clipped to that river's area. Rivers overlap at confluences, as their areas do.
Fields: seg_id (<RIVER>_<km from upstream, 4 digits>), river, km_start, km_end, km_mid, area_km2, receiving."""
import sys, numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import LineString, MultiPoint, Point
from shapely.ops import voronoi_diagram, unary_union
F, AL, RL, OUT = sys.argv[1:5]; SEG = float(sys.argv[5]) if len(sys.argv) > 5 else 20; SM = float(sys.argv[6]) if len(sys.argv) > 6 else 20
RECV = {"Amazon": None, "Beni": "Madeira", "Mamore": "Madeira", "Madre de Dios": "Beni", "Huallaga": "Maranon", "Pastaza": "Maranon",
        "Maranon": "Amazon", "Ucayali": "Amazon", "Napo": "Amazon", "Putumayo": "Amazon", "Japura": "Amazon", "Jurua": "Amazon",
        "Jutai": "Amazon", "Purus": "Amazon", "Yavari": "Amazon", "Madeira": "Amazon"}
EA = "ESRI:102033"   # South America Albers equal-area: lengths and areas in metres
riv = gpd.read_file(F, layer=RL).to_crs(EA); areas = gpd.read_file(F, layer=AL).to_crs(EA)
riv["geometry"] = riv.geometry.apply(lambda g: g if g.geom_type == "LineString" else max(g.geoms, key=lambda x: x.length))
lines = dict(zip(riv.river, riv.geometry)); out = []
for name, line in lines.items():
    a = areas[areas.river == name]
    if a.empty: print("no area for", name); continue
    area = unary_union(a.geometry.make_valid())
    p0, p1 = Point(line.coords[0]), Point(line.coords[-1]); rcv = RECV.get(name)
    if rcv and rcv in lines: down_is_end = p1.distance(lines[rcv]) < p0.distance(lines[rcv])
    else: down_is_end = p1.x > p0.x          # Amazon: flows east
    if not down_is_end: line = LineString(line.coords[::-1])
    d = np.arange(0, line.length, 500.0); pts = np.array([line.interpolate(x).coords[0] for x in d])
    w = max(1, int(SM * 1000 / 500)); k = np.ones(w) / w
    pad = np.vstack([np.repeat(pts[:1], w // 2, 0), pts, np.repeat(pts[-1:], w - 1 - w // 2, 0)])
    sm = np.column_stack([np.convolve(pad[:, i], k, mode="valid") for i in (0, 1)])
    axis = LineString(sm); L = axis.length
    dd = np.arange(0, L, 500.0); ap = [axis.interpolate(x) for x in dd]; sid = (dd // (SEG * 1000)).astype(int)
    vor = voronoi_diagram(MultiPoint(ap), envelope=area.buffer(50000))
    cells = gpd.GeoDataFrame(geometry=list(vor.geoms), crs=EA)
    pts_g = gpd.GeoDataFrame(dict(sid=sid), geometry=ap, crs=EA)
    cells = gpd.sjoin(cells, pts_g, predicate="contains", how="inner").dissolve(by="sid", as_index=False)
    cells["geometry"] = cells.geometry.intersection(area)
    cells = cells[~cells.geometry.is_empty & (cells.area > 1e6)]
    for _, c in cells.iterrows():
        s = int(c.sid); ks, ke = s * SEG, min((s + 1) * SEG, L / 1000)
        out.append(dict(seg_id=f"{name.upper().replace(' ', '_')}_{int(ks):04d}", river=name, km_start=ks, km_end=round(ke, 1),
                        km_mid=round((ks + ke) / 2, 1), area_km2=round(c.geometry.area / 1e6, 1), receiving=rcv or "", geometry=c.geometry))
    print(f"{name}: valley axis {L/1000:.0f} km (channel {line.length/1000:.0f} km, sinuosity {line.length/L:.2f}), {len(cells)} segments", flush=True)
g = gpd.GeoDataFrame(out, crs=EA).to_crs(4326); g.to_file(OUT)
print(f"{len(g)} segments, {g.area_km2.sum():,.0f} km2 (rivers overlap at confluences) -> {OUT}")
