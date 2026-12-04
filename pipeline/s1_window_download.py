"""Download Sentinel-1 RTC (Planetary Computer) clipped to one polygon (pilot_NAME.gpkg), 2016-2026.
One COG per acquisition (date + relative orbit): band1 VV, band2 VH, int16 dB*100, nodata -32768,
20 m grid in the polygon's projected CRS (its UTM zone; EPSG:32718 if the file is not projected),
average resampling from native 10 m, outside polygon = nodata. Resumable.
Env S1_DATES (default 2016-01-01/2026-11-30) limits the date range, e.g. for a quick test."""
import os, sys, time, numpy as np, pandas as pd, geopandas as gpd, rasterio, rasterio.features
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
from affine import Affine
import pystac_client, planetary_computer as pc
from concurrent.futures import ThreadPoolExecutor, as_completed
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",
                  GDAL_HTTP_MULTIPLEX="YES", GDAL_HTTP_MAX_RETRY="5", GDAL_HTTP_RETRY_DELAY="3", GDAL_HTTP_TIMEOUT="90", GDAL_HTTP_CONNECTTIMEOUT="30")
NAME=sys.argv[2]; OUT=f"s1_{NAME}"; LOG=f"s1_{NAME}_inventory.csv"; RES=20; NODATA=-32768; os.makedirs(OUT,exist_ok=True)
P5=gpd.read_file(f"pilot_{NAME}.gpkg")
P5=P5 if (P5.crs is not None and P5.crs.is_projected) else P5.to_crs(32718)
CRS=P5.crs.to_string(); poly=P5.geometry.iloc[0]
xmin,ymin,xmax,ymax=P5.total_bounds; xmin=np.floor(xmin/RES)*RES; ymax=np.ceil(ymax/RES)*RES
NX=int(np.ceil((xmax-xmin)/RES)); NY=int(np.ceil((ymax-ymin)/RES)); GT=Affine(RES,0,xmin,0,-RES,ymax)
MASK=rasterio.features.geometry_mask([poly],out_shape=(NY,NX),transform=GT,invert=True)
g5=P5.to_crs(4326).geometry.iloc[0]
cat=pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1")
items=[i for i in cat.search(collections=["sentinel-1-rtc"],intersects=g5.__geo_interface__,datetime=os.environ.get("S1_DATES","2016-01-01/2026-11-30")).items()]
groups={}
for i in items:
    k=(pd.Timestamp(i.datetime).strftime("%Y%m%d"), i.properties["sat:relative_orbit"]); groups.setdefault(k,[]).append(i)
print(f"{len(items)} items, {len(groups)} acquisitions", flush=True)

def read(href):
    with rasterio.open(href) as s, WarpedVRT(s,crs=CRS,transform=GT,width=NX,height=NY,
            resampling=Resampling.average,src_nodata=s.nodata,nodata=np.nan,dtype="float32") as v:
        return v.read(1)

def do(key):
    date,orb=key; its=groups[key]; fn=f"{OUT}/S1RTC_{NAME}_{date}_o{orb:03d}.tif"
    p=its[0].properties; rec=dict(date=date,orbit=orb,platform=p["platform"].upper(),pass_=p["sat:orbit_state"],
        n_frames=len(its),file=fn,item_ids=";".join(i.id for i in its))
    if os.path.exists(fn): rec.update(status="exists"); return rec
    t0=time.time(); out=np.full((2,NY,NX),NODATA,np.int16)
    for b,band in enumerate(["vv","vh"]):
        stack=[]
        for i in its:
            si=pc.sign(i)
            if band in si.assets: stack.append(read(si.assets[band].href))
        if not stack: continue
        a=np.nanmean(np.stack(stack),0) if len(stack)>1 else stack[0]
        ok=np.isfinite(a)&(a>0)&MASK
        out[b][ok]=np.clip(np.round(1000*np.log10(a[ok])),-32767,32767).astype(np.int16)   # dB*100
    rec.update(valid_vv=float((out[0]!=NODATA)[MASK].mean()), valid_vh=float((out[1]!=NODATA)[MASK].mean()), sec=round(time.time()-t0,1))
    prof=dict(driver="GTiff",width=NX,height=NY,count=2,dtype="int16",crs=CRS,transform=GT,nodata=NODATA,
              compress="deflate",predictor=2,tiled=True,blockxsize=256,blockysize=256)
    tmp=fn+".part"
    with rasterio.open(tmp,"w",**prof) as d:
        d.write(out); d.set_band_description(1,"VV_gamma0_dBx100"); d.set_band_description(2,"VH_gamma0_dBx100")
        d.update_tags(date=date,relative_orbit=orb,platform=rec["platform"],orbit_state=rec["pass_"],source="Planetary Computer sentinel-1-rtc",items=rec["item_ids"])
    os.replace(tmp,fn); rec.update(status="ok"); return rec

keys=sorted(groups); recs=[]; done=0
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 12) as ex:
    futs={ex.submit(do,k):k for k in keys}
    for f in as_completed(futs):
        try: r=f.result()
        except Exception as e: k=futs[f]; r=dict(date=k[0],orbit=k[1],status=f"error: {type(e).__name__}: {str(e)[:150]}")
        recs.append(r); done+=1
        if done%10==0 or done==len(keys):
            pd.DataFrame(recs).sort_values(["date","orbit"]).to_csv(LOG,index=False)
            print(f"{done}/{len(keys)} done, errors={sum(str(x.get('status','')).startswith('error') for x in recs)}", flush=True)
print("FINISHED", flush=True)
