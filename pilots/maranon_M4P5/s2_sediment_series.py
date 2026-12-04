"""Optical suspended-sediment proxy over the channel, Maranon M4 part 5, Sentinel-2 L2A 2016-2026 (Planetary Computer).
NOT YET RUN: needs network access to planetarycomputer.microsoft.com and *.blob.core.windows.net.
Per scene: read B03 (green), B04 (red), B08 (NIR), SCL on the 20 m part-5 grid (EPSG:32718);
keep permanent-water pixels (p5_refclasses_20m.tif == 1) whose SCL is water (6) and not cloud/shadow/cirrus/snow
(3,8,9,10,11); require >= 200 clear pixels (8 ha). Record median reflectance per band, red/green ratio and NIR/red,
and the clear-pixel count. Output s2_channel_reflectance.csv (one row per scene); monthly medians follow.
Reflectance -> SSC needs calibration against HYBAM gauge samples (e.g. exponential fit on red or NIR/red)."""
import numpy as np, pandas as pd, rasterio, sys
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
import pystac_client, planetary_computer as pc
from concurrent.futures import ThreadPoolExecutor
ref=rasterio.open("p5_refclasses_20m.tif"); W=ref.read(1)==1; T,H,Wd=ref.transform,ref.height,ref.width
cat=pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",modifier=pc.sign_inplace)
items=list(cat.search(collections=["sentinel-2-l2a"],bbox=[-74.89,-4.79,-74.66,-4.47],datetime="2016-01-01/2026-11-30",
                      query={"eo:cloud_cover":{"lt":95}}).items())
print(len(items),"scenes",flush=True)
def rd(h,rs):
    with rasterio.open(h) as s, WarpedVRT(s,crs="EPSG:32718",transform=T,width=Wd,height=H,resampling=rs) as v: return v.read(1)
def do(it):
    try:
        scl=rd(it.assets["SCL"].href,Resampling.nearest); ok=W&(scl==6)
        n=int(ok.sum()); r=dict(id=it.id,date=str(it.datetime.date()),tile=it.properties.get("s2:mgrs_tile"),n_clear=n,
            cloud_scene=it.properties.get("eo:cloud_cover"))
        if n<200: return r
        for b in ["B03","B04","B08"]:
            a=rd(it.assets[b].href,Resampling.average).astype("float32")
            off=1000 if it.properties.get("s2:processing_baseline","0")>="04.00" else 0
            r[b]=float(np.median((a[ok]-off)/10000))
        r["red_green"]=r["B04"]/r["B03"]; r["nir_red"]=r["B08"]/r["B04"]; return r
    except Exception as e: return dict(id=it.id,error=str(e)[:120])
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 12) as ex: rows=list(ex.map(do,items))
df=pd.DataFrame(rows); df.to_csv("s2_channel_reflectance.csv",index=False)
ok=df.dropna(subset=["B04"]); ok["month"]=pd.to_datetime(ok.date).dt.to_period("M")
m=ok.groupby("month").agg(n_dates=("date","nunique"),red=("B04","median"),nir_red=("nir_red","median"))
m.to_csv("s2_channel_monthly.csv"); print(f"usable scenes {len(ok)}/{len(df)}; months with >=1 usable date {len(m)}/131")
