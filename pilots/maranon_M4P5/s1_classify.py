"""Classify monthly orbit-171 composites, Maranon M4 part 5 (provisional thresholds, dB):
 1 water            VV < -16 and VH < -20
 2 bare sediment    VH < -20 and VV >= -16
 3 pioneer veg      -20 <= VH < -15
 4 closed veg/forest VH >= -15
 0 no data / outside polygon. Input dB smoothed with a 3x3 median filter first.
Writes ~/work/CL171.npy (months x rows x cols, uint8) and classes_o171_monthly.tif (one band per month)."""
import numpy as np, rasterio, pandas as pd, os
from scipy.ndimage import median_filter
W=os.path.expanduser("~/work"); S=np.load(f"{W}/S171.npy"); months=pd.read_csv(f"{W}/months171.csv").iloc[:,0].astype(str).tolist()
C=rasterio.open("p5_refclasses_20m.tif").read(1); IN=C>0
CL=np.zeros((S.shape[0],)+C.shape,np.uint8)
for i in range(S.shape[0]):
    vv=S[i,0].astype("float32")/100; vh=S[i,1].astype("float32")/100
    bad=(S[i,0]==-32768)|(S[i,1]==-32768)|~IN
    vv[bad]=np.nan; vh[bad]=np.nan
    fill_vv=np.where(np.isnan(vv),-30,vv); fill_vh=np.where(np.isnan(vh),-30,vh)
    vv=median_filter(fill_vv,3); vh=median_filter(fill_vh,3)
    c=np.where(vh>=-15,4,np.where(vh>=-20,3,np.where(vv<-16,1,2))).astype(np.uint8)
    c[bad]=0; CL[i]=c
np.save(f"{W}/CL171.npy",CL)
prof=rasterio.open("p5_refclasses_20m.tif").profile; prof.update(count=len(months),dtype="uint8",nodata=0,compress="deflate",tiled=True,blockxsize=256,blockysize=256)
with rasterio.open("classes_o171_monthly.tif","w",**prof) as d:
    d.write(CL)
    for i,m in enumerate(months): d.set_band_description(i+1,m)
print("classified",CL.shape)
