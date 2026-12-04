"""Waterline relative elevation, Maranon M4 part 5. No gauge yet: stage proxy = monthly open-water area in the
active belt (km2). For pixel p in year y with flood fraction f (months water / valid months, 0<f<1),
relative elevation z = quantile of that year's stage proxy at 1-f (the stage above which the pixel floods).
z is in stage-proxy units (km2 of belt water), relative, not cm. Outputs monthly/waterline_*.csv, waterline_z_annual.tif."""
import numpy as np, pandas as pd, rasterio, os
from scipy.stats import mannwhitneyu
W=os.path.expanduser("~/work"); X=np.load(f"{W}/X.npy"); E=np.load(f"{W}/events.npz"); idx=E["idx"]
belt=np.load(f"{W}/belt.npy").ravel()[idx]; A=np.load(f"{W}/annual_classes.npy")
axis=pd.period_range("2016-01","2026-11",freq="M"); yrs=list(range(2016,2027)); a=0.0004
val=X>0
stage=np.array([(X[t,belt]==1).sum()*a if val[t,belt].mean()>.9 else np.nan for t in range(len(axis))])
Z=np.full((len(yrs),idx.size),np.nan,np.float32)
for i,y in enumerate(yrs):
    sel=np.flatnonzero((axis.year==y)&np.isfinite(stage)); s=stage[sel]; xv=X[sel]
    nv=(xv>0).sum(0); f=(xv==1).sum(0)/np.maximum(nv,1); ok=belt&(nv>=8)&(f>0)&(f<1)
    Z[i,ok]=np.quantile(s,1-f[ok]) if s.size>=8 else np.nan
    print(y,"months",s.size,f"stage {np.nanmin(s):.1f}-{np.nanmax(s):.1f}",f"pixels with z {ok.sum()*a:.1f} km2")
ref=rasterio.open("p5_refclasses_20m.tif"); p=ref.profile; p.update(count=len(yrs),dtype="float32",nodata=np.nan,compress="deflate")
G=np.full((len(yrs),ref.height*ref.width),np.nan,np.float32); G[:,idx]=Z
with rasterio.open("waterline_z_annual.tif","w",**p) as d:
    d.write(G.reshape(len(yrs),ref.height,ref.width)); [d.set_band_description(i+1,str(y)) for i,y in enumerate(yrs)]
# 1) elevation change on pixels with z in both early (2017,2019,2020) and late (2023-2025) periods; 2018 excluded (Jul-Oct gap)
early=np.nanmedian(Z[[1,3,4]],0); late=np.nanmedian(Z[[7,8,9]],0); both=np.isfinite(early)&np.isfinite(late)
dz=late-early; print(f"\npixels with z early and late: {both.sum()*a:.2f} km2; median dz={np.median(dz[both]):+.2f} km2-units, share rising={np.mean(dz[both]>0):.2f}")
cat=E["cat"]
for k,n in [(3,"colonized"),(5,"other active"),(4,"eroded")]:
    m=both&(cat==k)
    if m.sum()>50: print(f"  {n:13s} median dz {np.median(dz[m]):+.2f}  share rising {np.mean(dz[m]>0):.2f}  ({m.sum()*a:.2f} km2)")
# 2) elevation at exposure vs colonization within 24 months
exp_=E["exp"]; pio=E["pio"]; e=np.flatnonzero((exp_<255)&belt); ye=axis[exp_[e].astype(int)].year.values
z0=Z[np.searchsorted(yrs,ye),e]; col=(pio[e]<255)&(pio[e]>=exp_[e])&(pio[e].astype(int)-exp_[e]<=24); fu=(len(axis)-1-exp_[e])>=24
m=np.isfinite(z0)&fu
r=mannwhitneyu(z0[m&col],z0[m&~col]); print(f"\nz in exposure year: colonized<=24m median {np.median(z0[m&col]):.2f} vs not {np.median(z0[m&~col]):.2f} (Mann-Whitney p={r.pvalue:.1e}; n={(m&col).sum()},{(m&~col).sum()} px)")
q=pd.qcut(z0[m],5); t=pd.DataFrame(dict(q=q,col=col[m])).groupby("q",observed=True).col.agg(["mean","size"]); print(t.round(3).to_string())
t.to_csv("monthly/waterline_colonization_by_z.csv")
# 3) stage proxy per month saved
pd.Series(stage,index=axis.to_timestamp()).to_csv("monthly/stage_proxy_belt_water_km2.csv",header=["belt_water_km2"])
