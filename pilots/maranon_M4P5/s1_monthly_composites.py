"""Monthly Sentinel-1 composites per orbit for Maranon M4 part 5, 2016-2026, with Sentinel-1C/1D
correction to Sentinel-1A by quantile mapping.
Correction: on orbit 171, Sentinel-1A and 1C/1D acquire the same scene from 2025-04. Each 1C (or 1D)
date is paired with the nearest 1A date on that orbit within 6 days; pixel values valid in both are pooled
and the 1C quantiles are mapped onto the 1A quantiles (per band, 0.5-99.5%, linear between knots,
constant offset beyond). The same mapping is applied on orbit 47 (no 1A there after 2019).
Composite: per orbit and calendar month, per-pixel median of corrected dB (median is unchanged by the
dB/linear transform). Output composites/oNNN/S1_M4P5_oNNN_YYYYMM.tif: band1 VV, band2 VH (dB*100, int16,
nodata -32768), band3 number of dates with valid VH. Also writes s1_p5_correction_quantiles.csv and
s1_p5_monthly_classmedians.csv (corrected per-date and monthly class medians)."""
import os, sys, glob, pickle, numpy as np, pandas as pd, rasterio
ORB=int(sys.argv[1]) if len(sys.argv)>1 else None
ND=-32768; rng=np.random.default_rng(0)
inv=pd.read_csv("s1_p5_inventory_classmedians.csv",parse_dates=["date"])[["file","date","orbit","platform"]]
inv["plat"]=inv.platform.str[-2:]       # 1A 1B 1C 1D
C=rasterio.open("p5_refclasses_20m.tif").read(1); INSIDE=C>0
NAMES={1:"permanent water",2:"new land 2018-2026 (bars)",3:"new water 2018-2026 (eroded bank)",4:"floodplain >2 km"}
def load(f):
    with rasterio.open(f"s1_p5/{f}") as s: a=s.read().astype("float32"); prof=s.profile
    a[a==ND]=np.nan; a/=100; a[:,~INSIDE]=np.nan; return a,prof
# ---- 1. fit correction ----
Q=np.r_[0.5:100:0.5]
if os.path.exists('s1_p5_correction_fit.pkl'): fit=pickle.load(open('s1_p5_correction_fit.pkl','rb'))
else:
 fit=None
if fit is None:
    fit={}
    o=inv[inv.orbit==171]; A=o[o.plat=="1A"]
    for p in ["1C","1D"]:
        xs={0:[],1:[]}; ys={0:[],1:[]}; npair=0
        for _,r in o[o.plat==p].iterrows():
            dt=(A.date-r.date).abs(); 
            if dt.min()>pd.Timedelta(days=6): continue
            a,_=load(A.loc[dt.idxmin(),"file"]); c,_=load(r.file); npair+=1
            for b in (0,1):
                ok=np.isfinite(a[b])&np.isfinite(c[b]); i=np.flatnonzero(ok.ravel())
                i=rng.choice(i,min(150000,i.size),replace=False)
                xs[b].append(c[b].ravel()[i]); ys[b].append(a[b].ravel()[i])
        fit[p]=dict(npair=npair)
        for b in (0,1):
            if npair: fit[p][b]=(np.percentile(np.concatenate(xs[b]),Q),np.percentile(np.concatenate(ys[b]),Q))
        print(p,"pairs:",npair,flush=True)
    if fit["1D"]["npair"]<3: fit["1D"]={**fit["1C"],"npair":fit["1D"]["npair"],"note":"uses 1C mapping"}
    pickle.dump(fit,open('s1_p5_correction_fit.pkl','wb'))
rows=[]
for p in ["1C","1D"]:
    for b,bn in ((0,"VV"),(1,"VH")):
        qx,qy=fit[p][b]
        for q,x,y in zip(Q,qx,qy): rows.append(dict(sensor=p,band=bn,q=q,src_dB=x,ref1A_dB=y,shift_dB=y-x,npairs=fit[p]["npair"]))
pd.DataFrame(rows).to_csv("s1_p5_correction_quantiles.csv",index=False)
def correct(a,p):
    if p not in fit: return a
    for b in (0,1):
        qx,qy=fit[p][b]; v=a[b]; ok=np.isfinite(v); x=v[ok]
        y=np.interp(x,qx,qy); lo=x<qx[0]; hi=x>qx[-1]
        y[lo]=x[lo]+(qy[0]-qx[0]); y[hi]=x[hi]+(qy[-1]-qx[-1]); v[ok]=y
    return a
# ---- 2. composites + class medians ----
inv["ym"]=inv.date.dt.strftime("%Y%m"); per=[]; mon=[]
sel=inv if ORB is None else inv[inv.orbit==ORB]
for (orb,ym),g in sel.groupby(["orbit","ym"]):
    stk=[]
    for _,r in g.iterrows():
        a,prof=load(r.file); a=correct(a,r.plat); stk.append(a)
        per.append(dict(date=r.date,orbit=orb,platform=r.platform,**{f"{bn}|{NAMES[k]}":np.nanmedian(a[b][C==k]) for k in NAMES for b,bn in ((0,"VV"),(1,"VH"))}))
    S=np.stack(stk)
    import warnings; warnings.simplefilter('ignore')
    with np.errstate(all="ignore"): med=np.nanmedian(S,0)
    n=np.isfinite(S[:,1]).sum(0).astype("int16")
    out=np.where(np.isfinite(med),np.round(med*100),ND).astype("int16")
    os.makedirs(f"monthly/o{orb:03d}",exist_ok=True)
    prof.update(count=3,dtype="int16",nodata=ND,compress="deflate",predictor=2,tiled=True,blockxsize=256,blockysize=256)
    with rasterio.open(f"monthly/o{orb:03d}/S1_M4P5_o{orb:03d}_{ym}.tif","w",**prof) as d:
        d.write(np.stack([out[0],out[1],n])); [d.set_band_description(i+1,t) for i,t in enumerate(["VV_dBx100","VH_dBx100","n_dates_VH"])]
    mon.append(dict(orbit=orb,month=ym,n_dates=len(g),platforms=";".join(sorted(g.plat.unique())),**{f"{bn}|{NAMES[k]}":np.nanmedian(med[b][C==k]) for k in NAMES for b,bn in ((0,"VV"),(1,"VH"))}))
    print(orb,ym,len(g),flush=True)
tag="" if ORB is None else f"_o{ORB:03d}"
pd.DataFrame(per).to_csv(f"monthly/corrected_classmedians{tag}.csv",index=False)
pd.DataFrame(mon).to_csv(f"monthly/monthly_classmedians{tag}.csv",index=False)
print("FINISHED",flush=True)
