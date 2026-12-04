"""Dynamics metrics, Maranon M4 part 5, orbit 171 classes.
Annual dry-season class per pixel = mode of valid classes Jun-Nov. Active belt = pixels within 1 km of
water in any annual map. Outputs in monthly/: transition matrix (pooled annual), residence times,
stationary vs observed shares, relative erodibility, hydroperiod, island/bar patches, erosion-accretion CCF."""
import numpy as np, pandas as pd, rasterio, os
from scipy import ndimage as ndi
W=os.path.expanduser("~/work"); X=np.load(f"{W}/X.npy"); E=np.load(f"{W}/events.npz"); idx=E["idx"]
C=rasterio.open("p5_refclasses_20m.tif").read(1); sh=C.shape; a=0.0004
axis=pd.period_range("2016-01","2026-11",freq="M"); yrs=range(2016,2027)
def grid(v,fill=0):
    g=np.full(sh[0]*sh[1],fill,v.dtype); g[idx]=v; return g.reshape(sh)
A={}
for y in yrs:
    sel=np.flatnonzero((axis.year==y)&(axis.month>=6)&(axis.month<=11))
    cnt=np.stack([(X[sel]==k).sum(0) for k in range(1,5)]); m=cnt.argmax(0)+1; m[cnt.sum(0)==0]=0
    A[y]=grid(m.astype(np.uint8))
wat_any=np.any([A[y]==1 for y in yrs],0)
belt=ndi.distance_transform_edt(~wat_any)<=50
print(f"active belt {belt.sum()*a:.0f} km2")
names=["water","bare","pioneer","closed veg"]
M=np.zeros((4,4))
for y in range(2016,2026):
    p=A[y][belt]; q=A[y+1][belt]; ok=(p>0)&(q>0)
    M+=np.histogram2d(p[ok],q[ok],bins=[np.arange(.5,5),np.arange(.5,5)])[0]
P=M/M.sum(1,keepdims=True)
Pm=pd.DataFrame(P,index=names,columns=names); print("\nannual transition probabilities (row = year t, col = year t+1):\n",Pm.round(3).to_string())
Pm.to_csv("monthly/transition_matrix_annual.csv")
res=1/(1-np.diag(P)); print("\nresidence time (years):",dict(zip(names,res.round(1))))
w,v=np.linalg.eig(P.T); st=np.real(v[:,np.argmin(abs(w-1))]); st/=st.sum()
obs=[(A[2026][belt]==k).mean() for k in range(1,5)]; o16=[(A[2016][belt]==k).mean() for k in range(1,5)]
print("shares 2016 / 2026 / stationary:",{n:(round(x,3),round(y,3),round(z,3)) for n,x,y,z in zip(names,o16,obs,st)})
print("annual P(-> water) by class (erodibility):",dict(zip(names[1:],P[1:,0].round(3))))
# hydroperiod: months water per year, active belt, by dry-season class of that year
hp=[]
for y in yrs:
    sel=np.flatnonzero(axis.year==y); xv=X[sel]; nv=(xv>0).sum(0); h=grid(((xv==1).sum(0)/np.maximum(nv,1)*12).astype(np.float32),np.nan)
    for k in (2,3,4):
        m=belt&(A[y]==k); hp.append(dict(year=y,cls=names[k-1],mean_months_water=float(np.nanmean(h[m])),km2=m.sum()*a))
hp=pd.DataFrame(hp); hp.to_csv("monthly/hydroperiod_by_class_year.csv",index=False)
print("\nmean months of open water per year, by dry-season class:\n",hp.pivot(index="year",columns="cls",values="mean_months_water").round(2).to_string())
# islands / bars: land components inside belt not connected to the largest land component
prev=None; rows=[]
for y in yrs:
    land=belt&(A[y]>=2); lab,n=ndi.label(land); sz=np.bincount(lab.ravel()); sz[0]=0
    main=sz.argmax(); isl=(lab>0)&(lab!=main)
    L,ni=ndi.label(isl); s=np.bincount(L.ravel())[1:]*a; keep=s>=0.0036   # >= 9 px
    veg=ndi.mean(A[y]>=3,L,np.arange(1,ni+1)) if ni else np.array([])
    if prev is not None and ni:
        ov=ndi.maximum(prev,L,np.arange(1,ni+1)); born=(ov==0)&keep
    else: born=np.zeros(ni,bool)
    rows.append(dict(year=y,n_patches=int(keep.sum()),area_km2=float(s[keep].sum()),veg_frac_area=float((veg[keep]*s[keep]).sum()/max(s[keep].sum(),1e-9)) if ni else np.nan,
                     n_new=int(born.sum()),new_area_km2=float(s[born].sum())))
    prev=isl
pt=pd.DataFrame(rows); pt.to_csv("monthly/island_patches_annual.csv",index=False); print("\nislands/bars (dry season):\n",pt.round(3).to_string())
# erosion vs accretion timing (reach level): monthly counts of erosion events and first exposures, deseasonalised CCF
ero=E["ero"]; exp_=E["exp"]
es=pd.Series(np.bincount(ero[ero<255],minlength=len(axis))*a,index=axis); xs=pd.Series(np.bincount(exp_[exp_<255],minlength=len(axis))*a,index=axis)
s=pd.DataFrame(dict(ero=es,acc=xs)).iloc[12:-12]
an=s.groupby(s.index.year).sum(); print("\nannual erosion vs exposure (km2):\n",an.round(2).T.to_string())
d=s-s.groupby(s.index.month).transform("mean")
cc={k:d.ero.corr(d.acc.shift(k)) for k in range(-12,13)}; best=max(cc,key=lambda k:abs(cc[k]))
print(f"CCF erosion(t) vs exposure(t-k): strongest k={best} r={cc[best]:.2f}; k=0 r={cc[0]:.2f}  (k>0: exposure leads)")
print("annual corr erosion vs exposure:",round(an.ero.corr(an.acc),2))
np.save(f"{W}/annual_classes.npy",np.stack([A[y] for y in yrs])); np.save(f"{W}/belt.npy",belt)
