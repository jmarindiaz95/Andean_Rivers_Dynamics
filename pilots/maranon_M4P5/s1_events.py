"""Per-pixel event dating from monthly classes (orbit 171), Maranon M4 part 5.
Regular monthly axis 2016-01..2026-11 (131 months); missing months = no data.
Pixel categories (from first and last 12 valid months, and whole record):
  1 stable water (water >=90% of valid months)   2 stable vegetation (classes 3-4 >=90%)
  3 colonized: water-dominated at start (>=50% water) and vegetated at end (>=75% classes 3-4)
  4 eroded: land-dominated at start (>=75% classes 2-4) and water-dominated at end (>=75% water)
  5 other active (seasonal bars, partial change)
Event dates (months since 2016-01; 255 = none), each needing >=6 valid months in its forward window:
  first exposure: first month with land (classes 2-4) in >=2 of 3 months
  pioneer onset:  first month with classes 3-4 in >=75% of the next 12 months
  closed onset:   first month with class 4 in >=75% of the next 12 months
  erosion:        first month with water in >=75% of the next 12 months, after a land-dominated start
Writes events_o171.tif (bands: category, exposure, pioneer, closed, erosion, class before erosion) and ~/work/events.npz"""
import numpy as np, pandas as pd, rasterio, os
W=os.path.expanduser("~/work"); CL=np.load(f"{W}/CL171.npy"); months=pd.read_csv(f"{W}/months171.csv").iloc[:,0].astype(str).tolist()
axis=pd.period_range("2016-01","2026-11",freq="M").strftime("%Y%m").tolist(); T=len(axis)
ref=rasterio.open("p5_refclasses_20m.tif"); C=ref.read(1); IN=C>0
idx=np.flatnonzero(IN.ravel()); N=idx.size
X=np.zeros((T,N),np.uint8)
for i,m in enumerate(months): X[axis.index(m)]=CL[i].ravel()[idx]
del CL
np.save(f"{W}/X.npy",X)
def fwd(x,k):
    n=x.shape[1]; c=np.vstack([np.zeros((1,n),np.int16),np.cumsum(x,0,dtype=np.int16)]); t=np.arange(T)
    e=np.minimum(t+k,T); return (c[e]-c[t]).astype(np.int16)
def first(cond):
    any_=cond.any(0); return np.where(any_,cond.argmax(0),255).astype(np.uint8)
def run(Xc):
    n=Xc.shape[1]; val=Xc>0; water=Xc==1; land=Xc>=2; veg=Xc>=3; closed=Xc==4; nv=val.sum(0)
    vk=fwd(val,12); ok=vk>=6; d=np.maximum(vk,1)
    fw_w=fwd(water,12)/d; fw_v=fwd(veg,12)/d; fw_c=fwd(closed,12)/d
    order=np.cumsum(val,0); last=nv-order+val
    s_=(order<=12)&val; e_=(last<=12)&val
    sw=(water&s_).sum(0)/np.maximum(s_.sum(0),1); sl=(land&s_).sum(0)/np.maximum(s_.sum(0),1)
    ew=(water&e_).sum(0)/np.maximum(e_.sum(0),1); ev=(veg&e_).sum(0)/np.maximum(e_.sum(0),1)
    fw=water.sum(0)/np.maximum(nv,1); fv=veg.sum(0)/np.maximum(nv,1)
    cat=np.full(n,5,np.uint8)
    cat[(sw>=.5)&(ev>=.75)]=3; cat[(sl>=.75)&(ew>=.75)]=4; cat[fw>=.9]=1; cat[fv>=.9]=2
    v3=fwd(val,3); exp_=first((fwd(land,3)>=2)&(v3>=2))
    pio=first((fw_v>=.75)&ok); clo=first((fw_c>=.75)&ok); ero=first((fw_w>=.75)&ok)
    pre=np.zeros(n,np.uint8)
    for j in np.flatnonzero((cat==4)&(ero<255)):
        t=ero[j]; h=Xc[max(0,t-12):t,j]; h=h[h>=2]
        pre[j]=np.bincount(h,minlength=5).argmax() if h.size else 0
    ero=np.where(cat==4,ero,255).astype(np.uint8)
    pio=np.where(np.isin(cat,[3,5]),pio,255).astype(np.uint8); clo=np.where(np.isin(cat,[3,5]),clo,255).astype(np.uint8)
    exp_=np.where(np.isin(cat,[3,5])&(sw>=.5),exp_,255).astype(np.uint8)
    return cat,exp_,pio,clo,ero,pre,sw.astype(np.float32)
R=[np.zeros(N,np.uint8) for _ in range(6)]+[np.zeros(N,np.float32)]
for k in range(0,N,100000):
    for r,v in zip(R,run(X[:,k:k+100000])): r[k:k+100000]=v
cat,exp_,pio,clo,ero,pre,sw=R
out=np.zeros((6,)+C.shape,np.uint8); out[1:5]=255
for b,a in enumerate([cat,exp_,pio,clo,ero,pre]): out[b].ravel()[idx]=a
p=ref.profile; p.update(count=6,dtype="uint8",nodata=None,compress="deflate")
with rasterio.open("events_o171.tif","w",**p) as d:
    d.write(out)
    for b,t in enumerate(["category 1 water 2 stable veg 3 colonized 4 eroded 5 other active","first exposure (months since 2016-01, 255 none)","pioneer onset","closed-vegetation onset","erosion","class before erosion 2 bare 3 pioneer 4 closed"]): d.set_band_description(b+1,t)
np.savez_compressed(f"{W}/events.npz",idx=idx,cat=cat,exp=exp_,pio=pio,clo=clo,ero=ero,pre=pre,sw=sw)
a=0.0004
print("km2 by category:",{k:round((cat==k).sum()*a,1) for k in range(1,6)})
