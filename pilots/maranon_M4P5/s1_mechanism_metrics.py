"""Mechanism metrics for one window from its event outputs (works for the Mac M4P5 files).
Turnover (reworking) time = active-belt area / mean annual eroded area (2017-2024, uncensored years).
Stabilization time = median months from first exposure to closed-vegetation onset (pixels with both).
Exposure-erosion lag: deseasonalised monthly series, CCF at lags 0..12 (exposure leading);
significance by 2000 circular-shift permutations of the exposure series, using the max |r| over lags 0..12."""
import numpy as np, pandas as pd, os, json
W=os.path.expanduser("~/work"); E=np.load(f"{W}/events.npz"); belt=np.load(f"{W}/belt.npy")
axis=pd.period_range("2016-01","2026-11",freq="M"); a=4e-4
exp_,pio,clo,ero=E["exp"],E["pio"],E["clo"],E["ero"]
er=pd.Series(np.bincount(ero[ero<255],minlength=len(axis))*a,index=axis)
yr=er.groupby(er.index.year).sum().loc[2017:2024]; belt_km2=belt.sum()*a
m=(exp_<255)&(clo<255)&(clo>=exp_); stab=float(np.median(clo[m].astype(int)-exp_[m]))
m1=(exp_<255)&(pio<255)&(pio>=exp_); stab_p=float(np.median(pio[m1].astype(int)-exp_[m1]))
xs=pd.Series(np.bincount(exp_[exp_<255],minlength=len(axis))*a,index=axis)
s=pd.DataFrame(dict(ero=er,acc=xs)).iloc[12:-12]; d=s-s.groupby(s.index.month).transform("mean")
def ccf(x,y): return np.array([np.corrcoef(x[k:],y[:len(y)-k])[0,1] if k else np.corrcoef(x,y)[0,1] for k in range(13)])
e_,x_=d.ero.values,d.acc.values; c=ccf(e_,x_); obs=np.nanmax(np.abs(c)); kb=int(np.nanargmax(np.abs(c)))
rng=np.random.default_rng(0); null=[np.nanmax(np.abs(ccf(e_,np.roll(x_,rng.integers(12,len(x_)-12))))) for _ in range(2000)]
p=float((np.sum(np.array(null)>=obs)+1)/2001)
out=dict(window="M4P5",belt_km2=round(belt_km2,1),mean_annual_erosion_km2=round(float(yr.mean()),3),turnover_years=round(belt_km2/float(yr.mean()),1),
         stabilization_months_exposure_to_closed=stab,median_months_exposure_to_pioneer=stab_p,
         ccf_best_lag_months=kb,ccf_best_r=round(float(c[kb]),2),ccf_perm_p=round(p,3))
out["ratio_turnover_to_stabilization"]=round(out["turnover_years"]/(stab/12),1)
json.dump(out,open("monthly/mechanism_metrics.json","w"),indent=1); print(json.dumps(out,indent=1))
