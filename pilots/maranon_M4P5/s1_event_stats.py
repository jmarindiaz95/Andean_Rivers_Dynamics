"""Statistics from events_o171: colonization lags, Kaplan-Meier time to pioneer vegetation after first exposure,
cohorts by exposure year, exposure duration vs lag, annual areas of colonization/erosion, class eroded,
and monthly water area (stage proxy). Writes event_stats_*.csv in monthly/ and prints a summary."""
import numpy as np, pandas as pd, os
from scipy.stats import spearmanr
W=os.path.expanduser("~/work"); E=np.load(f"{W}/events.npz"); X=np.load(f"{W}/X.npy")
axis=pd.period_range("2016-01","2026-11",freq="M"); T=len(axis); a=0.0004
cat,exp_,pio,clo,ero,pre=(E[k] for k in ["cat","exp","pio","clo","ero","pre"])
# monthly water area (stage proxy) over the active zone (all non-stable-veg pixels)
act=cat!=2; val=X>0
wa=pd.Series([(X[t,act]==1).sum()*a if val[t].mean()>.9 else np.nan for t in range(T)],index=axis.to_timestamp())
wa.to_csv("monthly/water_area_monthly.csv",header=["water_km2"])
yr=wa.groupby(wa.index.year).agg(["min","max"]); print("water area km2 min/max by year:\n",yr.round(1).T.to_string())
# lags
m=(exp_<255)&(pio<255)&(pio>=exp_); lag=(pio[m].astype(int)-exp_[m]); 
m2=m&(clo<255)&(clo>=pio); lag2=(clo[m2].astype(int)-pio[m2])
print(f"\nexposed pixels: {(exp_<255).sum()*a:.1f} km2; colonized after exposure: {m.sum()*a:.1f} km2")
print("lag exposure->pioneer (months) pct 10/25/50/75/90:",np.percentile(lag,[10,25,50,75,90]))
print("lag pioneer->closed (months) pct 10/25/50/75/90:",np.percentile(lag2,[10,25,50,75,90]), f"n={m2.sum()*a:.1f} km2")
# Kaplan-Meier time to pioneer onset since exposure, censored at end of record
e=exp_<255; t_ev=np.where(pio[e]<255,pio[e].astype(int)-exp_[e],T-1-exp_[e]).clip(0); ev=(pio[e]<255)&(pio[e]>=exp_[e])
ts=np.arange(0,121); S=1.0; km=[]
for t in ts:
    risk=(t_ev>=t).sum(); d=((t_ev==t)&ev).sum(); S*= (1-d/risk) if risk else 1; km.append((t,risk,d,1-S))
km=pd.DataFrame(km,columns=["months","at_risk","events","P_colonized"]); km.to_csv("monthly/km_time_to_pioneer.csv",index=False)
print("\nKaplan-Meier P(colonized) at 6/12/24/36/60 months:",km.set_index("months").P_colonized.loc[[6,12,24,36,60]].round(3).to_dict())
# cohorts by exposure year: share colonized within 24 months (cohorts with full follow-up)
ey=axis[exp_[e].astype(int)].year
df=pd.DataFrame(dict(year=ey,col24=ev&(t_ev<=24),fu=(T-1-exp_[e])>=24))
co=df[df.fu].groupby("year").agg(km2=("col24",lambda s:s.size*a),share_colonized_24m=("col24","mean"))
print("\ncohort by first-exposure year:\n",co.round(3).to_string()); co.to_csv("monthly/cohorts_exposure_year.csv")
# exposure duration in the 12 months after exposure vs lag
ex=X[:, np.flatnonzero(e)]; dur=[]
for j,t0 in enumerate(exp_[e].astype(int)):
    w=ex[t0:t0+12,j]; w=w[w>0]; dur.append((w>=2).mean()*12 if w.size>=6 else np.nan)
dur=np.array(dur); mm=ev&np.isfinite(dur)
r=spearmanr(dur[mm],t_ev[mm]); print(f"\nmonths exposed in first year vs lag to pioneer: Spearman rho={r.statistic:.2f} (n={mm.sum()} px)")
q=pd.qcut(dur[np.isfinite(dur)],4,duplicates="drop"); 
tab=pd.DataFrame(dict(q=q,col24=(ev&(t_ev<=24))[np.isfinite(dur)])).groupby("q",observed=True).col24.agg(["mean","size"])
print("share colonized within 24 months by first-year exposure (months):\n",tab.round(3).to_string())
# annual areas
ann=pd.DataFrame({"pioneer_onset_km2":pd.Series(axis[pio[pio<255].astype(int)].year).value_counts()*a,
                  "closed_onset_km2":pd.Series(axis[clo[clo<255].astype(int)].year).value_counts()*a,
                  "erosion_km2":pd.Series(axis[ero[ero<255].astype(int)].year).value_counts()*a}).sort_index().fillna(0)
print("\nannual areas (km2; last ~12 months censored by the 12-month window):\n",ann.round(2).to_string()); ann.to_csv("monthly/annual_event_areas.csv")
pc=pd.Series(pre[(cat==4)&(ero<255)]).map({0:"unknown",2:"bare",3:"pioneer",4:"closed veg"}).value_counts()*a
print("\nland type eroded (km2):",pc.round(2).to_dict())
