import numpy as np, pandas as pd, rasterio, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
plt.rcParams.update({"font.size":9,"axes.labelsize":9,"axes.titlesize":9,"xtick.labelsize":7,"ytick.labelsize":7,"legend.fontsize":8,
 "axes.spines.top":False,"axes.spines.right":False,"legend.frameon":False,"savefig.dpi":300,"savefig.bbox":"tight","axes.titlelocation":"left"})
km=pd.read_csv("monthly/km_time_to_pioneer.csv"); tm=pd.read_csv("monthly/transition_matrix_annual.csv",index_col=0)
ev=rasterio.open("events_o171.tif").read(1)
fig=plt.figure(figsize=(7.2,5.6)); gs=fig.add_gridspec(2,3,width_ratios=[1,1,1.05],hspace=.55,wspace=.5)
a=fig.add_subplot(gs[0,0]); a.step(km.months,km.P_colonized*100,where="post",color="#d9822b",lw=1.6)
a.set_xlabel("Months since bar first exposed"); a.set_ylabel("Colonized by pioneer\nvegetation (%)"); a.set_xlim(0,100); a.set_ylim(0,70)
a.set_title("Half of exposed bars\nvegetate within 5 years"); a.text(-0.3,1.18,"a",transform=a.transAxes,fontweight="bold",fontsize=10)
b=fig.add_subplot(gs[0,1]); labs=["≤3","3–4","4–7",">7"]; v=[11.0,28.0,36.4,64.0]; n=[14602,4318,6829,7795]
b.bar(range(4),v,color="#d9822b",width=.65)
for i,(x,k) in enumerate(zip(v,n)): b.text(i,x+1.5,f"{x:.0f}%",ha="center",fontsize=7)
b.set_xticks(range(4),labs); b.set_xlabel("Months exposed in first year"); b.set_ylabel("Colonized within 24 months (%)"); b.set_ylim(0,75)
b.set_title("Longer exposure,\nfaster colonization"); b.text(-0.3,1.18,"b",transform=b.transAxes,fontweight="bold",fontsize=10)
c=fig.add_subplot(gs[1,0:2]); cls=["bare","pioneer","closed veg"]; p=[tm.loc[k,"water"] for k in cls]
c.scatter(range(3),p,s=40,color=["#c9a227","#d9822b","#2e7d32"],zorder=3); c.vlines(range(3),1e-3,p,color="0.7",lw=1)
for i,x in enumerate(p): c.text(i+.08,x,f"{x:.3f}/yr",va="center",fontsize=7)
c.set_yscale("log"); c.set_ylim(1e-3,1); c.set_yticks([1e-3,1e-2,1e-1,1],["0.001","0.01","0.1","1"]); c.set_xticks(range(3),["Bare sediment","Pioneer vegetation","Closed vegetation"]); c.set_xlim(-.4,2.6)
c.set_ylabel("Annual probability\nof erosion to water"); c.set_title("Vegetation cuts erodibility ~110-fold (bare → closed)")
c.text(-0.15,1.12,"c",transform=c.transAxes,fontweight="bold",fontsize=10)
d=fig.add_subplot(gs[:,2]); cm=ListedColormap(["white","#9ecae1","#e0e0e0","#d9822b","#7b3294","#f2d16b"])
r_,c_=np.where((ev>0)&(ev!=2)); ev=ev[max(r_.min()-40,0):r_.max()+40,max(c_.min()-40,0):c_.max()+40]
d.imshow(ev,cmap=cm,vmin=-.5,vmax=5.5,interpolation="nearest"); d.set_xticks([]); d.set_yticks([])
for s in d.spines.values(): s.set_visible(False)
import matplotlib.patches as mp
d.legend(handles=[mp.Patch(color=c_,label=l) for c_,l in zip(["#9ecae1","#e0e0e0","#d9822b","#7b3294","#f2d16b"],["Stable water","Stable vegetation","Colonized 2016–26","Eroded 2016–26","Other active"])],
         loc="upper center",bbox_to_anchor=(.5,-.01),fontsize=7,ncol=1)
d.set_title("Change 2016–2026,\nM4 part 5 (~22 km)"); d.text(-0.12,1.16,"d",transform=d.transAxes,fontweight="bold",fontsize=10)
fig.savefig("P5_pilot_dynamics.png")
