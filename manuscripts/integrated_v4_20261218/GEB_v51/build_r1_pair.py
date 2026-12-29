"""Render Fig. 3 from the unchanged adopted R1 density estimator; no model refit."""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"analysis/axis_reanalysis"))
from axis_join import pair,read_axis
from analysis.v5 import r1_nuclear_distribution_audit as N
D=N.D
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
root=Path("work/bio18_geo/private")
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
locked=Path(sys.argv[2])
d,_=D.B.load_source(root/"decoded/observations.csv.gz",root/"decoded/measurement_receipt.json",D.B.EXTRA)
assert (len(d),d.accepted_key.nunique())==(157822,242)
raw=pd.read_csv(root/"decoded/observations.csv.gz",dtype={"obs_id":str},usecols=["obs_id","accepted_key","taxon_name"],low_memory=False)
_,new,cov=pair(d,raw.loc[d.index,"obs_id"],read_axis(root/"axis"))
assert (len(new),new.accepted_key.nunique())==(157493,241)
taxa,mu,sd=D.B.prepare(new,"photo_equal")
z=[(q["z"]-mu)/sd for q in taxa]
keys=list(new.groupby("accepted_key",sort=True).groups)
names,_=N.source_names(raw,keys)
pair_names=["Cirsium undulatum","Cirsium drummondii"]
a,b=[names[k] for k in pair_names]
ii,jj=np.triu_indices(len(z),1)
C,_,_=D.normalized(sum(D.climate_gram([v[:,:5] for v in z],s) for s in D.SEEDS[:2])/2)
K=[D.hdr(v[:,5:],.25) for v in z]
x=C[ii,jj];y=np.array([D.trait_pair(K[i],K[j])[1] for i,j in zip(ii,jj)])
row=pd.read_csv(locked/"r1_axis_overlap.csv").iloc[0]
assert len(x)==row.pairs==28920
np.testing.assert_allclose(y.mean(),row.mean_overlap,atol=1e-8)
binid=np.minimum((x*10).astype(int),9)
bins=pd.read_csv(locked/"r1_bins.csv")
for r in bins.itertuples():
    m=binid==r.bin-1
    assert m.sum()==r.n
    np.testing.assert_allclose([x[m].mean(),y[m].mean()],[r.climate,r.overlap],atol=1e-8)
p,xp= D.trait_pair(K[a],K[b])[1],float(C[a,b])
lo=np.minimum(K[a]["lo"],K[b]["lo"]);hi=np.maximum(K[a]["hi"],K[b]["hi"])
# Project the same normalized densities onto two display axes, without refitting.
m=[]
for q in [K[a],K[b]]:
    v=np.zeros(tuple(hi[:2]-lo[:2]),float)
    ss=tuple(slice(int(i),int(j)) for i,j in zip(q["lo"][:2]-lo[:2],q["hi"][:2]-lo[:2]))
    v[ss]=q["p"].sum(axis=2,dtype=np.float64)
    m.append(v)
over2=float(np.minimum(*m).sum())
X,Y=[np.arange(l,h)*.25 for l,h in zip(lo[:2],hi[:2])]
np.savez_compressed(out/"display.npz",X=X,Y=Y,m=m,bc=bins.climate,bo=bins.overlap,hx=x,hy=y)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8.5,"pdf.fonttype":42})
fig,(ax,bx)=plt.subplots(1,2,figsize=(168/25.4,3.38),gridspec_kw={"width_ratios":[1,1.25]})
fig.subplots_adjust(left=.104,right=.879,bottom=.20,top=.76,wspace=.37)
colors=["#326aa0","#bd5e2f"]
shared=np.minimum(*m)
if shared.max()>0: ax.contourf(X,Y,shared.T,levels=np.r_[shared.max()*np.array([.015,.05,.15,.35,.65]),shared.max()*1.01],cmap="Greys",alpha=.55)
for v,c in zip(m,colors):
    # 50 and 95% mass contours of the projected density.
    sv=np.sort(v.ravel())[::-1];ts=[sv[np.searchsorted(np.cumsum(sv),q)] for q in [.95,.50]]
    ax.contour(X,Y,v.T,levels=sorted(set(ts)),colors=[c],linewidths=[.9,1.45][:len(set(ts))])
ax.set(xlabel="Orientation (standardized)",ylabel="Chroma (standardized)")
ax.set_title(f"3-D overlap {p:.1%}  |  2-D {over2:.1%}",fontsize=8,pad=5)
hb=bx.hexbin(x,y*100,gridsize=42,extent=(0,1,0,100),mincnt=1,cmap="Greys",norm=LogNorm(vmin=1))
cb=fig.colorbar(hb,ax=bx,cax=fig.add_axes([.9,.20,.022,.56]));cb.set_label("Pairs per hexagon",fontsize=8)
bx.plot(bins.climate,bins.overlap*100,"o-",ms=3.5,color="#28535b",lw=1.4,label="Observed bin means")
bx.scatter([xp],[p*100],s=58,facecolor="#ffe497",edgecolor="#a24c28",marker="D",zorder=8,label="Example pair")
bx.set(xlim=(0,1),ylim=(0,100),xlabel="Climatic affinity",ylabel="Floral density overlap (%)")
bx.legend(loc="upper right",frameon=False,fontsize=7)
for t in [ax,bx]:t.spines[["top","right"]].set_visible(False)
fig.text(.104,.96,"a  Example taxon pair",weight="bold",fontsize=9.1)
fig.text(.104,.895,"C. undulatum",color=colors[0],style="italic",fontsize=8.6)
fig.text(.285,.895,"C. drummondii",color=colors[1],style="italic",fontsize=8.6)
fig.text(.521,.96,"b  All 28,920 taxon pairs",weight="bold",fontsize=9.1)
fig.text(.521,.895,f"Adjusted 0–0.9: +{row.pp_per_point9:.1f} pp [{row.lo_pp:.1f}, {row.hi_pp:.1f}]",color="#28535b",fontsize=8.4)
fig.savefig(out/"Fig3.pdf");fig.savefig(out/"Fig3.png",dpi=450);plt.close(fig)
receipt=dict(taxa=241,observations=157493,pairs=28920,mean_full_overlap=float(y.mean()),example=pair_names,example_n=[len(z[a]),len(z[b])],climate_affinity=xp,overlap_3d=p,overlap_2d=over2,projection="orientation/chroma; marginalized outline",all_bins_match=True,adjusted_effect_locked=[float(row.pp_per_point9),float(row.lo_pp),float(row.hi_pp)])
(out/"F3_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("PASS F3",json.dumps(receipt),flush=True)
