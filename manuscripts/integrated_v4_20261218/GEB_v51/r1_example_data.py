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
# Pick two illustrative pairs with one shared focal taxon, nearest to the
# observed mean overlap in the first and last bins having >=100 pairs.
rev={i:s for s,i in names.items() if len(z[i])>=50}
options=[]
for i in rev:
    candidates=[]
    for rowbin in [bins.iloc[0],bins[bins.n>=100].iloc[-1]]:
        ix=np.flatnonzero((binid==rowbin.bin-1)&((ii==i)|(jj==i)))
        choices=[(abs(float(y[t])-rowbin.overlap),int(ii[t]+jj[t]-i),int(t)) for t in ix if ii[t]+jj[t]-i in rev]
        if choices:candidates.append(min(choices))
    if len(candidates)==2:options.append((sum(q[0] for q in candidates),i,candidates))
_,i,chosen=min(options)
ids=[i]+[v[1] for v in chosen]
# Only anonymized aggregate grids, plot summaries and one trait vector.
record=z[i][:,5:]
k=np.argmin(np.sum((record-np.median(record,axis=0))**2,axis=1))
meta=dict(names=[rev[j] for j in ids],counts=[len(z[j]) for j in ids],
          fields=list(D.B.PHENOTYPE),raw=taxa[i]["z"][k,5:].tolist(),standardized=record[k].tolist(),
          centers=mu[5:].tolist(),scales=sd[5:].tolist(),
          affinity=[float(x[v[2]]) for v in chosen],overlap=[float(y[v[2]]) for v in chosen],
          adjusted=[float(row.pp_per_point9),float(row.lo_pp),float(row.hi_pp)])
print('EXAMPLE',json.dumps(meta),flush=True)
(out/'example.json').write_text(json.dumps(meta,indent=2))
lo=np.min([K[j]['lo'] for j in ids],axis=0)
hi=np.max([K[j]['hi'] for j in ids],axis=0)
grid=np.zeros((3,*map(int,hi-lo)))
for h,j in enumerate(ids):
    q=K[j]
    grid[h][tuple(slice(a,b) for a,b in zip(q['lo']-lo,q['hi']-lo))]=q['p']
    np.testing.assert_allclose(grid[h].sum(),1,atol=1e-6)
for h in [1,2]:
    np.testing.assert_allclose(np.minimum(grid[0],grid[h]).sum(),meta['overlap'][h-1],atol=1e-6)
np.savez_compressed(out/'r1_display.npz',grid=grid,lo=lo,x=x,y=y,bc=bins.climate,bo=bins.overlap)
print('PASS all bins and both three-dimensional overlaps')
