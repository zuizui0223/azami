"""Reproduce R1 and summarize partial residuals for Figure 3."""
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
from analysis.v5 import r1_measurement_support_validation as F
A,D,R=F.A,F.D,F.R

def fit(d,raw,reference,comparison,out=None):
    taxa,mu,sd=D.B.prepare(d,"photo_equal")
    z=[(q["z"]-mu)/sd for q in taxa]
    n=np.array([len(v) for v in z])
    keys=list(d.groupby("accepted_key",sort=True).groups)
    k=len(keys)
    lab=D.resolve(raw,keys,reference)
    blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(lab)])
    clim=[v[:,:5] for v in z]
    i,j=np.triu_indices(k,1)
    C,_,_=D.normalized(sum(D.climate_gram(clim,seed) for seed in D.SEEDS[:2])/2)
    G,rms=A.spatial_kernel(taxa)
    K=[np.eye(k),A.norm_kernel(G)]
    section=A.section_kernel(lab)
    if section is not None:K.append(section)
    X,names,_=A.design(n,i,j,C[i,j],rms[i,j],lab)
    Kde=[D.hdr(v[:,5:],.25) for v in z]
    yy=np.array([D.trait_pair(Kde[u],Kde[v])[F.METRICS.index("trait_density_overlap")] for u,v in zip(i,j)])
    cs,ys=float(C[i,j].std()),float(yy.std())
    assert cs>0 and ys>0
    X[:,-1]=(C[i,j]-C[i,j].mean())/cs
    y=(yy-yy.mean())/ys
    o=A.fit(A.compress(X,y,i,j,k),K)
    point=float(o["beta"][-1])
    assert o['gate']
    np.testing.assert_allclose(point,0.03779810420022913,atol=1e-7,rtol=0)
    cache=A.compress(X,y,i,j,k)
    u=sum(s*B@(cache['half']@o['q']) for s,B in zip(o['ratios'],K,strict=True))
    resid=y-X@o['beta']-u[i]-u[j]
    np.testing.assert_allclose(X.T@resid,0,atol=1e-6)
    partial=resid+point*X[:,-1]
    summary=[]
    clim=C[i,j]
    bins=np.minimum((clim*10).astype(int),9)
    for h in range(10):
        m=bins==h
        summary.append(dict(n=int(m.sum()),affinity=clim[m].mean(),x=X[m,-1].mean(),partial=partial[m].mean(),raw=yy[m].mean()))
    print('PARTIAL_R1',json.dumps(dict(beta=point,summary=summary)),flush=True)
    pd.DataFrame(summary).to_csv(out/'partial.csv',index=False)
root=Path("work/bio18_geo/private")
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
locked=Path(sys.argv[2])
d,_=D.B.load_source(root/"decoded/observations.csv.gz",root/"decoded/measurement_receipt.json",D.B.EXTRA)
assert (len(d),d.accepted_key.nunique())==(157822,242)
raw=pd.read_csv(root/"decoded/observations.csv.gz",dtype={"obs_id":str},usecols=["obs_id","accepted_key","taxon_name"],low_memory=False)
_,new,cov=pair(d,raw.loc[d.index,"obs_id"],read_axis(root/"axis"))
assert (len(new),new.accepted_key.nunique())==(157493,241)
table=pd.read_csv(D.S.MAP)
mapping=dict(zip(table.species,table.scheme+":"+table.section))
fit(new,raw,mapping,"axis_only_matched",out)
