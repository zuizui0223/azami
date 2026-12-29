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
rev={i:s for s,i in names.items()}
Y=np.zeros_like(C);Y[ii,jj]=y;Y+=Y.T.copy()
n=np.array([len(v) for v in z])
np.savez_compressed(out/'pairs.npz',x=x,y=y,n=n,bc=bins.climate,bo=bins.overlap,centers=mu[5:],scales=sd[5:],adjusted=[row.pp_per_point9,row.lo_pp,row.hi_pp])
(out/'names.json').write_text(json.dumps(rev))
print('COVERAGE',len(rev),len(z),flush=True)
scores=[]
for a,b in zip(ii,jj):
    if min(n[a],n[b])<50 or a not in rev or b not in rev: continue
    if C[a,b]<.5 or Y[a,b]<.6:continue
    for c in rev:
        if c in (a,b) or n[c]<40:continue
        low=max(Y[a,c],Y[b,c]);far=max(C[a,c],C[b,c])
        if low>.36 or far>.17:continue
        scores.append((min(C[a,b],Y[a,b])+.35*(C[a,b]+Y[a,b])-low-.45*far,a,b,c))
scores.sort(reverse=True)
ids=[]
for pos,limit in [([1,2],14),([3],12)]:
    seen=set()
    for r in scores:
        for h in pos:
            j=r[h]
            if j not in seen:seen.add(j);ids.append(j)
        if len(seen)>=limit:break
ids=list(dict.fromkeys(ids))
print('CANDIDATES',[(int(j),rev[j],int(n[j])) for j in ids],flush=True)
for j in ids:
    q=K[j]
    np.savez_compressed(out/f'g{j}.npz',lo=q['lo'],p=q['p'])
import requests,time
pool=[]
for j in ids:
    name=rev[j]
    idx=new.index[new.accepted_key==keys[j]]
    match={str(raw.at[ix,'obs_id']):ix for ix in idx}
    group=[]
    for page in [1,2]:
        time.sleep(1.1)
        try:
            r=requests.get('https://api.inaturalist.org/v1/observations',headers={'User-Agent':'Cirsium figure review/1.0'},params=dict(taxon_name=name,photo_license='cc-by,cc0,cc-by-sa',quality_grade='research',created_d2='2026-05-01',per_page=200,page=page),timeout=15)
            r.raise_for_status();obs=r.json()['results']
        except Exception as err:print('API',str(err)[:70]);continue
        for o in obs:
            if o['taxon']['name']!=name or str(o['id']) not in match:continue
            photos=[dict(pid=p['id'],url=p['url'].replace('/square.','/large.'),credit=p['attribution'],license=p['license_code']) for p in o['photos'] if p.get('license_code') in ['cc-by','cc0','cc-by-sa']]
            if not photos:continue
            ix=match[str(o['id'])]
            vals=new.loc[ix,list(D.B.PHENOTYPE)].to_numpy(dtype=float)
            coords=(vals-mu[5:])/sd[5:]
            group.append(dict(obs=o['id'],taxon=name,single=len(o['photos'])==1,photos=photos,values=vals.tolist(),z=coords.tolist(),delta=float(np.linalg.norm(coords-np.median(z[j][:,5:],axis=0))),j=int(j)))
        if len(obs)<200 or len(group)>=25:break
    group.sort(key=lambda t:t['delta'])
    print('MATCH',name,len(group),flush=True)
    pool+=[t for t in group if t['single']][:24]+[t for t in group if not t['single']][:24]
    (out/'choices.json').write_text(json.dumps(dict(choices=pool)))
