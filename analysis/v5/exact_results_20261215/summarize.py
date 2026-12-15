from pathlib import Path
import numpy as np, pandas as pd, json, hashlib
p=Path(__file__).resolve().parent
r=json.loads((p/'receipt.json').read_text())
assert r['commit']=='5c0dfc9aa4989f88f9e1f79345127035959bdb24'
assert hashlib.sha256((p/'loss.csv').read_bytes()).hexdigest()==r['sha']
assert not r['observer_input'] and not r['thinning'] and r['records']==161089
assert len(r['scales'])==12 and all(s['restored_scale_used'] and not s['recomputed_scale_used'] for s in r['scales'])
d=pd.read_csv(p/'loss.csv',float_precision='round_trip')
traits=['chroma','angle','outline']
species={'Cirsium arvense':[45875,40577],'Cirsium vulgare':[30560,44077]}
arms=['native','introduced']
keys=['species','arm','fold','trait','rep']
ix=pd.MultiIndex.from_product([list(species),arms,range(3),traits,range(400)],names=keys)
assert len(d)==len(ix)==14400 and not d.duplicated(keys).any()
f=d.set_index(keys).loc[ix]
assert np.isfinite(f.to_numpy()).all() and (f.to_numpy()>0).all()
assert d.groupby(['species','arm','fold','rep']).mass.nunique().max()==1
rows=[]
b=[]
for sp,counts in species.items():
 for trait in traits:
    scores=[]
    for arm,n in zip(arms,counts):
        a=f.xs((sp,arm,trait),level=['species','arm','trait']).sort_index()
        assert a['count'].groupby(level='rep').sum().eq(n).all()
        mass=a.mass.to_numpy().reshape(3,400)
        assert abs(mass[:,0].sum()-1)<1e-12
        x,y=[a[key].to_numpy().reshape(3,400) for key in ['base','climate']]
        full=1-y.sum(0)/x.sum(0)
        single=1-y[:,0]/x[:,0]
        omit=1-(y[:,0].sum()-y[:,0])/(x[:,0].sum()-x[:,0])
        scores.append(np.r_[full,single,omit])
    for name,z in zip(arms+['delta'],scores+[scores[1]-scores[0]]):
        v=z*100
        a=np.sort(v[1:400])
        rows.append([sp,trait,name,v[0],a[19],a[379],*v[400:]])
        b.extend([[sp,trait,name,i,x] for i,x in enumerate(v[:400])])
s=pd.DataFrame(rows,columns='species trait scope estimate p05 p95 fold0 fold1 fold2 omit0 omit1 omit2'.split())
s.to_csv(p/'summary.csv',index=False)
pd.DataFrame(b,columns='species trait scope rep skill_pct_or_delta_pp'.split()).to_csv(p/'replicates.csv',index=False)
print(s.round(4).to_string(index=False))
