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
inp=Path("work/public")
meta=json.loads((inp/'example.json').read_text())
gr=np.load(inp/'r1_display.npz')
np.testing.assert_allclose(mu[5:],meta['centers'])
np.testing.assert_allclose(sd[5:],meta['scales'])
G=gr['grid']
joint=G.min(0)
peak=(np.array(np.unravel_index(joint.argmax(),joint.shape))+gr['lo'])*.25
print('JOINT',joint.sum(),peak,'COLUMNS',list(pd.read_csv(root/'decoded/observations.csv.gz',nrows=0)))
public=json.loads((inp/'public.json').read_text())
pool=[];count=[]
for j,name in enumerate(meta['names']):
    idx=new.index[new.accepted_key==keys[names[name]]]
    assert len(idx)==meta['counts'][j]
    group=[]
    for ix in idx:
        obs=raw.at[ix,'obs_id']
        if obs not in public or public[obs]['taxon']!=name:continue
        vals=new.loc[ix,list(D.B.PHENOTYPE)].to_numpy(dtype=float)
        coords=(vals-mu[5:])/sd[5:]
        info=public[obs]
        group.append(dict(**info,values=vals.tolist(),z=coords.tolist(),delta=float(np.linalg.norm(coords-peak))))
    group.sort(key=lambda x:x['delta'])
    print('MATCH',name,len(group),sum(t['single'] for t in group),flush=True)
    count.append(len(group))
    single=[t for t in group if t['single']]
    chosen=single[:12]+[t for t in group if not t['single']][:6]
    pool+=chosen
assert pool
(out/'choices.json').write_text(json.dumps(dict(n=count,peak=peak.tolist(),common=float(joint.sum()),choices=pool),ensure_ascii=False))
