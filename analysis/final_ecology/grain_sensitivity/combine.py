"""Run on the directory containing the twelve downloaded multiscale.csv files and a reference.csv copy of ../multiscale/combined.csv."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

def holm(p):
    order=np.argsort(p.to_numpy())
    q=np.maximum.accumulate(p.to_numpy()[order]*np.arange(len(p),0,-1))
    return np.minimum(1,q[np.argsort(order)])

root=Path(sys.argv[1])
a=pd.concat([pd.read_csv(p) for p in root.rglob('multiscale.csv')],ignore_index=True)
assert len(a)==240 and set(a.grain)=={.5,2.,5.}
ref=pd.read_csv(root/'reference.csv')
ref['grain']=1.
a=pd.concat([a,ref[a.columns]],ignore_index=True)
assert len(a)==320 and not a.duplicated(['grain','trait','adjust','level','axis']).any()
assert a.groupby('trait')[['observations','taxa','clusters']].nunique().eq(1).all().all()
assert a.groupby(['trait','grain']).cells.nunique().eq(1).all()
assert a.groupby(['trait','adjust'])[['multiple','calibration_repeats']].nunique().eq(1).all().all()
np.testing.assert_allclose(a.p,2*t.sf(abs(a.beta/a.se),a.clusters-1),atol=1e-12)
pivot=a.pivot(index=['grain','trait','axis','adjust'],columns='level',values='beta')
np.testing.assert_allclose(pivot.regional-pivot.local,pivot.regional_minus_local,atol=1e-12)
m=((a.trait=='angle')&(a.axis=='annual_rain')&(a.level=='species'))|((a.trait=='angle')&(a.axis=='radiation')&(a.level=='regional'))|((a.trait=='chroma')&(a.axis=='precipitation_seasonality')&(a.level=='local'))
b=a[m].sort_values(['adjust','axis','grain']).copy()
assert b.groupby(['adjust','grain']).size().eq(3).all() and len(b)==24
b['expected_sign']=np.sign(b.beta)==np.where(b.axis=='radiation',-1,1)
b['pointwise_support']=b.expected_sign&((b.lo>0)|(b.hi<0))
b['holm3_fixed_links']=b.groupby(['adjust','grain']).p.transform(holm)
s=b.grain!=1
b.loc[s,'holm9_new_grids']=b[s].groupby('adjust').p.transform(holm)
b['holm12_including_reference']=b.groupby('adjust').p.transform(holm)
b.to_csv(root/'targets.csv',index=False)
a.sort_values(['adjust','grain','level','trait','axis']).to_csv(root/'all.csv',index=False)
print(b[['adjust','grain','axis','beta','lo','hi','p','holm3_fixed_links','holm9_new_grids','model_p','range_km','boundary']].round(6).to_string(index=False))
print(a.query("adjust==1 and level=='regional_minus_local' and ((trait=='angle' and axis in ['annual_rain','radiation']) or (trait=='chroma' and axis=='precipitation_seasonality'))")[['grain','axis','p']].to_string(index=False))
