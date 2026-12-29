"""Run on the directory containing the four downloaded multiscale.csv files."""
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
assert len(a)==80 and not a.duplicated(['trait','adjust','level','axis']).any()
assert a.groupby('trait')[['observations','taxa','cells']].nunique().eq(1).all().all()
np.testing.assert_allclose(a.p,2*t.sf(abs(a.beta/a.se),a.clusters-1),atol=1e-12)
pivot=a.pivot(index=['trait','axis','adjust'],columns='level',values='beta')
np.testing.assert_allclose(pivot.regional-pivot.local,pivot.regional_minus_local,atol=1e-12)
f=((a.trait=='angle')&a.axis.isin(['annual_rain','radiation']))|((a.trait=='chroma')&(a.axis=='precipitation_seasonality'))
d=a.level.eq('regional_minus_local')
a['focal']=f
a.loc[f&~d,'holm9']=a[f&~d].groupby('adjust').p.transform(holm)
a.loc[f,'holm3']=a[f].groupby(['adjust','level']).p.transform(holm)
a.loc[~d,'holm30']=a[~d].groupby('adjust').p.transform(holm)
a['expected_sign']=np.sign(a.beta)==np.where(a.axis=='radiation',-1,1)
a['expected_sign']=a.expected_sign.astype('boolean').mask(d|~f)
a.sort_values(['adjust','level','trait','axis']).to_csv(root/'combined.csv',index=False)
b=a[f].sort_values(['adjust','level','trait','axis'])
assert b.groupby(['adjust','level']).size().eq(3).all()
print(b[['adjust','level','trait','axis','beta','lo','hi','p','holm3','holm9','model_p']].round(5).to_string(index=False))
