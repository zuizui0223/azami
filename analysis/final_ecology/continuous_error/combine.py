"""Combine 4 downloaded continuous.csv files from the R2 workflow."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
def holm(p):
    order=np.argsort(p.to_numpy())
    q=np.maximum.accumulate(p.to_numpy()[order]*np.arange(len(p),0,-1))
    return np.minimum(1,q[np.argsort(order)])
src=Path(sys.argv[1])
a=pd.concat([pd.read_csv(p) for p in sorted(src.rglob('continuous.csv'))],ignore_index=True)
assert len(a)==20 and not a.duplicated(['trait','axis','adjust']).any()
assert a.groupby('trait').observations.nunique().eq(1).all()
a['focal']=((a.trait=='angle')&a.axis.isin(['annual_rain','radiation']))|((a.trait=='chroma')&(a.axis=='precipitation_seasonality'))
assert a.groupby('adjust').focal.sum().eq(3).all()
a['holm10']=a.groupby('adjust').p.transform(holm)
a.loc[a.focal,'holm3']=a[a.focal].groupby('adjust').p.transform(holm)
a.sort_values(['trait','axis','adjust']).to_csv(src/'combined.csv',index=False)
print(a[a.focal].to_string(index=False))
