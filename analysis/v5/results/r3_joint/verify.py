import pandas as pd,numpy as np
from pathlib import Path
p=Path(__file__).parent
a,b,v=[pd.read_csv(p/(k+'.csv')) for k in ['partition','effects','validation']]
assert (len(a),len(b),len(v))==(108,72,12)
for df in (a,b,v):assert np.isfinite(df.select_dtypes('number')).all().all()
np.testing.assert_allclose(a.between+a.local_mean+a.conditional,a.total)
assert b.gradient.max()<.01
for _,q in b.groupby(['km','field']):
 q=q.sort_values('p')
 np.testing.assert_allclose(q.holm,np.minimum(1,np.maximum.accumulate(q.p.to_numpy()*np.arange(18,0,-1))))
s=a.groupby(['species','km','grain','group'])[['between','local_mean','conditional','total','observed']].sum().reset_index()
for k in ['between','local_mean','conditional']:s[k+'_pct']=100*s[k]/s.total
s.to_csv(p/'summary.csv',index=False)
print(s.query('km==300 and (group=="all" or grain==20)').round(4).to_string(index=False))
