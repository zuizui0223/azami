import pandas as pd,numpy as np
from pathlib import Path
p=Path(__file__).parent
t=pd.read_csv(p/'field.csv')
assert len(t)==44 and np.isfinite(t.select_dtypes('number')).all().all()
for _,a in t.groupby(['mode','km']):
 b=a.sort_values('p')
 np.testing.assert_allclose(np.minimum(1,np.maximum.accumulate(b.p.to_numpy()*np.arange(len(b),0,-1))),b.holm)
a=pd.read_csv(p/'itd.csv')
b=a[(a.ref=='native')&~a.remove_shared].sort_values('p_lower')
np.testing.assert_allclose(np.maximum.accumulate(b.p_lower.to_numpy()*[2,1]),[.10,.5612])
print('verified')
