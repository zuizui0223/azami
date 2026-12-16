"""Known seasonal offsets and the same-region same-month partial slope."""
import numpy as np
import pandas as pd
from .fit import by_arm, prepare

rng=np.random.default_rng(918)
n=2400
r=rng.integers(0,14,n)
x=rng.normal(size=(n,5))+rng.normal(size=(14,5))[r]
m=np.where(rng.random(n)<(0.2+0.6*(r>6)),7,8)
t=pd.DataFrame({'tdwg_level3_code':r, 'observed_on':np.where(m==7,'2022-07-01','2022-08-01'),'latitude':42., 'longitude':-15.})
y=x@np.array([1.5,.12,.6,-.9,-.4])+rng.normal(size=14)[r]+5*(m==7)
w=rng.exponential(size=n)
z,s=prepare(t,x,y,np.arange(n)%38)
assert s['matched_regions']==14
p=by_arm(z,w)
for ax,v in [('BIO4',1.5),('BIO15',-.9)]:
    for name in ['balanced_july','balanced_august','within_month','within_month_year','august','july']:
        np.testing.assert_allclose(p[ax,name],v,atol=1e-8)
    a,_=prepare(t,x,y-5*(m==7),np.arange(n)%38)
    np.testing.assert_allclose(p[ax,'between_month_adjusted'],by_arm(a,w)[ax,'between'],atol=1e-8)
print('Synthetic checks passed.')
