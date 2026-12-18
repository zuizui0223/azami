"""Run with PR288 whole artifact ZIP (16612029037), or use the supplied aggregate extract."""
from pathlib import Path
import hashlib,sys,zipfile
import pandas as pd
import numpy as np
if len(sys.argv)>1:
 raw=Path(sys.argv[1])
 assert hashlib.sha256(raw.read_bytes()).hexdigest()=='d8c83125568a0e6c634546629ac3917232ee0caf6cde43f0b5abb8ee1957219f'
 with zipfile.ZipFile(raw) as z:
  d=pd.read_csv(z.open('summary.csv'))
  b=pd.read_csv(z.open('replay.csv'))
 keys=['species','background','weight']
 d=d.query("comparison=='introduced_vs_native' and density_stratum=='all' and conditional_depth=='full' and weight=='record'").copy()
 d=d.merge(b.query("comparison=='introduced_vs_native'")[keys+['reference_retention','target_retention']],on=keys,validate='many_to_one')
 d['species']=d.species.map({'Cirsium vulgare':'CV','Cirsium arvense':'CA'})
 d['background']=d.background.replace('none','raw')
 d[keys+['quadrature_rep','supported_nodes','volume_ratio','volume_broader','reference_retention','target_retention','common_trait_mass']].to_csv('lattice8.csv',index=False)
d=pd.read_csv('lattice8.csv')
r=pd.read_csv('r_hv_summary.csv').query("scope=='conditional'")
assert len(d)==12 and len(r)==6
out=[]
for t in r.itertuples():
 x=d[(d.species==t.species)&(d.background==t.background)]
 assert x.quadrature_rep.nunique()==len(x)==2 and x.supported_nodes.sum()==t.n
 for k in ['target_retention','reference_retention','common_trait_mass']:assert x[k].nunique()==1
 count=np.dot(x.supported_nodes,x.volume_broader)
 assert abs(count-round(count))<1e-6
 out.append(dict(species=t.species,background=t.background,n=t.n,R_ratio=t.mean_ratio,R_ratio_of_means=t.ratio_of_means,R_above=round(t.fraction_above_one*t.n),lattice_ratio=np.average(x.volume_ratio,weights=x.supported_nodes),lattice_above=round(count),native_retention=x.reference_retention.iloc[0],introduced_retention=x.target_retention.iloc[0],shared_floral_mass=x.common_trait_mass.iloc[0]))
z=pd.DataFrame(out).sort_values(['species','background'])
z.to_csv('volume_audit8.csv',index=False)
print(z.round(4).to_string(index=False))
cv=z[z.species=='CV']
assert set(cv.R_above)=={126,84,86} and set(cv.lattice_above)=={126,125}
assert np.allclose(cv.R_ratio,cv.R_ratio_of_means,atol=.012)
