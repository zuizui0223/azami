"""Independent labels frozen before accessing image angles. Aggregate-only output."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE
p=argparse.ArgumentParser()
for k in ('source','receipt','out','labels'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args()
r=json.loads(a.receipt.read_text())
assert hashlib.sha256(a.source.read_bytes()).hexdigest()==r['prepared_table_sha256']
assert r['native_observations']==313350
assert r['environment_decoding_status']=='physical_units_gsp_invalid_encoding_masked_v1'
assert hashlib.sha256(a.labels.read_bytes()).hexdigest()=='658b3ab41e5d758ea2ed7b6da2d2aca2b047b80b2087479fb4104fe119609c4c'
refs=pd.read_csv(a.labels)
assert refs.taxon_name.is_unique
angle=PHENOTYPE[0]
t=pd.read_csv(a.source,usecols=['obs_id','accepted_key','taxon_name',angle,angle+'__eligible'],low_memory=False)
assert len(t)==313350 and t.obs_id.is_unique
t=t[t[angle+'__eligible'].fillna(False).eq(True)&t[angle].between(0,180)]
g=t.groupby('taxon_name').agg(n=(angle,'size'),median=(angle,'median'),concepts=('accepted_key','nunique')).reset_index()
z=refs.merge(g,how='left',on='taxon_name',validate='one_to_one')
z['n']=z.n.fillna(0).astype(int)
z['eligible']=z.n.ge(5)&z.concepts.eq(1)&z.literature_state.isin(['upright','nodding'])
a.out.mkdir(parents=True,exist_ok=True)
z.to_csv(a.out/'orientation_taxa.csv',index=False)
out=[]
for scope in ('new','global','prior','combined'):
    q=z[z.eligible & ((z.scope==scope) if scope!='combined' else True)]
    x=q.loc[q.literature_state.eq('nodding'),'median'].to_numpy()
    y=q.loc[q.literature_state.eq('upright'),'median'].to_numpy()
    if min(len(x),len(y))==0:continue
    observed=float(np.median(x)-np.median(y));v=np.r_[x,y]
    rng=np.random.default_rng(20261222)
    hits=0
    for _ in range(99999):
        v1=rng.permutation(v);hits+=np.median(v1[:len(x)])-np.median(v1[len(x):])>=observed-1e-12
    out.append(dict(scope=scope,n_nodding=len(x),n_upright=len(y),median_nodding=float(np.median(x)),median_upright=float(np.median(y)),difference=observed,p_one_sided=(hits+1)/100000,ordering=float(mannwhitneyu(x,y).statistic/(len(x)*len(y)))))
print(json.dumps(out,indent=2))
(a.out/'orientation_summary.json').write_text(json.dumps(out,indent=2)+'\n')
