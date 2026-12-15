import pandas as pd,numpy as np,hashlib,json
from pathlib import Path
p=Path(__file__).resolve().parent
ref=p/'reference'
r=json.loads((p/'receipt.json').read_text())
rr=json.loads((ref/'receipt.json').read_text())
pre=json.loads((ref/'preflight.json').read_text())
assert r['climate_sources']==rr['original_CHELSA_sources'] and r['bootstrap_hash']==pre['bootstrap_hash']
assert r['counts']==rr['source_counts']
f=pd.read_csv(p/'loss.csv')
prior=pd.read_csv(ref/'fold_scores.csv')
idx=['species','scope','fold','metric']
old=prior[(prior.mc_stream=='main_MC')&(prior.model=='baseline')&(prior.metric!='joint')].set_index(idx)
ff=f[f.rep==0].rename(columns={'arm':'scope','trait':'metric'}).set_index(idx).loc[old.index]
np.testing.assert_allclose(ff.mass,old.target_mass,atol=1e-12,rtol=0)
assert (ff['count']==old.test_records).all()
scores=pd.read_csv(p/'summary.csv')
oldn=pd.read_csv(ref/'numerical_check.csv')
oldn=oldn[oldn.metric!='joint'].rename(columns={'metric':'trait','contrast':'scope'})
comp=scores.merge(oldn,on=['species','scope','trait'],suffixes=('','_MC'),validate='1:1')
assert len(comp)==18
comp['gap_pp']=comp.estimate-100*comp.estimate_MC
comp['gap_in_mcse']=comp.gap_pp/(100*comp.mcse)
comp['second_gap_in_mcse']=(comp.estimate-100*comp.independent_estimate)/(100*comp.independent_mcse)
comp.to_csv(p/'comparison.csv',index=False)
agg=f.groupby(['species','trait','rep','arm'])[['base','climate']].sum()
gain=((agg.base-agg.climate)/agg.base*100).unstack()
gain['delta']=gain.introduced-gain.native
for x in scores.itertuples():
    a=gain.loc[x.species,x.trait][x.scope]
    np.testing.assert_allclose([a.loc[0],*np.quantile(a.loc[1:].values,[19/398,379/398],method='nearest')],[x.estimate,x.p05,x.p95],atol=1e-11,rtol=0)
print(comp[['gap_in_mcse','second_gap_in_mcse']].abs().max())
print('Checked all 18 summaries, 36 cohort mass/count pairs and both Monte Carlo streams.')
