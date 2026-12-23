"""Verify published numerical anchors from existing aggregate outputs (not refit models)."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
D=Path(__file__).resolve().parent/'data'
def csv(n): return pd.read_csv(D/(n+'.csv'))
def js(n): return json.loads((D/(n+'.json')).read_text())
def close(a,b,tol=1e-5): np.testing.assert_allclose(a,b,atol=tol,rtol=0)
m=csv('M_focal_map_totals'); c=csv('M_focal_map_cells')
assert m.observations.tolist()==[45875,40577,30560,44077]
assert m.mapped_observations.sum()==160878 and len(c)==384 and c.records.min()>=5
assert c.groupby(['species','range_state']).records.sum().sort_index().equals(m.set_index(['species','range_state']).mapped_observations.sort_index())
assert csv('M_native_map_cells').records.sum()==157708
r=csv('M_R1_variance_and_coefficients'); close(r.iloc[0].estimate,70.47366145)
close(r.query('panel=="B"').estimate.iloc[0],.037183781237295876)
b=csv('R1_pair_bins'); assert b.n.sum()==29161; close(np.average(b.overlap,weights=b.n),.383,.001)
x=js('R1_cross_continent'); assert x['pairs']==13635; close(x['beta'],.032851333624193374)
r=csv('R2_coefficients').query('degrees==1'); assert len(r)==15
s=r[(r.conditional_model_lo*r.conditional_model_hi)>0]; assert len(s)==3
close(s.beta.to_numpy(),[.1170647486,-.190035765,.205943],.00001)
assert csv('R2_taxon_sign_counts').same_sign.tolist()==[27,29,34]
r=csv('R3_floral_overlap'); close(r.floral_overlap,[.9547719922829536,.9376072353980882])
r=csv('R3_annual_climate_overlap').query('bg=="raw" and rep==-1'); close(r.overlap,[.08429318812521347,.109201],.00001)
r=csv('R3_native_reference').query('kind=="native_geographic_holdout"'); close(r.groupby('species').native_native_overlap.median(),[.896512,.916649])
for f in sorted(D.glob('*.npz')):
    with np.load(f,allow_pickle=False) as g:
        assert set(g.files)=={prefix+'_'+suffix for prefix in ('floral','climate') for suffix in ('native','introduced','x','y')}
        for prefix in ('floral','climate'):
            for suffix in ('native','introduced'):
                a=g[prefix+'_'+suffix]; assert np.isfinite(a).all() and (a>=0).all(); close(a.sum(),1)
print('PASS: map cohorts, R1 pair counts/estimates, R2 1-degree coefficients and signs, R3 overlap benchmarks, four marginal grids per species.')
# Reconstruct the full 15-test Holm-adjusted conditional-normal p values.
from scipy.special import ndtr
r=csv('R2_coefficients').query('degrees==1').copy()
p=2*ndtr(-np.abs(r.beta/r.conditional_model_se))
order=np.argsort(p); adj=np.empty(len(p)); adj[order]=np.minimum(1,np.maximum.accumulate(np.array(p)[order]*np.arange(len(p),0,-1)))
r['holm']=adj
for trait,axis,expected in [('angle','annual_rain',.535530),('angle','radiation',.208879),('chroma','precipitation_seasonality',.007610)]:
    close(r[(r.trait==trait)&(r.axis==axis)].holm.iloc[0],expected,1e-6)
print('Holm-adjusted 15-test conditional-normal results:',r[['trait','axis','holm']].to_string(index=False))
assert (adj<.05).sum()==1
