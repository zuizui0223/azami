"""Verify v51 numerical anchors from locked aggregates. No primary model refit."""
import json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import ndtr
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
def csv(n):return pd.read_csv(D/'data'/(n+'.csv'))
def js(n):return json.loads((D/n).read_text())
def close(a,b,atol=1e-8):np.testing.assert_allclose(a,b,atol=atol,rtol=0)
assert js('data/coverage.json')==dict(historical=157822,matched=157493,unmatched_id=0,invalid_axis=329)
m=csv('focal_range_totals');c=csv('focal_range_cells_5deg')
assert m.observations.tolist()==[45800,40479,30494,43989] and m.observations.sum()==160762
assert len(c)==384 and c.records.min()>=5 and m.mapped_observations.sum()==160551
assert c.groupby(['species','range_state']).records.sum().sort_index().equals(m.set_index(['species','range_state']).mapped_observations.sort_index())
n=csv('native_map');assert len(n)==247 and n.records.min()>=5 and n.records.sum()==157379
v=csv('variance').query("comparison=='axis_only_matched' and trait=='joint3'").iloc[0]
close([v.estimate,v.lo,v.hi],[.629697,.522045,.719647],1e-6)
r=csv('r1_axis_overlap').iloc[0]
assert (r.taxa,r.records,r.pairs,r.deletion_fits,r.valid_deletion_fits)==(241,157493,28920,152,152) and bool(r.gate)
close([r.pp_per_point9,r.lo_pp,r.hi_pp],[4.7618079446532,2.772904659750452,6.750711229555948])
b=csv('r1_bins');assert b.n.sum()==28920
close(np.average(b.overlap,weights=b.n),r.mean_overlap)
cross=js('data/cross_continent.json')
assert cross['pairs']==13534 and cross['blocks_success']==cross['blocks_total']==150 and cross['gate']
close([cross['beta'],cross['lo'],cross['hi']],[.03477593312499653,.013476565248648268,.05607530100134479])
f3=js('evidence/F3_receipt.json');assert f3['pairs']==28920 and f3['observations']==157493 and f3['all_bins_match']
close(f3['adjusted_effect_locked'],[r.pp_per_point9,r.lo_pp,r.hi_pp])
r=csv('r2_axis_only_pointwise_1deg').query("cohort=='axis_only_matched'").copy()
assert len(r)==15 and not r.duplicated(['trait','axis']).any()
assert (r[['taxa','cells','records']].to_numpy()==[63,7112,153527]).all()
p=2*ndtr(-abs(r.beta/r.se));close(p,r.p);close(r.lo,r.beta-1.96*r.se,1e-5);close(r.hi,r.beta+1.96*r.se,1e-5)
idx=np.argsort(p);adj=np.empty(len(p));adj[idx]=np.minimum(1,np.maximum.accumulate(np.asarray(p)[idx]*np.arange(len(p),0,-1)));r['holm']=adj
r['nominal']=(r.lo*r.hi)>0
assert (r.nominal==r.pointwise_excludes_zero).all() and r.nominal.sum()==3 and (adj<.05).sum()==1
focal=[('angle','annual_rain',.1162520964894309,.550272),('angle','radiation',-.18392312024808388,.260334),('chroma','precipitation_seasonality',.201285,.011176)]
for trait,axis,beta,holm in focal:
 row=r[(r.trait==trait)&(r.axis==axis)].iloc[0];close(row.beta,beta,1e-6);close(row.holm,holm,1e-6)
b=csv('r2_partial_bins');assert len(b)==30
for (axis,trait),g in b.groupby(['axis','trait']):
 assert len(g)==10 and sorted(g.bin)==list(range(1,11))
 close(g.weight_fraction.sum(),1);close(g.beta,r[(r.axis==axis)&(r.trait==trait)].beta.iloc[0])
s=csv('r2_taxon_signs');assert s.same_sign.tolist()==[28,30,34] and (s.estimable==56).all()
assert (s.same_sign+s.opposite_sign+s.zero==s.estimable).all()
seed=js('seed_audit/joint.json');assert seed['all_directions']==1000 and seed['p']['all3']==72 and seed['holm15']['all3']==0 and seed['min_draws']==seed['max_draws']==24
seedtab=pd.read_csv(D/'seed_audit/summary.csv').merge(r,on=['trait','axis'],validate='one_to_one');assert len(seedtab)==15
close(seedtab.original_beta,seedtab.beta)
r=csv('r3_summary');assert (r.native+r.introduced).sum()==160762
assert r.native.tolist()==[45800,30494] and r.introduced.tolist()==[40479,43989]
close(r.floral_overlap,[.956195705871272,.938343510933641])
close(r.annual5_overlap,[.08478301672049741,.1104115679692746]);assert not r.historical_grid_reproduced.any()
h=csv('r3_holdouts');assert len(h)==77
for _,row in r.iterrows():
 q=h[(h.species==row.species)&(h.kind=='native_geographic_holdout')].native_native_overlap
 assert q.min()<=row.floral_overlap<=q.max()
f5=js('evidence/F5_receipt.json')
for i,row in r.iterrows():
 with np.load(D/'data'/f'marginal_grids_{i}.npz',allow_pickle=False) as g:
  assert set(g.files)=={a+'_'+b for a in ('floral','climate') for b in ('native','introduced','x','y')}
  for kind,full in [('floral',row.floral_overlap),('climate',row.annual5_overlap)]:
   a,b=g[kind+'_native'],g[kind+'_introduced'];assert a.shape==b.shape and a.shape==(len(g[kind+'_x']),len(g[kind+'_y']))
   for z in [a,b]:assert np.isfinite(z).all() and (z>=0).all();close(z.sum(),1)
   t=[t for t in f5 if t['species']==row.species and t['kind']==kind][0]
   close(np.minimum(a,b).sum(),t['marginal_overlap']);close(full,t['full_overlap'])
print('PASS: v51 cohorts, coarse maps, within-taxon variance, R1 effect and cross-continent, all 15 R2 pointwise tests and Holm, 30 bins, 1000-seed SI summary, R3 whole and marginal overlap, geographic holdouts.')
