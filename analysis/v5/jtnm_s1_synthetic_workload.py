"""Source-free workload test matching only published cohort support totals."""
import json,time
import numpy as np
from analysis.v5.jtnm_s1_niche_organization import summaries
rng=np.random.default_rng(20261210)
small=np.r_[np.full(85,9),np.full(40,22)]
small[85:112]+=1
assert len(small)==125 and small.sum()==1672
w=rng.lognormal(0,.8,79);remaining=79679-79*40
large=40+np.floor(w/w.sum()*remaining).astype(int)
large[:remaining-(large-40).sum()]+=1
n=np.r_[np.ones(36,int),small,45875,30560,large]
assert (len(n),n.sum(),(n==1).sum(),(n>=40).sum(),n[n>=40].sum(),n.max())==(242,157822,36,81,156114,45875)
taxa=[]
for i,k in enumerate(n):
    t=rng.normal(size=(k,3));e=rng.normal(size=(k,5))
    if i%3==1:e[:,0]=t[:,0]+.2*e[:,0]
    if i%3==2:e[:,0]=(t[:,0]**2-1)/np.sqrt(2)+.2*e[:,0]
    t*=np.exp(rng.uniform(-3,1));e*=np.exp(rng.uniform(-2,1))
    taxa.append(dict(key=f'synthetic_{i}',t=t,e=e))
start=time.monotonic();s,r,q=summaries(taxa)
assert (len(s),len(r),len(q))==(18,72,48)
assert set(s[s.scope=='all_available'].taxa)=={242}
assert set(s[s.scope=='ge40'].taxa)=={81}
assert set(s[s.scope=='all_available'].singleton_taxa)=={36}
assert set(s[s.depth=='depth32'].valid_depth_draws)=={81*32}
np.testing.assert_allclose(s.breadth_mean,s.within_mean+s.between_mean,rtol=1e-9,atol=1e-9)
for _,g in s.groupby(['scope','depth','bandwidth']):
    np.testing.assert_allclose(g.breadth_mean,g.breadth_mean.iloc[0],atol=1e-12,rtol=0)
    np.testing.assert_allclose(g.ITV_mean,g.ITV_mean.iloc[0],atol=1e-12,rtol=0)
    a=g[g.representation=='relative_traits'];b=g[g.representation=='relative_both']
    np.testing.assert_allclose(a.between_mean,b.between_mean,atol=1e-12,rtol=0)
print(json.dumps(dict(status='PASS',synthetic_only=True,records=int(n.sum()),taxa=len(n),singletons=int((n==1).sum()),eligible_taxa=int((n>=40).sum()),eligible_source_records=int(n[n>=40].sum()),largest_synthetic_taxon=int(n.max()),summary_rows=len(s),correlation_rows=len(r),quartile_rows=len(q),max_variance_identity_error=float(np.max(abs(s.breadth_mean-s.within_mean-s.between_mean))),elapsed_seconds=time.monotonic()-start)),flush=True)
