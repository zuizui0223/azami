"""Lower bound on state-specific niche TV from disjoint climatic excess masses."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA='1781289d828125eaccadc39f1478e2d4ba94c74d3e07e659eb34f855fe3a0681'
KEY=['species','comparison','scale','region','continent','weight','replicate','domain']
TRAITS=('chroma','angle','outline')
TOL=1e-9

def probability(lo,hi):
    p=np.array([lo,1-lo-hi,hi],float)
    assert np.isfinite(p).all() and p.min()>=-TOL and p.max()<=1+TOL
    p=np.clip(p,0,1);return p/p.sum()

def excess_prob(p,q,m):
    if m==0:return np.zeros_like(p)
    v=m*q
    assert np.all(v<=p+TOL)
    x=np.divide(v,p,out=np.full_like(p,np.nan),where=p>0)
    return np.clip(x,0,1)

def lower(x,y):return np.maximum(0.,x+y-1.)

def test():
    rng=np.random.default_rng(12)
    for i in range(500):
        a,b=rng.dirichlet(np.ones(6),size=2)
        p,q=rng.dirichlet(np.ones(6),size=2)
        f=np.maximum(a-b,0)/a;g=np.maximum(b-a,0)/b
        assert np.all(f+g<=1+TOL)
        d=.5*np.abs(p-q).sum()
        assert lower(p@f,q@g)<=d+TOL
    np.testing.assert_allclose(lower(.8,.7),.5)
    # Separated components example; the lower bound need not be tight.
    p=np.array([.8,0.,.2]);q=np.array([0.,.7,.3])
    assert lower(.8,.7)<=.5*np.abs(p-q).sum()
    print('PASS 500 finite-probability lower-bound checks')

def run(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('effect_draws.csv'),dtype={'region':str,'continent':str})
        geo=pd.read_csv(z.open('geometry_draws.csv'),dtype={'region':str,'continent':str})
        r=json.load(z.open('receipt.json'))
    assert len(d)==33540 and len(geo)==2580 and len(d[KEY[:5]].drop_duplicates())==215
    assert not d.duplicated(KEY+['endpoint']).any() and not geo.duplicated(KEY).any()
    np.testing.assert_allclose(geo.alpha+geo.excess_mass,1.,atol=TOL,rtol=0)
    z=d[d.endpoint.isin([x+'_'+t for t in TRAITS for x in ('low','high')])]
    g=geo.set_index(KEY);rows=[]
    for key,f in z.groupby(KEY,sort=True):
        ref=g.loc[key];alpha=float(ref.alpha);m=1-alpha;np.testing.assert_allclose(f.alpha,alpha,atol=TOL,rtol=0)
        f=f.set_index('endpoint');assert len(f)==6
        for t in TRAITS:
            a=f.loc['low_'+t];b=f.loc['high_'+t];p=[];x=[]
            for arm in ('reference','target'):
                full=probability(a[arm+'_full'],b[arm+'_full']);p.append(full)
                if m<=1e-12:x.append(np.where(full>0,0.,np.nan));continue
                q=probability(a[arm+'_excess'],b[arm+'_excess']);v=excess_prob(full,q,m);x.append(v)
                np.testing.assert_allclose(np.nansum(full*v),m,atol=TOL,rtol=0)
            for i,state in enumerate(('low','middle','high')):
                a0,b0=x[0][i],x[1][i]
                rows.append(dict(**dict(zip(KEY,key)),trait=t,state=state,alpha=alpha,low_ESS=bool(ref.low_ESS),
                    native_or_reference_state_mass=p[0][i],target_state_mass=p[1][i],reference_excess_given_state=a0,target_excess_given_state=b0,
                    conditional_niche_TV_lower=lower(a0,b0)))
    d=pd.DataFrame(rows);assert len(d)==23220 and not d.duplicated(KEY+['trait','state']).any()
    # Full weights have one draw; depth16 bounds are averaged only across defined draws.
    key=[x for x in KEY if x!='replicate']+['trait','state']
    q=d.groupby(key,as_index=False).agg(lower=('conditional_niche_TV_lower','mean'),defined_draws=('conditional_niche_TV_lower','count'),draws=('replicate','size'),low_ESS=('low_ESS','max'))
    assert len(q)==11610 and np.all(q.draws==np.where(q.weight=='depth16',4,1))
    group=q.groupby(key[:-2],as_index=False).agg(minimum_all_defined=('lower','min'),maximum=('lower','max'),mean=('lower','mean'),states_defined=('lower','count'),low_ESS=('low_ESS','max'))
    group['all9_gt25']=group.states_defined.eq(9)&group.minimum_all_defined.gt(.25)
    group['all9_gt50']=group.states_defined.eq(9)&group.minimum_all_defined.gt(.5)
    primary=group[(group.domain=='annual3')&group.weight.isin(['record','observer'])]
    p=primary[primary.scale=='TDWG3'].pivot(index=['species','comparison','region','continent'],columns='weight',values=['all9_gt25','all9_gt50','states_defined'])
    both=p['all9_gt25'].all(1);both50=p['all9_gt50'].all(1)
    summary=p.index.to_frame(index=False).assign(all9_gt25_both=both.to_numpy(),all9_gt50_both=both50.to_numpy()).groupby(['species','comparison']).agg(regions=('region','size'),all9_gt25_both=('all9_gt25_both','sum'),all9_gt50_both=('all9_gt50_both','sum')).reset_index()
    out.mkdir(parents=True,exist_ok=True)
    for n,v in [('state_bounds',q),('group_bounds',group),('regional_summary',summary)]:v.to_csv(out/(n+'.csv'),index=False)
    (out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE',source_sha256=SHA,source_effect_draws=33540,source_geometry_draws=2580,conditional_state_draws=len(d),state_rows=len(q),group_rows=len(group),aggregate_only=True,deterministic_estimate_bound=True,confidence_bound=False),indent=2)+'\n')
    print(q[(q.scale=='all')&(q.comparison=='introduced_vs_native')&(q.domain=='annual3')&q.weight.isin(['record','observer'])].groupby(['species','weight']).lower.agg(['min','max','mean']).to_string())
    print(summary.to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();test();run(a.source,a.out)
