"""Verify PR259 and separate shared/excess categorical composition from missing climate support."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA='d0ab6fc740760cad55b0b826bd965eeb6d6b78e0fd06842572e61e6de199db2a'
P258='4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9'
D1='babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143'
KEY=['species','comparison','scale','region','continent','background','weight']
K=KEY+['resolution','measure','representation']; F=K+['floor']; TOL=1e-8
LEVELS=['low','middle','high']
def read(path,sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    z=ZipFile(path);assert z.testzip() is None
    return z

def simplex(actual,known,mass):
    missing=mass-known.sum()
    assert missing>=-TOL and min(actual.min(),known.min())>=-TOL
    missing=max(0.,missing)
    np.testing.assert_allclose(actual.sum(),mass,atol=TOL,rtol=0)
    low=np.maximum(known-actual,0).sum()
    high=max(.5*np.abs(actual-known-missing*v).sum() for v in np.eye(len(actual)))
    assert low<=high+TOL and high<=mass+TOL
    return float(low),float(high),float(missing)

def run(source,previous,d1,out):
    errors={}
    def check(name,a,b):
        a,b=np.asarray(a,float),np.asarray(b,float)
        np.testing.assert_allclose(a,b,rtol=0,atol=TOL)
        errors[name]=max(errors.get(name,0.),float(np.max(np.abs(a-b))))
    # Exact simplex bounds checked against arbitrary missing-mass completions.
    rng=np.random.default_rng(259)
    for _ in range(200):
        a=rng.dirichlet(np.ones(3));m=rng.uniform(0,1);k=(1-m)*rng.dirichlet(np.ones(3));l,u,_=simplex(a,k,1.)
        for i in range(5):
            x=k+m*rng.dirichlet(np.ones(3));v=.5*np.abs(a-x).sum();assert l-TOL<=v<=u+TOL
    with read(source,SHA) as z:
        r=json.load(z.open('receipt.json'));t=pd.read_csv(z.open('transport.csv'));j=pd.read_csv(z.open('joint_tv.csv'));s=pd.read_csv(z.open('support.csv'));a=pd.read_csv(z.open('availability.csv'));p=pd.read_csv(z.open('marginal_replay.csv'));q=pd.read_csv(z.open('threshold_replay.csv'));dr=pd.read_csv(z.open('D1_replay.csv'));cuts=pd.read_csv(z.open('cutpoints.csv'))
    assert r['source']==161089 and r['status']=='COMPLETE'
    assert [len(v) for v in (t,j,s,a,p,q,dr,cuts)]==[138240,960,480,32,288,32,16,128]
    for v,keys in [(t,F+['functional','endpoint']),(j,F),(s,K),(a,KEY+['resolution']),(p,KEY+['adjustment','trait','level']),(q,KEY+['adjustment']),(dr,KEY),(cuts,['species','representation','axis','quantile'])]:assert not v.duplicated(keys).any()
    assert s.status.eq('complete').all()
    check('residual_lower',t.actual-t.predicted_upper,t.residual_lower);check('residual_upper',t.actual-t.predicted_lower,t.residual_upper)
    assert (t.predicted_lower<=t.predicted_upper+TOL).all()
    v=t.pivot(index=F+['endpoint'],columns='functional',values='actual').reset_index().merge(s[K+['alpha']],on=K,validate='many_to_one')
    check('actual_additive',v.full,v.shared+v.excess);check('actual_covariance',v.covariance,v.alpha*v.full-v.shared)
    with read(previous,P258) as z:
        p0=pd.read_csv(z.open('strata.csv'));q0=pd.read_csv(z.open('thresholds.csv'))
    m=p0[p0.scenario=='full'].groupby(KEY+['adjustment','trait','level'],as_index=False)[['reference_joint_mass','target_joint_mass']].sum();v=p.merge(m,on=KEY+['adjustment','trait','level'],validate='one_to_one');assert len(v)==288
    for arm in ['reference','target']:check('PR258_marginal',v[arm+'_frequency'],v[arm+'_joint_mass'])
    v=q.merge(q0[q0.scenario=='full'],on=KEY+['adjustment'],suffixes=('','_old'),validate='one_to_one');assert len(v)==32
    for col in ['q05','q50','q95','reference_low','reference_high','target_low','target_high']:check('PR258_threshold',v[col],v[col+'_old'])
    with read(d1,D1) as z:old=pd.read_csv(z.open('comparisons.csv'))
    v=dr.merge(old[old.scale=='all'],on=KEY,suffixes=('','_old'),validate='one_to_one');assert len(v)==16
    for col in dr.select_dtypes('number').columns:
        if col!='max_abs_D1_replay_error':check('D1',v[col],v[col+'_old'])
    # Each nonnegative climate-component functional permits a simplex of unknown phenotype mass.
    # Bound each component separately, not a claim of simultaneous attainability across components.
    rows=[];events=[]
    for key,g in t[t.functional.isin(['full','shared','excess'])].groupby(F+['functional'],sort=True):
        meta=dict(zip(F+['functional'],key));alpha=g.alpha.iloc[0];fn=key[-1];mass={'full':1.,'shared':alpha,'excess':1-alpha}[fn]
        assert mass>0 and len(g)==36
        for partition,h in g.groupby(g.endpoint.str.split(':').str[0]):
            x=h.actual.to_numpy();y=h.predicted_lower.to_numpy();lo,hi,missing=simplex(x,y,mass)
            check('missing_mass_width',h.predicted_upper-h.predicted_lower,np.repeat(missing,len(h)))
            if fn=='full':check('support_mass',missing,1-g.supported_target_mass.iloc[0])
            rows.append(dict(**meta,partition=partition,component_mass=mass,represented_component_fraction=1-missing/mass,lower_TV=lo/mass,upper_TV=hi/mass,unnormalized_lower_TV=lo,unnormalized_upper_TV=hi))
        for h in g.itertuples(index=False):events.append(dict(**meta,endpoint=h.endpoint,component_mass=mass,reference_frequency=h.reference_frequency,target_frequency=h.actual/mass,transport_lower=h.predicted_lower/mass,transport_upper=h.predicted_upper/mass,residual_lower=h.residual_lower/mass,residual_upper=h.residual_upper/mass,represented_component_fraction=1-(h.predicted_upper-h.predicted_lower)/mass))
    c,e=pd.DataFrame(rows),pd.DataFrame(events);assert len(c)==11520 and len(e)==103680
    v=c.query('functional=="full" and partition=="joint"').merge(j,on=F,suffixes=('','_original'),validate='one_to_one');assert len(v)==960
    for x in ['lower_TV','upper_TV']:check('original_joint_TV',v[x],v[x+'_original'])
    # Coarse vs quintile and all three measures are prespecified sensitivities; no pooling of independent samples.
    high=e[e.endpoint=='chroma:high'].copy();high['positive']=high.residual_lower>TOL;high['negative']=high.residual_upper<-TOL
    summary=high.groupby(['species','comparison','measure','representation','resolution','floor','functional'],as_index=False).agg(settings=('positive','size'),positive=('positive','sum'),negative=('negative','sum'),lower_min=('residual_lower','min'),lower_max=('residual_lower','max'),upper_min=('residual_upper','min'),upper_max=('residual_upper','max'),component_mass_min=('component_mass','min'),component_mass_max=('component_mass','max'),represented_min=('represented_component_fraction','min'),represented_max=('represented_component_fraction','max'))
    out.mkdir(parents=True,exist_ok=True)
    for name,x in [('component_TV',c),('component_events',e),('high_chroma_summary',summary),('availability',a),('support',s)]:x.to_csv(out/(name+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source=161089,source_sha256=SHA,previous_sha256=P258,D1_sha256=D1,rows={'source_transport':len(t),'component_TV':len(c),'component_events':len(e),'high_chroma_summary':len(summary)},checks=errors,aggregate_only=True,component_bounds_separate=True,not_exact_continuous_matching=True,no_new_fit=True,no_causal_inference=True)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
    print(summary.query('comparison=="introduced_vs_native" and representation=="original5" and floor=="represented"').to_string(index=False))
    print(c.query('comparison=="introduced_vs_native" and representation=="original5" and floor=="represented" and partition=="joint" and functional=="shared"').groupby(['species','measure','resolution'])[['lower_TV','upper_TV','represented_component_fraction']].agg(['min','max']).round(6).to_string())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['source','previous','d1','out']:p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();run(a.source,a.previous,a.d1,a.out)
