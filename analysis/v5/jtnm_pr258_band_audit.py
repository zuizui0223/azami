"""Retrospective audit of actual PR258 single-trait BIO15 bands and continuous transport.
Aggregate-only; no source restoration, new empirical fit, or inference of causal effects.
"""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA='4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9'
PREV='58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9'
BOUND='5657330fe1814d310040be6b8a5b1fa1ae86f48497926ee041dd7cb45e9bd966'
D1='babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143'
KEY=['species','comparison','scale','region','continent','background','weight','adjustment']
SKEY=KEY+['scenario']; LEVEL=['low','middle','high']; TOL=1e-7

def openzip(path,sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    z=ZipFile(path);assert z.testzip() is None
    return z

def tv(x,y):return float(.5*np.abs(x-y).sum())

def mixture(N,I):
    """Rows trait levels, columns common absolute climate bands."""
    b0,b1=N.sum(0),I.sum(0);p0,p1=N.sum(1),I.sum(1)
    assert min(b0.min(),b1.min())>0
    h0,h1=N/b0[None,:],I/b1[None,:]
    common=np.minimum(b0,b1);alpha=common.sum();m=common/alpha
    nn,ni,inn,ii=h0@b0,h1@b0,h0@b1,h1@b1
    composition=((inn-nn)+(ii-ni))/2
    conditional=((ni-nn)+(ii-inn))/2
    np.testing.assert_allclose(composition+conditional,ii-nn,atol=TOL,rtol=0)
    nstd,istd=h0@m,h1@m
    ctv=sum(m[j]*tv(h0[:,j],h1[:,j]) for j in range(len(m)))
    assert tv(nstd,istd)<=ctv+TOL
    return dict(b0=b0,b1=b1,p0=p0,p1=p1,h0=h0,h1=h1,alpha=alpha,nn=nn,ni=ni,inn=inn,ii=ii,
        composition=composition,conditional=conditional,nstd=nstd,istd=istd,
        conditional_TV=ctv,standardized_marginal_TV=tv(nstd,istd),transport_residual_TV=tv(p1,inn),observed_TV=tv(p0,p1))

def test():
    h=np.array([[.1,.2,.3],[.7,.5,.4],[.2,.3,.3]])
    a,b=np.array([.1,.8,.1]),np.array([.2,.4,.4]);r=mixture(h*a,h*b)
    np.testing.assert_allclose(r['conditional'],0,atol=TOL);assert r['transport_residual_TV']<TOL
    k=h.copy();k[0,:]-=.05;k[2,:]+=.05;r=mixture(h*a,k*a)
    np.testing.assert_allclose(r['composition'],0,atol=TOL);np.testing.assert_allclose(r['conditional'],[-.05,0,.05],atol=TOL)

def run(source,previous,bounds,d1,out):
    test();errs={}
    def check(name,a,b):
        a,b=np.asarray(a,float),np.asarray(b,float);np.testing.assert_allclose(a,b,atol=TOL,rtol=0)
        errs[name]=max(errs.get(name,0.),float(np.max(np.abs(a-b))))
    with openzip(source,SHA) as z:
        rec=json.load(z.open('receipt.json'));s=pd.read_csv(z.open('strata.csv'));t=pd.read_csv(z.open('transport.csv'));q=pd.read_csv(z.open('thresholds.csv'));l=pd.read_csv(z.open('slopes.csv'));d=pd.read_csv(z.open('D1_replay.csv'));sc=pd.read_csv(z.open('native_scale.csv'))
    assert rec['source']==161089 and rec['status']=='COMPLETE'
    assert (len(s),len(t),len(q),len(l),len(d),len(sc))==(1296,3456,48,144,16,10)
    for a,k in [(s,SKEY+['trait','level','climate']),(t,SKEY+['trait','level','floor','functional']),(q,SKEY),(l,SKEY+['trait']),(d,KEY[:-1]),(sc,['species','variable'])]:assert not a.duplicated(k).any()
    with openzip(previous,PREV) as z:
        pdirection=pd.read_csv(z.open('direction.csv'));pm=pd.read_csv(z.open('masses.csv'));psc=pd.read_csv(z.open('native_scale.csv'))
    with openzip(d1,D1) as z:old=pd.read_csv(z.open('comparisons.csv'))
    qf=q[q.scenario=='full'];w=qf.merge(pdirection.query('kind=="summary" and label=="unconditional" and variable=="chelsa_bio15"'),on=KEY,validate='one_to_one');assert len(w)==32
    for a,b in [('q05','reference_record_q05'),('q50','reference_record_q50'),('q95','reference_record_q95'),('reference_low','reference_record_low_tail'),('reference_high','reference_record_high_tail'),('target_low','target_record_low_tail'),('target_high','target_record_high_tail')]:check('PR256_thresholds',w[a],w[b])
    u=d.merge(old[old.scale=='all'],on=KEY[:-1],suffixes=('','_old'),validate='one_to_one');assert len(u)==16
    for c in d.select_dtypes('number').columns:
        if c!='max_abs_D1_replay_error':check('D1_replay',u[c],u[c+'_old'])
    u=sc.merge(psc,on=['species','variable'],suffixes=('','_old'),validate='one_to_one');assert len(u)==10
    for c in ['native_mean','native_sd']:check('native_scale',u[c],u[c+'_old'])
    z=s.merge(q,on=SKEY,validate='many_to_one',suffixes=('','_q'));assert len(z)==1296
    for arm in ('reference','target'):
        check('conditional_probability',z[arm+'_conditional_frequency'],z[arm+'_joint_mass']/z[arm+'_climate_mass'])
        check('band_mass',z[arm+'_climate_mass'],np.select([z.climate=='low',z.climate=='high'],[z[arm+'_low'],z[arm+'_high']],default=1-z[arm+'_low']-z[arm+'_high']))
    base=pm.query('kind=="state" and label!="all"').copy()
    for i,trait in enumerate(('chroma','angle','outline')):
        base['level']=base.label.str.split(':').str[i]
        exp=base.groupby(KEY+['level'],as_index=False)[['reference_mass','target_mass']].sum()
        obs=s[(s.scenario=='full')&(s.trait==trait)].groupby(KEY+['level'],as_index=False)[['reference_joint_mass','target_joint_mass']].sum()
        j=obs.merge(exp,on=KEY+['level'],validate='one_to_one');assert len(j)==96
        for a in ('reference','target'):check('PR256_trait_mass',j[a+'_joint_mass'],j[a+'_mass'])
    for name in ('lower','upper'):check('transport_residual',t['residual_'+name],t.actual-t['predicted_'+('upper' if name=='lower' else 'lower')])
    assert (t.predicted_lower<=t.predicted_upper+TOL).all()
    # Actual target functionals: full=shared+excess; covariance=alpha*full-shared.
    tt=t.pivot(index=SKEY+['trait','level','floor'],columns='functional',values='actual').reset_index().merge(q[SKEY+['alpha']],on=SKEY,validate='many_to_one')
    check('transport_actual',tt.full,tt.shared+tt.excess);check('transport_covariance',tt.covariance,tt.alpha*tt.full-tt.shared)
    levels=[];summ=[]
    for key,g in s.groupby(SKEY+['trait'],sort=True):
        assert len(g)==9
        n,i=[g.pivot(index='level',columns='climate',values=a+'_joint_mass').loc[LEVEL,LEVEL].to_numpy() for a in ('reference','target')]
        check('joint_total',[n.sum(),i.sum()],[1,1]);r=mixture(n,i);meta=dict(zip(SKEY+['trait'],key))
        check('conditional_table',r['h0'],g.pivot(index='level',columns='climate',values='reference_conditional_frequency').loc[LEVEL,LEVEL].to_numpy());check('conditional_table',r['h1'],g.pivot(index='level',columns='climate',values='target_conditional_frequency').loc[LEVEL,LEVEL].to_numpy())
        summ.append(dict(**meta,common_band_mass=r['alpha'],**{k:r[k] for k in ('conditional_TV','standardized_marginal_TV','transport_residual_TV','observed_TV')}))
        for j,lev in enumerate(LEVEL):
            levels.append(dict(**meta,level=lev,reference=r['nn'][j],target=r['ii'][j],raw_delta=r['ii'][j]-r['nn'][j],transported_native=r['inn'][j],composition=r['composition'][j],conditional=r['conditional'][j],standardized_reference=r['nstd'][j],standardized_target=r['istd'][j],standardized_delta=r['istd'][j]-r['nstd'][j],transport_residual=r['ii'][j]-r['inn'][j]))
    a,b=pd.DataFrame(levels),pd.DataFrame(summ);assert len(a)==432 and len(b)==144
    # Compare the EXACT observed single-trait tables with the earlier conservative LP relaxations.
    with openzip(bounds,BOUND) as z:
        e=pd.read_csv(z.open('band_frequency_bounds.csv')).query('variable=="chelsa_bio15"').rename(columns={'category':'level','climate_band':'climate'})
        f=pd.read_csv(z.open('standardized_transport_bounds.csv')).query('variable=="chelsa_bio15"').rename(columns={'category':'level'})
        h=pd.read_csv(z.open('joint_compatibility.csv')).query('variable=="chelsa_bio15" and partition!="joint3"').rename(columns={'partition':'trait'})
    def inside(name,x,lo,hi):
        err=max(float(np.maximum(lo-x,0).max()),float(np.maximum(x-hi,0).max()));assert err<TOL,(name,err);errs[name]=err
    j=s[s.scenario=='full'].merge(e,on=KEY+['trait','level','climate'],validate='one_to_one');assert len(j)==864
    for arm in ('reference','target'):inside('prior_event_bounds',j[arm+'_conditional_frequency'],j[arm+'_lower'],j[arm+'_upper'])
    j=a[a.scenario=='full'].merge(f,on=KEY+['trait','level'],validate='one_to_one');assert len(j)==288
    for c in ('standardized_delta','transport_residual'):inside('prior_standardized_bounds',j[c],j[c+'_lower'],j[c+'_upper'])
    j=b[b.scenario=='full'].merge(h,on=KEY+['trait'],validate='one_to_one');assert len(j)==96
    for c in ('conditional_TV','standardized_marginal_TV','transport_residual_TV'):
        err=float(np.maximum(j['min_'+c]-j[c],0).max());assert err<TOL,(c,err);errs['prior_joint_lower_bounds']=max(errs.get('prior_joint_lower_bounds',0.),err)
    # Full continuous transport uses different, smoothed one-dimensional support.
    j=t[(t.floor=='represented')&(t.functional=='full')].merge(a,on=SKEY+['trait','level'],validate='one_to_one');assert len(j)==432
    check('continuous_full_actual',j.actual,j.target)
    s=s.assign(delta=s.target_conditional_frequency-s.reference_conditional_frequency)
    l=l.assign(common_mean_delta=l.common_target_mean-l.common_reference_mean,slope_delta=l.target_slope-l.reference_slope)
    out.mkdir(parents=True,exist_ok=True)
    for name,x in [('band_contrasts',s),('four_mixtures',a),('conditional_TV',b),('continuous_transport_crosswalk',j),('slopes',l),('thresholds',q)]:x.to_csv(out/(name+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source=161089,source_sha256=SHA,previous_sha256=PREV,bounds_sha256=BOUND,d1_sha256=D1,rows={'strata':len(s),'four_mixtures':len(a),'conditional_TV':len(b),'continuous_crosswalk':len(j)},checks=errs,aggregate_only=True,no_new_raw_fit=True,no_causal_inference=True,joint_27_state_bands_available=False)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
    sel=lambda x:x.query('comparison=="introduced_vs_native" and adjustment=="common_availability" and trait=="chroma"')
    print('CV/CA high chroma four mixtures');print(sel(a).query('level=="high"')[['species','background','weight','scenario','reference','target','raw_delta','composition','conditional','standardized_delta','transport_residual']].to_string(index=False))
    print('CV/CA chroma TV');print(sel(b)[['species','background','weight','scenario','conditional_TV','standardized_marginal_TV','transport_residual_TV']].to_string(index=False))
    print('split chroma TV');print(b.query('comparison=="native_split_observer" and adjustment=="common_availability" and trait=="chroma"')[['species','background','weight','conditional_TV','standardized_marginal_TV','transport_residual_TV']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for x in ('source','previous','bounds','d1','out'):p.add_argument('--'+x,type=Path,required=True)
    a=p.parse_args();run(a.source,a.previous,a.bounds,a.d1,a.out)
