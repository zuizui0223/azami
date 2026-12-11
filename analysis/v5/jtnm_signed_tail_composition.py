"""PR256 state-averaged signed-tail decomposition and geographic concentration."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA='58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9'
PREV='4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c'
KEY=['species','comparison','scale','region','continent','background','weight','adjustment']
COMP=['within_TDWG3','between_TDWG3_within_TDWG1','between_TDWG1','total']
FIELDS=['mean','record_low_tail','record_high_tail','record_q05','record_q50','record_q95','record_span90','centroid_low_tail','centroid_high_tail','centroid_q05','centroid_q50','centroid_q95','centroid_span90']+[c+'_'+s for c in COMP[:3] for s in ('low','high')]
REG=['record_low_tail','record_high_tail','centroid_low_tail','centroid_high_tail','record_anchor_low','record_anchor_high','centroid_anchor_low','centroid_anchor_high']+[c+'_'+s for c in COMP[:3] for s in ('low','high')]
TOL=1e-8

def four(p,q,a,b):
    nn,ni,inn,ii=p@a,p@b,q@a,q@b
    composition=((inn-nn)+(ii-ni))/2;conditional=((ni-nn)+(ii-inn))/2
    np.testing.assert_allclose(composition+conditional,ii-nn,atol=TOL,rtol=0)
    return nn,ni,inn,ii,composition,conditional

def load(src,prev,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    assert hashlib.sha256(prev.read_bytes()).hexdigest()==PREV
    with ZipFile(src) as z:
        assert z.testzip() is None and len(z.namelist())==6
        r=json.load(z.open('receipt.json'));d=pd.read_csv(z.open('direction.csv'));m=pd.read_csv(z.open('masses.csv'));g=pd.read_csv(z.open('regional.csv'));sc=pd.read_csv(z.open('native_scale.csv'));dr=pd.read_csv(z.open('D1_replay.csv'))
    with ZipFile(prev) as z:
        assert z.testzip() is None and len(z.namelist())==7
        c=pd.read_csv(z.open('covariance.csv'));pm=pd.read_csv(z.open('masses.csv'));pc=pd.read_csv(z.open('loadings.csv'));pr=pd.read_csv(z.open('D1_replay.csv'))
    assert r['source']==161089 and (len(d),len(m),len(g),len(sc),len(dr))==(1984,992,13280,10,16)
    k=KEY+['kind','label'];dk=k+['variable'];rk=KEY+['label','variable','arm','geography']
    assert not d.duplicated(dk).any() and not m.duplicated(k).any() and not g.duplicated(rk+['region_code']).any()
    errors={}
    def check(name,a,b):
        a,b=np.asarray(a,float),np.asarray(b,float);np.testing.assert_allclose(a,b,rtol=0,atol=TOL);errors[name]=max(errors.get(name,0.),float(np.max(np.abs(a-b))))
    for col in [v[6:] for v in d if v.startswith('delta_')]:check('signed_deltas',d['target_'+col]-d['reference_'+col],d['delta_'+col])
    for arm in ('reference','target'):
        for v in COMP[:3]:check('signed_variance',d[arm+'_'+v+'_low']+d[arm+'_'+v+'_high'],d[arm+'_'+v])
        check('nested_variance',sum(d[arm+'_'+v] for v in COMP[:3]),d[arm+'_total'])
        check('record_variance',d[arm+'_total'],d[arm+'_record_centered_variance'])
        st=d[d.kind=='state']
        for v in ('record','centroid'):check('anchor_moments',st[arm+'_'+v+'_anchor_low']+st[arm+'_'+v+'_anchor_high'],st[arm+'_'+v+'_centered_variance']+(st[arm+'_mean']-st[arm+'_native_center'])**2)
    cv=c[(c.variable1==c.variable2)&c.variable1.isin(d.variable.unique())].rename(columns={'variable1':'variable'})
    assert len(cv)==7936
    for v in COMP:
        x=cv[cv.component==v].merge(d,on=dk,validate='one_to_one');assert len(x)==len(d)
        for arm in ('reference','target','delta'):check('PR255_variances',x[arm],x[arm+'_'+v])
    x=m.merge(pm,on=k,suffixes=('','_old'),validate='one_to_one');assert len(x)==992
    for v in ('reference_mass','target_mass','trait_common_mass'):check('PR255_mass',x[v],x[v+'_old'])
    x=sc.merge(pc[pc.axis=='PC1'][['species','variable','native_mean','native_sd']],on=['species','variable'],suffixes=('','_old'),validate='one_to_one');assert len(x)==10
    for v in ('native_mean','native_sd'):check('native_scale',x[v],x[v+'_old'])
    x=dr.merge(pr,on=KEY[:-1],suffixes=('','_old'),validate='one_to_one');assert len(x)==16
    for v in dr.select_dtypes('number').columns:
        if v!='max_abs_D1_replay_error':check('D1_replay',x[v],x[v+'_old'])
    v=d[(d.kind=='summary')&d.label.isin(['unconditional','common_phenotype'])]
    for arm in ('reference','target'):
        for geo in ('TDWG1','TDWG3'):
            x=g[(g.arm==arm)&(g.geography==geo)].groupby(rk,as_index=False)[['mass']+REG].sum().merge(v,on=KEY+['label','variable'],validate='one_to_one');assert len(x)==128
            for col in ['mass']+REG:check('regional_sums',x[col],x[arm+'_'+col])
    states=d[(d.kind=='state')&(d.label!='all')].merge(m,on=k,suffixes=('','_p'),validate='many_to_one')
    rows=[]
    for key,x in states.groupby(KEY+['variable'],sort=True):
        assert len(x)==27
        p=x.reference_mass_p.to_numpy();q=x.target_mass_p.to_numpy();check('phenotype_mass',[p.sum(),q.sum()],[1,1]);cm=np.minimum(p,q);alpha=cm.sum();cm/=alpha
        match=d[(d.kind=='summary')&(d.label=='common_phenotype')];sym=d[(d.kind=='summary')&(d.label=='symmetric_within_phenotype')]
        for col,val in zip(KEY+['variable'],key):match=match[match[col]==val];sym=sym[sym[col]==val]
        assert len(match)==len(sym)==1
        for field in FIELDS:
            a=x['reference_'+field].to_numpy();b=x['target_'+field].to_numpy();nn,ni,inn,ii,C,K=four(p,q,a,b)
            check('common_phenotype', [cm@a,cm@b],match[['reference_'+field,'target_'+field]].to_numpy()[0]);check('symmetric_phenotype',K,sym['delta_'+field].iloc[0])
            rows.append(dict(zip(KEY+['variable'],key),functional=field,Q_NN=nn,Q_NI=ni,Q_IN=inn,Q_II=ii,delta=ii-nn,composition=C,conditional=K,common_delta=float(cm@(b-a)),common_mass=alpha,positive_states=int(((b-a)>TOL).sum()),negative_states=int(((b-a)<-TOL).sum()),minimum_state_delta=float((b-a).min()),maximum_state_delta=float((b-a).max())))
    f=pd.DataFrame(rows);assert len(f)==64*len(FIELDS)
    region_rows=[];con=[]
    for key,x in g[g.geography=='TDWG3'].groupby(KEY+['label','variable'],sort=True):
        a=x[x.arm=='reference'];b=x[x.arm=='target'];assert len(a)>0 and len(b)>0
        for field in REG:
            n=float(a[field].sum());i=float(b[field].sum());named=b[~b.pooled_sparse.astype(bool)].sort_values([field,'region_code'],ascending=[False,True]);top=named.iloc[0];val=float(top[field]);sparse=float(b[b.pooled_sparse.astype(bool)][field].sum())
            con.append(dict(zip(KEY+['label','variable'],key),functional=field,reference_total=n,target_total=i,delta=i-n,leading_named_region=top.region_code,leading_region_contribution=val,leading_region_mass=top.mass,leading_share=val/i if i>0 else np.nan,top3_named_share=named.head(3)[field].sum()/i if i>0 else np.nan,sparse_share=sparse/i if i>0 else np.nan,fixed_center_remainder_delta=i-n-val))
            for rr in b.itertuples(index=False):
                value=getattr(rr,field);region_rows.append(dict(zip(KEY+['label','variable'],key),functional=field,region_code=rr.region_code,parent_code=rr.parent_code,pooled_sparse=rr.pooled_sparse,mass=rr.mass,contribution=value,share=value/i if i>0 else np.nan))
    co=pd.DataFrame(con);rr=pd.DataFrame(region_rows)
    assert len(co)==128*len(REG)
    out.mkdir(parents=True,exist_ok=True)
    for name,z in [('four_mixtures',f),('regional_concentration',co),('regional_target_contributions',rr)]:z.to_csv(out/(name+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source=161089,source_hash=SHA,pr255_hash=PREV,direction_rows=len(d),regional_source_rows=len(g),four_mixture_rows=len(f),concentration_rows=len(co),regional_target_rows=len(rr),errors=errors,retrospective=True,no_new_fit=True,no_causal_inference=True,leaveout_recomputed=False)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
    p=f[(f.comparison=='introduced_vs_native')&(f.adjustment=='common_availability')&(f.variable=='chelsa_bio15')&f.functional.isin(['mean','record_low_tail','record_high_tail','record_span90'])]
    print(p[['species','background','weight','functional','Q_NN','Q_II','delta','composition','conditional','common_delta']].to_string(index=False))
    q=co[(co.comparison=='introduced_vs_native')&(co.adjustment=='common_availability')&(co.variable=='chelsa_bio15')&(co.label=='common_phenotype')&co.functional.isin(['between_TDWG3_within_TDWG1_low','between_TDWG3_within_TDWG1_high'])]
    print(q[['species','background','weight','functional','delta','leading_named_region','leading_share','leading_region_mass','fixed_center_remainder_delta']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--previous',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    np.testing.assert_allclose(four(np.array([.8,.2]),np.array([.2,.8]),np.array([1.,2.]),np.array([2.,3.]))[-2:],[.6,1.])
    load(a.source,a.previous,a.out)
