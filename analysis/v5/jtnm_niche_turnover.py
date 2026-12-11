"""Part II: exact geometry turnover and phenotype-centroid coherence from aggregates."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

D1_SHA='babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143'
V02_SHA='68e15395cb0ffff9250c7409d34f4aac1e9e96cd13968e4be3dcb17ff6421266'
KEY=['species','comparison','scale','region','continent','background','weight']
TOL=1e-8

def read(path,sha,member):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(member),dtype={'region':str,'continent':str}),json.load(z.open('receipt.json'))

def turnover(n,i,c):
    n,i,c=map(lambda a:np.asarray(a,float),(n,i,c))
    assert np.all(n>0) and np.all(i>0) and np.all((c>=0)&(c<=np.minimum(n,i)))
    gain=(i-c)/n;loss=(n-c)/n;gross=gain+loss;net=(i-n)/n
    bal=np.divide(2*np.minimum(gain,loss),gross,out=np.full_like(gross,np.nan),where=gross>0)
    np.testing.assert_allclose(net,gain-loss,rtol=0,atol=TOL)
    return gain,loss,gross,net,bal

def coherence(M,S,alpha,A0,A1):
    M,S,alpha,A0,A1=map(lambda a:np.asarray(a,float),(M,S,alpha,A0,A1))
    assert np.all(M>=0)&np.all(S>=0)&np.all((alpha>0)&(alpha<=1+TOL))&np.all(A0>=0)&np.all(A1>=0)
    m2=M*M;s2=S*S
    q=np.divide(m2,m2+s2,out=np.full_like(m2,np.nan),where=m2+s2>0)
    # A fixed nonzero mean direction, conditional common phenotype mixture.
    nonpos=np.where(M>0,1-q,np.nan)
    half=np.divide(.25*m2,s2+.25*m2,out=np.full_like(m2,np.nan),where=M>0)
    comp=np.sqrt(np.maximum(0,1-alpha)/alpha)*(np.sqrt(A0)+np.sqrt(A1))
    raw_lower=np.maximum(0,M-comp);raw_upper=M+comp
    return q,nonpos,half,comp,raw_lower,raw_upper

def test():
    g,l,d,n,b=turnover(100,110,70)
    np.testing.assert_allclose([g,l,d,n,b],[.4,.3,.7,.1,6/7],atol=TOL)
    assert np.isnan(turnover(100,100,100)[-1])
    # Check distribution-free coherence and centroid-composition bounds against actual finite mixtures.
    rng=np.random.default_rng(60)
    for _ in range(300):
        p,q=rng.dirichlet(np.ones(8),size=2);a,b=rng.normal(size=(2,8,3))
        m=np.minimum(p,q);alpha=m.sum();m/=alpha
        delta=b-a;u=m@delta;M=np.linalg.norm(u);S=np.sqrt(m@np.sum((delta-u)**2,axis=1))
        A0=p@np.sum((a-p@a)**2,axis=1);A1=q@np.sum((b-q@b)**2,axis=1)
        Q,N,H,C,L,U=coherence(M,S,alpha,A0,A1)
        np.testing.assert_allclose(Q,M*M/(m@np.sum(delta**2,axis=1)),atol=TOL)
        assert m[delta@u<=0].sum()<=N+TOL
        assert m[delta@u>=.5*M*M].sum()+TOL>=H
        raw=np.linalg.norm(q@b-p@a);assert L-TOL<=raw<=U+TOL
    print('PASS geometry and 300 exact finite-mixture checks')

def run(d1,v02,out):
    d,r=read(d1,D1_SHA,'comparisons.csv');v,s=read(v02,V02_SHA,'metrics.csv')
    assert r['cohort']==s['cohort']==161089 and len(d)==1188 and len(v)==64
    assert not d.duplicated(KEY).any() and not v.duplicated(KEY+['bandwidth','adjustment']).any()
    d=d[d.status=='descriptive'].copy();assert len(d)==227
    n=d.matched_reference_HDR_cells;i=d.matched_target_HDR_cells;c=d.matched_intersection_cells
    g,l,t,k,b=turnover(n,i,c)
    d['gain_per_native_HDR']=g;d['loss_per_native_HDR']=l;d['symmetric_difference_per_native_HDR']=t
    d['net_volume_change']=k;d['balanced_turnover_fraction']=b
    np.testing.assert_allclose(d.matched_volume_ratio,1+k,atol=TOL,rtol=0)
    np.testing.assert_allclose(d.matched_HDR_Jaccard,c/(n+i-c),atol=TOL,rtol=0)
    np.testing.assert_allclose(d.matched_reference_unshared_volume,l,atol=TOL,rtol=0)
    np.testing.assert_allclose(d.matched_target_unshared_volume,g*n/i,atol=TOL,rtol=0)
    cols=KEY+['limited_coverage','matched_reference_HDR_cells','matched_target_HDR_cells','matched_intersection_cells','matched_volume_ratio','matched_HDR_Jaccard','matched_target_mass_in_reference_HDR','matched_reference_mass_in_target_HDR','gain_per_native_HDR','loss_per_native_HDR','symmetric_difference_per_native_HDR','net_volume_change','balanced_turnover_fraction']
    geom=d[cols].copy()
    q,n,h,c,l,u=coherence(v.matched_centroid_shift,v.centroid_shift_heterogeneity,v.trait_common_mass,v.reference_between_phenotype_breadth,v.target_between_phenotype_breadth)
    v['common_centroid_shift_share']=q;v['nonpositive_projection_mass_upper']=n;v['half_mean_projection_mass_lower']=h
    v['composition_centroid_correction_upper']=c;v['marginal_centroid_shift_lower']=l;v['marginal_centroid_shift_upper']=u
    v['composition_bound_over_matched_shift']=c/v.matched_centroid_shift.replace(0,np.nan)
    v['climate_trace_ratio']=v.target_climate_breadth/v.reference_climate_breadth
    # Keep both estimands distinct: v0.2 availability-only covariance trace, D1 availability AND continuous trait-frequency matched HDR.
    z=v[v.adjustment=='common_availability'].merge(geom,on=KEY,validate='many_to_one')
    assert len(z)==32
    summary=[]
    for key,g in geom.groupby(['species','comparison','scale'],sort=True):
        row=dict(zip(['species','comparison','scale'],key),rows=len(g),groups=len(g[['region','continent']].drop_duplicates()),limited_coverage_rows=int(g.limited_coverage.astype(bool).sum()))
        for k in ['net_volume_change','gain_per_native_HDR','loss_per_native_HDR','balanced_turnover_fraction']:
            for f in ('min','max','mean'):row[k+'_'+f]=float(getattr(g[k],f)())
        summary.append(row)
    out.mkdir(parents=True,exist_ok=True)
    for name,w in [('geometry',geom),('geometry_summary',pd.DataFrame(summary)),('centroid',v),('crosswalk',z)]:w.to_csv(out/(name+'.csv'),index=False)
    rec=dict(status='COMPLETE',cohort=161089,D1_SHA256=D1_SHA,v02_SHA256=V02_SHA,D1_rows=1188,supported_geometry_rows=len(geom),centroid_rows=len(v),crosswalk_rows=len(z),retrospective=True,aggregate_only=True,no_new_fit=True,confidence_bounds=False,causal=False)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec))
    print(z[(z.comparison=='introduced_vs_native')&(z.background=='buffer200km')&(z.weight=='record')&(z.bandwidth==.6)][['species','net_volume_change','climate_trace_ratio','common_centroid_shift_share','half_mean_projection_mass_lower','composition_bound_over_matched_shift']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--d1',type=Path,required=True);p.add_argument('--v02',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();test();run(a.d1,a.v02,a.out)
