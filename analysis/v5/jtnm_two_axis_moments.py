"""Exact categorical phenotype linear moments on BIO15 and RSDS, from archived aggregates."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

SOURCE={
 'direction':'58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9',
 'covariance':'4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c',
 'frequencies':'4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9'}
KEY=['species','comparison','scale','region','continent','background','weight','adjustment']
AXES=['chelsa_bio15','chelsa_rsds_mean']; TRAITS=['chroma','angle','outline']; LEVEL=['low','middle','high']
TOL=1e-8

def load(path,kind,names):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SOURCE[kind]
    with ZipFile(path) as z:
        assert z.testzip() is None
        r=json.load(z.open('receipt.json'));assert r['source']==161089 and r['status']=='COMPLETE'
        return [pd.read_csv(z.open(n),dtype={'region':str,'continent':str}) for n in names]

def moments(p,m,S):
    assert np.min(p)>=0
    np.testing.assert_allclose(p.sum(),1,atol=TOL,rtol=0)
    mu=p@m;d=m-mu
    within=np.einsum('s,sij->ij',p,S);between=np.einsum('s,si,sj->ij',p,d,d)
    cov=within+between
    assert np.linalg.eigvalsh(cov).min()>1e-10
    return mu,cov,within,between,(p[:,None]*d).T

def project(cov,cross,pr,inds):
    ix=np.asarray(inds);V=cov[np.ix_(ix,ix)];C=cross[ix]
    assert np.linalg.eigvalsh(V).min()>1e-10
    b=np.zeros_like(cross);b[ix]=np.linalg.solve(V,C)
    np.testing.assert_allclose((cov@b-cross)[ix],0,atol=TOL,rtol=0)
    v=np.sum(b*cross,axis=0);var=pr*(1-pr)
    assert np.all(v>=-TOL) and np.all(v<=var+TOL)
    r2=np.divide(v,var,out=np.full_like(v,np.nan),where=var>0)
    np.testing.assert_allclose(b.sum(1),0,atol=TOL,rtol=0)
    return b,r2

def contrast(p,q,mu,nu,b,c):
    d=nu-mu
    transported=p+d@b
    reverse=q-d@c
    comp=d@((b+c)/2)
    conditional=q-p-comp
    middle0=p+d@b/2;middle1=q-d@c/2
    np.testing.assert_allclose(conditional,middle1-middle0,atol=TOL,rtol=0)
    np.testing.assert_allclose(comp+conditional,q-p,atol=TOL,rtol=0)
    for v in (transported,reverse,middle0,middle1):np.testing.assert_allclose(v.sum(),1,atol=TOL,rtol=0)
    return transported,reverse,comp,conditional,middle0,middle1

def selftest():
    # Exact table: two binary states with known relation and identical means test.
    p=np.array([.3,.7]);mu=np.array([[1.,0.],[-1.,2.]])
    S=np.repeat(np.eye(2)[None,:,:],2,axis=0)
    m,v,w,b,c=moments(p,mu,S);B,r=project(v,c,p,[0,1]);assert np.all(r>0)
    q=np.array([.4,.6]);z=contrast(p,q,m,m,B,B);np.testing.assert_allclose(z[3],q-p)
    z=contrast(p,p+np.array([.05,-.05]),np.zeros(2),np.array([.1,0.]),np.array([[.5,-.5],[0.,0.]]),np.array([[.5,-.5],[0.,0.]]));np.testing.assert_allclose(z[3],0,atol=TOL)
    print('PASS synthetic moment/projection/decomposition tests')

def run(direction,covariance,frequencies,out):
    selftest();d,m=load(direction,'direction',['direction.csv','masses.csv']);c,cm=load(covariance,'covariance',['covariance.csv','masses.csv']);f,sl=load(frequencies,'frequencies',['strata.csv','slopes.csv'])
    assert (len(d),len(m),len(c),len(cm),len(f),len(sl))==(1984,992,59520,992,1296,144)
    K=KEY+['kind','label'];assert not d.duplicated(K+['variable']).any() and not m.duplicated(K).any() and not c.duplicated(K+['component','variable1','variable2']).any()
    errors={}
    def check(name,a,b):
        a,b=np.asarray(a,float),np.asarray(b,float);np.testing.assert_allclose(a,b,atol=TOL,rtol=0)
        errors[name]=max(errors.get(name,0.),float(np.max(np.abs(a-b))))
    j=m.merge(cm,on=K,validate='one_to_one',suffixes=('','_old'));assert len(j)==992
    for k in ('reference_mass','target_mass','trait_common_mass'):check('PR255_mass',j[k],j[k+'_old'])
    dc=c[(c.component=='total')&c.variable1.isin(AXES)&c.variable2.isin(AXES)].copy();assert len(dc)==2976
    d1=d[d.variable.isin(AXES)].copy();assert len(d1)==1984
    diag=dc[dc.variable1==dc.variable2].rename(columns={'variable1':'variable'}).merge(d1,on=K+['variable'],validate='one_to_one');assert len(diag)==1984
    for a in ('reference','target'):check('PR256_variance',diag[a],diag[a+'_record_centered_variance'])
    nrow=[];arow=[];prows=[];summary=[]
    for key,g in m.groupby(KEY,sort=True):
        meta=dict(zip(KEY,key));s=g[(g.kind=='state')&(g.label!='all')].sort_values('label');assert len(s)==27
        labels=np.array([v.split(':') for v in s.label]);assert labels.shape==(27,3)
        parts=[('joint3',list(s.label),np.eye(27))]+[(t,LEVEL,np.stack([labels[:,j]==l for l in LEVEL]).astype(float)) for j,t in enumerate(TRAITS)]
        sub=d1.copy();cc=dc.copy()
        for k,v in meta.items():sub=sub[sub[k]==v];cc=cc[cc[k]==v]
        arr=[]
        for arm in ('reference','target'):
            p=s[arm+'_mass'].to_numpy();state=sub[(sub.kind=='state')&(sub.label!='all')].pivot(index='label',columns='variable',values=arm+'_mean').loc[s.label,AXES].to_numpy()
            covs=np.zeros((27,2,2));U=np.zeros((2,2))
            for i,a in enumerate(AXES):
                for k,b in enumerate(AXES):
                    z=cc[((cc.variable1==a)&(cc.variable2==b))|((cc.variable1==b)&(cc.variable2==a))]
                    covs[:,i,k]=z[(z.kind=='state')&(z.label!='all')].set_index('label').loc[s.label,arm].to_numpy()
                    U[i,k]=z[(z.kind=='state')&(z.label=='all')][arm].iloc[0]
            assert np.linalg.eigvalsh(covs).min()>-TOL
            mu,V,W,B,C=moments(p,state,covs);u=sub[(sub.kind=='state')&(sub.label=='all')].set_index('variable').loc[AXES,arm+'_mean'].to_numpy()
            check('marginal_mean',mu,u);check('marginal_covariance',V,U)
            arr.append((p,mu,V,C))
            for i,a in enumerate(AXES):
                arow.append(dict(**meta,arm=arm,axis=a,mean=mu[i],variance=V[i,i],between_state_variance=B[i,i],within_state_variance=W[i,i],between_fraction=B[i,i]/V[i,i],cross_axis_covariance=V[0,1]))
        p,mu,V,C=arr[0];q,nu,W,E=arr[1]
        ff=f[f.scenario=='full'];ss=sl[sl.scenario=='full']
        for k,v in meta.items():ff=ff[ff[k]==v];ss=ss[ss[k]==v]
        assert len(ff)==27 and len(ss)==3
        for arm,center in [('reference',mu),('target',nu)]:check('PR258_BIO15_mean',ss[arm+'_bio15_mean'],np.repeat(center[0],3))
        for part,names,P in parts:
            pp=P@p;qq=P@q;cn=C@P.T;ci=E@P.T
            if part!='joint3':
                for arm,pr in [('reference',pp),('target',qq)]:check('PR258_trait_marginal',ff[ff.trait==part].groupby('level')[arm+'_joint_mass'].sum().loc[names].to_numpy(),pr)
            B0={};B1={};R0={};R1={}
            for name,inds in [('BIO15',[0]),('RSDS',[1]),('BIO15_RSDS',[0,1])]:
                b,r=project(V,cn,pp,inds);a,t=project(W,ci,qq,inds);B0[name]=b;B1[name]=a;R0[name]=r;R1[name]=t
                z=contrast(pp,qq,mu,nu,b,a);trans,rev,comp,cond,mid0,mid1=z
                prob_valid=bool(np.all(np.r_[trans,rev,mid0,mid1]>=-TOL)&np.all(np.r_[trans,rev,mid0,mid1]<=1+TOL))
                summary.append(dict(**meta,partition=part,projection=name,observed_TV=.5*np.abs(qq-pp).sum(),native_projection_residual_half_L1=.5*np.abs(qq-trans).sum(),midpoint_residual_half_L1=.5*np.abs(cond).sum(),mean_shift_half_L1=.5*np.abs(comp).sum(),all_affine_vectors_valid=prob_valid,reference_mean_R2=float(np.nanmean(r)),target_mean_R2=float(np.nanmean(t))))
                for j,lev in enumerate(names):
                    nrow.append(dict(**meta,partition=part,level=lev,projection=name,reference_frequency=pp[j],target_frequency=qq[j],observed_delta=qq[j]-pp[j],native_projection_at_target_mean=trans[j],native_projection_residual=qq[j]-trans[j],symmetric_mean_shift=comp[j],midpoint_conditional_difference=cond[j],reference_at_midpoint=mid0[j],target_at_midpoint=mid1[j],reference_slope_BIO15=b[0,j],target_slope_BIO15=a[0,j],reference_slope_RSDS=b[1,j],target_slope_RSDS=a[1,j],reference_R2=r[j],target_R2=t[j],all_affine_vectors_valid=prob_valid))
            for r in (R0,R1):
                assert np.nanmin(r['BIO15_RSDS']-r['BIO15'])>=-TOL and np.nanmin(r['BIO15_RSDS']-r['RSDS'])>=-TOL
            # Moment covariance is a direct observed relationship, not a fitted niche boundary.
            for j,lev in enumerate(names):
                prows.append(dict(**meta,partition=part,level=lev,reference_cov_BIO15=cn[0,j],target_cov_BIO15=ci[0,j],reference_cov_RSDS=cn[1,j],target_cov_RSDS=ci[1,j]))
    nr,ar,pr,su=map(pd.DataFrame,(nrow,arow,prows,summary));assert (len(nr),len(ar),len(pr),len(su))==(3456,128,1152,384)
    out.mkdir(parents=True,exist_ok=True)
    for name,z in [('frequency_projections',nr),('climate_moments',ar),('trait_climate_covariances',pr),('partition_summary',su)]:z.to_csv(out/(name+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source=161089,hashes=SOURCE,rows=dict(projections=len(nr),climate_moments=len(ar),trait_climate_covariances=len(pr),partition_summary=len(su)),checks=errors,exact_moments=True,affine_projection_not_probability_model=True,no_new_raw_fit=True,no_causal_inference=True)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
    z=nr.query('comparison=="introduced_vs_native" and adjustment=="common_availability" and partition=="chroma" and level=="high"')
    print(z[['species','background','weight','projection','reference_frequency','target_frequency','native_projection_at_target_mean','native_projection_residual','symmetric_mean_shift','midpoint_conditional_difference','reference_slope_BIO15','reference_slope_RSDS','target_slope_BIO15','target_slope_RSDS','reference_R2','target_R2','all_affine_vectors_valid']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for name in ('direction','covariance','frequencies','out'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.direction,a.covariance,a.frequencies,a.out)
