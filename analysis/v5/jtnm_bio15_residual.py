"""Part II: fixed-native linear BIO15 projection, residual and geographic dispersion."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

SHA='4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c'
OLD='d22758b96e7dd4102092671eb1ecd0aa35339bc0082a52a9628e322a202fb0dc'
AX=['chelsa_bio12','chelsa_bio01','chelsa_bio04','chelsa_bio15','chelsa_rsds_mean']
IDX=[0,1,2,4];Y=3;TOL=1e-8
KEY=['species','comparison','scale','region','continent','background','weight','adjustment']
COMP=['within_TDWG3','between_TDWG3_within_TDWG1','between_TDWG1','total']
FIELDS=['BIO15','projection','residual','cross']

def checked(src,sha):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==sha
    z=ZipFile(src);assert z.testzip() is None
    return z

def fit(c):
    a=c[np.ix_(IDX,IDX)];v=c[IDX,Y]
    eig=np.linalg.eigvalsh(a);cut=max(0.,eig[-1])*1e-10
    rank=int((eig>cut).sum());b=np.linalg.pinv(a,rcond=1e-10,hermitian=True)@v
    np.testing.assert_allclose(a@b,v,atol=TOL,rtol=0)
    cond=float(eig[-1]/eig[eig>cut][0]) if rank else None
    return b,rank,cond

def split(c,b):
    p=np.zeros(5);p[IDX]=b;r=np.eye(5)[Y]-p
    vals=np.array([c[Y,Y],p@c@p,r@c@r,2*p@c@r])
    assert vals[:3].min()>=-TOL
    np.testing.assert_allclose(vals[0],vals[1:].sum(),atol=TOL,rtol=0)
    return vals

def test():
    a=np.eye(5);b=np.eye(5);b[Y,Y]=3.
    x,_,_=fit(a);np.testing.assert_allclose(split(b,x)-split(a,x),[2,0,2,0])
    # A changed relationship with identical innovation variance.
    for s,t in [(1.,2.),(-1.,1.)]:
        n=np.eye(5);i=n.copy();n[0,Y]=n[Y,0]=s;n[Y,Y]=1+s*s
        i[0,Y]=i[Y,0]=t;i[Y,Y]=1+t*t
        x,_,_=fit(n);y,_,_=fit(i)
        np.testing.assert_allclose(split(i,y)[2],split(n,x)[2],atol=TOL)
        np.testing.assert_allclose(split(i,x)[2]-split(i,y)[2],(t-s)**2,atol=TOL)
    a=np.ones((5,5));x,k,_=fit(a);assert k==1
    np.testing.assert_allclose(split(a,x)[2:],0,atol=TOL)
    print('PASS fixed projection, relation change, collinear covariance and identity checks')

def audit_old(src):
    with checked(src,OLD) as z:
        c=pd.read_csv(z.open('counts.csv'));p=pd.read_csv(z.open('profiles.csv'));t=pd.read_csv(z.open('tails.csv'))
    assert (len(c),len(p),len(t))==(12,96,72)
    assert not p.duplicated(['species','direction','axis']).any() and not t.duplicated(['species','direction','trait','tail']).any()
    p=p[p.axis=='chelsa_bio15'].drop(columns='axis')
    np.testing.assert_allclose(p.novel_mean-p.analogous_mean,p.paired_difference,atol=TOL,rtol=0,equal_nan=True)
    np.testing.assert_allclose(t.novel_pct-t.analogous_pct,t.difference_pp,atol=TOL,rtol=0,equal_nan=True)
    # Pair counts and block counts are preserved, including suppressed rows.
    assert c.merge(p,on=['species','direction']).matched_pairs.eq(c.merge(p,on=['species','direction']).pairs).all()
    d=t.pivot(index=['species','direction'],columns=['trait','tail'],values='difference_pp');d.columns=['_'.join(x)+'_delta_pp' for x in d.columns]
    p=p.merge(d.reset_index(),on=['species','direction'],validate='one_to_one')
    for sp,g in p.groupby('species'):
        a=g[g.direction=='all'].iloc[0];q=g[g.direction!='all'];assert q.pairs.sum()==a.pairs
        if q.loc[q.pairs>0,'paired_difference'].notna().all():
            for k in ['analogous_mean','novel_mean','paired_difference']+d.columns.tolist():
                np.testing.assert_allclose(np.average(q.loc[q.pairs>0,k],weights=q.loc[q.pairs>0,'pairs']),a[k],atol=TOL,rtol=0)
    return p

def run(src,old,out):
    test()
    with checked(src,SHA) as z:
        r=json.load(z.open('receipt.json'));c=pd.read_csv(z.open('covariance.csv'),dtype={'region':str,'continent':str});m=pd.read_csv(z.open('masses.csv'),dtype={'region':str,'continent':str})
    assert r['status']=='COMPLETE' and r['source']==161089 and len(c)==59520 and len(m)==992
    key=KEY+['kind','label','component'];assert not c.duplicated(key+['variable1','variable2']).any() and not m.duplicated(KEY+['kind','label']).any()
    np.testing.assert_allclose(c.target-c.reference,c.delta,rtol=0,atol=TOL)
    mat={}
    for k,g in c.groupby(key,sort=True):
        assert len(g)==15
        a=np.zeros((5,5));b=a.copy()
        for x in g.itertuples(index=False):
            i,j=AX.index(x.variable1),AX.index(x.variable2);a[i,j]=a[j,i]=x.reference;b[i,j]=b[j,i]=x.target
        assert min(np.linalg.eigvalsh(a).min(),np.linalg.eigvalsh(b).min())>=-TOL
        mat[k]=(a,b)
    assert len(mat)==3968
    co={};fits=[];rows=[];err=0.
    for k,(a,b) in mat.items():
        if k[-1]=='total':
            e=np.stack([mat[k[:-1]+(j,)] for j in COMP[:3]]).sum(0)
            err=max(err,float(np.max(abs(e-np.stack([a,b])))))
            np.testing.assert_allclose(e,[a,b],atol=TOL,rtol=0)
        if k[-3:]==('summary','common_phenotype','total'):
            x,rank,cond=fit(a);y,trank,tcond=fit(b);co[k[:len(KEY)]]=x
            v0=split(a,x);v1=split(b,x);v2=split(b,y)
            assert abs(v0[-1])<=TOL and abs(v2[-1])<=TOL
            assert v1[2]>=v2[2]-TOL
            np.testing.assert_allclose(v1[2]-v2[2],(x-y)@b[np.ix_(IDX,IDX)]@(x-y),atol=TOL,rtol=0)
            f=dict(zip(KEY,k[:len(KEY)]),reference_rank=rank,target_rank=trank,reference_condition=cond,target_condition=tcond,
                reference_residual=v0[2],target_fixed_reference_residual=v1[2],target_own_optimal_residual=v2[2],
                delta_own_optimal_residual=v2[2]-v0[2],target_projection_mismatch_penalty=v1[2]-v2[2])
            f.update({'reference_beta_'+AX[j]:v for j,v in zip(IDX,x)});f.update({'target_beta_'+AX[j]:v for j,v in zip(IDX,y)});fits.append(f)
    assert len(co)==32
    for k,(a,b) in mat.items():
        x=co[k[:len(KEY)]];v0=split(a,x);v1=split(b,x)
        f=dict(zip(key,k))
        for label,vals in [('reference',v0),('target',v1),('delta',v1-v0)]:f.update({label+'_'+s:float(v) for s,v in zip(FIELDS,vals)})
        rows.append(f)
    d=pd.DataFrame(rows);f=pd.DataFrame(fits);s=[]
    st=d[(d.kind=='state')&(d.label!='all')].merge(m,on=KEY+['kind','label'],validate='many_to_one')
    assert len(st)==3456
    for k,g in st.groupby(KEY+['component'],sort=True):
        assert len(g)==27
        mass=np.minimum(g.reference_mass,g.target_mass);alpha=mass.sum();mass=mass/alpha
        np.testing.assert_allclose(alpha,g.trait_common_mass,atol=TOL,rtol=0)
        a,b=mat[k[:-1]+('summary','common_phenotype',k[-1])];beta=co[k[:-1]]
        delta=g[['delta_'+x for x in FIELDS]].to_numpy()
        np.testing.assert_allclose(mass@delta,split(b,beta)-split(a,beta),atol=TOL,rtol=0)
        for name in FIELDS:
            col='delta_'+name;v=g[col].to_numpy();pos=v>TOL;neg=v<-TOL
            s.append(dict(zip(KEY+['component'],k),measure=name,states=len(g),positive_states=int(pos.sum()),negative_states=int(neg.sum()),positive_common_mass=float(mass@pos),minimum=float(v.min()),maximum=float(v.max()),common_weighted_delta=float(mass@v)))
    ss=pd.DataFrame(s);assert len(ss)==512
    # Geographic component linear functional must sum exactly for each measure.
    for _,g in d.groupby(KEY+['kind','label']):
        for prefix in ['reference','target','delta']:
            fields=[prefix+'_'+x for x in FIELDS];np.testing.assert_allclose(g[g.component=='total'][fields].iloc[0],g[g.component!='total'][fields].sum(),atol=TOL,rtol=0)
    p=audit_old(old)
    out.mkdir(parents=True,exist_ok=True)
    for name,v in [('matrix_components',d),('projection_fits',f),('state_summary',ss),('older_direction_profiles',p)]:v.to_csv(out/(name+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source_records=161089,PR255_sha256=SHA,PR184_sha256=OLD,matrices=len(d),projection_fits=len(f),state_summary_rows=len(ss),older_profile_rows=len(p),max_geographic_matrix_replay_error=err,pinv_relative_cutoff=1e-10,no_new_raw_fit=True,aggregate_only=True,causal=False,source_free_tests='PASS')
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    mask=(d.comparison=='introduced_vs_native')&(d.adjustment=='common_availability')&(d.kind=='summary')&(d.label=='common_phenotype')
    print(d[mask][['species','background','weight','component']+['delta_'+x for x in FIELDS]].to_string(index=False))
    print(f[(f.comparison=='introduced_vs_native')&(f.adjustment=='common_availability')][['species','background','weight','reference_residual','target_fixed_reference_residual','target_own_optimal_residual','delta_own_optimal_residual','target_projection_mismatch_penalty']].to_string(index=False))
    print(ss[(ss.comparison=='introduced_vs_native')&(ss.adjustment=='common_availability')&(ss.measure=='residual')][['species','background','weight','component','positive_states','positive_common_mass','minimum','maximum']].to_string(index=False))
    print(p.to_string(index=False));print(json.dumps(receipt))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--older',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.source,a.older,a.out)
