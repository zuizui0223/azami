"""Exploratory native R2: continuous within-taxon slopes with response noise.
Matérn Vecchia REML with species and section intercepts/slopes. No cell means.
Precision sensitivity only: within-observation scatter includes biological
variation. Keep observation medians. Do not divide slopes by reliability."""
import gzip,io,os,json
from scipy.stats import t as student
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from analysis.v4 import s1_climate_trait_hypervolume as H
from final_bridge import S1,FIELDS,read_final
import r2_stable_rarefaction_1deg as R
M=R.M


V=M.H
P=V.P
matern=V.matern
def vecchia_gram(t,ratio,scale):
    """Gram of whitened design & response and logdet of unit-nugget covariance."""
    assert ratio>0
    noise=t['noise'];n=t["n"];A=t["A"];Gm=np.zeros((P+1,P+1));ld=0.
    for start,end,idx,ok,d,dd in t["chunks"]:
        m=idx.shape[1];a=A[start:end]
        if m==0:
            v=noise[start:end]+ratio;white=a/np.sqrt(v[:,None])
        else:
            K=ratio*matern(dd,scale)*ok[:,:,None]*ok[:,None,:]
            K[:,np.arange(m),np.arange(m)]+=np.where(ok,noise[np.maximum(idx,0)],1.)
            c=ratio*matern(d,scale)*ok
            alpha=np.linalg.solve(K,c[:,:,None])[:,:,0]
            v=noise[start:end]+ratio-np.sum(alpha*c,axis=1)
            if not np.isfinite(v).all() or np.any(v<=0):raise FloatingPointError("conditional covariance")
            white=(a-np.einsum("nm,nmp->np",alpha,A[np.maximum(idx,0)]))/np.sqrt(v[:,None])
        Gm+=white.T@white;ld+=float(np.log(v).sum())
    return (Gm+Gm.T)/2,ld


def read(path,aad,cols):
    b=path.read_bytes()
    raw=AESGCM(bytes.fromhex(os.environ['AZAMI_METADATA_KEY'])).decrypt(b[:12],b[12:],aad.encode())
    return pd.read_csv(io.BytesIO(gzip.decompress(raw)),dtype={'obs_id':str,'photo_id':str},usecols=cols)

def repeated(ids):
    cols=['obs_id','photo_id','chroma_primary']
    parts=list(Path('work/shards').rglob('final-*.aesgcm'))
    assert len(parts)==512
    q=pd.concat([read(p,'azami-final-traits-head-v1-'+str(int(p.stem.split('-')[1])),cols) for p in sorted(parts)])
    assert len(q)==1255791 and q.photo_id.nunique()==637745
    p=q.groupby(['obs_id','photo_id']).chroma_primary.median().dropna().reset_index()
    p=p[p.obs_id.isin(ids.index)].copy()
    p['species']=p.obs_id.map(ids)
    assert p.obs_id.nunique()==len(ids) and p.species.notna().all()
    a=p.groupby(['species','obs_id']).chroma_primary.agg(['mean','count',lambda x:x.var(ddof=0)])
    a.columns=['y','n','v']
    r=a[a.n>=2].copy()
    vp=r.groupby(level=0).v.mean().mean()
    vo=r.groupby(level=0).y.var(ddof=0).mean()
    print('PHOTO',len(r),len(p),float(vp),float(vo),flush=True)
    return a.reset_index().set_index('obs_id').n,float(vp/(vp+vo)),len(r)

def main(source,receipt,new,out):
    out.mkdir(parents=True,exist_ok=True)
    k=int(os.environ['TRAIT'])
    adjust=int(os.environ['ADJUST'])
    trait=M.TRAITS[k]
    old,_=M.load_source(source,receipt,M.EXTRA)
    assert len(old)==157822
    d=pd.read_csv(source,usecols=[*H._required_cols(),*M.EXTRA,'taxon_name'],dtype={'obs_id':str},low_memory=False)
    v=read_final(new).set_index('obs_id').reindex(d.obs_id.to_numpy()).set_index(d.index)
    xcols=list(H.CLIMATE+M.EXTRA)
    base=np.isfinite(d[xcols+['latitude','longitude']].to_numpy(float)).all(1)
    angle=d[S1[0]].where(d[S1[0]+'__eligible'].fillna(False).eq(True)&d[S1[0]].between(0,180))
    values=[angle,v[FIELDS[1]],v[FIELDS[2]]]
    assert (base&np.isfinite(np.column_stack(values)).all(1)).sum()==158607
    mp=pd.read_csv(M.S.MAP)
    mapping=dict(zip(mp.species,mp.scheme+":"+mp.section))
    data=d.loc[base&np.isfinite(values[k])].copy()
    data['y']=values[k].loc[data.index]
    assert len(data)==[170066,193190][k] and data.accepted_key.notna().all()
    frac=0.;nr=0
    data['count']=1
    if adjust:
        if k==0:
            # GEB v34 nested_variance, repeat_only. Effective count is a
            # proxy based on usable heads, not independent photographs.
            counts=read(Path('work/final-source/observations-final.aesgcm'),'azami-final-traits-observation-v1',['obs_id','orientation_final_n']).set_index('obs_id').orientation_final_n
            frac=0.480089299580134/(0.480089299580134+0.3363149902216022)
            nr=96889
        else:
            counts,frac,nr=repeated(data.set_index('obs_id').accepted_key)
        data['count']=data.obs_id.map(counts)
        assert data['count'].ge(1).all() and 0<frac<1
    # Working variance of response median. Normal asymptotic median
    # efficiency capped at one half for n>=3, exact factors at n=1 and n=2. Overall nugget refitted.
    n=data['count'].to_numpy(float)
    data['noise']=1-frac+frac*np.where(n<=2,1/n,np.minimum(.5,np.pi/(2*n)))
    data['noise']/=data.noise.mean()
    print('PANEL',trait,adjust,len(data),float(frac),int((n>1).sum()),data.noise.describe().to_dict(),flush=True)
    cols=xcols+['y']
    w=1/data.groupby('accepted_key').y.transform('size').to_numpy()
    z=data[cols].to_numpy(float)
    z-=np.average(z,axis=0,weights=w)
    z/=np.sqrt(np.average(z*z,axis=0,weights=w))
    data[cols]=z
    keys=[];taxa=[];noise=[]
    for key,g in data.groupby('accepted_key',sort=True):
        keys.append(key)
        taxa.append(dict(z=g[cols].to_numpy(),geo=g[['latitude','longitude']].to_numpy()))
        noise.append(g.noise.to_numpy())
    labels=M.resolve(d,keys,mapping)
    seed=20261208+10000*k
    T=V.prepare(taxa,labels,seed,6)
    for i,t in enumerate(T):
        order=np.random.default_rng(seed+i).permutation(t['n'])
        t['noise']=noise[i][order]
        np.testing.assert_allclose(t['A'][:,-1],taxa[i]['z'][order,-1])
    if not adjust:
        for t in sorted(T,key=lambda t:t['n'],reverse=True)[:2]:
            a,b=vecchia_gram(t,.3,100.)
            c,e=V.vecchia_gram(t,.3,100.)
            np.testing.assert_allclose(a,c);np.testing.assert_allclose(b,e)
    V.vecchia_gram=vecchia_gram
    theta,r,diag,variance,scale=V.estimate(T,True)
    print('FIT',diag,scale,variance,flush=True)
    assert diag['converged']
    results=[]
    df=r['clusters']-1
    for j,axis in enumerate(M.B.AXES,6):
        b=r['beta'][j]
        row=dict(trait=trait,adjust=adjust,axis=axis,beta=b,observations=len(data),taxa=len(keys),clusters=df+1,range_km=scale,scatter_fraction=frac,calibration_repeats=nr,multiple=int((n>1).sum()),boundary=diag['boundaries'],gap=diag['start_objective_gap'])
        for name,prefix in [('cov_cluster',''),('cov_model','model_')]:
            se=np.sqrt(r[name][j,j])
            delta=student.ppf(.975,df)*se
            row.update({prefix+x:y for x,y in dict(se=se,lo=b-delta,hi=b+delta,p=2*student.sf(abs(b/se),df)).items()})
        results.append(row)
    tab=pd.DataFrame(results)
    assert np.isfinite(tab.select_dtypes('number')).all().all()
    tab.to_csv(out/'continuous.csv',index=False)
    print('CONTINUOUS',tab.to_csv(index=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for key in ['source','receipt','new','out']:p.add_argument('--'+key,type=Path,required=True)
    main(**vars(p.parse_args()))
