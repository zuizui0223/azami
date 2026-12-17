import os
"""Same frozen training sample for two geographic destinations. Aggregate export only."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
import ctypes
OUT=Path("work/submission/hac_transfer")
def batch(train,test,obs,target):
    fn=ctypes.CDLL(str(Path('geo_fast.so').resolve())).predict
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[ctypes.c_int]*2+[arr]*5
    fn.restype=None
    out=np.empty((4,len(test),3))
    assert train.shape==(len(obs),8) and test.shape==(len(target),8)
    fn(len(train),len(test),*[np.ascontiguousarray(x,dtype=float) for x in [train,test,obs,target]],out)
    assert np.isfinite(out).all() and out.min()>=0
    return out
def analyze(sp,x,y,u,ids,xy,rows):
    n,i=ids
    a,b=np.radians(xy).T
    unit=np.column_stack((np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)))
    _,_,V=np.linalg.svd(unit[n]-unit[n].mean(0),full_matrices=False)
    v=V[0]*np.sign(V[0,np.argmax(abs(V[0]))])
    pos=unit[n]@v
    fold=int(os.environ['SIDE'])
    # Hold out the outer geographic quintile. Reserve a random tenth of
    # observers in the remaining region, independently of traits or climate.
    order=n[np.argsort(pos if fold==0 else -pos,kind="stable")]
    far=order[:len(n)//5]
    rem=order[len(far):]
    rng=np.random.default_rng(11731+fold)
    eligible=rem[~np.isin(u[rem],u[np.r_[far,i]])]
    uu=rng.permutation(np.unique(u[eligible]))
    near=eligible[np.isin(u[eligible],uu[:len(uu)//10])]
    pool=eligible[~np.isin(u[eligible],u[near])]
    d=cKDTree(unit[np.r_[far,i]]).query(unit[pool])[0]
    pool=rng.permutation(pool[d>2*np.sin(200/12742)])
    assert len(pool)>=12000 and len(near)>100
    train=pool[:12000]
    z=np.column_stack((y,x))
    z=(z-z[train].mean(0))/z[train].std(0)
    groups=[near,far,i]
    test=np.concatenate(groups)
    assert not np.isin(u[train],u[test]).any()
    cols=[]
    info=[]
    offset=0
    for dest,idx in zip(['random','far','introduced'],groups):
        values=batch(z[train],z[idx],G.weight(u[train],'observer'),G.weight(u[idx],'observer'))
        for k,mode in enumerate(['record','observer']):
            w=G.weight(u[idx],mode)
            for alpha in [1.,.1]:
                g=np.log(1-alpha+alpha*values[k,:,0])
                mu=w@g
                v=np.zeros(len(test))
                v[offset:offset+len(idx)]=w*(g-mu)
                cols.append(v)
                info.append(dict(target=dest,weight=mode,alpha=alpha,gain=mu,n=len(idx)))
        offset+=len(idx)
    for j in range(8):
        h=8+j%4
        cols.append(cols[h]-cols[j])
        info.append(dict(info[j],target='introduced_minus_'+info[j]['target'],gain=info[h]['gain']-info[j]['gain'],n=info[h]['n']+info[j]['n']))
    V=np.column_stack(cols)
    assert np.max(abs(V.sum(0)))<1e-8
    for r,se in uncertainties(unit[test],u[test],V):
        for v,s in zip(info,se):
            rows.append(dict(v,species=sp,fold=fold,method=r,se=s))

def uncertainties(x,u,V):
    lab=np.unique(u,return_inverse=True)[1].ravel()
    W=np.zeros((max(lab)+1,V.shape[1]))
    np.add.at(W,lab,V)
    yield 'observer',np.linalg.norm(W,axis=0)
    for f in [2.,1.,.5]:
        for radius,err in zip([500/f,1000/f],joint_se(x*f,V)):
            if f==2. and radius==500 or f==.5 and radius==1000:continue
            yield str(int(radius)),err

def joint_se(x,V):
    xyz,ix=np.unique(x,axis=0,return_inverse=True)
    W=np.zeros((len(xyz),V.shape[1]))
    np.add.at(W,ix.ravel(),V)
    out=np.zeros((2,W.shape[1]))
    fn=ctypes.CDLL(str(Path('geo_fast.so').resolve())).covariance
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[ctypes.c_int]*2+[arr]*3
    fn.restype=None
    fn(len(xyz),W.shape[1],np.ascontiguousarray(xyz),W,out)
    assert (out>=-1e-9).all()
    return np.sqrt(np.maximum(out,0))

def sensitivity():
    from analysis.v5.seasonal_exposure import normals
    w=pd.read_csv(A.ROOT/'private/focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(w)==297622 and w.obs_id.is_unique
    v=A.load_three_axis(A.ROOT/'private/original-measured.csv.gz')
    w=w.drop(columns=[k for k in v if k!='obs_id'],errors='ignore').merge(v,on='obs_id',validate='one_to_one')
    cols=list(R.cols())
    ok=np.isfinite(w[cols].to_numpy(float)).all(1)
    for c in cols:
        if 'angle' in c or 'orientation' in c:ok &= w[c].between(0,180).to_numpy()
    w=w.loc[ok & w.range_state.isin(['native','introduced'])].sort_values('obs_id').reset_index(drop=True)
    data=normals(w,A.ROOT/'temp')
    t,p,s=[data[a].astype(float) for a in ['tavg','prec','srad']]
    x=np.column_stack([t.mean(1),t.std(1),p.sum(1),100*p.std(1)/(1+p.mean(1)),s.mean(1)])
    valid=np.isfinite(x).all(1)
    result=[]
    for sp in ['Cirsium '+os.environ['TAXON']]:
        ids=[np.flatnonzero((w.taxon_name==sp)&(w.range_state==r)&valid) for r in ['native','introduced']]
        n,i=ids

        assert (len(n),len(i))=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        analyze(sp,x,w[cols].to_numpy(float),w.user_id.to_numpy(),ids,w[['latitude','longitude']].to_numpy(float),result)
    assert len(result)==100
    OUT.mkdir(exist_ok=False,parents=True)
    pd.DataFrame(result).to_csv(OUT/'hac.csv',index=False)
if __name__=='__main__':
    from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R
    sensitivity()

