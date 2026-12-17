import os
"""Same frozen training sample for two geographic destinations. Aggregate export only."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
import ctypes
OUT=Path("work/submission/overlap_transfer")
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
    train=pool[:12000]
    compare(sp,fold,'original',train,far,i,unit,x,y,u,rows)
    # Concentrate training in western Europe to extend native test distances.
    if fold==0:
        la,lo=np.radians([50.,5.])
        center=np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
        ok=n[~np.isin(u[n],u[i])]
        train=ok[np.argsort(np.linalg.norm(unit[ok]-center,axis=1),kind='stable')[:12000]]
        far=n[~np.isin(u[n],u[train])]
        far=far[cKDTree(unit[train]).query(unit[far])[0]>2*np.sin(200/12742)]
        compare(sp,fold,'compact',train,far,i,unit,x,y,u,rows)

def overlap(d,c,n,tol,extra):
    features=[d/tol]
    if extra:features.append(c/.2)
    X=np.column_stack(features)
    edges=cKDTree(X[:n]).sparse_distance_matrix(cKDTree(X[n:]),1,p=np.inf,output_type="coo_matrix")
    a,b=edges.row,edges.col
    # Local harmonic overlap. Each edge has equal mass at both ends.
    q=1./(np.bincount(a)[a]+np.bincount(b)[b])
    if not len(q):return np.zeros(len(d)),0,0.,0.
    q/=q.sum()
    w=np.r_[np.bincount(a,weights=q,minlength=n),np.bincount(b,weights=q,minlength=len(d)-n)]
    return w,len(a),q@abs(d[a]-d[n+b]),q@abs(c[a]-c[n+b])

def spatial(unit,V):
    from scipy.spatial.distance import cdist
    xyz,ix=np.unique(unit,axis=0,return_inverse=True)
    W=np.zeros((len(xyz),V.shape[1]))
    np.add.at(W,ix.ravel(),V)
    total=np.zeros((2,V.shape[1]))
    for j in range(0,len(W),128):
        D=cdist(xyz[j:j+128],xyz)*6371
        for k,r in enumerate([500,1000]):
            t=np.minimum(D/r,1.)
            total[k]+=np.sum(((1-t)**4*(1+4*t)@W)*W[j:j+128],axis=0)
    return np.sqrt(np.maximum(total,0))

def compare(sp,fold,design,train,far,i,unit,x,y,u,rows):
    test=np.r_[far,i]
    assert len(train)==12000 and not np.isin(u[train],u[test]).any()
    z=np.column_stack((y,x))
    z=(z-z[train].mean(0))/z[train].std(0)
    d=12742*np.arcsin(np.clip(cKDTree(unit[train]).query(unit[test])[0]/2,0,1))
    c=cKDTree(z[train,3:]).query(z[test,3:])[0]
    n=len(far)
    vals=[]
    for tol,extra in [(100,False),(100,True),(25,True),(250,True)]:
        w,edges,gap,cgap=overlap(d,c,n,tol,extra)
        a=np.flatnonzero(w[:n]>0)
        b=n+np.flatnonzero(w[n:]>0)
        ids=np.r_[a,b]
        print(sp,fold,design,tol,extra,len(a),len(b),edges,flush=True)
        base=dict(species=sp,fold=fold,design=design,tol=tol,clim=extra,edges=edges,n_native=n,n_intro=len(i),used_n=len(a),used_i=len(b))
        if min(len(a),len(b))<20:
            rows.append(base)
            continue
        assert np.allclose([w[a].sum(),w[b].sum()],1) and gap<=tol+1e-6
        if extra:assert cgap<=.200001
        base.update(gap=gap,cgap=cgap)
        for side,g in [('n',a),('i',b)]:
            ow=np.bincount(np.unique(u[test[g]],return_inverse=True)[1].ravel(),weights=w[g])
            for name,v in [('ess',1/(w[g]@w[g])),('obsess',1/(ow@ow)),('obsmax',ow.max()),('km',w[g]@d[g]),('nov',w[g]@c[g])]:
                base[name+'_'+side]=v
        out=batch(z[train],z[test[ids]],np.ones(len(train))/len(train),w[ids]/2)
        for k,pool in [(1,'weighted'),(0,'uniform')]:
            for alpha in [1.,.1]:
                score=np.zeros(len(test))
                score[ids]=np.log(1-alpha+alpha*out[k,:,0])
                assert np.isfinite(score).all()
                gn=w[a]@score[a]
                gi=w[b]@score[b]
                v=np.r_[w[:n]*(gn-score[:n]),w[n:]*(score[n:]-gi)]
                lab=np.unique(u[test],return_inverse=True)[1].ravel()
                vals.append((dict(base,pool=pool,alpha=alpha,gn=gn,gi=gi,delta=gi-gn,
                         se_obs=np.linalg.norm(np.bincount(lab,weights=v))),v))
    if vals:
        V=np.column_stack([v for _,v in vals])
        keep=np.any(V!=0,axis=1)
        h,j=spatial(unit[test[keep]],V[keep])
        for (r,_),s,t in zip(vals,h,j):
            rows.append(dict(r,se500=s,se1000=t))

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
    assert len(result)>=4
    OUT.mkdir(exist_ok=False,parents=True)
    pd.DataFrame(result).to_csv(OUT/'overlap.csv',index=False)
if __name__=='__main__':
    from analysis.v5.part2_fixed_phenotype_state_niches import A,R
    sensitivity()

