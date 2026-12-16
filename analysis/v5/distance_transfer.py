import os
"""Same frozen training sample for two geographic destinations. Aggregate export only."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
import ctypes
OUT=Path("work/submission/distance_transfer")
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

def pairs(d,c,n,tol,extra):
    # Iterate closest available assignments, no reuse within a comparison.
    f=[d/tol]
    if extra:f.append(c/.2)
    X=np.column_stack(f)
    a,b=np.arange(n),np.arange(n,len(d))
    out=[]
    while len(a) and len(b):
        gap,j=cKDTree(X[b]).query(X[a],p=np.inf,distance_upper_bound=1)
        z=np.flatnonzero(gap<1)
        if not len(z):break
        z=z[np.argsort(gap[z],kind='stable')]
        choose=z[np.unique(j[z],return_index=True)[1]]
        out.append(np.c_[a[choose],b[j[choose]]])
        a=np.delete(a,choose)
        b=np.delete(b,j[choose])
    return np.vstack(out).T if out else np.empty((2,0),int)

def compare(sp,fold,design,train,far,i,unit,x,y,u,rows):
    test=np.r_[far,i]
    assert len(train)==12000 and not np.isin(u[train],u[test]).any()
    z=np.column_stack((y,x))
    z=(z-z[train].mean(0))/z[train].std(0)
    d=12742*np.arcsin(np.clip(cKDTree(unit[train]).query(unit[test])[0]/2,0,1))
    c=cKDTree(z[train,3:]).query(z[test,3:])[0]
    n=len(far)
    print(design,n,np.percentile(d[:n],[0,50,95,100]),np.percentile(d[n:],[0,50,95,100]),flush=True)
    def score(ids):
        return batch(z[train],z[ids],G.weight(u[train],'observer'),G.weight(u[ids],'observer'))[:2,:,0]
    for tol,extra in [(100,False),(25,False),(250,False),(100,True)]:
        a,b=pairs(d,c,n,tol,extra)
        m=len(a)
        print('pairs',tol,extra,m,flush=True)
        base=dict(species=sp,fold=fold,design=design,tol=tol,clim=extra,pairs=m,n_native=n,n_intro=len(i),
            native_max=d[:n].max(),intro_min=d[n:].min(),within_max=(d[n:]<=d[:n].max()).mean())
        if m<20:
            rows.append(base)
            continue
        assert len(np.unique(np.r_[a,b]))==2*m and (a<n).all() and (b>=n).all()
        assert abs(d[a]-d[b]).max()<=tol+1e-7
        if extra:assert abs(c[a]-c[b]).max()<=.200001
        ids=test[np.r_[a,b]]
        base.update(km_n=d[a].mean(),km_i=d[b].mean(),gap=abs(d[a]-d[b]).mean(),
            c_n=c[a].mean(),c_i=c[b].mean(),cgap=abs(c[a]-c[b]).mean(),
            obs_n=len(np.unique(u[ids[:m]])),obs_i=len(np.unique(u[ids[m:]])))
        # Precompute spatial dependence kernels on the sphere.
        from scipy.spatial.distance import cdist
        def spatial(v,r):
            total=0.
            for j in range(0,len(ids),300):
                t=cdist(unit[ids[j:j+300]],unit[ids])*(6371/r)
                K=np.maximum(0,1-t)**4*(1+4*t)
                total+=np.sum((K@v)*v[j:j+300],axis=0)
            return np.sqrt(np.maximum(total,0))
        vals=[]
        for pool,hit in [('joint',score(ids)),('separate',np.hstack([score(ids[:m]),score(ids[m:])]))]:
            for k,mode in enumerate(['record','observer']):
                # Observer sensitivity in training and normalization, same paired record weights.
                for alpha in [1.,.1]:
                    g=np.log(1-alpha+alpha*hit[k])
                    assert np.isfinite(g).all()
                    gn,gi=g[:m].mean(),g[m:].mean()
                    v=np.r_[gn-g[:m],g[m:]-gi]/m
                    lab=np.unique(u[ids],return_inverse=True)[1].ravel()
                    vals.append((dict(base,pool=pool,mode=mode,alpha=alpha,gn=gn,gi=gi,delta=gi-gn,
                             se_obs=np.linalg.norm(np.bincount(lab,weights=v))),v))
        # Within-range distance gradients and adjusted contrast on matched records.
        ell=np.log2(d[np.r_[a,b]])
        ell-=ell.mean()
        flag=np.repeat([0.,1.],m)
        X=np.column_stack((np.ones(2*m),flag,ell*(1-flag),ell*flag))
        L=np.linalg.pinv(X)
        for r,_ in vals:
            r.update(sdlog_n=ell[:m].std(),sdlog_i=ell[m:].std())
        gradients=[]
        for r,v in vals:
            g=np.r_[r['gn']-m*v[:m],r['gi']+m*v[m:]]
            coef=L@g
            residual=g-X@coef
            for j,name in enumerate(['adjusted','slope_n','slope_i'],1):
                r[name]=coef[j]
                gradients.append(L[j]*residual)
        V=np.column_stack([v for _,v in vals]+gradients)
        h500,h1000=spatial(V,500),spatial(V,1000)
        for j,(r,_) in enumerate(vals):
            for k,name in enumerate(['adjusted','slope_n','slope_i']):
                r[name+'_se500']=h500[len(vals)+3*j+k]
                r[name+'_se1000']=h1000[len(vals)+3*j+k]
            rows.append(dict(r,se500=h500[j],se1000=h1000[j]))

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
    pd.DataFrame(result).to_csv(OUT/'distance.csv',index=False)
if __name__=='__main__':
    from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R
    sensitivity()

