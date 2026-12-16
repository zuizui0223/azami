import os
"""Same frozen training sample for two geographic destinations. Aggregate export only."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
import ctypes
OUT=Path("work/submission/matched_transfer")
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
    # Broad native training sample for 20k, with its own 12k comparator.
    whole=n[~np.isin(u[n],u[np.r_[near,i]])]
    whole=rng.permutation(whole)
    assert len(whole)>=20000
    plans=[('buffer',pool,[1000,3000,5000,10000,12000], [('random',near),('far',far),('introduced',i)]),
           ('broad',whole,[12000,20000],[('random',near),('introduced',i)])]
    for design,base,sizes,tests in plans:
      for size in sizes:
        train=base[:size]
        assert len(train)==size
        z=np.column_stack((y,x))
        z=(z-z[train].mean(0))/z[train].std(0)
        for dest,test in tests:
            assert not np.isin(u[train],u[test]).any()
            km=12742*np.arcsin(np.clip(cKDTree(unit[train]).query(unit[test])[0]/2,0,1))
            if design=='buffer' and dest!='random':assert min(km)>200
            scores=batch(z[train],z[test],G.weight(u[train],'observer'),G.weight(u[test],'observer'))
            for k,values in enumerate(scores):
                h=1. if k<2 else .5
                mode=['record','observer'][k%2]
                hit,e,t=values.T
                for group,keep in [('all',km>=0),('supported',(e>=20)&(t>=20))]:
                    labels,idx=np.unique(u[test][keep],return_inverse=True)
                    w=G.weight(u[test][keep],mode)
                    for alpha in [1.,.1]:
                        gain=np.log(np.maximum(1-alpha+alpha*hit[keep],1e-300))
                        g=w@gain
                        cs=np.bincount(idx.ravel(),weights=w*(gain-g))
                        se=np.linalg.norm(cs)*np.sqrt(len(labels)/(len(labels)-1))
                        rows.append(dict(species=sp,design=design,pool=len(base),fold=fold,target=dest,h=h,weight=mode,subset=group,alpha=alpha,
                           train=len(train),n=keep.sum(),observers=len(labels),min_km=km[keep].min(),median_km=np.median(km[keep]),
                           gain=g,lo=g-1.96*se,hi=g+1.96*se,climate_support=w@(e[keep]>=20),trait_support=w@(t[keep]>=20),floor_count=sum(gain<-690)))
            print(sp,fold,dest,len(train),len(test),flush=True)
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
    assert len(result)==304
    OUT.mkdir(exist_ok=False,parents=True)
    pd.DataFrame(result).to_csv(OUT/'matched.csv',index=False)
if __name__=='__main__':
    from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R
    sensitivity()

