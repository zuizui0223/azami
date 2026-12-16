"""Conditional choice among observed climates; never export observation rows."""
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R,U
OUT=A.ROOT/'native_transfer'
def scores(t,x,u,v,y,users,h):
    # K_E normalized over native rows. Integrate over all destination
    # candidates before evaluating each trait-specific denominator.
    m=len(t); n=len(v)
    out={}
    for mode in U.MODES:
        w=G.weight(u,mode); b=G.weight(users,mode)
        norm=np.zeros(m)
        hit=np.empty(n);support=np.empty(n);ts=np.empty(n)
        for start in range(0,n,160):
            sl=slice(start,start+160)
            E=cdist(y[sl],x,'sqeuclidean')
            T=cdist(v[sl],t,'sqeuclidean')
            for z in (E,T):
                z-=z.min(1,keepdims=True)
                z*=-.5/h**2
                np.exp(z,out=z)
            E*=w
            E/=E.sum(1,keepdims=True)
            support[sl]=1/np.einsum('ij,ij->i',E,E)
            # Switch to the species-only prediction outside effective native coverage.
            E[support[sl]<20]=w
            norm+=b[sl]@E
            hit[sl]=np.einsum('ij,ij->i',E,T)
            T*=w
            ts[sl]=T.sum(1)**2/np.einsum('ij,ij->i',T,T)
        np.testing.assert_allclose(norm.sum(),1,atol=1e-9)
        for start in range(0,n,160):
            sl=slice(start,start+160)
            T=cdist(v[sl],t,'sqeuclidean')
            T-=T.min(1,keepdims=True)
            T*=-.5/h**2
            np.exp(T,out=T)
            hit[sl]/=T@norm
        hit[ts<20]=1.
        assert np.isfinite(hit).all() and min(hit)>=0
        out[mode]=(hit,support,ts)
    return out

def analyze(sp,x,Y,u,ids,rows):
    n,i=ids
    rng=np.random.default_rng(10823)
    uniq,ix=np.unique(u[n],return_inverse=True)
    fold=(rng.permutation(len(uniq))%2)[ix.ravel()]
    cases=[('native',n[fold!=j],n[fold==j]) for j in (0,1)]+[('introduced',n,i)]
    data={}
    for label,tr,te in cases:
        if label=='native':assert not np.isin(u[te],u[tr]).any()
        def scale(z):
            return (z-z[tr].mean(0))/z[tr].std(0)
        X=scale(x);T=scale(Y)
        for h in [.5,1.]:
            pred=scores(T[tr],X[tr],u[tr],T[te],X[te],u[te],h)
            for mode,(hit,e,r) in pred.items():
                data.setdefault((label,h,mode),[]).append((te,hit,e,r))
        print(sp,label,len(tr),len(te),flush=True)
    for (label,h,mode),parts in data.items():
        te,hit,e,r=[np.concatenate(c) for c in zip(*parts)]
        assert len(np.unique(te))==len(te)==len(n if label=='native' else i)
        for group in ['all','supported','new_observers']:
            keep={'all':np.ones(len(te),bool),'supported':(e>=20)&(r>=20),
                  'new_observers':~np.isin(u[te],u[n])}[group]
            if label=='native' and group=='new_observers':continue
            unique,idx=np.unique(u[te][keep],return_inverse=True)
            idx=idx.ravel()
            b=G.weight(u[te][keep],mode)
            for alpha in [1.,.1]:
                gain=np.log(np.maximum(1-alpha+alpha*hit[keep],1e-300))
                mean=b@gain
                cluster=np.bincount(idx,weights=b*(gain-mean))
                se=np.linalg.norm(cluster)*np.sqrt(len(unique)/(len(unique)-1))
                rows.append(dict(species=sp,target=label,h=h,weight=mode,subset=group,
                    alpha=alpha,n=keep.sum(),observers=len(unique),gain=mean,
                    lo=mean-1.96*se,hi=mean+1.96*se,win=b@(gain>1e-10),
                    average_ratio=b@hit[keep],climate_supported=b@(e[keep]>=20),
                    trait_supported=b@(r[keep]>=20),floor_count=sum(gain<-690)))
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
    for sp in sorted(w.taxon_name.unique()):
        ids=[np.flatnonzero((w.taxon_name==sp)&(w.range_state==r)&valid) for r in ['native','introduced']]
        n,i=ids

        assert (len(n),len(i))=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        analyze(sp,x,w[cols].to_numpy(float),w.user_id.to_numpy(),ids,result)
    assert len(result)==80
    OUT.mkdir(exist_ok=False,parents=True)
    pd.DataFrame(result).to_csv(OUT/'transfer.csv',index=False)
if __name__=='__main__':
    sensitivity()

