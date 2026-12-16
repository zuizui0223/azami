"""Nested randomization of joint floral states on WorldClim records."""
import numpy as np
import pandas as pd
from analysis.v5 import state_spatial_climate as old
from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R,U,categories
from analysis.v5.state_spatial_climate import sums,calc,arm,contrast,DRAWS

OUT=A.ROOT/'nested_state'
states=[]
def global_null(M,l,seed):
    rng=np.random.default_rng(seed)
    return np.array([calc(sums(M,rng.permutation(l))) for _ in range(DRAWS)])

def stats(n,i):
    r=np.log(i[...,3:]/n[...,3:])
    return np.array([*contrast(n,i),r.std(),np.ptp(r),np.exp(r.max()),n[0],i[0]])

def audit(sp,bg,mode,arrays,rows):
    obs=[calc(sums(m,l)) for m,l,_ in arrays]
    actual=stats(*obs)
    lbl=old.names+['sd_log_ratio','log_range','max_ratio','TN','TI']
    for size in [0,5,10]:
        if size:
            pairs=[arm(*v,size,20261216+j) for j,v in enumerate(arrays)]
            sims=[a[1] for a in pairs]
            boot=np.array([stats(x,y) for x,y in zip(pairs[0][0],pairs[1][0])])
        else:
            sims=[global_null(m,l,18642+j) for j,(m,l,_) in enumerate(arrays)]
        null=np.array([stats(x,y) for x,y in zip(*sims)])
        assert np.isfinite(null).all() and np.max(abs(null[:,0]-actual[0]))<1e-9
        meta=dict(species=sp,background=bg,weight=mode,deg=size)
        for k,name in enumerate(lbl):
            lo,mid,hi=np.quantile(null[:,k],[.025,.5,.975])
            a,b=np.quantile(boot[:,k],[.025,.975]) if size else (None,None)
            rows.append(dict(**meta,metric=name,point=actual[k],low=a,high=b,
                null_low=lo,null_median=mid,null_high=hi,
                p_upper=(1+sum(null[:,k]>=actual[k]-1e-10))/(DRAWS+1),
                p_lower=(1+sum(null[:,k]<=actual[k]+1e-10))/(DRAWS+1),
                all27_count=sum(null[:,7]==27)))
        ratios=np.vstack([obs[1][3:]/obs[0][3:],sims[1][:,3:]/sims[0][:,3:]])
        log=np.log(ratios)
        z=(log-log.mean(0))/log.std(0)
        mx=np.abs(z).max(1)
        for j in range(27):
            name=':'.join(['low','middle','high'][k] for k in np.unravel_index(j,(3,3,3)))
            states.append(dict(**meta,state=name,ratio=ratios[0,j],null_median=np.median(ratios[1:,j]),
                z=z[0,j],p_max=np.mean(mx>=abs(z[0,j])-1e-10)))
        print(sp,bg,mode,size,'ok',flush=True)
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
    result=[];support=[]
    for sp in sorted(w.taxon_name.unique()):
        ids=[np.flatnonzero((w.taxon_name==sp)&(w.range_state==r)&valid) for r in ['native','introduced']]
        n,i=ids
        xn=x[n]
        z=(x-xn.mean(0))/xn.std(0)
        _,_,V=np.linalg.svd(z[n],full_matrices=False)
        pc=z@V[:3].T
        pc/=pc[n].std(0)
        cut=np.quantile(w.loc[n,cols].to_numpy(float),[.2,.8],axis=0)
        labs=[np.ravel_multi_index(categories(w.loc[ix,cols].to_numpy(float),cut).T,(3,3,3)) for ix in ids]
        for r,ix,l in zip(['native','introduced'],ids,labs):
            support.append(dict(species=sp,arm=r,trait_complete=sum((w.taxon_name==sp)&(w.range_state==r)),valid=len(ix),min_state=min(np.bincount(l,minlength=27)),traits='|'.join(cols)))
        for bg,X in [('WorldClim_PC3',pc),('WorldClim_precip_CV',z[:,3:4])]:
            for mode in U.MODES:
                arrays=[]
                for ix,l in zip(ids,labs):
                    y=X[ix]
                    u=w.loc[ix,'user_id'].to_numpy()
                    weights=G.weight(u,mode)
                    M=np.zeros((len(ix),5));M[:,0]=1;M[:,1:1+y.shape[1]]=y;M[:,4]=(y*y).sum(1)
                    M*=weights[:,None]
                    np.testing.assert_allclose(calc(sums(M,l))[0],weights@((y-weights@y)**2).sum(1),atol=1e-9)
                    arrays.append((M,l,w.loc[ix,['latitude','longitude']].to_numpy(float)))
                audit(sp,bg,mode,arrays,result)
    assert len(result)==336
    pd.DataFrame(result).to_csv(OUT/'nested.csv',index=False)
    pd.DataFrame(support).to_csv(OUT/'support.csv',index=False)

if __name__=='__main__':
    OUT.mkdir(exist_ok=False,parents=True)
    sensitivity()
    assert len(states)==648
    pd.DataFrame(states).to_csv(OUT/'states.csv',index=False)
