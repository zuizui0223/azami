"""Record-level environmental profiles. No geographic bins or thinning."""
import numpy as np
import pandas as pd
from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R,U,categories
OUT=A.ROOT/'flower_profiles'
AXES=['tmean','tseason','rain','pseason','solar']
def describe(X,P,w):
    w=w/w.sum()
    mu=w@X
    var=w@((X-mu)**2)
    total=w@((P-w@P)**2).sum(1)
    out=dict(pc_trace=total,effective_n=1/(w@w))
    for k,name in enumerate(AXES):
        z=X[:,k]
        order=np.argsort(z)
        q=z[order][np.searchsorted(np.cumsum(w[order]),[.1,.5,.9])]
        out.update({name+'_'+key:value for key,value in zip(['mean','variance','q10','q50','q90'],[mu[k],var[k],*q])})
    return out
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
        xn=x[n]
        z=(x-xn.mean(0))/xn.std(0)
        Y=w[cols].to_numpy(float)
        assert 'chroma' in cols[0] and 'angle' in cols[1]
        assert (len(n),len(i))=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        _,_,V=np.linalg.svd(z[n],full_matrices=False)
        pc=z@V[:3].T
        pc/=pc[n].std(0)
        cut=np.quantile(Y[n],[.2,.8],axis=0)
        for side,idx in zip(['native','introduced'],ids):
            lab=np.ravel_multi_index(categories(Y[idx],cut).T,(3,3,3))
            user=w.loc[idx,'user_id'].to_numpy()
            assert np.bincount(lab,minlength=27).min()>=50
            for mode in U.MODES:
                wt=G.weight(user,mode)
                for j in range(-1,27):
                    keep=(lab==j) if j>=0 else np.ones(len(idx),bool)
                    ix=idx[keep]
                    state='all' if j<0 else ':'.join(['low','middle','high'][k] for k in np.unravel_index(j,(3,3,3)))
                    result.append(dict(species=sp,arm=side,weight=mode,state=state,n=len(ix),observers=len(np.unique(user[keep])),mass=wt[keep].sum(),**describe(x[ix],pc[ix],wt[keep])))
    r=pd.DataFrame(result)
    assert len(r)==224 and r.query("state!='all' and weight=='record'").n.sum()==161089
    OUT.mkdir(exist_ok=False,parents=True)
    r.to_csv(OUT/'profiles.csv',index=False)

if __name__=='__main__':
    sensitivity()
