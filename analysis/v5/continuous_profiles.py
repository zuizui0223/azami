"""Record-level environmental profiles. No geographic bins or thinning."""
import numpy as np
import pandas as pd
from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R,U
OUT=A.ROOT/'continuous_profiles'
AXES=['tmean','tseason','rain','pseason','solar']

from scipy.spatial.distance import cdist
H=.5
def inner(a,b):
    x,u=a
    y,v=b
    out=np.zeros(u.shape[1])
    for k in range(0,len(x),256):
        d=cdist(x[k:k+256],y,'sqeuclidean')
        d*=-1/(4*H*H)
        np.exp(d,out=d)
        out+=np.sum((d@v)*u[k:k+256],axis=0)
    return out

def profiles(t,z,user,mode,nodes):
    w=G.weight(user,mode)
    k=np.exp(-.5/H**2*cdist(t,nodes,'sqeuclidean'))*w[:,None]
    p=k.sum(0)
    k=np.column_stack((w,k/p))
    ess=1/(k*k).sum(0)
    ids=np.unique(user,return_inverse=True)[1].ravel()
    workers=np.zeros((int(ids.max())+1,k.shape[1]))
    np.add.at(workers,ids,k)
    oe=1/(workers*workers).sum(0)
    X,ix=np.unique(z,axis=0,return_inverse=True)
    W=np.zeros((len(X),k.shape[1]))
    np.add.at(W,ix.ravel(),k)
    np.testing.assert_allclose(W.sum(0),1,atol=1e-10)
    np.testing.assert_allclose(W.T@X,k.T@z,atol=1e-10)
    return (X,W),p,ess,oe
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

        T=(Y-Y[n].mean(0))/Y[n].std(0)
        for mode in U.MODES:
            rng=np.random.default_rng(713401)
            wt=G.weight(w.loc[n,'user_id'].to_numpy(),mode)
            nodes=T[rng.choice(n,128,p=wt)]+H*rng.normal(size=(128,3))
            B=[profiles(T[j],z[j],w.loc[j,'user_id'].to_numpy(),mode,nodes) for j in ids]
            a,b=B[0][0],B[1][0]
            aa,ab,bb=inner(a,a),inner(a,b),inner(b,b)
            affinity=ab/np.sqrt(aa*bb)
            assert (affinity>=0).all() and (affinity<=1+1e-8).all()
            mass=np.minimum(1,B[1][1]/B[0][1])
            re=np.minimum(B[0][2],B[1][2])
            oe=np.minimum(B[0][3],B[1][3])
            for k in range(129):
                result.append(dict(species=sp,weight=mode,node=k,rep=(k-1)//64,
                    mass=mass[k-1] if k else 1,record_ess=re[k],observer_ess=oe[k],
                    affinity=affinity[k],native_L2_sq=aa[k],introduced_L2_sq=bb[k],cross=ab[k],
                    **{name:nodes[k-1,j] if k else np.nan for j,name in enumerate(['chroma','angle','outline'])}))
    OUT.mkdir(exist_ok=False,parents=True)
    pd.DataFrame(result).to_csv(OUT/'conditional.csv',index=False)
if __name__=='__main__':
    sensitivity()

