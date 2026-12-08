"""Fixed-bin phenotype probability mass estimators for the exploratory Part I/II pilot.
Bins are fixed from the native reference; no outcome-adaptive cutpoints.
Aggregate-only downstream. TV is a plug-in distance; unbiased categorical MMD2
uses distinct record pairs and is unbiased only under independent sampling.
"""
import numpy as np

def cuts(x, q, weights=None):
    x=np.asarray(x,float)
    assert x.ndim==2 and len(x)>0 and np.isfinite(x).all()
    if weights is None:
        return np.quantile(x,q,axis=0)
    w=np.asarray(weights,float)
    assert w.shape==(len(x),) and (w>0).all()
    out=[]
    for j in range(x.shape[1]):
        order=np.argsort(x[:,j],kind="stable")
        v=x[order,j]; ww=w[order]
        p=(np.cumsum(ww)-ww/2)/ww.sum()
        out.append(np.interp(q,p,v))
    return np.stack(out,axis=1)

def codes(x,c):
    x=np.asarray(x,float); c=np.asarray(c,float)
    assert x.ndim==2 and c.ndim==2 and x.shape[1]==c.shape[1]
    assert np.isfinite(x).all() and np.isfinite(c).all()
    assert np.all(np.diff(c,axis=0)>=0)
    marginal=np.column_stack([np.searchsorted(c[:,j],x[:,j],side="right") for j in range(x.shape[1])])
    k=len(c)+1
    joint=marginal@(k**np.arange(x.shape[1]-1,-1,-1))
    return joint,marginal,k

def counts(x,c,w=None):
    j,m,k=codes(x,c)
    return [np.bincount(j,weights=w,minlength=k**m.shape[1]).astype(float)]+[
        np.bincount(m[:,i],weights=w,minlength=k).astype(float) for i in range(m.shape[1])]

def normalize(c):
    c=np.asarray(c,float)
    s=c.sum(axis=-1,keepdims=True)
    return np.divide(c,s,out=np.full_like(c,np.nan),where=s>0)

def overlap(a,b):
    return np.minimum(normalize(a),normalize(b)).sum(axis=-1)

def tv(a,b):
    return 1-overlap(a,b)

def distinct_l2(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    n,m=a.sum(-1),b.sum(-1)
    if np.any(n<2) or np.any(m<2):raise ValueError("two records per region required")
    p,q=normalize(a),normalize(b)
    return ((a*(a-1)).sum(-1)/(n*(n-1))+
            (b*(b-1)).sum(-1)/(m*(m-1))-2*(p*q).sum(-1))

def by_block(code,blocks,w,k,ids):
    code=np.asarray(code,int); blocks=np.asarray(blocks); w=np.asarray(w,float)
    assert len(code)==len(blocks)==len(w)
    assert np.all((code>=0)&(code<k)) and np.all(w>=0)
    ix=np.searchsorted(ids,blocks)
    assert np.all(ids[ix]==blocks)
    return np.bincount(ix*k+code,weights=w,minlength=len(ids)*k).reshape(len(ids),k)

def interval(v,minimum=.9):
    v=np.asarray(v,float); good=v[np.isfinite(v)]
    if len(good)<minimum*len(v):return (float("nan"),float("nan"),len(good))
    return (*np.quantile(good,[.025,.975]),len(good))

def self_test():
    x=np.array([[0.,1.,2.],[1.,2.,3.],[2.,3.,4.],[3.,4.,5.]])
    c=cuts(x,[.2,.8],np.ones(4))
    a=counts(x,c)
    assert len(a[0])==27 and all(z.sum()==4 for z in a)
    assert np.isclose(overlap(a[0],a[0]),1)
    assert np.isclose(tv([4,0],[0,4]),1)
    assert np.isclose(distinct_l2([4,0],[0,4]),2)
    assert np.isclose(distinct_l2([2,2],[2,2]),-1/3)
    assert np.isclose(distinct_l2([4,0],[4,0]),0)
    j,_,k=codes(x,c);b=by_block(j,np.array([0,0,1,1]),np.ones(4),k**3,np.array([0,1]))
    np.testing.assert_allclose(b.sum(0),a[0])
    print("probability mass, finite-sample distance, and block aggregation checks passed")
if __name__=="__main__":self_test()
