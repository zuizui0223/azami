"""Climate-weighted ordinal signature, disjoint role groups, signed cross distance.
No estimated rank density. Exact conditional sums within a fixed partition.
"""
import numpy as np

N_SPLITS=4
N_ROLES=8
FEATURES=('chroma_angle','chroma_outline','angle_outline','three_trait')
TOL=1e-9

def role_labels(n,seed):
    rng=np.random.default_rng(seed)
    perm=rng.permutation(n)
    labels=np.empty(n,int);labels[perm]=np.arange(n)%N_ROLES
    return labels

def signature(t,k,labels):
    """t n x 3; k n x climate cells, nonnegative (not normalized).
    Two disjoint 4-role halves. Cyclic average of four anchor choices.
    Each comparator is a different group from anchor and other comparators.
    """
    t=np.asarray(t,float);k=np.asarray(k,float);labels=np.asarray(labels,int)
    assert t.shape==(len(k),3) and k.ndim==2 and labels.shape==(len(t),)
    assert np.isfinite(t).all() and np.isfinite(k).all() and (k>=0).all()
    assert ((labels>=0)&(labels<N_ROLES)).all()
    c=k.shape[1]
    totals=np.stack([k[labels==g].sum(0) for g in range(N_ROLES)])
    sq=np.stack([(k[labels==g]**2).sum(0) for g in range(N_ROLES)])
    ess=np.divide(totals**2,sq,out=np.zeros_like(totals),where=sq>0)
    valid=np.all(totals>0,axis=0)
    result=np.zeros((2,c,4))
    if not valid.any():return result,valid,ess.min(0)
    kv=k[:,valid];mass=totals[:,valid];ids=[np.flatnonzero(labels==g) for g in range(N_ROLES)]
    r=np.zeros((2,int(valid.sum()),4))
    for half in range(2):
        for shift in range(4):
            anchor=4*half+shift;aa=ids[anchor];ww=kv[aa]/mass[anchor]
            s=[]
            for j in range(3):
                group=4*half+(shift+j+1)%4;bb=ids[group]
                ix=bb[np.argsort(t[bb,j],kind='stable')];val=t[ix,j]
                cs=np.vstack((np.zeros((1,kv.shape[1])),np.cumsum(kv[ix],axis=0)))
                lo=np.searchsorted(val,t[aa,j],side='left');hi=np.searchsorted(val,t[aa,j],side='right')
                # E sign(anchor - comparator), ties receive zero.
                z=(cs[lo]+cs[hi]-mass[group])/mass[group]
                assert abs(z).max()<=1+TOL
                s.append(np.clip(z,-1.,1.))
            h=[s[0]*s[1],s[0]*s[2],s[1]*s[2],s[0]*s[1]*s[2]]
            r[half]+=np.stack([(ww*v).sum(0) for v in h],axis=1)/4
    result[:,valid]=r
    assert abs(result).max()<=1+TOL
    return result,valid,ess.min(0)

def distance(a,b):
    """Naive mean squared discrepancy vs signed cross product, per feature."""
    d=a-b;naive=(d[0]**2+d[1]**2)/2;cross=d[0]*d[1];gap=(d[0]-d[1])**2/2
    np.testing.assert_allclose(naive-cross,gap,atol=TOL,rtol=0)
    return naive,cross,gap

def direct_signature(t,k,labels):
    """Small brute-force independent comparator sign expectation."""
    out=np.zeros((2,k.shape[1],4))
    for h in range(2):
        for shift in range(4):
            a=np.flatnonzero(labels==4*h+shift);w=k[a]/k[a].sum(0)
            s=[]
            for j in range(3):
                b=np.flatnonzero(labels==4*h+(shift+j+1)%4)
                v=k[b]/k[b].sum(0)
                s.append(np.sign(t[a,j,None]-t[b,j])@v)
            for j,z in enumerate([s[0]*s[1],s[0]*s[2],s[1]*s[2],s[0]*s[1]*s[2]]):out[h,:,j]+=(w*z).sum(0)/4
    return out

def selftest():
    rng=np.random.default_rng(20261211);err=0.
    for i in range(50):
        t=rng.integers(-3,4,(32,3)).astype(float);k=rng.uniform(.01,1,(32,4));lab=role_labels(len(t),i)
        a,valid,ess=signature(t,k,lab);assert valid.all()
        b=direct_signature(t,k,lab)
        c,*_=signature(np.column_stack((np.exp(t[:,0]),t[:,1]*2+9,t[:,2]**3)),k,lab)
        err=max(err,float(abs(a-b).max()),float(abs(a-c).max()))
        assert err<TOL
        n,d,g=distance(a,b);assert (g>=0).all()
    t=rng.normal(size=(40,3));k=np.ones((40,2));lab=role_labels(40,11);k[lab==0,1]=0
    a,ok,ess=signature(t,k,lab);assert ok.tolist()==[True,False] and ess[1]==0
    # All eight groups have the same complete parity law. Independent comparator
    # groups give a pure third ordinal moment; pairs are zero.
    p=np.array([[a,b,c] for a in (-1,1) for b in (-1,1) for c in (-1,1) if a*b*c==1]);q=p.copy();q[:,0]*=-1
    a,_,_=signature(np.tile(p,(8,1)),np.ones((32,1)),np.repeat(np.arange(8),4))
    b,_,_=signature(np.tile(q,(8,1)),np.ones((32,1)),np.repeat(np.arange(8),4))
    np.testing.assert_allclose(a[:,:,0:3],0.,atol=TOL);np.testing.assert_allclose(b[:,:,0:3],0.,atol=TOL)
    np.testing.assert_allclose(a[:,:,3],.125,atol=TOL);np.testing.assert_allclose(b[:,:,3],-.125,atol=TOL)
    n,c,g=distance(a,b);np.testing.assert_allclose(c,[[0,0,0,.0625]],atol=TOL)
    return {'direct_and_monotone_cases':50,'maximum_error':err,'parity_third_feature_difference':.25,'parity_third_squared_difference':.0625}

if __name__=='__main__':
    import json
    print(json.dumps(selftest(),indent=2))
