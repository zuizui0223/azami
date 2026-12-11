"""Rank-first weighted empirical checkerboard projection and fixed rank smoothing.
Source-independent; rank cells are numerical quadrature, not biological types.
"""
from itertools import product
import numpy as np
from scipy.ndimage import gaussian_filter

K=32
H=.10
TOL=1e-9
DEPTH=512
REPS=4
PAIR_AXES=(2,1,0)
METRICS=('joint','chroma_angle','chroma_outline','angle_outline')

def tv(a,b):return float(.5*np.abs(a-b).sum())
def check(a,b,tol=TOL):np.testing.assert_allclose(a,b,atol=tol,rtol=0)

def rank_bins(p,k=K):
    """Atom-to-rank-cell mass fractions; preserve ties and quantify roundoff."""
    p=np.asarray(p,dtype=np.longdouble)
    assert p.ndim==1 and np.isfinite(p).all() and (p>=0).all() and abs(p.sum()-1)<TOL
    p=p/p.sum();r=np.cumsum(p,dtype=np.longdouble);l=np.r_[np.longdouble(0),r[:-1]]
    edges=np.arange(k+1,dtype=np.longdouble)/k
    overlap=np.maximum(0,np.minimum(r[:,None],edges[1:])-np.maximum(l[:,None],edges[:-1]))
    den=overlap.sum(1);ok=den>0
    a=np.divide(overlap,den[:,None],out=np.zeros_like(overlap),where=ok[:,None]).astype(float)
    # An atom too small to advance the cumulative sum has a limiting rank cell.
    lost=(~ok)&(p>0);a[np.flatnonzero(lost),np.clip(np.floor(l[lost]*k).astype(int),0,k-1)]=1.
    width_error=float(abs(den-p).sum());zero_mass=float(p[lost].sum())
    err=max(width_error,float(abs(p.astype(float)@a-1/k).sum()),float(abs(a[p>0].sum(1)-1).max()))
    assert err<TOL and zero_mass<TOL,(err,zero_mass)
    return a,err,zero_mass

def normalize_density(a):
    neg=float(-np.minimum(a,0.).sum());err=max(neg,abs(float(a.sum())-1.))
    assert np.isfinite(a).all() and err<TOL,(err,'density mass')
    a=np.maximum(a,0.);a/=a.sum()
    k=a.shape[0]
    assert a.shape==(k,k,k)
    err=max(err,*[float(abs(a.sum(axis=tuple(i for i in range(3) if i!=j))-1/k).sum()) for j in range(3)])
    assert err<TOL,(err,'uniform margins')
    return a,err

def diff_support(a):
    # Rank-interval allocation has at most four changes along a regular grid.
    d=np.diff(np.pad(a,((0,0),(1,1))),axis=1)
    i,j=np.nonzero(d);n=np.bincount(i,minlength=len(a));assert n.max()<=4
    offsets=np.arange(len(i))-np.repeat(np.cumsum(n)-n,n)
    idx=np.zeros((len(a),4),np.int64);coef=np.zeros((len(a),4))
    idx[i,offsets]=j;coef[i,offsets]=d[i,j]
    return idx,coef

def empirical_rank(t,w,k=K):
    t=np.asarray(t,float);w=np.asarray(w,float)
    assert t.ndim==2 and t.shape==(len(w),3) and np.isfinite(t).all()
    assert np.isfinite(w).all() and (w>=0).all() and abs(w.sum()-1)<TOL
    good=w>0;t=t[good];w=w[good];w=w/w.sum()
    idx=[];coef=[];err=0.;zero=0.
    for j in range(3):
        _,a=np.unique(t[:,j],return_inverse=True)
        p=np.bincount(a,weights=w);b,e,z=rank_bins(p,k)
        i,c=diff_support(b);idx.append(i[a]);coef.append(c[a]);err=max(err,e);zero=max(zero,z)
    # Difference-array rectangle deposition costs <=64 weighted bincounts,
    # even for an interval spanning many rank cells. Cumulative sum recovers
    # exactly the projected empirical checkerboard mass.
    dim=k+1;d=np.zeros(dim**3)
    for i,j,l in product(range(4),repeat=3):
        c=w*coef[0][:,i]*coef[1][:,j]*coef[2][:,l]
        if not np.any(c):continue
        ix=(idx[0][:,i]*dim+idx[1][:,j])*dim+idx[2][:,l]
        d+=np.bincount(ix,weights=c,minlength=d.size)
    a=d.reshape((dim,)*3).cumsum(0).cumsum(1).cumsum(2)[:k,:k,:k]
    a,e=normalize_density(a)
    return a,max(err,e),zero

def histogram_rank(h,k=K):
    h=np.asarray(h,float);assert h.ndim==3 and abs(h.sum()-1)<TOL and (h>=0).all()
    bins=[];err=0.;zero=0.
    for j in range(3):
        a,e,z=rank_bins(h.sum(axis=tuple(i for i in range(3) if i!=j)),k)
        bins.append(a);err=max(err,e);zero=max(zero,z)
    for j,a in enumerate(bins):h=np.moveaxis(np.tensordot(h,a,axes=(j,0)),-1,j)
    h,e=normalize_density(h)
    return h,max(e,err),zero

def smooth(h):
    k=h.shape[0]
    return normalize_density(gaussian_filter(h,H*k,mode='reflect',truncate=4.))

def compare(a,b):
    return np.array([tv(a,b),*[tv(a.sum(axis=ax),b.sum(axis=ax)) for ax in PAIR_AXES]])

def resample(t,z,w,v,seed,k=K):
    """Four fixed-depth empirical-resampling replicates, not biological CIs."""
    rng=np.random.default_rng(seed);a=np.full(DEPTH,1/DEPTH);out=[];err=zero=0.
    for _ in range(REPS):
        g=[]
        for x,p in ((t,w),(t,w),(z,v),(z,v)):
            hit=rng.choice(len(p),DEPTH,replace=True,p=p/p.sum())
            d,e,s=empirical_rank(x[hit],a,k);d,e2=smooth(d);g.append(d)
            err=max(err,e,e2);zero=max(zero,s)
        out.append(np.stack([compare(g[0],g[2]),compare(g[0],g[1]),compare(g[2],g[3])]))
    return np.stack(out),err,zero

def selftest():
    rng=np.random.default_rng(20261211);err=0.;cases=0
    for _ in range(40):
        t=rng.integers(-2,4,(36,3)).astype(float);w=rng.gamma(.5,1,len(t));w/=w.sum()
        a,e,z=empirical_rank(t,w,8)
        matrices=[]
        for j in range(3):
            _,ix=np.unique(t[:,j],return_inverse=True);mat,*_=rank_bins(np.bincount(ix,weights=w),8);matrices.append(mat[ix])
        b=np.einsum('n,ni,nj,nk->ijk',w,*matrices,optimize=True)
        check(a,b);err=max(err,float(abs(a-b).sum()),e)
        transformed=np.column_stack((np.exp(t[:,0]),t[:,1]*.1+10,t[:,2]**3))
        c,*_=empirical_rank(transformed,w,8);check(a,c);err=max(err,float(abs(a-c).sum()));cases+=1
    # Factorized law with nonuniform/unequal atom counts.
    h=np.einsum('i,j,k->ijk',[.7,.3],[.2,.1,.7],[.5,.5])
    a,e,z=histogram_rank(h,8);check(a,np.full((8,8,8),1/8**3));err=max(err,e)
    t=np.indices(h.shape).reshape(3,-1).T;b,*_=empirical_rank(t,h.ravel(),8);check(a,b)
    # Two parity laws, identical pair marginals but opposite joint arrangement.
    t=np.indices((2,2,2)).reshape(3,-1).T;w=(t.sum(1)%2==0).astype(float)/4;v=.25-w
    a,*_=empirical_rank(t,w,16);b,*_=empirical_rank(t,v,16)
    check(compare(a,b),[1.,0.,0.,0.]);aa,e=smooth(a);bb,f=smooth(b)
    parity=compare(aa,bb);assert parity[0]>0;check(parity[1:],0.);err=max(err,e,f)
    # Nearly zero weights and all ties; projected marginals remain uniform.
    t=np.ones((3,3));a,e,z=empirical_rank(t,np.array([1e-200,.3,.7]),8);check(a,1/8**3);err=max(err,e)
    # Fixed-depth calibration is reproducible, identity not asserted for finite samples.
    t=rng.normal(size=(200,3));z=rng.normal(size=(250,3));w=np.ones(len(t))/len(t);v=np.ones(len(z))/len(z)
    a,e,f=resample(t,z,w,v,19,8);b,g,h=resample(t,z,w,v,19,8);assert np.array_equal(a,b);err=max(err,e,g)
    return {'direct_projection_and_monotone_cases':cases,'max_numeric_error':err,
            'parity_rank_TV_after_smoothing':float(parity[0]),'same_seed_resampling_exact':True,'rank_cells':K,'rank_bandwidth':H,'depth':DEPTH,'replicates':REPS}

if __name__=='__main__':
    import json
    print(json.dumps(selftest(),indent=2))
