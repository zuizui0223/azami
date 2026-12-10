"""Continuous trait-conditioned geographic climate breadth.

Numerical KDE quadrature; no hard trait classes and no observer dependence.
Input arrays are supplied by an authorized source workflow; this module never
downloads, restores, or exports private observation data.
"""
import argparse
import json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter

H=.5
STEP=.25
PAD=int(np.ceil(4*H/STEP))+1
MAX_CELLS=3_000_000
TOL=1e-8
COMP=("climate_kernel","within_TDWG3_record_means","between_TDWG3_within_TDWG1","between_TDWG1","total")
PROJECTIONS={"chroma":(0,),"angle":(1,),"outline":(2,),"joint":(0,1,2)}

def extent(y):
    y=np.asarray(y,float)
    assert y.ndim==2 and 1<=y.shape[1]<=3 and len(y)>0 and np.isfinite(y).all()
    b=np.floor(y/STEP).astype(np.int64)
    lo=b.min(0)-PAD
    hi=b.max(0)+PAD+2
    if np.prod(hi-lo,dtype=np.int64)>MAX_CELLS:
        raise ValueError("trait_lattice_memory_gate")
    return lo,hi

def smooth(y,values,ext):
    """Mass-conserving linear deposition and product Gaussian smoothing."""
    lo,hi=ext
    shape=tuple(hi-lo)
    if np.prod(shape,dtype=np.int64)>MAX_CELLS:raise ValueError("trait_lattice_memory_gate")
    z=np.asarray(y,float)/STEP
    b=np.floor(z).astype(np.int64)
    f=z-b
    v=np.asarray(values,float)
    if v.ndim==1:v=v[:,None]
    assert len(v)==len(y) and np.isfinite(v).all()
    a=np.zeros((v.shape[1],int(np.prod(shape,dtype=np.int64))))
    for off in product((0,1),repeat=y.shape[1]):
        o=np.asarray(off)
        k=np.ravel_multi_index((b+o-lo).T,shape)
        w=np.prod(np.where(o,f,1-f),axis=1)
        for j in range(v.shape[1]):
            a[j]+=np.bincount(k,weights=w*v[:,j],minlength=a.shape[1])
    a=a.reshape((v.shape[1],)+shape)
    gaussian_filter(a,sigma=(0,)+(H/STEP,)*len(shape),mode="constant",truncate=4.,output=a)
    np.testing.assert_allclose(a.reshape(len(a),-1).sum(1),v.sum(0),rtol=TOL,atol=TOL)
    return a

def energy(p,a):
    """Mass times squared conditional mean; no invented empty-cell mean."""
    assert np.min(p)>=0
    u=np.divide(a,p[None,...],out=np.zeros_like(a),where=p[None,...]>0)
    return np.sum(a*u,axis=0)

def grouped_energy(y,v,labels,ext,expected_mass):
    """Crop each group to its exact padded support, then add to common grid."""
    lo,hi=ext
    shape=tuple(hi-lo)
    result=np.zeros(shape)
    check_mass=np.zeros(shape)
    for label in np.unique(labels):
        take=labels==label
        sub=y[take]
        if not np.any(v[take,0]>0):continue
        a,b=extent(sub)
        assert np.all(a>=lo) and np.all(b<=hi)
        sl=tuple(slice(int(x),int(z)) for x,z in zip(a-lo,b-lo))
        fields=smooth(sub,v[take],(a,b))
        check_mass[sl]+=fields[0]
        result[sl]+=energy(fields[0],fields[1:])
    np.testing.assert_allclose(check_mass,expected_mass,atol=TOL,rtol=TOL)
    return result

def raw_moments(e):
    e=np.asarray(e,float)
    assert e.ndim==2 and len(e)>0 and np.isfinite(e).all()
    m=np.full(len(e),1/len(e))
    return m,m[:,None]*e,m[:,None]*e*e

def continuous_arm(y,m,a,b,r1,r3,ext=None):
    """All supplied mass retained, climate kernel moments may be reweighted.

    m is normalized record mass, a,b are mass-weighted per-record climate
    first/diagonal second moments. Both arms must use the same climate scale.
    """
    y,m,a,b=map(lambda z:np.asarray(z,float),(y,m,a,b))
    r1,r3=np.asarray(r1),np.asarray(r3)
    assert len(y)==len(m)==len(a)==len(b)==len(r1)==len(r3)>0
    assert a.shape==b.shape and a.ndim==2 and a.shape[1]>0
    assert np.isfinite(y).all() and np.isfinite(m).all() and np.isfinite(a).all() and np.isfinite(b).all()
    assert (m>=0).all()
    np.testing.assert_allclose(m.sum(),1.,atol=TOL,rtol=0)
    for g in np.unique(r3):assert len(np.unique(r1[r3==g]))==1
    if ext is None:ext=extent(y)
    # Centering does not alter variance; removes large offset cancellation.
    mu=a.sum(0)/m.sum()
    b=b-2*a*mu+m[:,None]*mu**2
    a=a-m[:,None]*mu
    assert np.abs(a[m==0]).sum()<=TOL and np.abs(b[m==0]).sum()<=TOL
    k=b.sum(1)-np.divide(a*a,m[:,None],out=np.zeros_like(a),where=m[:,None]>0).sum(1)
    assert np.maximum(-k,0).sum()<=TOL
    v=np.column_stack((m,a,b.sum(1),k))
    z=smooth(y,v,ext)
    p=z[0];f=z[1:-2];s=z[-2];kernel=z[-1]
    e0=energy(p,f)
    e3=grouped_energy(y,v[:,:1+a.shape[1]],r3,ext,p)
    e1=grouped_energy(y,v[:,:1+a.shape[1]],r1,ext,p)
    numer=np.stack((kernel,s-e3-kernel,e3-e1,e1-e0,s-e0))
    for c in numer:
        assert np.maximum(-c,0).sum()<TOL*max(1.,float(s.sum()))
    np.testing.assert_allclose(numer[:-1].sum(0),numer[-1],atol=TOL,rtol=TOL)
    # Integrated conditional breadth plus between-continuous-neighborhood
    # centroid variance equals the unconditional climate trace.
    np.testing.assert_allclose(numer[-1].sum()+e0.sum(),b.sum(),atol=TOL,rtol=TOL)
    cond=np.divide(numer,p[None,...],out=np.full_like(numer,np.nan),where=p[None,...]>0)
    return dict(ext=ext,p=p,density=p/STEP**y.shape[1],numer=numer,conditional=cond,
                total_climate_trace=float(b.sum()),between_trait=float(e0.sum()))

def compare(y0,m0,a0,b0,r10,r30,y1,m1,a1,b1,r11,r31):
    ext=extent(np.vstack((y0,y1)))
    n=continuous_arm(y0,m0,a0,b0,r10,r30,ext)
    i=continuous_arm(y1,m1,a1,b1,r11,r31,ext)
    p,q=n["p"],i["p"]
    c=np.minimum(p,q);alpha=float(c.sum())
    d=i["conditional"]-n["conditional"]
    ok=c>0
    if alpha<=0:
        return n,i,dict(status="NO_COMMON_TRAIT_MASS",common_mass=alpha)
    assert np.isfinite(d[:,ok]).all()
    w=c[ok]/alpha
    delta=d[:,ok]@w
    np.testing.assert_allclose(delta[:-1].sum(),delta[-1],atol=TOL,rtol=TOL)
    diff=(q-p)[ok];bd=d[-1,ok]
    cross={}
    for name,mask in (("gain",diff>TOL*c[ok]),("loss",diff<-TOL*c[ok]),("same",abs(diff)<=TOL*c[ok])):
        for name2,k in (("broader",bd>TOL),("narrower",bd<-TOL),("same",abs(bd)<=TOL)):
            ix=mask&k
            cross[name+"_"+name2]=float(w[ix].sum())
    np.testing.assert_allclose(sum(cross.values()),1.,atol=TOL)
    r=dict(status="COMPLETE",common_mass=alpha,trait_TV=float(.5*abs(p-q).sum()),
      reference_within_trait=float(n["numer"][-1].sum()),target_within_trait=float(i["numer"][-1].sum()),
      reference_between_trait=n["between_trait"],target_between_trait=i["between_trait"],
      common_weighted_delta=dict(zip(COMP,delta.tolist())),common_density_breadth_mass=cross)
    np.testing.assert_allclose(1-alpha,r["trait_TV"],atol=TOL)
    return n,i,r

def direct_check(y,m,a,b,r1,r3,arm):
    # Exhaustive per-record smoothing matrix, independent direct moments;
    # small synthetic data only, deliberately inefficient.
    n=len(y);ext=arm["ext"]
    K=np.stack([smooth(y[j:j+1],np.ones(1),ext)[0].ravel() for j in range(n)])
    P=m@K
    out=np.zeros((len(COMP),len(P)))
    for j in np.flatnonzero(P>0):
        w=K[:,j]/P[j]
        z=m*w
        mu=np.divide(a,m[:,None],out=np.zeros_like(a),where=m[:,None]>0)
        sig=b.sum(1)-np.sum(a*mu,axis=1)
        v0=float(w@sig)
        mm=z@mu
        v1=v2=v3=0.
        for c in np.unique(r1):
            hit=r1==c;mass=z[hit].sum()
            if mass<=0:continue
            mc=z[hit]@mu[hit]/mass
            v3+=mass*np.sum((mc-mm)**2)
            for g in np.unique(r3[hit]):
                take=hit&(r3==g);mg=z[take].sum()
                if mg<=0:continue
                cg=z[take]@mu[take]/mg
                v2+=mg*np.sum((cg-mc)**2)
                v1+=z[take]@np.sum((mu[take]-cg)**2,axis=1)
        out[:,j]=np.array([v0,v1,v2,v3,v0+v1+v2+v3])*P[j]
    np.testing.assert_allclose(P.reshape(arm["p"].shape),arm["p"],atol=TOL,rtol=TOL)
    np.testing.assert_allclose(out.reshape(arm["numer"].shape),arm["numer"],atol=TOL,rtol=TOL)

def selftest():
    # Exact nested geography-only variance: within region zero, within
    # continent between regions 1, between continents 4, total 5.
    y=np.zeros((4,1));e=np.column_stack((np.arange(4)*2.,np.zeros((4,2))))
    m,a,b=raw_moments(e);r1=np.array([0,0,1,1]);r3=np.arange(4)
    z=continuous_arm(y,m,a,b,r1,r3)
    np.testing.assert_allclose(z["numer"].reshape(5,-1).sum(1),[0,0,1,4,5],atol=TOL)
    rng=np.random.default_rng(20261210)
    # Continuous phenotype, different region distributions and a known
    # per-record climate kernel covariance (not observed geographic variance).
    y=rng.normal(0,.45,(18,3));r3=np.arange(18)%6;r1=r3//2
    e=rng.normal(size=(18,3))+r1[:,None]
    m,a,b=raw_moments(e);b+=m[:,None]*np.array([.05,.1,.2])
    for sub in ((0,),(1,),(2,),(0,1,2)):
        t=y[:,sub]
        z=continuous_arm(t,m,a,b,r1,r3)
        direct_check(t,m,a,b,r1,r3,z)
        np.testing.assert_allclose(z["numer"][0].sum(),.35,atol=TOL)
        _,_,r=compare(t,m,a,b,r1,r3,t,m,a,b,r1,r3)
        np.testing.assert_allclose(list(r["common_weighted_delta"].values()),0,atol=TOL)
        j=rng.permutation(len(y))
        zz=continuous_arm(t[j],m[j],a[j],b[j],r1[j],r3[j],z["ext"])
        np.testing.assert_allclose(zz["numer"],z["numer"],rtol=TOL,atol=TOL)
    # Same shape distribution, broader climatic distributions only through
    # geographical means; recover the signed component change exactly.
    t=np.zeros((4,3));m,a,b=raw_moments(np.column_stack((np.arange(4)*2.,np.zeros((4,2)))))
    m1,a1,b1=raw_moments(np.column_stack((np.arange(4)*4.,np.zeros((4,2)))))
    r1=np.array([0,0,1,1]);r3=np.arange(4)
    _,_,r=compare(t,m,a,b,r1,r3,t,m1,a1,b1,r1,r3)
    np.testing.assert_allclose(list(r["common_weighted_delta"].values()),[0,0,3,12,15],atol=TOL)
    # Continuous frequency and climate breadth vary in two different arms.
    n=180;t=rng.normal(size=(n,1));u=t+.4
    r3=np.arange(n)%12;r1=r3//3
    m,a,b=raw_moments(rng.normal(size=(n,3)))
    m1,a1,b1=raw_moments(rng.normal(size=(n,3))*1.4)
    _,_,r=compare(t,m,a,b,r1,r3,u,m1,a1,b1,r1,r3)
    assert 0<r["common_mass"]<1
    print("PASS exact kernel summation, continuous single/joint traits, nested geographic variance, kernel separation, row-order invariance, common mass and signed density-breadth identities",flush=True)
    return dict(status="SYNTHETIC_VALIDATION_COMPLETE",h=H,step=STEP,projections=list(PROJECTIONS),
                geographic_only_known_change=[0,0,3,12,15],empirical_continuous_geography=False,
                synthetic_only=True,private_input_access=False)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--receipt",type=Path)
    args=p.parse_args()
    if not args.self_test:raise SystemExit("Only source-free self-test is exposed; authorized source workflow supplies arrays in memory.")
    r=selftest()
    if args.receipt:
        args.receipt.parent.mkdir(parents=True,exist_ok=True)
        args.receipt.write_text(json.dumps(r,indent=2)+"\n")
    print("CONTINUOUS_GEO_RECEIPT",json.dumps(r),flush=True)
