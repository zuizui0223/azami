"""Exact probability-integral helpers copied from V19 R2 at 08d2dd37eb0ff76b4664ab51c9bcd55e5db35c9a;
Part II trait order follows the frozen S2 raw source.
"""
import numpy as np
from scipy.special import ndtr
from numpy.polynomial.legendre import leggauss
from analysis.v5 import v19_continuous_probability_part2 as P
TRAITS=P.NAMES
AXES=tuple(P.A.AXES)
PAIRS=((0,1),(0,2),(1,2))
TAILS=("low","middle","high")
EVENTS=tuple(t+"_"+k for t in TRAITS for k in TAILS)+tuple(
    TRAITS[i]+"_"+a+"__"+TRAITS[j]+"_"+b
    for i,j in PAIRS for a in ("low","high") for b in ("low","high"))
SIGNS=(1.,-1.)
COMPONENTS=("M1_mean","M3_mean","M3_scale","M3_correlation","M3_total")
SEED=20261209
BOOT=999
Z,W=leggauss(32)
Z64,W64=leggauss(64)

def phi(x):return np.exp(-.5*x*x)/np.sqrt(2*np.pi)

def bvn(a,b,r,rule=(Z,W)):
    """Plackett integral with r=sin(theta), smooth bounded quadrature.
    Vectorized in blocks of events; no stochastic integration."""
    assert np.all(np.abs(r)<1)
    z,w=rule;theta=np.arcsin(r)
    out=ndtr(a)*ndtr(b)
    for k,v in zip(z,w):
        t=theta*(k+1)/2
        s=np.sin(t);c=np.cos(t)
        # Stable equivalent of a^2 - 2*r*a*b + b^2.
        expo=-.5*(a*a+((b-s*a)/c)**2)
        out+=theta*v*np.exp(expo)/(4*np.pi)
    lo=np.maximum(0.,ndtr(a)+ndtr(b)-1.);hi=np.minimum(ndtr(a),ndtr(b))
    if np.any(out<lo-2e-6) or np.any(out>hi+2e-6):
        raise RuntimeError("BIVARIATE_QUADRATURE_BOUNDS")
    return np.clip(out,lo,hi)

def bvn_grad(a,b,r):
    s=np.sqrt(1-r*r)
    return (phi(a)*ndtr((b-r*a)/s),phi(b)*ndtr((a-r*b)/s),
            np.exp(-.5*(a*a+((b-r*a)/s)**2))/(2*np.pi*s))

def corr_from_cov(c):
    sd=np.sqrt(np.diagonal(c,axis1=-2,axis2=-1))
    rr=c/sd[...,None]/sd[...,None,:]
    return sd,rr

def signed_z(mu,sd,cut):
    return np.stack(((cut[0]-mu)/sd,(mu-cut[1])/sd),axis=-1)

def margins(p):
    return np.stack((p[:,:,0],1-p[:,:,0]-p[:,:,1],p[:,:,1]),axis=-1).reshape(len(p),9)

def event_probs(mu,c,cut,check=False):
    sd,r=corr_from_cov(c)
    z=signed_z(mu,sd,cut)
    p=ndtr(z)
    marg=margins(p)
    cols=[marg]
    max_error=0.
    for i,j in PAIRS:
        for a,sa in enumerate(SIGNS):
            for b,sb in enumerate(SIGNS):
                ri=sa*sb*r[:,i,j]
                v=bvn(z[:,i,a],z[:,j,b],ri)
                cols.append(v[:,None])
                if check:
                    vv=bvn(z[:,i,a],z[:,j,b],ri,(Z64,W64))
                    max_error=max(max_error,float(np.max(np.abs(v-vv))))
    if max_error>2e-6:raise RuntimeError("BIVARIATE_QUADRATURE_PRECISION "+str(max_error))
    return np.column_stack(cols),max_error

def event_observed(y,cut):
    p=np.stack((y<cut[0],y>=cut[1]),axis=-1).astype(float)
    cols=[margins(p)]
    for i,j in PAIRS:
        for a in range(2):
            for b in range(2):cols.append((p[:,i,a]*p[:,j,b])[:,None])
    return np.column_stack(cols)

