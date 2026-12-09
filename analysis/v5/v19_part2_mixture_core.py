"""Continuous counterpart of the original 27-category spatial softmax field.
A fixed training-only Gaussian density dictionary; conditional weights from
the original two-scale spherical Wendland/section/taxon design. Optimize the
continuous observed-data mixture likelihood, never hard component labels.
Nonconvex fit: stationarity diagnostics, NOT a global ridge gap certificate.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp,softmax,ndtr
from scipy.optimize import minimize,check_grad
from sklearn.mixture import GaussianMixture
from analysis.v5 import v19_part2_mixture_events as E

K=8
SEED=20261209
REG_COV=.01
CHECKPOINTS=(160,480,1200)
STATIONARITY=.02
MODELS=("mixture_constant","mixture_space","mixture_four","mixture_five")
PAIRS=E.PAIRS
EVENTS=E.EVENTS
TRAITS=E.TRAITS
METRICS=("logscore","mse","independent_minus_joint_logscore","all_marginal_brier","all_joint_pair_brier")
AXES=E.AXES
EXCESS=tuple("excess_"+e for e in EVENTS[9:])
NAMES=tuple("mean_"+t for t in TRAITS)+tuple("variance_"+t for t in TRAITS)+tuple(
    "covariance_"+TRAITS[i]+"__"+TRAITS[j] for i,j in PAIRS)+EVENTS+EXCESS

def dictionary(y,seed):
    # No climate labels, no test outcomes. Shared dictionary across all models.
    # K is fixed a priori as a modest pilot, not chosen by heldout success.
    g=GaussianMixture(n_components=K,covariance_type="full",reg_covar=REG_COV,
        n_init=2,max_iter=300,tol=1e-4,random_state=seed).fit(y)
    if not np.isfinite(g.lower_bound_) or not np.isfinite(g.covariances_).all():
        raise RuntimeError("DICTIONARY_NONFINITE")
    order=np.lexsort(g.means_.T[::-1])
    return (g.weights_[order],g.means_[order],g.covariances_[order],
        dict(converged=bool(g.converged_),iterations=int(g.n_iter_),
             lower_bound=float(g.lower_bound_),min_weight=float(g.weights_.min()),
             min_eigenvalue=float(np.linalg.eigvalsh(g.covariances_).min())))

def logdens(y,mu,c):
    out=np.empty((len(y),len(mu)));marg=np.empty((len(y),len(mu),3))
    for k,(m,v) in enumerate(zip(mu,c)):
        l=np.linalg.cholesky(v);e=y-m
        u=np.linalg.solve(l,e.T).T
        out[:,k]=-.5*(3*np.log(2*np.pi)+2*np.log(np.diag(l)).sum()+(u*u).sum(1))
        var=np.diag(v)
        marg[:,k,:]=-.5*(np.log(2*np.pi*var)+e**2/var)
    return out,marg

def fg(v,A,inv,ld,offset):
    t=v.reshape(A.shape[1],ld.shape[1])
    z=A@t+offset
    norm=logsumexp(z,axis=1)
    den=logsumexp(z+ld,axis=1)
    loss=float((norm-den).sum()+.5*np.sum((t*inv[:,None])**2))
    # Derivative is predicted mixture weight minus conditional component
    # responsibility given the continuous observed trait vector.
    p=np.exp(z-norm[:,None]);r=np.exp(z+ld-den[:,None])
    grad=A.T@(p-r)+t*inv[:,None]**2
    return loss,grad.ravel()

def fit(X,ld,offset):
    s=np.sqrt(1+.08*np.asarray(X.power(2).sum(0)).ravel())
    inv=1/s;A=X.multiply(inv).tocsr()
    n,p=A.shape
    v=np.zeros(p*ld.shape[1]);start=fg(v,A,inv,ld,offset)[0]
    last=0;initial=start;nit=0;trace=[]
    for cap in CHECKPOINTS:
        q=minimize(fg,v,args=(A,inv,ld,offset),jac=True,method="L-BFGS-B",
            options=dict(maxiter=cap-last,ftol=1e-11,gtol=1e-5,maxcor=8))
        v=q.x;nit+=q.nit;last=cap
        loss,grad=fg(v,A,inv,ld,offset)
        if not np.isfinite(loss) or not np.isfinite(grad).all() or loss>start+1e-7:
            raise RuntimeError("MIXTURE_GATE_NUMERICAL_FAILURE")
        gn=float(np.linalg.norm(grad.reshape(p,-1)*s[:,None])/np.sqrt(n))
        trace.append(dict(budget=cap,iterations=nit,loss_per_record=loss/n,
                          gradient_l2_per_sqrt_record=gn,optimizer_success=bool(q.success)))
        start=loss
        if gn<=STATIONARITY:break
    # The observed-data objective is nonconvex. This is a first-order
    # diagnostic only. Report all results, but withhold validation claims
    # for any comparison whose fit has not passed the stationary threshold.
    return v.reshape(p,-1)*inv[:,None],dict(stationary=bool(gn<=STATIONARITY),
         iterations=int(nit),loss_per_record=float(loss/n),initial_loss_per_record=float(initial/n),
         gradient_l2_per_sqrt_record=gn,trace=trace)

def predict(X,b,offset):return softmax(X@b+offset,axis=1)

def moments(p,mu,c):
    m=p@mu
    sec=np.einsum("nk,kij->nij",p,c+mu[:,:,None]*mu[:,None,:])
    cov=sec-m[:,:,None]*m[:,None,:]
    return m,cov

def comp_stats(mu,c,cut):
    ev,err=E.event_probs(mu,c,cut,True)
    raw2=c+mu[:,:,None]*mu[:,None,:]
    return ev,raw2,err

def stats(p,mu,c,ev):
    m,v=moments(p,mu,c);a=p@ev
    cross=np.column_stack([v[:,i,j] for i,j in PAIRS])
    ex=[];k=9
    for i,j in PAIRS:
        for l in (0,2):
            for h in (0,2):
                ex.append(a[:,k]-a[:,3*i+l]*a[:,3*j+h]);k+=1
    return np.column_stack((m,np.diagonal(v,axis1=1,axis2=2),cross,a,*ex))

def derivative(p,beta,mu,c,ev):
    """Exact change in soft mixture weights, holding component densities
    fixed. Includes full mean/variance/covariance and event probabilities."""
    dp=p*(beta-(p*beta).sum(1,keepdims=True))
    m=p@mu;dm=dp@mu
    second=np.einsum("nk,kij->nij",dp,c+mu[:,:,None]*mu[:,None,:])
    dc=second-dm[:,:,None]*m[:,None,:]-m[:,:,None]*dm[:,None,:]
    a=p@ev;da=dp@ev;ex=[];k=9
    for i,j in PAIRS:
        for l in (0,2):
            for h in (0,2):
                ex.append(da[:,k]-da[:,3*i+l]*a[:,3*j+h]-a[:,3*i+l]*da[:,3*j+h]);k+=1
    return np.column_stack((dm,np.diagonal(dc,axis1=1,axis2=2),
                           np.column_stack([dc[:,i,j] for i,j in PAIRS]),da,*ex))

def loss(p,ld,lm,y,obs,mu,c,ev):
    lp=np.log(np.maximum(p,1e-300))
    joint=logsumexp(lp+ld,axis=1)
    ind=logsumexp(lp[:,:,None]+lm,axis=1).sum(1)
    pm=p@ev
    b=(pm-obs)**2
    return np.column_stack((-joint,np.mean((y-p@mu)**2,axis=1),joint-ind,
                            b[:,:9].mean(1),b[:,9:].mean(1))),pm,b

def self_test():
    from scipy import sparse
    rng=np.random.default_rng(38)
    # Continuous synthetic mixture: known opposite logistic changes in weights.
    n=4000;x=rng.uniform(-2,2,n);X=sparse.csr_matrix(np.column_stack((np.ones(n),x)))
    m=np.array([[-1.,-.8,0.],[1.,.8,0.]])
    c=np.stack((np.eye(3)*.3,np.eye(3)*.3))
    p=softmax(np.column_stack((x,-x)),axis=1)
    lab=(rng.random(n)>=p[:,0]).astype(int)
    y=m[lab]+rng.normal(size=(n,3))*np.sqrt(.3)
    ld,lm=logdens(y,m,c);off=np.log(np.array([.5,.5]));inv=np.ones(2)
    v=rng.normal(scale=.1,size=4)
    assert check_grad(lambda v:fg(v,X[:200],inv,ld[:200],off)[0],lambda v:fg(v,X[:200],inv,ld[:200],off)[1],v)<3e-5
    b,di=fit(X[:2000],ld[:2000],off)
    q=predict(X[2000:],b,off);assert np.corrcoef(q[:,0],x[2000:])[0,1]>.9
    cut=np.array([[-.8,-.8,-.8],[.8,.8,.8]])
    ev,_,_=comp_stats(m,c,cut);obs=E.event_observed(y[2000:],cut)
    ll,_,_=loss(q,ld[2000:],lm[2000:],y[2000:],obs,m,c,ev)
    ll0,_,_=loss(np.full_like(q,.5),ld[2000:],lm[2000:],y[2000:],obs,m,c,ev)
    assert ll[:,0].mean()<ll0[:,0].mean()-.1
    beta=np.broadcast_to(b[1],q.shape)
    ds=derivative(q,beta,m,c,ev)
    eps=1e-5;eta=np.log(q)
    delta=(stats(softmax(eta+eps*beta,axis=1),m,c,ev)-stats(softmax(eta-eps*beta,axis=1),m,c,ev))/(2*eps)
    np.testing.assert_allclose(ds,delta,atol=2e-7)
    np.testing.assert_allclose(ds[:,9:18].reshape(len(q),3,3).sum(-1),0,atol=1e-12)
    _,v=moments(q,m,c);assert np.linalg.eigvalsh(v).min()>0
    # One-component case exactly reduces to a Gaussian density.
    ld1,lm1=logdens(y[:10],m[:1],c[:1])
    ev1,_,_=comp_stats(m[:1],c[:1],cut)
    l,_,_=loss(np.ones((10,1)),ld1,lm1,y[:10],E.event_observed(y[:10],cut),m[:1],c[:1],ev1)
    np.testing.assert_allclose(l[:,0],-ld1[:,0])
    print("PASS continuous mixture likelihood gradient, heldout signal, Gaussian reduction, exact probability derivatives and normalization",flush=True)

