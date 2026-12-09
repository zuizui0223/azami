"""V19 stage 2: fixed continuous mean field, climate-dependent predictive
scales and conditional correlation. Not a full joint likelihood fit, not
local biological variation: cross-fitted predictive error includes geography,
photo error and mean misfit. No post-result tuning or new significance search.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize, check_grad
from scipy.stats import chi2, norm
from analysis.v5 import v19_continuous_wendland as S

B,F,J=S.B,S.F,S.J
RIDGE=.01
LIMIT=2.
RHO_LIMIT=.999
GRAD_LIMIT=1e-4
MODELS=("M1","M2","M3")
LEVELS=("within","among")
PAIRS=S.PAIRS
NAMES=B.TRAITS
EPS=1e-4

def scale_matrix(u, beta, base):
    t=np.tanh(u@beta/LIMIT)
    return base[None,:]*np.exp(LIMIT*t),1-t*t

def correlation(a):
    """Vine/partial correlation factor: a=(rho12,rho13,rho23|1)."""
    a,b,c=a.T
    sa=np.sqrt(1-a*a);sb=np.sqrt(1-b*b);sc=np.sqrt(1-c*c)
    l=np.zeros((len(a),3,3))
    l[:,0,0]=1.
    l[:,1,0]=a;l[:,1,1]=sa
    l[:,2,0]=b;l[:,2,1]=sb*c;l[:,2,2]=sb*sc
    return l@l.transpose(0,2,1)

def get_partial(r):
    a,b=r[0,1],r[0,2]
    c=(r[1,2]-a*b)/np.sqrt((1-a*a)*(1-b*b))
    p=np.array([a,b,c])
    if np.any(np.abs(p)>=RHO_LIMIT):raise ValueError("BASE_CORRELATION_BOUND")
    return p

def objective_scale(v,u,e,base,rinv):
    beta=v.reshape(u.shape[1],3)
    sd,der=scale_matrix(u,beta,base)
    z=e/sd
    rz=z@rinv
    value=np.mean(np.log(sd).sum(1)+.5*(z*rz).sum(1))+.5*RIDGE*(v@v)
    grad=(u.T@((1-z*rz)*der)/len(e)).ravel()+RIDGE*v
    return value,grad

def partial(u,beta,offset):
    t=np.tanh(u@beta+offset)
    return RHO_LIMIT*t,RHO_LIMIT*(1-t*t)

def objective_corr(v,u,z,offset):
    beta=v.reshape(u.shape[1],3)
    p,der=partial(u,beta,offset)
    a,b,c=p.T
    sa=np.sqrt(1-a*a);sb=np.sqrt(1-b*b);sc=np.sqrt(1-c*c)
    q0=z[:,0]
    q1=(z[:,1]-a*q0)/sa
    h=(z[:,2]-b*q0)/sb
    q2=(h-c*q1)/sc
    value=np.mean(np.log(sa)+np.log(sb)+np.log(sc)+.5*(q0*q0+q1*q1+q2*q2))+.5*RIDGE*(v@v)
    dq1=-q0/sa+q1*a/(1-a*a)
    dh=-q0/sb+h*b/(1-b*b)
    da=-a/(1-a*a)+(q1-q2*c/sc)*dq1
    db=-b/(1-b*b)+q2*dh/sc
    dc=-c/(1-c*c)+q2*(-q1/sc+q2*c/(1-c*c))
    grad=(u.T@(np.column_stack((da,db,dc))*der)/len(z)).ravel()+RIDGE*v
    return value,grad

def fit_objective(fun,args,ncol):
    v=np.zeros(ncol*3)
    init=fun(v,*args)[0]
    r=minimize(fun,v,args=args,jac=True,method="L-BFGS-B",
               options={"maxiter":400,"ftol":1e-12,"gtol":1e-7,"maxls":40})
    loss,grad=fun(r.x,*args)
    g=float(np.max(np.abs(grad)))
    if not np.isfinite(r.x).all() or not np.isfinite(loss) or not np.isfinite(g) or g>GRAD_LIMIT or loss>init+1e-9:
        raise RuntimeError(f"CALIBRATION_OPTIMIZER_FAILED gradient={g:.9g} status={r.status}")
    return r.x.reshape(ncol,3),dict(gradient_max=g,iterations=int(r.nit),objective=float(loss),
                                   initial=float(init),optimizer_success=bool(r.success))

def fit_cov(u,e):
    c=S.covariance(e);base=np.sqrt(np.diag(c))
    r=c/base[:,None]/base[None,:]
    b2,d2=fit_objective(objective_scale,(u,e,base,np.linalg.inv(r)),u.shape[1])
    sd,_=scale_matrix(u,b2,base)
    off=np.arctanh(get_partial(r)/RHO_LIMIT)
    b3,d3=fit_objective(objective_corr,(u,e/sd,off),u.shape[1])
    return c,base,r,b2,b3,off,d2,d3

def predict_cov(u,base,r,b2,b3,off):
    sd,_=scale_matrix(u,b2,base)
    rr=correlation(partial(u,b3,off)[0])
    return sd,rr,sd[:,:,None]*r[None,:,:]*sd[:,None,:],sd[:,:,None]*rr*sd[:,None,:]

def scores(y,mu,c):
    """Same scores and fixed energy draws as stage 1, varying covariance."""
    e=y-mu
    l=np.linalg.cholesky(c)
    z=np.linalg.solve(l,e[:,:,None])[:,:,0]
    sd=np.sqrt(np.diagonal(c,axis1=1,axis2=2))
    log=.5*(3*np.log(2*np.pi)+2*np.log(np.diagonal(l,axis1=1,axis2=2)).sum(1)+(z*z).sum(1))
    energy=np.empty(len(e))
    for i in range(0,len(e),512):
        ll=l[i:i+512];ee=e[i:i+512]
        a=np.einsum("kj,nij->nki",S.Z1,ll)
        b=np.einsum("kj,nij->nki",S.Z2,ll)
        energy[i:i+len(ee)]=np.linalg.norm(ee[:,None,:]-a,axis=2).mean(1)-.5*np.linalg.norm(a-b,axis=2).mean(1)
    vg=np.zeros(len(e))
    for j,k in PAIRS:
        v=S.expected_abs(mu[:,j]-mu[:,k],np.sqrt(c[:,j,j]+c[:,k,k]-2*c[:,j,k]))
        vg+=(np.abs(y[:,j]-y[:,k])-v)**2/3
    ind=.5*(3*np.log(2*np.pi)+2*np.log(sd).sum(1)+((e/sd)**2).sum(1))
    out=dict(logscore=log,energy=energy,variogram=vg,mse=np.mean(e**2,axis=1),
             joint90=((z*z).sum(1)<=chi2.ppf(.90,3)).astype(float),
             independent_minus_joint_logscore=ind-log)
    out.update({"marginal80_"+t:(np.abs(e[:,j]/sd[:,j])<=norm.ppf(.90)).astype(float) for j,t in enumerate(NAMES)})
    return out

def derivs(u,base,b2,b3,off):
    _,der=scale_matrix(u,b2,base)
    sd=der[:,None,:]*b2[None,1:,:] # d log sd / d standardized climate unit
    corr=np.empty((len(u),10,3))
    for j in range(10):
        shift=np.zeros_like(u[:1]);shift[0,j+1]=EPS
        rp=correlation(partial(u+shift,b3,off)[0])
        rm=correlation(partial(u-shift,b3,off)[0])
        corr[:,j]=np.column_stack([(rp[:,a,b]-rm[:,a,b])/(2*EPS) for a,b in PAIRS])
    return sd,corr

def summarize(v,w,blocks,cl):
    return J.interval(J.joint_draw(v,w,blocks,cl)[:,0])

def self_test():
    rng=np.random.default_rng(902)
    n=16000
    u=np.column_stack((np.ones(n),rng.uniform(-1,1,n)))
    true=np.column_stack((np.exp(.5*u[:,1]),np.ones(n),np.exp(-.3*u[:,1])))
    p=np.column_stack((.5*np.tanh(2*u[:,1]),np.full(n,.15),np.full(n,-.2)))
    c=correlation(p)
    e=np.einsum("nij,nj->ni",np.linalg.cholesky(c),rng.normal(size=(n,3)))*true
    # Independent finite-difference check of both analytic gradients.
    small=u[:200];ee=e[:200];base=np.ones(3);ri=np.eye(3);off=np.zeros(3)
    for fun,args in ((objective_scale,(small,ee,base,ri)),(objective_corr,(small,ee,off))):
        v=rng.normal(scale=.1,size=6)
        err=check_grad(lambda x:fun(x,*args)[0],lambda x:fun(x,*args)[1],v)
        assert err<2e-5,(fun.__name__,err)
    # Known changes in variance and correlation recovered in independent draws.
    c,base,r,b2,b3,off,d2,d3=fit_cov(u[:8000],e[:8000])
    sd,rr,c2,c3=predict_cov(u[8000:],base,r,b2,b3,off)
    assert np.all(np.linalg.eigvalsh(c3)>0)
    assert np.corrcoef(sd[:,0],u[8000:,1])[0,1]>.8
    assert np.corrcoef(rr[:,0,1],u[8000:,1])[0,1]>.8
    yy=e[8000:];mu=np.zeros_like(yy)
    s1=scores(yy,mu,np.broadcast_to(c,(len(yy),3,3)))
    s2=scores(yy,mu,c2);s3=scores(yy,mu,c3)
    assert s1["logscore"].mean()>s2["logscore"].mean()>s3["logscore"].mean()
    for k,v in S.scores(yy[:100],mu[:100],c).items():
        np.testing.assert_allclose(v,s1[k][:100],atol=1e-10)
    # Diagonals held exactly fixed in M3; correlations need not be.
    np.testing.assert_allclose(np.diagonal(c2,axis1=1,axis2=2),np.diagonal(c3,axis1=1,axis2=2))
    # Null: no climate information in variance/correlation, no systematic gain.
    en=rng.multivariate_normal(np.zeros(3),np.array([[1,.3,-.1],[.3,1,.2],[-.1,.2,1]]),n)
    cn,bs,rn,bn2,bn3,on,*_=fit_cov(u[:8000],en[:8000])
    _,_,cn2,cn3=predict_cov(u[8000:],bs,rn,bn2,bn3,on)
    z0=scores(en[8000:],np.zeros_like(en[8000:]),np.broadcast_to(cn,(8000,3,3)))["logscore"].mean()
    z3=scores(en[8000:],np.zeros_like(en[8000:]),cn3)["logscore"].mean()
    assert z0-z3<.01
    print("PASS gradient, positive-definiteness, fixed marginal variance, stage1 scoring identity, independent synthetic signal and null checks",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out","baseline"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    g,keys=pd.factorize(d.accepted_key,sort=True)
    sections=S.resolve(raw,list(keys),dict(zip(table.species,table.scheme+":"+table.section)))
    geo=d[["latitude","longitude"]].to_numpy(float)
    _,center,scale=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/scale[:5]
    yraw=d[list(B.PHENOTYPE)].to_numpy(float)
    _,X,info=J.hierarchy_design(geo,g,x,sections)
    u=np.column_stack((np.ones(len(d)),X[:,info["base"]:info["base"]+10].toarray()))
    fold=F.folds(geo);blocks=F.block(geo);cl=J.section_clusters(g,sections)
    val={m:{} for m in MODELS}
    sdder=np.empty((len(d),10,3));cder=np.empty_like(sdder)
    diagnostics=[];covdiag=[]
    for k in range(F.NFOLD):
        train=fold!=k;test=~train
        cy,sy=S.train_scale(yraw,g,train);y=(yraw-cy)/sy
        ee=[];uu=[]
        for j in range(F.NFOLD):
            if j==k:continue
            ca=fold==j;tr=train&~ca
            b,diag=S.fit(X[tr],y[tr])
            diagnostics.append(dict(outer_fold=k,role="inner_mean",calibration_fold=j,**diag))
            ee.append(y[ca]-X[ca]@b);uu.append(u[ca])
        # Identical baseline covariance and mean to M1 in stage 1.
        c,base,r,b2,b3,off,d2,d3=fit_cov(np.vstack(uu),np.vstack(ee))
        covdiag.extend([dict(fold=k,model="M2",**d2),dict(fold=k,model="M3",**d3)])
        b,diag=S.fit(X[train],y[train])
        diagnostics.append(dict(outer_fold=k,role="outer_mean",calibration_fold=-1,**diag))
        mu=X[test]@b
        sd,rr,c2,c3=predict_cov(u[test],base,r,b2,b3,off)
        np.testing.assert_allclose(np.diagonal(c2,axis1=1,axis2=2),np.diagonal(c3,axis1=1,axis2=2),rtol=1e-12)
        sdder[test],cder[test]=derivs(u[test],base,b2,b3,off)
        for m,cc in zip(MODELS,(np.broadcast_to(c,(test.sum(),3,3)),c2,c3)):
            sc=scores(y[test],mu,cc)
            for name,v in sc.items():
                if name not in val[m]:val[m][name]=np.empty(len(d))
                val[m][name][test]=v
        print("fold",k,"mean_gap",diag["gap"],"M2_gradient",d2["gradient_max"],"M3_gradient",d3["gradient_max"],flush=True)
    rows=[];slopes=[]
    for wm,w in J.weights(g).items():
        for m in MODELS:
            for metric,v in val[m].items():
                rows.append(dict(weight=wm,model=m,metric=metric,**summarize(v,w,blocks,cl)))
        for left,right in (("M1","M2"),("M2","M3"),("M1","M3")):
            for metric in ("logscore","energy","variogram","mse"):
                v=val[left][metric]-val[right][metric]
                rows.append(dict(weight=wm,model=left+"_minus_"+right,metric=metric,**summarize(v,w,blocks,cl)))
        for level,lev in enumerate(LEVELS):
            for j,axis in enumerate(B.AXES):
                k=level*5+j
                for h,t in enumerate(NAMES):
                    slopes.append(dict(weight=wm,component="log_predictive_sd",level=lev,axis=axis,trait=t,
                                       **summarize(sdder[:,k,h],w,blocks,cl)))
                for h,(a1,a2) in enumerate(PAIRS):
                    slopes.append(dict(weight=wm,component="predictive_correlation",level=lev,axis=axis,
                                       trait=NAMES[a1]+"__"+NAMES[a2],**summarize(cder[:,k,h],w,blocks,cl)))
    result=pd.DataFrame(rows)
    base=pd.read_csv(a.baseline/"heldout_scores.csv")
    old=base.loc[base.model=="M1",["weight","model","metric","estimate"]]
    comp=result.loc[result.model=="M1",["weight","model","metric","estimate"]].merge(old,on=["weight","model","metric"],suffixes=("_new","_old"),validate="one_to_one")
    assert len(comp)==len(old)==18
    comp["difference"]=comp.estimate_new-comp.estimate_old
    if comp.difference.abs().max()>2e-5:raise RuntimeError("STAGE1_REPLAY_FAILED")
    a.out.mkdir(parents=True,exist_ok=True)
    for name,df in (("heldout_scores",result),("predictive_distribution_derivatives",pd.DataFrame(slopes)),
                    ("mean_fit_certificates",pd.DataFrame(diagnostics)),("covariance_fit_diagnostics",pd.DataFrame(covdiag)),
                    ("baseline_replay",comp)):
        df.to_csv(a.out/(name+".csv"),index=False)
    print(result.to_string(index=False),flush=True)
    # Full predeclared signed atlas, with no significance selection.
    print(pd.DataFrame(slopes).query("weight == 'equal_group'").to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",records=len(d),taxa=len(keys),baseline_run=48236671417,
                 max_baseline_difference=float(comp.difference.abs().max()),mean_fits=len(diagnostics),
                 covariance_fits=len(covdiag),max_covariance_gradient=float(max(z["gradient_max"] for z in covdiag)),
                 stage="fixed stage1 M1 mean; M2 climate scales, fixed M1 correlation; M3 climate partial correlations, fixed M2 scales",
                 penalty=RIDGE,log_sd_multiplier_limit=LIMIT,partial_correlation_limit=RHO_LIMIT,
                 covariance="cross-fitted predictive error, not local biological covariance",
                 intervals="conditional on fitted models; no refit uncertainty; no multiplicity claim",
                 axes=list(B.AXES),traits=list(NAMES),aggregate_only=True,part2="NOT FIT")
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
