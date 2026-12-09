"""One climate-blind marginal spatial-scale validation, no R1/R2 association fit."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm
from analysis.v5 import v143_continuous_field_gate as g

# Original successful phase-1 log 148076057880, displayed precision.
REF=np.array([[.9944980687,1.418884615,.921803685],
              [.8870852637,1.3439333,.955015017],
              [1.036493247,1.462925835,.9434479426]])
BASE=np.array([[.9939636546,1.418625658,.9191449709],
               [.8908299841,1.352471188,.9555388921],
               [1.038320963,1.464960441,.9431240229]])

def profile(T,r,tau,j):
    ss=0.;ld=0.;mu=[];info=[];df=0
    for t in T:
        G,d=g.gram(t,r,tau)
        a=G[0,0];b=G[0,j+1]
        mu.append(b/a);info.append(a)
        ss+=G[j+1,j+1]-b*b/a
        ld+=d+np.log(a);df+=len(t["y"])-1
    if df<=0 or not np.isfinite(ss) or ss<=0:raise ValueError("Invalid marginal REML support")
    v=ss/df
    return dict(obj=ld+df*np.log(v),variance=v,mu=np.array(mu),info=np.array(info),df=df)

def fit(T,j):
    n=sum(len(t["y"]) for t in T)
    def objective(theta):
        try:return profile(T,*np.exp(theta),j)["obj"]/n
        except (AssertionError,ValueError,FloatingPointError,np.linalg.LinAlgError):return 1e20
    fits=[minimize(objective,np.log(start),bounds=g.BOUNDS,method="L-BFGS-B",
                   options=dict(maxiter=60,ftol=1e-9,gtol=1e-6,eps=1e-4))
          for start in ((50.,1.),(500.,4.))]
    best=min(fits,key=lambda a:a.fun)
    r,tau=np.exp(best.x);a=profile(T,r,tau,j)
    a.update(range_km=float(r),tau=float(tau),both_converged=bool(all(f.success for f in fits)),
             objective_gap=float(abs(fits[0].fun-fits[1].fun)*n),
             at_boundary=bool(any(abs(x-l)<.002 or abs(x-u)<.002 for x,(l,u) in zip(best.x,g.BOUNDS))))
    return a

def scores(T,tests,f,j):
    rng=np.random.default_rng(g.SEED+4+j)
    rows=[]
    for i,(t,test) in enumerate(zip(T,tests,strict=True)):
        if test is None:continue
        q,y,idx=test
        U,H,D=g.latent_factor(t["p"],q,f["range_km"],f["tau"])
        p,c=g.posterior(U,H,D,t["y"][:,j:j+1],f["mu"][i:i+1],f["info"][i])
        banks=[]
        for _ in range(2):
            W=g.solve(U,np.sqrt(D)[:,None]*rng.normal(size=(len(q),g.DRAWS//2)))
            banks.append(np.mean(W*W,axis=1))
        v=(banks[0]+banks[1])/2+c*c/f["info"][i]+f["tau"]
        V=v[idx]*f["variance"]
        e=y[:,j]-p[idx,0]
        rows.append([np.mean(e*e),np.mean(.5*(np.log(2*np.pi*V)+e*e/V)),
                     np.mean(np.abs(e)<=norm.ppf(.95)*np.sqrt(V)),
                     np.mean(np.abs(banks[0]-banks[1]))/np.mean(v)])
    a=np.mean(rows,axis=0);a[0]=np.sqrt(a[0]);return a

def selftest():
    rng=np.random.default_rng(91);p=rng.normal(size=(15,3))*100
    y=rng.normal(size=(15,3));r=80.;tau=.4;T=[g.prep(p,y,40)]
    K=g.matern(g.distances(p,p),r)+tau*np.eye(len(p))
    inv=np.linalg.inv(K);one=np.ones(len(p));a=one@inv@one
    for j in range(3):
        f=profile(T,r,tau,j);mu=one@inv@y[:,j]/a;v=y[:,j]-mu
        s=v@inv@v/(len(p)-1);obj=np.linalg.slogdet(K)[1]+np.log(a)+(len(p)-1)*np.log(s)
        np.testing.assert_allclose([f["obj"],f["variance"],f["mu"][0],f["info"][0]],[obj,s,mu,a],atol=1e-9)
    print("PASS marginal profile REML against dense covariance",flush=True)

def evaluate(frame,out):
    selftest()
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    # Exact previous holdout, order and training scale. No climate in fits.
    data=[];rng=np.random.default_rng(g.SEED)
    for _,d in frame.groupby("accepted_key",sort=True):
        geo=d[["latitude","longitude"]].to_numpy(float)
        geo[:,1]=(geo[:,1]+180)%360-180;geo[np.abs(geo[:,0])==90,1]=0
        y=d[list(g.PHENOTYPE)].to_numpy(float)
        loc,idx=np.unique(geo,axis=0,return_inverse=True);p=g.xyz(loc)
        test=np.zeros(len(loc),bool)
        if len(loc)>=5:
            a=int(rng.integers(len(loc)));dist=np.linalg.norm(p-p[a],axis=1)
            test[np.argsort(dist,kind="stable")[:max(1,len(loc)//5)]]=True
        data.append((p,idx,y,test,~test[idx]))
    mean=np.mean([y[tr].mean(0) for p,i,y,te,tr in data],axis=0)
    sd=np.sqrt(np.mean([(y[tr]**2).mean(0) for p,i,y,te,tr in data],axis=0)-mean*mean)
    assert (sd>0).all()
    T=[];tests=[]
    for p,idx,y,test,tr in data:
        y=(y-mean)/sd;order=rng.permutation(np.flatnonzero(tr))
        T.append(g.prep(p[idx[order]],y[order]))
        if test.any():
            q=p[test];remap=np.full(len(p),-1);remap[test]=np.arange(len(q))
            ix=np.flatnonzero(~tr);tests.append((q,y[ix],remap[idx[ix]]))
        else:tests.append(None)
    assert (sum(len(t["y"]) for t in T),sum(t is not None for t in tests),
            sum(len(t[1]) for t in tests if t is not None),
            sum(len(t[0]) for t in tests if t is not None))==(126359,174,31463,31045)
    base=g.profile(T,1,1,True)
    baserows=[]
    for i,test in enumerate(tests):
        if test is None:continue
        q,y,idx=test;V=(1+1/base["info"][i])*np.diag(base["Sigma"])
        e=y-base["mus"][i]
        baserows.append(np.stack([np.mean(e*e,axis=0),np.mean(.5*(np.log(2*np.pi*V)+e*e/V),axis=0),
            np.mean(np.abs(e)<=norm.ppf(.95)*np.sqrt(V),axis=0)],axis=1))
    b=np.mean(baserows,axis=0);b[:,0]=np.sqrt(b[:,0])
    np.testing.assert_allclose(b,BASE,rtol=2e-8,atol=2e-8)
    rows=[]
    for j,trait in enumerate(g.TRAITS):
        f=fit(T,j);v=scores(T,tests,f,j)
        gate=bool(f["both_converged"] and not f["at_boundary"] and f["objective_gap"]<2 and
            .8<=v[2]<=.98 and v[3]<.15 and v[0]<min(b[j,0],REF[j,0]) and v[1]<min(b[j,1],REF[j,1]))
        rows.append(dict(trait=trait,range_km=f["range_km"],tau=f["tau"],
             marginal_spatial_fraction=1/(1+f["tau"]),both_converged=f["both_converged"],
             objective_gap=f["objective_gap"],at_boundary=f["at_boundary"],
             intercept_rmse=b[j,0],common_field_rmse=REF[j,0],separate_field_rmse=v[0],
             intercept_nll=b[j,1],common_field_nll=REF[j,1],separate_field_nll=v[1],
             separate_coverage90=v[2],mc_bank_error=v[3],marginal_gate=gate))
    tab=pd.DataFrame(rows)
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    tab.to_csv(out/"trait_specific_holdout.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(status="TRAIT_SPECIFIC_VALIDATION_COMPLETE",
        records=len(frame),taxa=len(T),train=126359,test=31463,test_taxa=174,test_locations=31045,
        reference_run=48237481797,reference_job=148076057880,
        gate="Per trait both starts, no boundary, objective gap <2, coverage in [.8,.98], MC discrepancy <.15, RMSE and NLL improve versus both fixed common field and intercept",
        limitation="Same holdout reused; not an independent validation. Marginal fits share one range/nugget per trait across taxa; no joint cross-trait covariance or taxon-specific ranges. No climate associations tested; no grid replacement or R1 inference."
        ),indent=2)+"\n")
    print("TRAIT_SPECIFIC_BEGIN\n"+tab.to_csv(index=False,float_format="%.10g")+"TRAIT_SPECIFIC_END",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true",required=True);p.parse_args();selftest()
