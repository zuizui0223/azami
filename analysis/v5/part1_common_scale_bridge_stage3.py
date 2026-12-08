"""Fixed supported-cohort conditional location-scale / regional mean models.
Weights and climate scales are inherited from Stage 1/2. Aggregate outputs only.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import t as student_t
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_common_scale_bridge_stage2 as S
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

P=5
MAIN_PENALTY=.10
ESTIMANDS=("local_mean","regional_mean","regional_minus_local","log_local_variance")

def summaries(taxa,mean,sd,grain):
    out=[]
    for t in taxa:
        z=(t["z"]-mean)/sd;w=t["w"];geo=t["geo"]
        keys,idx=np.unique(B.codes(geo,grain),axis=0,return_inverse=True)
        n=len(keys);mass=np.bincount(idx,weights=w,minlength=n)
        def m(a):
            return np.column_stack([np.bincount(idx,weights=w*a[:,j],minlength=n) for j in range(a.shape[1])])/mass[:,None]
        mu=m(z);r=z-mu[idx]
        xx=m((r[:,:5,None]*r[:,None,:5]).reshape(-1,25)).reshape(n,5,5)
        xy=m((r[:,:5,None]*r[:,None,5:]).reshape(-1,15)).reshape(n,5,3)
        yy=m(r[:,5:]**2)
        h=np.bincount(idx,weights=w*w,minlength=n)/mass**2
        if np.any(h>=1-1e-12):raise ValueError("UNSUPPORTED_CELL")
        region=mu[:,:5]-mass@mu[:,:5]
        y=mu[:,5:]-mass@mu[:,5:]
        np.testing.assert_allclose(mass@region,np.zeros(5),atol=1e-10)
        np.testing.assert_allclose(mass@mu,w@z,atol=1e-10)
        out.append(dict(mass=mass,x=region,y=y,xx=xx,xy=xy,yy=yy,h=h))
    return out

def regional(summary,penalty):
    A=np.stack([s["x"].T@(s["mass"][:,None]*s["x"]) for s in summary])
    Y=np.stack([s["x"].T@(s["mass"][:,None]*s["y"]) for s in summary])
    eye=np.eye(P)
    inv=np.linalg.inv(A+penalty*eye)
    lhs=eye-penalty*inv.mean(0)
    rhs=(inv@Y).mean(0)
    if np.linalg.cond(lhs)>1e10:raise ValueError("RANK_DEFICIENT_REGIONAL")
    common=np.linalg.solve(lhs,rhs)
    individual=inv@(Y+penalty*common)
    np.testing.assert_allclose(individual.mean(0),common,atol=1e-8)
    np.testing.assert_allclose(A@individual-Y+penalty*(individual-common),0,atol=1e-8)
    return common,individual

def pack(summary,trait,correct):
    n=len(summary)
    ids=np.repeat(np.arange(n),[len(s["mass"]) for s in summary])
    w=np.concatenate([s["mass"] for s in summary])/n
    x=np.concatenate([s["x"] for s in summary])
    xx=np.concatenate([s["xx"] for s in summary])
    xy=np.concatenate([s["xy"][:,:,trait] for s in summary])
    yy=np.concatenate([s["yy"][:,trait] for s in summary])
    c=1/(1-np.concatenate([s["h"] for s in summary])) if correct else np.ones(len(w))
    return n,ids,w,x,xx,xy,yy,c

def objective(flat,data,penalty):
    n,ids,w,x,xx,xy,yy,c=data
    theta=flat.reshape(n,11)
    bl=theta[ids,:5];ds=theta[ids,6:]
    eta=theta[ids,5]+np.einsum("ij,ij->i",x,ds)
    v=np.exp(-eta)
    xb=np.einsum("ijk,ik->ij",xx,bl)
    q=c*(yy-2*np.einsum("ij,ij->i",bl,xy)+np.einsum("ij,ij->i",bl,xb))
    # Exact empirical second moments are positive semidefinite; tolerate roundoff.
    if q.min() < -1e-8:raise ValueError("NEGATIVE_RESIDUAL_MOMENT")
    q=np.maximum(q,0.)
    loss=.5*np.sum(w*(eta+q*v))
    gz=.5*w*(1-q*v)
    gb=w[:,None]*(c*v)[:,None]*(xb-xy)
    g=np.column_stack([gb,gz,gz[:,None]*x])
    grad=np.zeros_like(theta)
    np.add.at(grad,ids,g)
    dev=theta-theta.mean(0);dev[:,5]=0
    loss+=.5*penalty*np.sum(dev*dev)/n
    grad+=penalty*dev/n
    return loss,grad.ravel()

def local_fit(summary,trait,penalty,correct,start=None):
    data=pack(summary,trait,correct);n=data[0]
    if start is None:
        theta=np.zeros((n,11))
        theta[:,5]=np.log(np.maximum([s["mass"]@(s["yy"][:,trait]/(1-s["h"]) if correct else s["yy"][:,trait]) for s in summary],1e-6))
    else:theta=np.asarray(start).copy()
    bounds=([(-10.,10.)]*5+[(-12.,6.)]+[(-5.,5.)]*5)*n
    result=minimize(objective,theta.ravel(),args=(data,penalty),jac=True,method="L-BFGS-B",bounds=bounds,
                    options=dict(maxiter=2000,ftol=1e-12,gtol=1e-8,maxls=50))
    mat=result.x.reshape(n,11)
    b=np.asarray(bounds)
    edge=int(np.sum((result.x-b[:,0]<1e-5)|(b[:,1]-result.x<1e-5)))
    grad=float(np.max(np.abs(result.jac)))
    ok=bool(result.success and np.isfinite(result.fun) and np.isfinite(mat).all() and edge==0 and grad<5e-5)
    diagnostics=dict(ok=ok,iterations=int(result.nit),max_gradient=grad,boundary=edge,loss=float(result.fun))
    return mat,diagnostics

def estimate(summary,penalty,correct,do_jack=False):
    n=len(summary);reg,_=regional(summary,penalty);fits=[];diagn=[]
    full=np.full((3,4,5),np.nan)
    for j in range(3):
        fit,d=local_fit(summary,j,penalty,correct);fits.append(fit);diagn.append(dict(trait=B.TRAITS[j],stage="full",**d))
        if d["ok"]:
            loc=fit[:,:5].mean(0);scale=fit[:,6:].mean(0)
            full[j]=np.stack([loc,reg[:,j],reg[:,j]-loc,scale])
    draws=[]
    if do_jack:
        for k in range(n):
            keep=np.arange(n)!=k
            sub=[s for i,s in enumerate(summary) if keep[i]]
            r,_=regional(sub,penalty)
            v=np.full_like(full,np.nan)
            for j in range(3):
                if not diagn[j]["ok"]:continue
                f,d=local_fit(sub,j,penalty,correct,fits[j][keep])
                diagn.append(dict(trait=B.TRAITS[j],stage="jackknife",**d))
                if d["ok"]:
                    loc=f[:,:5].mean(0)
                    v[j]=np.stack([loc,r[:,j],r[:,j]-loc,f[:,6:].mean(0)])
            draws.append(v)
            if (k+1)%5==0:print("PASS jackknife refits attempted",k+1,"/",n,flush=True)
    return full,np.array(draws),diagn

def results(full,jack,n,variant,grain,penalty,correct):
    rows=[]
    for j,tr in enumerate(B.TRAITS):
        for k,est in enumerate(ESTIMANDS):
            for i,axis in enumerate(B.AXES):
                val=full[j,k,i];se=lo=hi=p=np.nan
                if len(jack)==n and np.isfinite(jack[:,j,k,i]).all() and np.isfinite(val):
                    u=jack[:,j,k,i];se=np.sqrt((n-1)/n*np.sum((u-u.mean())**2))
                    if se>1e-12:
                        crit=student_t.ppf(.975,n-1);lo=val-crit*se;hi=val+crit*se;p=2*student_t.sf(abs(val/se),n-1)
                rows.append(dict(variant=variant,grain=grain,penalty=penalty,iid_corrected=correct,
                                 taxa=n,trait=tr,axis=axis,estimand=est,estimate=val,se=se,lo=lo,hi=hi,p=p,
                                 variance_ratio=np.exp(val) if est=="log_local_variance" and np.isfinite(val) else np.nan))
    return rows

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    c1,_=B.geo_aggregate(d,1,B.EXTRA);c5,_=B.geo_aggregate(d,5,B.EXTRA)
    common=set(c1.accepted_key)&set(c5.accepted_key)
    assert (len(set(c1.accepted_key)),len(set(c5.accepted_key)),len(common))==(63,31,31)
    d=d[d.accepted_key.isin(common)];assert len(d)==132998
    full,mean,sd=B.prepare(d,"density100")
    np.testing.assert_allclose(sd,[654.5956734273515,6.177209550004056,3.2156570083300156,292.0144549507852,23.558244033102213,42.7696742691359,13.542973597829107,.15286806112731482],rtol=1e-10)
    ts=S.select(full);assert len(ts)==30 and sum(len(t["z"]) for t in ts)==126671
    specs=[("primary",ts,1,.10,True,True),("coarse",ts,5,.10,True,False),
           ("photo_equal",S.equal(ts),1,.10,True,False),("uncorrected",ts,1,.10,False,False),
           ("weak_pooling",ts,1,.02,True,False),("strong_pooling",ts,1,.50,True,False)]
    for sector in (0,1,2):
        sub=[]
        for t in ts:
            keep=geographic_sector(t["geo"][:,1])!=sector
            if keep.sum()<40:continue
            q=S.subset(t,keep)
            if S.eligible(q):sub.append(q)
        assert len(sub)==[15,21,28][sector]
        specs.append(("omit_sector_"+str(sector),sub,1,.10,True,False))
    R=[];C=[];D=[]
    for name,taxa,grain,penalty,correct,jack in specs:
        g=summaries(taxa,mean,sd,grain)
        nc=sum(len(s["mass"]) for s in g)
        if name=="primary":assert nc==3181
        if name=="coarse":assert nc==519
        f,j,di=estimate(g,penalty,correct,jack)
        R+=results(f,j,len(taxa),name,grain,penalty,correct)
        C.append(dict(variant=name,taxa=len(taxa),records=sum(len(t["z"]) for t in taxa),cells=nc,
                      grain=grain,penalty=penalty,iid_corrected=correct,jackknife=jack))
        # Only group-level convergence summaries, never individual taxon parameters.
        for stage in ("full","jackknife"):
            for tr in B.TRAITS:
                q=[r for r in di if r["trait"]==tr and r["stage"]==stage]
                if q:D.append(dict(variant=name,trait=tr,stage=stage,attempted=len(q),successful=sum(r["ok"] for r in q),
                                   max_iterations=max(r["iterations"] for r in q),max_gradient=max(r["max_gradient"] for r in q),
                                   max_boundary=max(r["boundary"] for r in q)))
        print("PASS variant processed",name,len(taxa),nc,"full successful",sum(r["ok"] for r in di if r["stage"]=="full"),flush=True)
    r=pd.DataFrame(R);mask=r.variant.eq("primary");assert mask.sum()==60
    r["holm_p"]=np.nan;r.loc[mask,"holm_p"]=multipletests(r.loc[mask,"p"].fillna(1),method="holm")[1]
    r.loc[r.p.isna(),"holm_p"]=np.nan
    frames={"coefficients":r,"support":pd.DataFrame(C),"diagnostics":pd.DataFrame(D)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(k+".csv"),index=False)
        if k=="coefficients":f=f[mask | ((f.axis=="annual_rain")&(f.trait=="angle") | (f.axis=="precipitation_seasonality")&(f.trait=="chroma"))]
        print(k.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="exploratory_stage3_conditional_location_scale",source=prov,common_records=len(d),supported_records=126671,
        supported_taxa=30,primary_tests=60,primary_penalty=MAIN_PENALTY,conditional_within_cell_moments=True,
        regional_mean_separate=True,variance_ratio="exp(log variance coefficient)",uncertainty="delete-one-taxon jackknife refits t29",
        iid_correction_diagnostic_only=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS Stage 3 complete; failed fits if any are reported as missing",flush=True)
if __name__=="__main__":main()
