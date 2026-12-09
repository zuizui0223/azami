"""Climate-blind, joint continuous phenotype field: first validation gate.
Response-first Vecchia matrix-normal likelihood and latent conditional Vecchia.
No geographic aggregation; no R1/R2 significance or outcome-based scale choice.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve_triangular
from scipy.stats import norm
from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE

M=15
SEED=20261209
EARTH=6371.0088
TRAITS=("angle","chroma","outline")
DRAWS=512
LATENT_JITTER=1e-10 # numerical diagonal stabilization, not an estimated nugget
BOUNDS=((np.log(5.),np.log(5000.)),(np.log(.001),np.log(1000.)))

def xyz(geo):
    g=np.radians(np.asarray(geo,float))
    c=np.cos(g[:,0])
    return EARTH*np.column_stack((c*np.cos(g[:,1]),c*np.sin(g[:,1]),np.sin(g[:,0])))

def matern(d,r):
    q=np.sqrt(3)*d/r
    return (1+q)*np.exp(-q)

def distances(a,b):
    return np.linalg.norm(a[:,None,:]-b[None,:,:],axis=-1)

def predecessors(p,m):
    n=len(p); m=min(m,n-1)
    ix=np.full((n,m),-1,np.int32);ds=np.full((n,m),np.inf)
    if m==0:return ix
    def split(lo,hi):
        if hi-lo<=1:return
        mid=(lo+hi)//2;k=min(m,mid-lo)
        d,j=cKDTree(p[lo:mid]).query(p[mid:hi],k=k,workers=1)
        d=np.asarray(d).reshape(hi-mid,k);j=np.asarray(j).reshape(hi-mid,k)+lo
        a=np.concatenate([ds[mid:hi],d],axis=1)
        b=np.concatenate([ix[mid:hi],j],axis=1)
        keep=np.argsort(a,axis=1,kind="stable")[:,:m]
        ds[mid:hi]=np.take_along_axis(a,keep,axis=1)
        ix[mid:hi]=np.take_along_axis(b,keep,axis=1)
        split(lo,mid);split(mid,hi)
    split(0,n)
    np.testing.assert_array_equal((ix>=0).sum(1),np.minimum(np.arange(n),m))
    assert np.all((ix<0)|(ix<np.arange(n)[:,None]))
    return ix

def chunks(p,nn):
    for lo in range(0,len(p),512):
        hi=min(lo+512,len(p));j=nn[lo:hi];ok=j>=0
        near=p[np.maximum(j,0)]
        d=np.linalg.norm(p[lo:hi,None,:]-near,axis=-1)
        dd=np.linalg.norm(near[:,:,None,:]-near[:,None,:,:],axis=-1)
        yield lo,hi,j,ok,d,dd

def prep(p,y,m=M):
    return dict(p=p,y=y,A=np.column_stack([np.ones(len(y)),y]),
                chunks=list(chunks(p,predecessors(p,m))))

def gram(t,r,tau):
    A=t["A"];G=np.zeros((4,4));ld=0.
    for lo,hi,j,ok,d,dd in t["chunks"]:
        a=A[lo:hi];m=j.shape[1]
        if m==0:
            v=np.full(len(a),1+tau);w=a/np.sqrt(v[:,None])
        else:
            K=matern(dd,r)*ok[:,:,None]*ok[:,None,:]
            K[:,np.arange(m),np.arange(m)]+=tau+(~ok)
            c=matern(d,r)*ok
            b=np.linalg.solve(K,c[...,None])[...,0]
            v=1+tau-np.sum(b*c,axis=1)
            assert np.all(v>0) and np.isfinite(v).all()
            w=(a-np.einsum("nm,nmp->np",b,A[np.maximum(j,0)]))/np.sqrt(v[:,None])
        G+=w.T@w;ld+=np.log(v).sum()
    return (G+G.T)/2,float(ld)

def profile(T,r,tau,independent=False):
    S=np.zeros((3,3));ld=0.;mus=[];infos=[];df=0
    for t in T:
        if independent:G=t["A"].T@t["A"];d=0.
        else:G,d=gram(t,r,tau)
        a=G[0,0];b=G[0,1:];mu=b/a
        mus.append(mu);infos.append(a)
        S+=G[1:,1:]-np.outer(b,b)/a
        ld+=d+np.log(a);df+=len(t["y"])-1
    if df<=3:raise ValueError("No REML support")
    C=(S+S.T)/(2*df)
    L=np.linalg.cholesky(C)
    return dict(obj=3*ld+2*df*np.log(np.diag(L)).sum(),Sigma=C,
                mus=np.array(mus),info=np.array(infos),df=df)

def fit(T):
    n=sum(len(t["y"]) for t in T)
    def obj(theta):
        try:return profile(T,*np.exp(theta))["obj"]/n
        except (AssertionError,ValueError,FloatingPointError,np.linalg.LinAlgError):
            return 1e20
    results=[]
    for start in ((50.,1.),(500.,4.)):
        f=minimize(obj,np.log(start),bounds=BOUNDS,method="L-BFGS-B",
                   options=dict(maxiter=60,ftol=1e-9,gtol=1e-6,eps=1e-4))
        print("FIELD_OPT",bool(f.success),int(f.nfev),float(f.fun),flush=True)
        results.append(f)
    best=min(results,key=lambda f:f.fun)
    r,tau=np.exp(best.x)
    d=profile(T,r,tau)
    d.update(range_km=float(r),tau=float(tau),converged=bool(best.success),
             both_converged=bool(all(f.success for f in results)),
             start_objective_gap=float(abs(results[0].fun-results[1].fun)*n),
             at_boundary=bool(any(abs(x-a)<.002 or abs(x-b)<.002 for x,(a,b) in zip(best.x,BOUNDS))))
    return d

def latent_factor(p,q,r,tau,m=M):
    """Conditional latent values at distinct target coordinates, given training y.
    All observed values precede all latent nodes; each latent node conditions on
    m nearest observations plus m nearest previous latent nodes. Full neighbours
    give exact GP conditional. H maps observations, U maps latent innovations.
    """
    n=len(q);k=min(m,len(p));j=cKDTree(p).query(q,k=k,workers=1)[1].reshape(n,k)
    jj=predecessors(q,m);D=np.empty(n)
    rr=[np.arange(n)];cc=[np.arange(n)];vv=[np.ones(n)]
    hr=[];hc=[];hv=[]
    for lo in range(0,n,512):
        hi=min(lo+512,n);obs=j[lo:hi];lat=jj[lo:hi];ok=lat>=0
        a=np.concatenate([p[obs],q[np.maximum(lat,0)]],axis=1)
        valid=np.column_stack([np.ones(obs.shape,bool),ok])
        d=np.linalg.norm(q[lo:hi,None,:]-a,axis=-1)
        dd=np.linalg.norm(a[:,:,None,:]-a[:,None,:,:],axis=-1)
        K=matern(dd,r)*valid[:,:,None]*valid[:,None,:]
        z=np.arange(a.shape[1]);K[:,z,z]+=~valid
        K[:,np.arange(k),np.arange(k)]+=tau
        kz=np.arange(k,a.shape[1]);K[:,kz,kz]+=LATENT_JITTER*ok
        c=matern(d,r)*valid
        b=np.linalg.solve(K,c[...,None])[...,0]
        D[lo:hi]=1+LATENT_JITTER-np.sum(c*b,axis=1)
        assert np.all(D[lo:hi]>0)
        ix=np.arange(lo,hi)[:,None]
        hr.append(np.broadcast_to(ix,obs.shape).ravel());hc.append(obs.ravel());hv.append(b[:,:k].ravel())
        rr.append(np.broadcast_to(ix,lat.shape)[ok]);cc.append(lat[ok]);vv.append(-b[:,k:][ok])
    U=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(n,n)).tocsr()
    H=coo_matrix((np.concatenate(hv),(np.concatenate(hr),np.concatenate(hc))),shape=(n,len(p))).tocsr()
    return U,H,D

def solve(U,b):
    return spsolve_triangular(U,b,lower=True,unit_diagonal=True)

def posterior(U,H,D,y,mu,info):
    one=np.ones(len(D));center=solve(U,U@one-H@np.ones(len(y)))
    mean=solve(U,H@y)+center[:,None]*mu
    return mean,center

def validate(T,tests,field,baseline):
    metrics=[];rng=np.random.default_rng(SEED+4)
    for i,(t,test) in enumerate(zip(T,tests,strict=True)):
        if test is None:continue
        q,y,idx=test
        r,tau=field["range_km"],field["tau"]
        U,H,D=latent_factor(t["p"],q,r,tau)
        mu,c=posterior(U,H,D,t["y"],field["mus"][i],field["info"][i])
        # Monte Carlo diagonal only, with two independent fixed half banks.
        # Draws are joint across targets; observation nugget added analytically.
        varbanks=[]
        for _ in range(2):
            W=solve(U,np.sqrt(D)[:,None]*rng.normal(size=(len(q),DRAWS//2)))
            varbanks.append(np.mean(W*W,axis=1))
        v=(varbanks[0]+varbanks[1])/2+c*c/field["info"][i]+tau
        bank_err=float(np.mean(np.abs(varbanks[0]-varbanks[1]))/np.mean(v))
        pred=mu[idx];var=v[idx,None]*np.diag(field["Sigma"])
        bm=np.broadcast_to(baseline["mus"][i],y.shape)
        bv=np.broadcast_to((1+1/baseline["info"][i])*np.diag(baseline["Sigma"]),y.shape)
        for mode,mean,V in (("field",pred,var),("intercept",bm,bv)):
            e=y-mean
            score=.5*(np.log(2*np.pi*V)+e*e/V)
            cover=np.abs(e)<=norm.ppf(.95)*np.sqrt(V)
            metrics.append(dict(mode=mode,records=len(y),locations=len(q),bank_error=bank_err,
                mse=np.mean(e*e,axis=0),logscore=np.mean(score,axis=0),coverage=np.mean(cover,axis=0)))
    rows=[]
    for mode in ("field","intercept"):
        a=[t for t in metrics if t["mode"]==mode]
        for j,tr in enumerate(TRAITS):
            rows.append(dict(model=mode,trait=tr,taxa=len(a),test_records=sum(t["records"] for t in a),
               test_locations=sum(t["locations"] for t in a),
               rmse_equal_taxon=float(np.sqrt(np.mean([t["mse"][j] for t in a]))),
               nll_equal_taxon=float(np.mean([t["logscore"][j] for t in a])),
               coverage90_equal_taxon=float(np.mean([t["coverage"][j] for t in a])),
               mean_mc_bank_error=float(np.mean([t["bank_error"] for t in a])),
               max_mc_bank_error=max(t["bank_error"] for t in a)))
    return pd.DataFrame(rows)

def selftest():
    rng=np.random.default_rng(83)
    p=rng.normal(size=(12,3))*100;q=rng.normal(size=(7,3))*100
    y=rng.normal(size=(len(p),3));r=180.;tau=.4
    K=matern(distances(p,p),r)+tau*np.eye(len(p));A=np.column_stack([np.ones(len(p)),y])
    G,ld=gram(prep(p,y,30),r,tau)
    np.testing.assert_allclose(G,A.T@np.linalg.solve(K,A),rtol=1e-9,atol=1e-9)
    np.testing.assert_allclose(ld,np.linalg.slogdet(K)[1],atol=1e-9)
    U,H,D=latent_factor(p,q,r,tau,30)
    F=matern(distances(q,p),r);Q=matern(distances(q,q),r)+LATENT_JITTER*np.eye(len(q))
    B=np.linalg.solve(K,F.T).T
    np.testing.assert_allclose(solve(U,H.toarray()),B,atol=1e-9)
    W=solve(U,np.diag(np.sqrt(D)))
    np.testing.assert_allclose(W@W.T,Q-B@F.T,atol=1e-9)
    mu=G[0,1:]/G[0,0]
    mean,c=posterior(U,H,D,y,mu,G[0,0])
    np.testing.assert_allclose(mean,B@y+(1-B.sum(1))[:,None]*mu,atol=1e-9)
    np.testing.assert_allclose(c,1-B.sum(1),atol=1e-9)
    # Full Cartesian regional covariance identity on continuous sample measure.
    x=rng.normal(size=(8,5));z=rng.normal(size=(6,5));a=rng.normal(size=(8,3));b=rng.normal(size=(6,3))
    dx=(x[:,None]-z[None]).reshape(-1,5);dy=(a[:,None]-b[None]).reshape(-1,3)
    cov=lambda X,Y:(X-X.mean(0)).T@(Y-Y.mean(0))/len(X)
    np.testing.assert_allclose(cov(dx,dy),cov(x,a)+cov(z,b),atol=1e-12)
    print("PASS dense GP likelihood, full-neighbor joint latent conditional and signed projection identity",flush=True)

def evaluate(frame,out):
    selftest()
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    # Select only outcome and location columns for modeling; no climate design.
    data=[];rng=np.random.default_rng(SEED)
    for _,g in frame.groupby("accepted_key",sort=True):
        geo=g[["latitude","longitude"]].to_numpy(float)
        geo[:,1]=(geo[:,1]+180)%360-180
        geo[np.abs(geo[:,0])==90,1]=0
        y=g[list(PHENOTYPE)].to_numpy(float)
        loc,idx=np.unique(geo,axis=0,return_inverse=True);p=xyz(loc)
        # Coordinate-group holdout, no geographical aggregation or train/test
        # leakage at identical recorded coordinates. At least five unique sites.
        test=np.zeros(len(loc),bool)
        if len(loc)>=5:
            a=int(rng.integers(len(loc)));d=np.linalg.norm(p-p[a],axis=1)
            test[np.argsort(d,kind="stable")[:max(1,len(loc)//5)]]=True
        tr=~test[idx]
        data.append((p,idx,y,test,tr))
    # Training-only equal-taxon scale for prediction audit (not final R1/R2 scale).
    mean=np.mean([y[tr].mean(0) for p,i,y,te,tr in data],axis=0)
    sd=np.sqrt(np.mean([(y[tr]**2).mean(0) for p,i,y,te,tr in data],axis=0)-mean*mean)
    assert np.all(sd>0)
    T=[];tests=[]
    for p,idx,y,test,tr in data:
        y=(y-mean)/sd
        order=rng.permutation(np.flatnonzero(tr))
        T.append(prep(p[idx[order]],y[order]))
        if test.any():
            q=p[test];remap=np.full(len(p),-1);remap[test]=np.arange(len(q))
            ix=np.flatnonzero(~tr);tests.append((q,y[ix],remap[idx[ix]]))
        else:tests.append(None)
    print("FIELD_SUPPORT",len(T),sum(len(t["y"]) for t in T),sum(t is not None for t in tests),flush=True)
    field=fit(T);base=profile(T,1,1,True)
    tab=validate(T,tests,field,base)
    f=tab[tab.model=="field"].reset_index(drop=True);b=tab[tab.model=="intercept"].reset_index(drop=True)
    # One prospective descriptive engineering gate: aggregate log score improves
    # and every trait has broadly calibrated 90% marginal coverage; no p test.
    good=bool(field["both_converged"] and not field["at_boundary"] and
              field["start_objective_gap"]<2 and
              f.nll_equal_taxon.mean()<b.nll_equal_taxon.mean() and
              f.coverage90_equal_taxon.between(.8,.98).all() and
              (f.mean_mc_bank_error<.15).all())
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    tab.to_csv(out/"spatial_holdout.csv",index=False)
    diag={k:field[k] for k in ("range_km","tau","converged","both_converged","start_objective_gap","at_boundary","df")}
    diag["trait_covariance"]=field["Sigma"].tolist()
    receipt=dict(status="FIELD_GATE_PASS" if good else "FIELD_GATE_NOT_PASSED",
        input_records=len(frame),candidate_taxa=len(T),training_records=sum(len(t["y"]) for t in T),
        test_taxa=sum(t is not None for t in tests),test_records=int(f.test_records.iloc[0]),
        fit=diag,neighbors=M,draws=DRAWS,latent_numerical_jitter=LATENT_JITTER,
        definition="climate-free separable matrix-normal phenotype field; shared Matern range and nugget ratio across all taxa and traits, separate taxon fixed intercepts; response-first Vecchia",
        gate="both starts converge, objective gap <2, no boundary, mean marginal heldout NLL improves, each equal-taxon coverage90 in [.8,.98], mean relative two-bank variance discrepancy <.15",
        limitations="One fixed coordinate-region holdout; no observer correction, no individual/measurement separation, conditional plug-in covariance; common separable covariance restrictive. Not wall-to-wall range coverage or biological validation. No R1/R2 inference or new primary results.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("FIELD_HOLDOUT_BEGIN\n"+tab.to_csv(index=False,float_format="%.10g")+"FIELD_HOLDOUT_END",flush=True)
    print("FIELD_RECEIPT_BEGIN\n"+json.dumps(receipt)+"\nFIELD_RECEIPT_END",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true",required=True);p.parse_args();selftest()
