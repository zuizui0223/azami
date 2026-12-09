"""R2 all-trait marginal distribution and signed continuous-mean associations.
Fixed PR197 frame/design, nine native decile knots, all five climate axes.
No new significance search, no joint trait-dependence claim.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import logsumexp,softmax
from scipy.sparse.linalg import lsmr
from analysis.v5 import v143_orientation_probability as P
from analysis.v5.probability_distribution_pilot import cuts

Q=np.arange(1,10)/10
BOOT=999
SEED=20261209
TRAITS=("angle","chroma","outline")
GAP=1e-4
MODELS=("space_only","all_five")

def distribution_fit(X,y,K):
    X=sparse.csr_matrix(X,dtype=float);y=np.asarray(y,int)
    n,p=X.shape;assert len(y)==n and np.all((y>=0)&(y<K))
    inv=1/np.sqrt(1+.25*np.asarray(X.power(2).sum(0)).ravel())
    A=X.multiply(inv).tocsr();idx=np.arange(n)
    def fg(v):
        a=v.reshape(p,K);z=A@a;L=logsumexp(z,axis=1)
        b=a*inv[:,None]
        loss=(L-z[idx,y]).sum()+.5*np.sum(b*b)
        prob=np.exp(z-L[:,None]);prob[idx,y]-=1
        grad=A.T@prob+a*inv[:,None]**2
        return float(loss),grad.ravel()
    v=np.zeros(p*K);total=0;gap=np.inf
    for budget in (160,320,720):
        opt=minimize(fg,v,jac=True,method="L-BFGS-B",
            options=dict(maxiter=budget,ftol=1e-13,gtol=1e-7,maxcor=12))
        v=opt.x;total+=int(opt.nit)
        grad=opt.jac.reshape(p,K)/inv[:,None]
        gap=float(np.sum(grad*grad)/(2*n))
        if np.isfinite(gap) and gap<=GAP:break
    b=v.reshape(p,K)*inv[:,None]
    if not np.isfinite(b).all() or not np.isfinite(gap) or gap>GAP:
        raise RuntimeError(f"DISTRIBUTION_CERTIFICATE_FAILED gap={gap:.9g}")
    return b,dict(parameters=int(b.size),iterations=total,gap_per_record=gap,
        optimizer_success=bool(opt.success),min_training_category=int(np.bincount(y,minlength=K).min()))

def mean_fit(X,y):
    X=sparse.csr_matrix(X,dtype=float);n,p=X.shape
    inv=1/np.sqrt(1+np.asarray(X.power(2).sum(0)).ravel())
    A=sparse.vstack([X.multiply(inv),sparse.diags(inv)],format="csr")
    q=lsmr(A,np.r_[y,np.zeros(p)],atol=1e-10,btol=1e-10,maxiter=3000)
    b=q[0]*inv;grad=X.T@(X@b-y)+b;gap=float(grad@grad/(2*n))
    if not np.isfinite(b).all() or not np.isfinite(gap) or gap>GAP:
        raise RuntimeError(f"MEAN_CERTIFICATE_FAILED gap={gap:.9g}")
    return b,dict(parameters=p,iterations=int(q[2]),gap_per_record=gap,
        optimizer_success=int(q[1]) in (1,2),min_training_category=None)

def slopes(b,info,ix):
    # Shape n x 10 x K. Same fixed / taxon / known-section effects as PR197.
    b=np.asarray(b,float)
    if b.ndim==1:b=b[:,None]
    K=b.shape[1];g=info["group_codes"][ix];base=info["base"]
    ng=info["groups"];ns=info["sections"]
    within=b[base:base+5][None,:,:]+.35*b[base+10:base+10+5*ng].reshape(ng,5,K)[g]
    if ns:
        known=info["known"][ix];sc=info["section_codes"][ix]
        within[known]+=.35*b[base+10+5*ng:].reshape(ns,5,K)[sc[known]]
    among=np.broadcast_to(b[base+5:base+10],within.shape)
    return np.concatenate([within,among],axis=1)

def tails(p):
    return np.cumsum(p[:,::-1],axis=1)[:,::-1][:,1:]

def tail_derivatives(p,b):
    avg=np.einsum("nk,ntk->nt",p,b)
    v=p[:,None,:]*(b-avg[:,:,None])
    np.testing.assert_allclose(v.sum(2),0,atol=1e-10)
    return np.cumsum(v[:,:,::-1],axis=2)[:,:,::-1][:,:,1:]

def dist_scores(y,z,idx):
    p=softmax(z,axis=1);t=tails(p)[:,idx]
    observed=(y[:,None]>idx).astype(float)
    logloss=logsumexp(z,axis=1)-z[np.arange(len(y)),y]
    rps=np.mean((observed-t)**2,axis=1)
    assert np.all(np.diff(t,axis=1)<=1e-10) and np.all((t>=-1e-10)&(t<=1+1e-10))
    return p,np.column_stack([logloss,rps])

def report_effects(a,terms,fold,w,blocks,cluster,trait,weight):
    A=P.J.joint_draw(a,w,blocks,cluster,seed=SEED,boot=BOOT)
    good=np.isfinite(A[1:]).all(1);v=A[1:][good]
    sd=np.std(v,axis=0,ddof=1) if len(v)>1 else np.full(a.shape[1],np.nan)
    nz=np.isfinite(sd)&(sd>1e-12)
    width=np.full(a.shape[1],np.nan)
    if len(v)>=.9*BOOT and nz.any():
        q=np.quantile(np.max(np.abs((v[:,nz]-A[0,nz])/sd[nz]),axis=1),.95)
        width[nz]=q*sd[nz]
    rows=[]
    for j,term in enumerate(terms):
        f=[float(np.average(a[fold==k,j],weights=w[fold==k])) for k in range(3)]
        rows.append(dict(trait=trait,weight=weight,**term,fold_min=min(f),fold_max=max(f),
            **P.J.interval(A[:,j]),conditional_band_lo=float(A[0,j]-width[j]),
            conditional_band_hi=float(A[0,j]+width[j])))
    return rows

def selftest():
    rng=np.random.default_rng(27);x=rng.normal(size=(700,4))
    X=sparse.csr_matrix(np.column_stack([np.ones(len(x)),x]))
    truth=rng.normal(size=(5,4));z=X@truth
    p=softmax(z,axis=1);y=np.array([rng.choice(4,p=v) for v in p])
    b,cert=distribution_fit(X,y,4);assert cert["gap_per_record"]<=GAP
    p,score=dist_scores(y,X@b,np.arange(3));assert np.isfinite(score).all()
    beta=np.broadcast_to(b[1:][None,:,:],(len(y),4,4))
    a=tail_derivatives(p,beta)
    eps=1e-6
    for k in range(4):
        np.testing.assert_allclose((tails(softmax(X@b+eps*b[k+1],axis=1))-tails(p))/eps,a[:,k],atol=2e-6)
    v=rng.normal(size=len(x));q,_=mean_fit(X,v)
    np.testing.assert_allclose(q,np.linalg.solve((X.T@X).toarray()+np.eye(5),X.T@v),atol=1e-6)
    # Hierarchy coefficient adapter agrees with the existing binary derivative.
    geo=np.array([[0,0],[3,3],[20,30],[-5,-6],[35,65],[-40,20]])
    g=np.repeat([0,1],3);x=rng.normal(size=(6,5));sections=np.array(["a","unmapped"])
    _,A,info=P.J.hierarchy_design(geo,g,x,sections)
    c=rng.normal(size=A.shape[1]);pr=1/(1+np.exp(-(A@c)))
    s=slopes(c,info,np.ones(len(g),bool))[:,:,0]
    np.testing.assert_allclose(s*pr[:,None]*(1-pr[:,None]),P.derivatives(c,info,np.ones(len(g),bool),pr),atol=1e-12)
    print("PASS coherent ordinal tails, signed derivatives, ridge fit and PR197 hierarchy adapter",flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--source",type=Path);p.add_argument("--receipt",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--trait",choices=TRAITS)
    a=p.parse_args()
    if a.self_test:selftest();return
    B=P.B;J=P.J;F=P.F
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(P.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    g,keys=pd.factorize(d.accepted_key,sort=True);sections=P.resolve(raw,list(keys),mp)
    geo=d[["latitude","longitude"]].to_numpy(float)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    Y=d[list(B.PHENOTYPE)].to_numpy(float)
    assert np.isfinite(Y).all() and int((Y[:,0]>90).sum())==48975
    j=TRAITS.index(a.trait);yr=Y[:,j];y=(yr-center[5+j])/sd[5+j]
    ew=1/np.bincount(g)[g]
    native=cuts(yr[:,None],Q,ew)[:,0]
    knots,idx=np.unique(native,return_inverse=True);K=len(knots)+1
    cats=np.searchsorted(knots,yr,side="right")
    assert K>=2
    # All decile events preserved even if numerical cutpoints coincide.
    thresholds=[dict(trait=a.trait,quantile=float(q),cutoff=float(c),event="trait >= cutoff",
        native_equal_taxon_probability=float(np.average(yr>=c,weights=ew)),
        native_record_probability=float(np.mean(yr>=c))) for q,c in zip(Q,native,strict=True)]
    X0,X1,info=J.hierarchy_design(geo,g,x,sections)
    assert (X0.shape[1],X1.shape[1],int(np.sum(sections!="unmapped")))==(17096,18366,100)
    fold=F.folds(geo);assert len(np.unique(fold))==3
    n=len(y);pred={m:np.empty((n,3)) for m in MODELS}
    effect=np.empty((n,10*(1+len(Q))));cal=[];certs=[]
    terms=[]
    for e in P.TERMS:terms.append(dict(endpoint="continuous_mean_z",quantile=None,cutoff=None,term=e,units="trait_SD_per_climate_SD"))
    for q,c in zip(Q,native,strict=True):
        for e in P.TERMS:terms.append(dict(endpoint="exceedance_probability",quantile=float(q),cutoff=float(c),term=e,units="probability_per_climate_SD"))
    for k in range(3):
        tr=fold!=k;te=~tr
        for m,X in zip(MODELS,(X0,X1),strict=True):
            b,cert=mean_fit(X[tr],y[tr]);v=X[te]@b
            pred[m][te,0]=(y[te]-v)**2
            certs.append(dict(model=m,endpoint="mean",fold=k,train=int(tr.sum()),test=int(te.sum()),**cert))
            if m=="all_five":effect[te,:10]=slopes(b,info,te)[:,:,0]
            b,cert=distribution_fit(X[tr],cats[tr],K)
            pr,score=dist_scores(cats[te],X[te]@b,idx)
            pred[m][te,1:]=score
            certs.append(dict(model=m,endpoint="distribution",fold=k,train=int(tr.sum()),test=int(te.sum()),**cert))
            if m=="all_five":
                de=tail_derivatives(pr,slopes(b,info,te))[:,:,idx]
                effect[te,10:]=de.transpose(0,2,1).reshape(int(te.sum()),-1)
            exceed=tails(pr)[:,idx]
            for weight,w0 in (("record",np.ones(int(te.sum()))),("equal_taxon",ew[te])):
                for i,q in enumerate(Q):
                    cal.append(dict(trait=a.trait,weight=weight,model=m,fold=k,quantile=float(q),
                        predicted=float(np.average(exceed[:,i],weights=w0)),
                        observed=float(np.average(yr[te]>=native[i],weights=w0))))
            print("CERTIFIED",a.trait,k,m,cert,flush=True)
    assert np.isfinite(effect).all() and all(np.isfinite(v).all() for v in pred.values())
    blocks=F.block(geo);cluster=J.section_clusters(g,sections)
    effects=[];scores=[]
    for weight,w in (("record",np.ones(n)),("equal_taxon",ew)):
        effects+=report_effects(effect,terms,fold,w,blocks,cluster,a.trait,weight)
        for m,v in list(pred.items())+[("space_minus_all",pred["space_only"]-pred["all_five"])]:
            A=J.joint_draw(v,w,blocks,cluster,seed=SEED,boot=BOOT)
            for i,met in enumerate(("mean_mse","ordinal_logloss","ranked_probability_score")):
                vals=[float(np.average(v[fold==k,i],weights=w[fold==k])) for k in range(3)]
                scores.append(dict(trait=a.trait,weight=weight,model=m,metric=met,
                    fold_min=min(vals),fold_max=max(vals),**J.interval(A[:,i])))
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in (("effects",effects),("holdout_scores",scores),("calibration",cal),("thresholds",thresholds),("certificates",certs)):
        pd.DataFrame(rows).to_csv(a.out/(name+".csv"),index=False)
    print("EFFECTS_BEGIN\n"+pd.DataFrame(effects).to_csv(index=False)+"EFFECTS_END",flush=True)
    print("SCORES_BEGIN\n"+pd.DataFrame(scores).to_csv(index=False)+"SCORES_END",flush=True)
    rec=dict(status="ALL_TRAIT_MARGINAL_R2_COMPLETE",trait=a.trait,records=n,taxa=len(keys),
        mapped_taxa=100,classes=K,category_counts=np.bincount(cats,minlength=K).tolist(),
        original_cutpoints=native.tolist(),source="authenticated original S1",
        field="fixed PR197 900/2000km spherical Wendland hierarchy; no geographic aggregation",
        collinearity="identical full design as PR197; archived raw and nuisance-adjusted diagnostics retained",
        inference="fixed-frame held-out derivatives; evaluation cluster resampling only, no training-refit CI or new P values",
        conditional_band="descriptive max standardized deviation across all 100 terms per trait/weight, not calibrated simultaneous inference",
        distribution="coherent marginal exceedance probabilities at nine fixed native deciles; not full continuous CDF or joint trait dependence",
        scale="common native equal-taxon trait/climate scaling and native reference deciles, transductive evaluation",
        aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("RECEIPT",json.dumps(rec),flush=True)

if __name__=="__main__":main()
