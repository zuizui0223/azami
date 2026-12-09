"""Continuous geographic probability of image-axis angle >90 degrees.
Fixed V19 hierarchical spherical basis, full five-climate design and targeted
rainfall ablation. No significance-based variable or threshold selection.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from scipy.sparse.linalg import lsmr
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_section_integration import resolve
from analysis.v5.part1_grid_free_sections import MAP

GAP=1e-4
SEED=20261209
MODELS=("space_only","other_four","all_five")
LEVELS=("within","among")
TERMS=tuple(level+":"+a for level in LEVELS for a in B.AXES)

def fit(X,y):
    X=sparse.csr_matrix(X,dtype=float)
    y=np.asarray(y,float)
    assert len(y)==X.shape[0] and np.isin(y,[0,1]).all()
    n,p=X.shape
    scale=np.sqrt(1+.25*np.asarray(X.power(2).sum(0)).ravel())
    inv=1/scale
    A=X.multiply(inv).tocsr()
    def fg(v):
        z=A@v
        b=v*inv
        loss=np.sum(np.logaddexp(0,z)-y*z)+.5*(b@b)
        grad=A.T@(expit(z)-y)+v*inv**2
        return float(loss),np.asarray(grad)
    v=np.zeros(p)
    total=0
    for budget in (160,320,720):
        opt=minimize(fg,v,jac=True,method="L-BFGS-B",
            options=dict(maxiter=budget,ftol=1e-13,gtol=1e-7,maxcor=15))
        v=opt.x;total+=int(opt.nit)
        b=v*inv
        grad=X.T@(expit(X@b)-y)+b
        gap=float(grad@grad/(2*n))
        if np.isfinite(gap) and gap<=GAP:break
    if not np.isfinite(b).all() or not np.isfinite(gap) or gap>GAP:
        raise RuntimeError(f"LOGIT_OBJECTIVE_CERTIFICATE_FAILED gap={gap:.9g}")
    return b,dict(parameters=p,iterations=total,gap_per_record=gap,
                  loss_per_record=float(opt.fun/n),optimizer_success=bool(opt.success))

def keep_columns(X,info):
    p=X.shape[1];base=info["base"];ng=info["groups"];ns=info["sections"]
    assert tuple(B.AXES)==("annual_rain","mean_temperature","radiation",
        "temperature_seasonality","precipitation_seasonality")
    assert p==base+10+5*ng+5*ns
    keep=np.ones(p,bool)
    keep[[base,base+5]]=False
    keep[base+10+5*np.arange(ng)]=False
    keep[base+10+5*ng+5*np.arange(ns)]=False
    return keep

def matrix_report(G,labels,scope,weight,fold):
    G=(G+G.T)/2
    sd=np.sqrt(np.maximum(np.diag(G),0))
    R=np.divide(G,sd[:,None]*sd[None,:],
        out=np.full_like(G,np.nan),where=(sd[:,None]*sd[None,:])>1e-14)
    valid=np.isfinite(R).all()
    if valid:
        ev=np.linalg.eigvalsh(R)
        rank=int(np.sum(ev>max(ev[-1],1)*1e-10))
        cond=float(ev[-1]/ev[0]) if ev[0]>1e-10 else None
        vif=np.diag(np.linalg.inv(R)) if rank==len(labels) else np.full(len(labels),np.nan)
    else:
        rank=0;cond=None;vif=np.full(len(labels),np.nan)
    summary=[dict(scope=scope,weight=weight,fold=fold,term=t,
                  variance=float(G[j,j]),vif=float(vif[j]),
                  condition=cond,rank=rank,columns=len(labels)) for j,t in enumerate(labels)]
    corr=[dict(scope=scope,weight=weight,fold=fold,term1=a,term2=b,
               correlation=float(R[j,k])) for j,a in enumerate(labels)
          for k,b in enumerate(labels)]
    return summary,corr

def raw_diagnostics(X,g,fold):
    rows=[];corr=[]
    for k in (-1,0,1,2):
        ix=np.ones(len(g),bool) if k==-1 else fold!=k
        gg=g[ix];a=X[ix]
        for wm,w in (("record",np.ones(len(gg))),("equal_taxon",1/np.bincount(gg)[gg])):
            w=w/w.sum()
            for name,sl in (("within",slice(0,5)),("among",slice(5,10)),("joint",slice(0,10))):
                d=a[:,sl];z=d-w@d;G=z.T@(z*w[:,None])
                a1,a2=matrix_report(G,TERMS[sl],name,wm,k)
                rows.extend(a1);corr.extend(a2)
    return rows,corr

def partial_information(X,base):
    """Outcome-blind logistic working information at p=.5.
    Residualize the 10 fixed climate columns against all penalized nuisance
    columns, with the exact unit ridge of the fit. No claim of unpenalized
    identifiability: the nuisance prior itself influences this diagnostic.
    """
    C=.5*X[:,base:base+10].toarray()
    Z=.5*sparse.hstack([X[:,:base],X[:,base+10:]],format="csr")
    n,p=Z.shape
    inv=1/np.sqrt(1+np.asarray(Z.power(2).sum(0)).ravel())
    A=sparse.vstack([Z.multiply(inv),sparse.diags(inv)],format="csr")
    coef=np.empty((p,10));gaps=[]
    for j in range(10):
        q=lsmr(A,np.r_[C[:,j],np.zeros(p)],atol=1e-9,btol=1e-9,maxiter=2000)
        coef[:,j]=q[0]*inv
        grad=Z.T@(Z@coef[:,j]-C[:,j])+coef[:,j]
        gaps.append(float(grad@grad/(2*n)))
    R=C-Z@coef
    S=(R.T@R+coef.T@coef)/n
    full=C.T@C/n
    rows,corr=matrix_report(S,TERMS,"ridge_nuisance_adjusted_working","record",-1)
    for j,row in enumerate(rows):
        row.update(retained_working_information=float(S[j,j]/full[j,j]) if full[j,j]>0 else None,
                   max_projection_gap=max(gaps),projection_certified=bool(max(gaps)<=GAP))
    if max(gaps)>GAP:
        # Keep failure visible, do not present unresolved projection as a result.
        for row in rows:row.update(vif=None,condition=None,retained_working_information=None)
        for row in corr:row["correlation"]=None
    return rows,corr

def derivatives(b,info,ix,p):
    g=info["group_codes"][ix];base=info["base"]
    ng=info["groups"];ns=info["sections"]
    a=b[base:base+5][None,:]+.35*b[base+10:base+10+5*ng].reshape(ng,5)[g]
    if ns:
        known=info["known"][ix];sc=info["section_codes"][ix]
        a[known]+=.35*b[base+10+5*ng:].reshape(ns,5)[sc[known]]
    other=np.broadcast_to(b[base+5:base+10],a.shape)
    return p[:,None]* (1-p[:,None])*np.column_stack([a,other])

def losses(y,z):
    p=expit(z)
    return np.column_stack([np.logaddexp(0,z)-y*z,(p-y)**2])

def selftest():
    rng=np.random.default_rng(19);n=1200
    a=rng.normal(size=(n,5));a[:,1]=.96*a[:,0]+.15*a[:,1]
    z=np.column_stack([np.ones(n),a]);y=rng.binomial(1,expit(.4+.9*a[:,0]))
    b,d=fit(sparse.csr_matrix(z),y)
    assert d["gap_per_record"]<=GAP
    assert np.mean(losses(y,z@b)[:,0])<np.log(2)
    G=np.cov(a,rowvar=False);r,_=matrix_report(G,tuple("abcde"),"synthetic","record",-1)
    assert r[0]["vif"]>20 and r[1]["vif"]>20
    geo=np.array([[0,0],[3,3],[20,30],[-5,-6],[35,65],[-40,20]])
    g=np.repeat([0,1],3);x=rng.normal(size=(6,5));sections=np.array(["a","unmapped"])
    X0,X1,info=J.hierarchy_design(geo,g,x,sections)
    keep=keep_columns(X1,info)
    assert (~keep).sum()==2+info["groups"]+info["sections"]
    b=rng.normal(size=X1.shape[1]);p=expit(X1@b)
    dd=derivatives(b,info,np.ones(len(g),bool),p)
    # Hold nuisance, group means and other predictors fixed for a local contrast.
    q=X1.toarray();i=2;eps=1e-5;base=info["base"]
    q[i,base]+=eps;q[i,base+10+5*g[i]]+=.35*eps
    if info["known"][i]:q[i,info["section_slope_start"]+5*info["section_codes"][i]]+=.35*eps
    np.testing.assert_allclose((expit(q@b)[i]-p[i])/eps,dd[i,0],atol=1e-5)
    print("PASS logistic fit, collinearity, rainfall ablation and derivative algebra",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    g,keys=pd.factorize(d.accepted_key,sort=True)
    sections=resolve(raw,list(keys),mp)
    geo=d[["latitude","longitude"]].to_numpy(float)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    angle=d[B.PHENOTYPE[0]].to_numpy(float)
    assert np.isfinite(angle).all() and np.all((angle>=0)&(angle<=180))
    y=(angle>90).astype(int)
    assert 0<y.sum()<len(y)
    X0,X1,info=J.hierarchy_design(geo,g,x,sections)
    fold=F.folds(geo)
    assert len(np.unique(fold))==3
    z=X1[:,info["base"]:info["base"]+10].toarray()
    vr,cr=raw_diagnostics(z,g,fold)
    v,c=partial_information(X1,info["base"]);vr.extend(v);cr.extend(c)
    print("CLIMATE_DIAGNOSTICS_BEGIN\n"+pd.DataFrame(vr).to_csv(index=False)+"CLIMATE_DIAGNOSTICS_END",flush=True)
    keep=keep_columns(X1,info);XR=X1[:,keep].tocsr()
    fits=[];coefs=[]
    pred={m:np.empty(len(y)) for m in MODELS};dd=np.empty((len(y),10))
    for k in range(F.NFOLD):
        tr=fold!=k;te=~tr
        for m,X in zip(MODELS,(X0,XR,X1)):
            b,cert=fit(X[tr],y[tr])
            pred[m][te]=X[te]@b
            fits.append(dict(model=m,fold=k,train=int(tr.sum()),test=int(te.sum()),**cert))
            if m=="all_five":
                dd[te]=derivatives(b,info,te,expit(pred[m][te]))
                for j,t in enumerate(TERMS):coefs.append(dict(fold=k,term=t,beta=float(b[info["base"]+j])))
            print("FIT_CERTIFIED",m,k,cert,flush=True)
    blocks=F.block(geo);cluster=J.section_clusters(g,sections)
    val=[];effects=[];cal=[];foldrows=[]
    for wm,w in (("record",np.ones(len(g))),("equal_taxon",1/np.bincount(g)[g])):
        ls={m:losses(y,pred[m]) for m in MODELS}
        for name,v in [(m,ls[m]) for m in MODELS]+[
            ("space_minus_all",ls["space_only"]-ls["all_five"]),
            ("other_four_minus_all",ls["other_four"]-ls["all_five"])]:
            b=J.joint_draw(v,w,blocks,cluster)
            for j,met in enumerate(("logloss","brier")):
                val.append(dict(weight=wm,comparison=name,metric=met,**J.interval(b[:,j])))
            for k in range(F.NFOLD):
                ix=fold==k
                for j,met in enumerate(("logloss","brier")):
                    foldrows.append(dict(weight=wm,comparison=name,metric=met,fold=k,
                        estimate=float(np.average(v[ix,j],weights=w[ix]))))
        dr=J.joint_draw(dd,w,blocks,cluster)
        for j,t in enumerate(TERMS):
            vals=[float(np.average(dd[fold==k,j],weights=w[fold==k])) for k in range(F.NFOLD)]
            effects.append(dict(weight=wm,term=t,fold_min=min(vals),fold_max=max(vals),**J.interval(dr[:,j])))
        for m in MODELS:
            p=expit(pred[m]);bins=np.minimum(9,(10*p).astype(int))
            for k in range(10):
                ix=bins==k
                if not ix.any():continue
                cal.append(dict(weight=wm,model=m,bin=k,records=int(ix.sum()),
                     mass=float(w[ix].sum()/w.sum()),mean_probability=float(np.average(p[ix],weights=w[ix])),
                     observed_fraction=float(np.average(y[ix],weights=w[ix]))))
    out=a.out;out.mkdir(parents=True,exist_ok=False)
    tables=dict(climate_diagnostics=vr,climate_correlations=cr,fit_certificates=fits,
                fixed_logit_coefficients=coefs,holdout_scores=val,holdout_folds=foldrows,
                probability_derivatives=effects,calibration=cal)
    for name,rows in tables.items():pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
    for name,rows in (("PROBABILITY_EFFECTS",effects),("HOLDOUT_SCORES",val)):
        print(name+"_BEGIN\n"+pd.DataFrame(rows).to_csv(index=False)+name+"_END",flush=True)
    n=np.bincount(g);k=np.bincount(g,weights=y)
    rec=dict(status="ORIENTATION_PROBABILITY_COMPLETE",records=len(y),taxa=len(keys),
             above_90=int(y.sum()),exact_90=int((angle==90).sum()),taxa_both_states=int(((k>0)&(k<n)).sum()),
             equal_taxon_prevalence=float(np.mean(k/n)),mapped_taxa=int(np.sum(sections!="unmapped")),
             folds=3,models=list(MODELS),fits=len(fits),outcome="image vertical angle >90 degrees",
             climate=list(B.AXES),scale="native equal-taxon, fixed covariates; transductive",
             design="V19 fixed continuous spherical Wendland basis, unit ridge MAP",
             weighting="record training; record and equal-taxon evaluation",
             interpretation="probability of observed image-angle state, not occupancy, gravity orientation or selection",
             uncertainty="conditional evaluation resampling by geographic and taxonomic clusters; no refit CI or new significance test",
             diagnostics="ordinary raw VIF plus penalized nuisance-adjusted design-only information, not proof of identifiability",
             source_identity="authenticated original S1",aggregate_only=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("RECEIPT",json.dumps(rec),flush=True)

if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:selftest()
    else:main()
