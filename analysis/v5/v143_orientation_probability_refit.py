"""Fixed all-five training/evaluation multiplier refit sensitivity.
Three fold jobs share deterministic weights; no protected rows exported.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from analysis.v5 import v143_orientation_probability as P

NBOOT=199
SEED=20261210

def weighted_fit(X,y,w,start):
    X=sparse.csr_matrix(X,dtype=float);y=np.asarray(y,float)
    n,p=X.shape;w=np.asarray(w,float);w=w/w.sum()*n
    assert w.shape==(n,) and np.isfinite(w).all() and (w>0).all()
    scale=np.sqrt(1+.25*np.asarray(X.power(2).T@w).ravel())
    inv=1/scale;A=X.multiply(inv).tocsr()
    def fg(v):
        z=A@v;b=v*inv
        loss=w@(np.logaddexp(0,z)-y*z)+.5*(b@b)
        grad=A.T@(w*(expit(z)-y))+v*inv**2
        return float(loss),np.asarray(grad)
    v=start*scale;total=0
    for budget in (160,320,720):
        opt=minimize(fg,v,jac=True,method="L-BFGS-B",
                     options=dict(maxiter=budget,ftol=1e-13,gtol=1e-7,maxcor=15))
        v=opt.x;total+=int(opt.nit);b=v*inv
        grad=X.T@(w*(expit(X@b)-y))+b
        gap=float(grad@grad/(2*n))
        if np.isfinite(gap) and gap<=P.GAP:break
    ok=bool(np.isfinite(b).all() and np.isfinite(gap) and gap<=P.GAP)
    return b,dict(valid=ok,gap=gap,iterations=total)

def weights(block,cluster):
    b=np.unique(block,return_inverse=True)[1];c=np.unique(cluster,return_inverse=True)[1]
    rng=np.random.default_rng(SEED)
    wb=rng.exponential(size=(NBOOT,b.max()+1))
    wc=rng.exponential(size=(NBOOT,c.max()+1))
    return b,c,wb,wc

def selftest():
    rng=np.random.default_rng(55);x=sparse.csr_matrix(np.column_stack([np.ones(400),rng.normal(size=(400,5))]))
    y=rng.binomial(1,expit(np.asarray(x@np.arange(6)/6)))
    b,_=P.fit(x,y)
    q,cert=weighted_fit(x,y,np.ones(len(y)),b)
    assert cert["valid"]
    np.testing.assert_allclose(P.losses(y,x@q).mean(0),P.losses(y,x@b).mean(0),atol=1e-4)
    w=rng.exponential(size=len(y));a,cert=weighted_fit(x,y,w,b)
    assert cert["valid"] and not np.allclose(a,b)
    u=weights(np.arange(10)%3,np.arange(10)%4)
    v=weights(np.arange(10)%3,np.arange(10)%4)
    for q,r in zip(u,v,strict=True):np.testing.assert_array_equal(q,r)
    print("PASS fixed weighted objective and shared multiplier stream")

def evaluate(a):
    B=P.B;J=P.J;F=P.F
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(P.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    g,keys=pd.factorize(d.accepted_key,sort=True);sections=P.resolve(raw,list(keys),mp)
    geo=d[["latitude","longitude"]].to_numpy(float)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    angle=d[B.PHENOTYPE[0]].to_numpy(float);y=(angle>90).astype(int)
    assert (int(y.sum()),int((angle==90).sum()))==(48975,0)
    _,X,info=J.hierarchy_design(geo,g,x,sections)
    fold=F.folds(geo);tr=fold!=a.fold;te=~tr;Xt=X[tr].tocsr();Xe=X[te].tocsr()
    b0,cert=P.fit(Xt,y[tr])
    b,c,wb,wc=weights(F.block(geo),J.section_clusters(g,sections))
    ew=1/np.bincount(g)[g]
    rows=[];certs=[]
    for rep in range(NBOOT+1):
        w=np.ones(len(y)) if rep==0 else wb[rep-1,b]*wc[rep-1,c]
        if rep==0:
            beta=b0;diag=dict(valid=True,gap=cert["gap_per_record"],iterations=cert["iterations"])
        else:beta,diag=weighted_fit(Xt,y[tr],w[tr],b0)
        certs.append(dict(fold=a.fold,replicate=rep,**diag))
        if diag["valid"]:
            dd=P.derivatives(beta,info,te,expit(Xe@beta))
            for mode,weight in (("record",w[te]),("equal_taxon",w[te]*ew[te])):
                v=weight@dd
                rows.extend(dict(fold=a.fold,replicate=rep,weight=mode,term=term,
                     numerator=float(v[j]),denominator=float(weight.sum()))
                     for j,term in enumerate(P.TERMS))
        if rep%20==0:print("REFIT_CHECKPOINT",a.fold,rep,diag,flush=True)
    a.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(a.out/"moments.csv",index=False)
    pd.DataFrame(certs).to_csv(a.out/"certificates.csv",index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(fold=a.fold,replicates=NBOOT,records=len(y),taxa=len(keys),
        train=int(tr.sum()),test=int(te.sum()),geographic_blocks=int(b.max()+1),taxonomic_clusters=int(c.max()+1),
        seed=SEED,aggregate_only=True),indent=2)+"\n")

def summarize(root,out,reference):
    folders=[root/f"v143-probability-refit-fold-{i}" for i in range(3)]
    cert=pd.concat([pd.read_csv(p/"certificates.csv") for p in folders],ignore_index=True)
    mom=pd.concat([pd.read_csv(p/"moments.csv") for p in folders],ignore_index=True)
    for i,p in enumerate(folders):
        r=json.loads((p/"receipt.json").read_text())
        assert (r["fold"],r["replicates"],r["records"],r["taxa"],r["seed"])==(i,NBOOT,157822,242,SEED)
    assert len(cert)==3*(NBOOT+1) and not cert.duplicated(["fold","replicate"]).any()
    assert not mom.duplicated(["fold","replicate","weight","term"]).any()
    valid=cert.groupby("replicate").valid.all()
    assert len(valid)==NBOOT+1 and bool(valid.loc[0])
    assert len(mom)==20*int(cert.valid.sum())
    point=mom.loc[mom.replicate==0].groupby(["weight","term"])[["numerator","denominator"]].sum()
    point=point.numerator/point.denominator
    ref=pd.read_csv(reference).set_index(["weight","term"]).estimate
    assert len(point)==len(ref)==20
    err=float(np.max(np.abs(point-ref)))
    if err>2e-6:raise ValueError(f"BASELINE_REPLAY_FAILED {err}")
    ids=valid.index[valid & (valid.index>0)]
    tab=mom[mom.replicate.isin(ids)].groupby(["replicate","weight","term"])[["numerator","denominator"]].sum()
    v=(tab.numerator/tab.denominator).unstack(["weight","term"])
    if len(ids)>=.95*NBOOT:
        lo=v.quantile(.025);hi=v.quantile(.975)
    else:
        lo=hi=pd.Series(np.nan,index=point.index)
    rows=[dict(weight=k[0],term=k[1],estimate=float(p),refit_lo=float(lo[k]),refit_hi=float(hi[k]),
               valid=len(ids),planned=NBOOT) for k,p in point.items()]
    out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(out/"refit_intervals.csv",index=False)
    cert.to_csv(out/"certificates.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(status="REFIT_INTERVALS_COMPLETE" if len(ids)>=.95*NBOOT else "REFIT_SUPPORT_FAILED",
        baseline_max_error=err,valid=int(len(ids)),planned=NBOOT,folds=3,
        interpretation="conditional positive cluster multiplier training-plus-evaluation sensitivity; not calibrated confidence coverage; no new p values"),indent=2)+"\n")
    print("REFIT_RESULTS_BEGIN\n"+pd.DataFrame(rows).to_csv(index=False)+"REFIT_RESULTS_END",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--source",type=Path);p.add_argument("--receipt",type=Path)
    p.add_argument("--fold",type=int,choices=range(3));p.add_argument("--out",type=Path)
    p.add_argument("--summarize",type=Path);p.add_argument("--reference",type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    elif a.summarize is not None:summarize(a.summarize,a.out,a.reference)
    else:evaluate(a)
