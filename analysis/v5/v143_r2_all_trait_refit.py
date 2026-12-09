"""Training + evaluation multiplier refits of the frozen PR200 all-five models."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import logsumexp,softmax
from scipy.sparse.linalg import lsmr
from analysis.v5 import v143_r2_all_trait_distributions as D
from analysis.v5 import v143_orientation_probability as P
from analysis.v5 import v143_orientation_probability_refit as R
from analysis.v5.probability_distribution_pilot import cuts

N=R.NBOOT
SHARDS=4
W=("record","equal_taxon")
COLS=[f"e{i:03d}" for i in range(100)]
GAP=D.GAP

def norm(w,n):
    w=np.asarray(w,float)
    assert w.shape==(n,) and np.isfinite(w).all() and (w>0).all()
    return w*n/w.sum()

def weighted_mean(X,y,w,start,sq):
    n,p=X.shape;w=norm(w,n)
    inv=1/np.sqrt(1+np.asarray(sq.T@w).ravel())
    r=np.sqrt(w)
    A=sparse.vstack([X.multiply(r[:,None]).multiply(inv),sparse.diags(inv)],format="csr")
    q=lsmr(A,np.r_[r*y,np.zeros(p)],atol=1e-10,btol=1e-10,maxiter=3000,x0=start/inv)
    b=q[0]*inv
    grad=X.T@(w*(X@b-y))+b
    gap=float(grad@grad/(2*n))
    return b,dict(valid=bool(np.isfinite(b).all() and np.isfinite(gap) and gap<=GAP),
        gap=gap,iterations=int(q[2]),optimizer_success=int(q[1]) in (1,2))

def weighted_distribution(X,y,w,start,sq):
    n,p=X.shape;K=start.shape[1];w=norm(w,n)
    inv=1/np.sqrt(1+.25*np.asarray(sq.T@w).ravel())
    A=X.multiply(inv).tocsr();idx=np.arange(n)
    def fg(v):
        a=v.reshape(p,K);z=A@a;L=logsumexp(z,axis=1)
        b=a*inv[:,None]
        loss=w@(L-z[idx,y])+.5*np.sum(b*b)
        prob=np.exp(z-L[:,None]);prob[idx,y]-=1
        grad=A.T@(prob*w[:,None])+a*inv[:,None]**2
        return float(loss),grad.ravel()
    v=(start/inv[:,None]).ravel();total=0;gap=np.inf
    for budget in (160,320,720):
        opt=minimize(fg,v,jac=True,method="L-BFGS-B",
            options=dict(maxiter=budget,ftol=1e-13,gtol=1e-7,maxcor=12))
        v=opt.x;total+=int(opt.nit)
        grad=opt.jac.reshape(p,K)/inv[:,None]
        gap=float(np.sum(grad*grad)/(2*n))
        if np.isfinite(gap) and gap<=GAP:break
    b=v.reshape(p,K)*inv[:,None]
    return b,dict(valid=bool(np.isfinite(b).all() and np.isfinite(gap) and gap<=GAP),
        gap=gap,iterations=total,optimizer_success=bool(opt.success))

def baseline_cert(d):
    return dict(valid=True,gap=d["gap_per_record"],iterations=d["iterations"],
        optimizer_success=d["optimizer_success"])

def terms(trait,native):
    return [dict(trait=trait,endpoint="continuous_mean_z",q=0,cutoff=None,term=t,
        units="trait_SD_per_climate_SD") for t in P.TERMS]+[
        dict(trait=trait,endpoint="exceedance_probability",q=int(round(q*100)),cutoff=float(c),term=t,
            units="probability_per_climate_SD")
        for q,c in zip(D.Q,native,strict=True) for t in P.TERMS]

def evaluation(bm,bd,X,info,te,idx):
    mean=D.slopes(bm,info,te)[:,:,0]
    p=softmax(X@bd,axis=1)
    de=D.tail_derivatives(p,D.slopes(bd,info,te))[:,:,idx]
    out=np.column_stack([mean,de.transpose(0,2,1).reshape(len(mean),-1)])
    assert out.shape[1]==100 and np.isfinite(out).all()
    return out

def selftest():
    rng=np.random.default_rng(71);x=rng.normal(size=(500,4))
    X=sparse.csr_matrix(np.column_stack([np.ones(len(x)),x]));sq=X.power(2)
    z=rng.normal(size=len(x));y=rng.integers(0,4,size=len(x))
    m,_=D.mean_fit(X,z);b,_=D.distribution_fit(X,y,4)
    w=rng.exponential(size=len(x));v=norm(w,len(x))
    q,c=weighted_mean(X,z,w,m,sq)
    assert c["valid"]
    exact=np.linalg.solve((X.T@X.multiply(v[:,None])).toarray()+np.eye(5),X.T@(v*z))
    np.testing.assert_allclose(q,exact,atol=1e-6)
    a,c=weighted_distribution(X,y,np.ones(len(x)),b,sq)
    assert c["valid"]
    np.testing.assert_allclose(softmax(X@a,axis=1),softmax(X@b,axis=1),atol=.003,rtol=0)
    a,c=weighted_distribution(X,y,w,b,sq)
    assert c["valid"]
    pr=softmax(X@a,axis=1);pr[np.arange(len(y)),y]-=1
    grad=X.T@(pr*v[:,None])+a
    np.testing.assert_allclose(c["gap"],np.sum(grad*grad)/(2*len(y)),atol=1e-12)
    assert not np.allclose(a,b)
    ids=np.concatenate(np.array_split(np.arange(1,N+1),SHARDS))
    np.testing.assert_array_equal(ids,np.arange(1,N+1))
    print("PASS weighted mean, multinomial objective certificate and complete fixed shard partition",flush=True)

def run(a):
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
    Y=d[list(B.PHENOTYPE)].to_numpy(float)
    assert np.isfinite(Y).all() and int((Y[:,0]>90).sum())==48975
    j=D.TRAITS.index(a.trait);yr=Y[:,j];y=(yr-center[5+j])/sd[5+j]
    ew=1/np.bincount(g)[g]
    native=cuts(yr[:,None],D.Q,ew)[:,0]
    knots,idx=np.unique(native,return_inverse=True);K=len(knots)+1
    cats=np.searchsorted(knots,yr,side="right")
    _,X,info=J.hierarchy_design(geo,g,x,sections)
    assert X.shape[1]==18366 and int(np.sum(sections!="unmapped"))==100
    fold=F.folds(geo);tr=fold!=a.fold;te=~tr
    Xt=X[tr].tocsr();Xe=X[te].tocsr();sq=Xt.power(2)
    bm0,cm=D.mean_fit(Xt,y[tr])
    bd0,cd=D.distribution_fit(Xt,cats[tr],K)
    b,c,wb,wc=R.weights(F.block(geo),J.section_clusters(g,sections))
    stream=hashlib.sha256(wb.tobytes()+wc.tobytes()).hexdigest()
    reps=np.r_[0,np.array_split(np.arange(1,N+1),SHARDS)[a.shard]]
    rows=[];certs=[]
    for rep in reps:
        w=np.ones(len(d)) if rep==0 else wb[rep-1,b]*wc[rep-1,c]
        if rep==0:bm,bd=bm0,bd0;cm1,cd1=baseline_cert(cm),baseline_cert(cd)
        else:
            bm,cm1=weighted_mean(Xt,y[tr],w[tr],bm0,sq)
            bd,cd1=weighted_distribution(Xt,cats[tr],w[tr],bd0,sq)
        for endpoint,cert in (("mean",cm1),("distribution",cd1)):
            certs.append(dict(trait=a.trait,fold=a.fold,shard=a.shard,replicate=int(rep),endpoint=endpoint,**cert))
        if cm1["valid"] and cd1["valid"]:
            E=evaluation(bm,bd,Xe,info,te,idx)
            for weight,v in (("record",w[te]),("equal_taxon",w[te]*ew[te])):
                rows.append(dict(trait=a.trait,fold=a.fold,shard=a.shard,replicate=int(rep),weight=weight,
                    denominator=float(v.sum()),**dict(zip(COLS,v@E,strict=True))))
        if rep==0 or rep%10==0:print("REFIT",a.trait,a.fold,a.shard,int(rep),cm1,cd1,flush=True)
    a.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(a.out/"moments.csv",index=False)
    pd.DataFrame(certs).to_csv(a.out/"certificates.csv",index=False)
    rec=dict(trait=a.trait,fold=a.fold,shard=a.shard,records=len(d),taxa=len(keys),seed=R.SEED,
        stream_sha256=stream,replicates=[int(i) for i in reps],cutoffs=native.tolist(),
        train=int(tr.sum()),test=int(te.sum()),aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")

def summarize(root,reference,out):
    certs=[];mom=[];receipts=[]
    for t in D.TRAITS:
        for f in range(3):
            for s in range(SHARDS):
                path=root/f"r2-refit-{t}-{f}-{s}"
                r=json.loads((path/"receipt.json").read_text())
                ids=np.r_[0,np.array_split(np.arange(1,N+1),SHARDS)[s]]
                assert (r["trait"],r["fold"],r["shard"],r["records"],r["taxa"],r["seed"])==(t,f,s,157822,242,R.SEED)
                np.testing.assert_array_equal(r["replicates"],ids);receipts.append(r)
                c=pd.read_csv(path/"certificates.csv");m=pd.read_csv(path/"moments.csv")
                assert len(c)==2*len(ids) and not c.duplicated(["replicate","endpoint"]).any()
                assert set(c.replicate)==set(ids) and set(c.endpoint)=={"mean","distribution"}
                assert c.trait.eq(t).all() and c.fold.eq(f).all() and c.shard.eq(s).all()
                good=c.groupby("replicate").valid.all()
                assert bool(good.loc[0]) and c.loc[c.valid,"gap"].between(0,GAP).all()
                assert len(m)==2*int(good.sum()) and not m.duplicated(["replicate","weight"]).any()
                assert set(m.replicate)==set(good.index[good]) and set(m.weight)==set(W)
                assert m.trait.eq(t).all() and m.fold.eq(f).all() and m.shard.eq(s).all()
                assert np.isfinite(m[COLS+["denominator"]]).all().all() and (m.denominator>0).all()
                mom.append(m);certs.append(c)
    assert len({r["stream_sha256"] for r in receipts})==1
    m=pd.concat(mom,ignore_index=True);c=pd.concat(certs,ignore_index=True)
    # Every shard replays the same unweighted fit for a warm start.
    for _,g in m[m.replicate==0].groupby(["trait","fold","weight"]):
        assert len(g)==SHARDS
        v=g[COLS].to_numpy()/g.denominator.to_numpy()[:,None]
        np.testing.assert_allclose(v,np.broadcast_to(v[0],v.shape),atol=2e-6,rtol=0)
    m=m[(m.replicate!=0)|(m.shard==0)].copy()
    c0=c[(c.replicate!=0)|(c.shard==0)].copy()
    assert not c0.duplicated(["trait","fold","replicate","endpoint"]).any()
    assert len(c0)==3*3*(N+1)*2
    assert not m.duplicated(["trait","fold","replicate","weight"]).any()
    status=c0.groupby(["trait","replicate"]).valid.all().unstack("trait")
    common=status.index[status.all(axis=1)&(status.index>0)]
    assert status.loc[0].all()
    rows=[];allvals={};points={};maxerr=0
    for t in D.TRAITS:
        d=m[m.trait==t]
        ref=pd.read_csv(reference/f"v143-r2-marginal-{t}"/"effects.csv")
        rec=json.loads((reference/f"v143-r2-marginal-{t}"/"receipt.json").read_text())
        native=np.array(rec["original_cutpoints"])
        for r in receipts:
            if r["trait"]==t:np.testing.assert_allclose(r["cutoffs"],native,atol=1e-8,rtol=0)
        ts=pd.DataFrame(terms(t,native))
        ref["q"]=np.rint(ref["quantile"].fillna(0)*100).astype(int)
        ids=status.index[status[t]&(status.index>0)]
        assert len(ts)==100
        for w in W:
            u=d[(d.weight==w)&d.replicate.isin(np.r_[0,ids])]
            assert u.groupby("replicate").size().eq(3).all()
            agg=u.groupby("replicate")[COLS+["denominator"]].sum()
            v=agg[COLS].div(agg.denominator,axis=0)
            point=v.loc[0].to_numpy()
            rr=ts.merge(ref[ref.weight==w][["endpoint","q","term","estimate"]],on=["endpoint","q","term"],validate="one_to_one")
            assert len(rr)==100
            err=float(np.max(abs(point-rr.estimate.to_numpy())));maxerr=max(err,maxerr)
            if err>2e-6:raise RuntimeError(f"BASELINE_REPLAY_FAILED {t} {w} {err}")
            values=v.loc[ids].to_numpy()
            if len(ids)>=.95*N:lo,hi=np.quantile(values,[.025,.975],axis=0)
            else:lo=hi=np.full(100,np.nan)
            allvals[t,w]=v.loc[common].to_numpy();points[t,w]=point
            for k,z in enumerate(ts.to_dict("records")):
                rows.append(dict(**z,weight=w,estimate=float(point[k]),refit_lo=float(lo[k]),refit_hi=float(hi[k]),
                    valid=int(len(ids)),planned=N,index=k))
    for w in W:
        v=np.concatenate([allvals[t,w] for t in D.TRAITS],axis=1)
        point=np.concatenate([points[t,w] for t in D.TRAITS])
        width=np.full(300,np.nan)
        if len(common)>=.95*N:
            sd=v.std(0,ddof=1);nz=sd>1e-12
            if nz.any():
                crit=np.quantile(np.max(abs((v[:,nz]-point[nz])/sd[nz]),axis=1),.95)
                width[nz]=crit*sd[nz]
        for row in rows:
            if row["weight"]!=w:continue
            i=100*D.TRAITS.index(row["trait"])+row["index"]
            row.update(global_envelope_lo=float(row["estimate"]-width[i]),
                       global_envelope_hi=float(row["estimate"]+width[i]),common_valid=int(len(common)))
    assert len(rows)==600
    out.mkdir(parents=True,exist_ok=False)
    tab=pd.DataFrame(rows).drop(columns="index")
    tab.to_csv(out/"refit_intervals.csv",index=False)
    c.to_csv(out/"certificates.csv",index=False)
    pd.DataFrame(receipts).to_csv(out/"shard_receipts.csv",index=False)
    receipt=dict(status="R2_REFIT_COMPLETE" if len(common)>=.95*N else "R2_REFIT_COMMON_SUPPORT_FAILED",
        baseline_max_error=maxerr,planned=N,common_valid=int(len(common)),traits=list(D.TRAITS),
        trait_valid={t:int((status[t]&(status.index>0)).sum()) for t in D.TRAITS},shards=36,
        interpretation="fixed-frame positive cluster multiplier training and evaluation sensitivity; pointwise trait-valid and global common-valid max-deviation envelopes; not calibrated confidence or new P values")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("REFIT_RESULTS_BEGIN\n"+tab.to_csv(index=False)+"REFIT_RESULTS_END",flush=True)
    print("RECEIPT",json.dumps(receipt),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out","summarize","reference"):p.add_argument("--"+k,type=Path)
    p.add_argument("--trait",choices=D.TRAITS);p.add_argument("--fold",type=int,choices=range(3))
    p.add_argument("--shard",type=int,choices=range(SHARDS));a=p.parse_args()
    if a.self_test:selftest()
    elif a.summarize is not None:summarize(a.summarize,a.reference,a.out)
    else:run(a)
