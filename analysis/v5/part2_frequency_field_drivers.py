"""Full-range frequency-first driver comparison; protected S2, aggregate only."""
import argparse,json
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import logsumexp,softmax
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_climate_blind_spatial_atlas as A
from analysis.v5 import phenotype_probability_field as W
from analysis.v5 import phenotype_joint_dependence_field as J
from analysis.v5.part2_redistribution_mechanism_audit import exposure,EXPOSURES
from analysis.v5.part2_signed_reassembly_repeatability import bins,MARG

R,E=B.R,B.E
OUT=B.ROOT/"part2_frequency_field_drivers"
MODELS=("region","annual","monthly","space","space_annual","space_monthly")
CONTRASTS=((0,1),(0,2),(0,3),(3,4),(3,5),(1,2))
RANGES=("native","introduced")
EVENTS=tuple(t+"_"+k for t in ("angle","chroma","outline") for k in ("low","middle","high"))
METRICS=("joint_nll","joint_brier","marginal_brier")+EVENTS
SEED=20261210
BOOT=399
GAP=1e-4

def onehot(g,k):
    return sparse.csr_matrix((np.ones(len(g)),(np.arange(len(g)),g)),shape=(len(g),k))

def loss_gradient(X,y,w,b):
    z=X@b
    l=logsumexp(z,axis=1)
    prob=np.exp(z-l[:,None])
    prob[np.arange(len(y)),y]-=1
    loss=float(w@(l-z[np.arange(len(y)),y])+.5*np.sum(b*b))
    grad=X.T@(prob*w[:,None])+b
    return loss,grad

def fit(X,y,w):
    n,p=X.shape
    assert n==len(y)==len(w) and w.min()>0
    sw=float(w.sum())
    s=np.sqrt(1+.08*np.asarray(X.multiply(X).T@w).ravel())
    Z=X.multiply(1/s[None,:]).tocsr()
    def fg(v):
        t=v.reshape(p,27);b=t/s[:,None]
        z=Z@t;l=logsumexp(z,axis=1)
        q=np.exp(z-l[:,None]);q[np.arange(n),y]-=1
        val=float(w@(l-z[np.arange(n),y])+.5*np.sum(b*b))
        grad=Z.T@(q*w[:,None])+b/s[:,None]
        return val,grad.ravel()
    v=np.zeros(p*27);iters=0;gap=np.inf
    for step in (160,320,720):
        opt=minimize(fg,v,jac=True,method="L-BFGS-B",options=dict(maxiter=step,ftol=1e-13,gtol=1e-7,maxcor=12))
        v=opt.x;iters+=int(opt.nit)
        grad=opt.jac.reshape(p,27)*s[:,None]
        gap=float(np.sum(grad*grad)/(2*sw))
        if gap<=GAP:break
    b=v.reshape(p,27)/s[:,None]
    if not np.isfinite(b).all() or not np.isfinite(gap):raise ValueError("NONFINITE_FIT")
    return b,dict(certified=bool(gap<=GAP),gap_per_cell=gap,iterations=iters,train_cells=sw,
                  parameters=b.size,loss_per_cell=float(opt.fun/sw),optimizer_status=int(opt.status))

def climate_design(x,g,rg,train,w):
    nt=rg[train]==0
    if nt.sum()<20:raise ValueError("native training reference insufficient")
    a=x[train][nt];nw=w[nt]/w[nt].sum()
    mu=nw@a;sd=np.sqrt(nw@((a-mu)**2))
    assert np.isfinite(sd).all() and (sd>1e-8).all()
    z=(x-mu)/sd
    centers=np.zeros((g.max()+1,x.shape[1]))
    for k in np.unique(g[train]):
        ix=g[train]==k
        centers[k]=np.average(z[train][ix],axis=0,weights=w[ix])
    z=z-centers[g]
    p=sparse.csr_matrix(z)
    dev=sparse.csr_matrix(z*(rg[:,None]==1))
    return sparse.hstack([p,.35*dev],format="csr")

def design_fixed(geo,g,rg):
    base=sparse.hstack([sparse.csr_matrix(np.full((len(g),1),4.)),1.5*onehot(rg,2),1.5*onehot(g,g.max()+1)],format="csr")
    sp=sparse.hstack([.8*J.crossed_basis(W.field(geo),g),.8*J.crossed_basis(J.fine_field(geo),g)],format="csr")
    return base,sp

def fold_targets(g,bl,folds,h,u):
    cases=[];coverage=[]
    for k in range(W.NFOLD):
        tr=[np.flatnonzero((folds!=k)&(h!=j)) for j in (0,1)]
        for j in (0,1):
            assert len(set(u[tr[j]])&set(u[(folds==k)&(h==j)]))==0
        good=set()
        for s in np.unique(g[folds==k]):
            if all(len(set(bl[t][g[t]==s]))>=2 and len(set(u[t][g[t]==s]))>=20 for t in tr):good.add(s)
        target=[]
        for s in np.unique(g[folds==k]):
            for b in np.unique(bl[(g==s)&(folds==k)]):
                ix=np.flatnonzero((g==s)&(bl==b)&(folds==k))
                tt=[ix[h[ix]==j] for j in (0,1)]
                n=[len(set(u[t])) for t in tt]
                ok=s in good and min(n)>=8
                coverage.append((int(s),int(b),len(ix),bool(ok)))
                if ok:target.append((int(s),int(b),tt))
        if target:
            for j in (0,1):
                test=np.concatenate([t[2][j] for t in target])
                assert not set(bl[tr[j]])&set(bl[test])
                assert not set(u[tr[j]])&set(u[test])
            cases.append((k,tr,target))
    return cases,coverage

def per_row_loss(p,y):
    o=np.eye(27)[y];m=p@MARG;target=o@MARG
    a=(m-target)**2
    assert np.allclose(p.sum(1),1,atol=1e-10)
    return np.column_stack([-np.log(np.maximum(p[np.arange(len(y)),y],1e-300)),((p-o)**2).sum(1),a.mean(1),a])

def eval_fields(f,annual,monthly,y):
    geo=f[["latitude","longitude"]].to_numpy(float)
    rg=(f.range_state.to_numpy()=="introduced").astype(int)
    label=np.array([str(r)+":"+str(d) for r,d in zip(rg,f.tdwg1)])
    names,g=np.unique(label,return_inverse=True)
    bl=R.block(f);folds=W.folds(geo);u=f.user_id.astype(str).to_numpy();h=E.obs_fold(u)
    c=A.cellid(f.latitude,f.longitude,1)+64800*g
    base,sp=design_fixed(geo,g,rg)
    cases,coverage=fold_targets(g,bl,folds,h,u)
    rows=[];diag=[]
    for k,tr,targets in cases:
        by={}
        for half in (0,1):
            train=tr[half]
            test=np.concatenate([t[2][half] for t in targets])
            wt=A.localweights(c[train],u[train])*len(np.unique(c[train]))
            assert np.isclose(wt.sum(),len(np.unique(c[train])))
            ca=climate_design(annual,g,rg,train,wt)
            cm=climate_design(monthly,g,rg,train,wt)
            xs=[base,sparse.hstack([base,ca],format="csr"),sparse.hstack([base,cm],format="csr"),
                sparse.hstack([base,sp],format="csr"),sparse.hstack([base,sp,ca],format="csr"),sparse.hstack([base,sp,cm],format="csr")]
            pos=0;losses=[];freq=[]
            for name,x in zip(MODELS,xs):
                coef,z=fit(x[train],y[train],wt)
                diag.append(dict(fold=k,half=half,model=name,train_records=len(train),test_records=len(test),**z))
                print("fit",k,half,name,z,flush=True)
                p=softmax(x[test]@coef,axis=1)
                losses.append(per_row_loss(p,y[test]))
                freq.append(p@MARG)
            l=np.stack(losses,axis=1);m=np.stack([np.eye(27)[y[test]]@MARG,*freq],axis=1)
            for group,b,tt in targets:
                q=tt[half];n=len(q);w=A.localweights(c[q],u[q]);sl=slice(pos,pos+n)
                assert np.array_equal(q,test[sl])
                by.setdefault((group,b),[]).append((np.einsum("i,ijk->jk",w,l[sl]),np.einsum("i,ijk->jk",w,m[sl]),n))
                pos+=n
            assert pos==len(test)
        for (group,b),v in by.items():
            assert len(v)==2
            rows.append(dict(range_state=RANGES[int(names[group][0])],group=group,block=b,
                loss=np.mean([r[0] for r in v],axis=0),freq=np.mean([r[1] for r in v],axis=0),records=sum(r[2] for r in v)))
    cv=[]
    for i,name in enumerate(names):
        rr=[x for x in coverage if x[0]==i]
        cv.append(dict(range_state=RANGES[int(name[0])],TDWG1=name.split(":",1)[1],
             records_total=int((g==i).sum()),records_evaluated=sum(x[2] for x in rr if x[3]),
             blocks_total=len(rr),blocks_evaluated=sum(x[3] for x in rr)))
    return rows,diag,cv

def summarize(rows,certified):
    out=[];profile=[]
    bs=sorted(set(v["block"] for v in rows))
    # A shared global spatial-block resample, preserving each range's weight.
    loss=np.full((2,len(bs),len(MODELS),len(METRICS)),np.nan)
    freq=np.full((2,len(bs),1+len(MODELS),9),np.nan)
    present=np.zeros((2,len(bs)),bool);counts=np.zeros((2,len(bs)),int)
    for i,rg in enumerate(RANGES):
        for j,b in enumerate(bs):
            a=[v for v in rows if v["range_state"]==rg and v["block"]==b]
            if a:
                present[i,j]=True;counts[i,j]=sum(v["records"] for v in a)
                loss[i,j]=np.mean([v["loss"] for v in a],axis=0)
                freq[i,j]=np.mean([v["freq"] for v in a],axis=0)
    def calc(a,which,w):
        result=[]
        for i in which:
            v=present[i]&(w>0)
            if not v.any():return None
            result.append(np.average(a[i,v],axis=0,weights=w[v]))
        return np.mean(result,axis=0)
    def with_contrasts(a):
        return np.concatenate([a,np.stack([a[i]-a[j] for i,j in CONTRASTS])],axis=0)
    labels=MODELS+tuple(MODELS[i]+"_minus_"+MODELS[j] for i,j in CONTRASTS)
    for scope,which in (("native",[0]),("introduced",[1]),("equal_ranges",[0,1])):
        val=calc(loss,which,np.ones(len(bs))) if bs else None
        nblocks=int(present[which].any(0).sum());ns=counts[which].sum()
        status="insufficient_support";valid=0
        point=np.full((len(labels),len(METRICS)),np.nan);lo=point.copy();hi=point.copy()
        if val is not None:
            point=with_contrasts(val);status="descriptive_only"
            if all(present[i].sum()>=8 for i in which):
                rng=np.random.default_rng(SEED)
                keep=np.flatnonzero(present[which].any(0))
                draws=rng.multinomial(len(keep),np.ones(len(keep))/len(keep),size=BOOT)
                z=[]
                for draw in draws:
                    w=np.zeros(len(bs));w[keep]=draw
                    v=calc(loss,which,w)
                    if v is not None:z.append(with_contrasts(v))
                valid=len(z)
                if valid>=.95*BOOT:
                    lo,hi=np.quantile(z,[.025,.975],axis=0);status="conditional_pointwise"
            if not certified:status="numerical_provisional"
        for j,name in enumerate(labels):
            for k,m in enumerate(METRICS):
                out.append(dict(scope=scope,model_or_contrast=name,metric=m,records=int(ns),blocks=nblocks,
                    estimate=point[j,k],lo=lo[j,k],hi=hi[j,k],valid_bootstrap=valid,status=status))
    v=[calc(freq,[i],np.ones(len(bs))) if bs else None for i in (0,1)]
    for j,name in enumerate(("observed",)+MODELS):
        for k,e in enumerate(EVENTS):
            a=v[0][j,k] if v[0] is not None else np.nan;b=v[1][j,k] if v[1] is not None else np.nan
            obs=v[1][0,k]-v[0][0,k] if all(x is not None for x in v) else np.nan
            profile.append(dict(model=name,endpoint=e,native=a,introduced=b,delta=b-a,delta_minus_observed=b-a-obs))
    return out,profile

def self_test():
    rng=np.random.default_rng(3);x=sparse.csr_matrix(rng.normal(size=(90,4)));y=rng.integers(0,27,size=90)
    w=rng.uniform(.1,1,size=90);b=rng.normal(scale=.1,size=(4,27));d=rng.normal(size=b.shape)
    a,g=loss_gradient(x,y,w,b);eps=1e-6
    fd=(loss_gradient(x,y,w,b+eps*d)[0]-loss_gradient(x,y,w,b-eps*d)[0])/(2*eps)
    np.testing.assert_allclose(fd,np.sum(g*d),atol=1e-6)
    b,di=fit(x,y,w);assert di["certified"]
    p=softmax(x@b,axis=1);l=per_row_loss(p,y);assert l.shape==(90,12) and (l>=0).all()
    np.testing.assert_allclose(np.mean(l[:,3:],axis=1),l[:,2])
    # Both observer halves; support and strict target exclusion.
    g=np.zeros(12*20,int);bl=np.repeat(np.arange(12),20);h=np.tile(np.repeat([0,1],10),12)
    u=np.array([str(i) for i in range(len(g))]);fold=bl%3
    cases,cov=fold_targets(g,bl,fold,h,u)
    assert len(cases)==3 and sum(t[3] for t in cov)==12
    print("PASS weighted objective gradient, convergence, event scores and double holdout",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    sn,si=B.load(sp);f=pd.concat([sn,si],ignore_index=True)
    annual=f[B.CLIMATE].to_numpy(float);monthly,_=exposure(f)
    assert np.isfinite(annual).all() and np.isfinite(monthly).all(),"EXPOSURE_COHORT_CHANGED"
    z=f[B.TRAITS].to_numpy(float);cut=np.quantile(z[:len(sn)],[.2,.8],axis=0)
    y=np.argmax(bins(z,cut),axis=1)
    rows,di,cov=eval_fields(f,annual,monthly,y)
    cert=bool(di) and all(x["certified"] for x in di)
    scores,profile=summarize(rows,cert)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,items in (("scores",scores),("frequency_profile",profile),("fit_diagnostics",di),("coverage",cov)):
        df=pd.DataFrame(items);df["species"]=sp
        assert not set(df)&{"obs_id","user_id","latitude","longitude","block","cell","observer"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name=="scores":df=df[df.metric.isin(METRICS[:3])]
        print(name+"\n"+df.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,native=len(sn),introduced=len(si),
        trait_order=B.TRAITS,annual_axes=B.CLIMATE,monthly_axes=EXPOSURES,models=MODELS,folds=W.NFOLD,
        observer_halves=2,all_fits_certified=cert,bootstrap=BOOT,aggregate_only=True,climate_core_filter=False,
        limitation="conditional predictive associations, not causal attribution of regional shift"),indent=2)+"\n")
if __name__=="__main__":main()
