"""Native S1 point-level hierarchical seasonal field; aggregate outputs only."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import cg
from analysis.v5 import part1_matched_seasonal_hierarchy as H
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J

MODELS=("space_calendar","annual","observed_month","annual_plus_deviation")
CONTRASTS=((0,1),(0,2),(1,2),(1,3),(0,3))
LABELS=MODELS+("gain_annual_over_base","gain_monthly_over_base","gain_monthly_over_annual",
               "gain_deviation_over_annual","gain_joint_over_base")
WEIGHTS=("observer","record")
TRAITS=("joint",)+H.TRAITS
SEED=20261210
BOOT=399
SC=[
    np.array([86.627773862396,15108.85937293037,15.208430058058257]),
    np.array([80.92529089994608,5814.400537141286,9.688579995667034]),
    np.array([72.57813529849862,24.181871830597025,1.024468170410951]),
    np.array([40.74375173475577,11.186967902031052,0.13469279827062752])]

def obs_fold(users):
    return np.array([int.from_bytes(hashlib.sha256((str(u)+"|V19-20261209").encode()).digest()[:8],"little")%2
                     for u in users],int)

def row_weights(d,mode,train=False):
    w=H.observation_weights(d,mode)
    total=len(d) if mode=="record" else len(d[["accepted_key","user_id"]].drop_duplicates())
    w=w/w.sum()
    return w*total if train else w

def base_design(geo,z,g):
    n=len(g);ng=int(g.max())+1
    I=sparse.csr_matrix((np.ones(n),(np.arange(n),g)),shape=(n,ng))
    b1=F.field(geo);b2=J.fine_field(geo)
    return sparse.hstack([sparse.csr_matrix(np.column_stack([np.full(n,4.),z[:,6:18]])),
        1.5*I,.8*b1,.8*b2,.8*J.crossed_basis(b1,g),.8*J.crossed_basis(b2,g)],format="csr")

def climate_design(a,g,tr,w):
    # Training-only within/between taxon decomposition. Unseen taxa have no
    # estimated mean and are never included in validation support.
    ng=int(g.max())+1;p=a.shape[1]
    mass=np.bincount(g[tr],weights=w,minlength=ng)
    mu=np.column_stack([np.bincount(g[tr],weights=w*a[tr,j],minlength=ng) for j in range(p)])
    np.divide(mu,mass[:,None],out=mu,where=mass[:,None]>0)
    between=mu[g];within=a-between
    n=len(g)
    ix=(g[:,None]*p+np.arange(p)).ravel()
    dev=sparse.csr_matrix((within.ravel(),(np.repeat(np.arange(n),p),ix)),shape=(n,ng*p))
    np.testing.assert_allclose(np.column_stack([np.bincount(g[tr],weights=w*within[tr,j],minlength=ng) for j in range(p)]),
                               0,atol=1e-7)
    return sparse.hstack([sparse.csr_matrix(within),sparse.csr_matrix(between),.35*dev],format="csr")

def ridge(X,y,w):
    q=X.multiply(np.sqrt(w)[:,None]).tocsr()
    G=(q.T@q).tocsr()+sparse.eye(X.shape[1],format="csr")
    rhs=np.asarray(X.T@(w[:,None]*y))
    s=1/np.sqrt(G.diagonal())
    Q=G.multiply(s[:,None]).multiply(s[None,:]).tocsr()
    ans=[];steps=[];status=[]
    for j in range(y.shape[1]):
        it=[0]
        def count(_):it[0]+=1
        b,info=cg(Q,s*rhs[:,j],rtol=1e-11,atol=1e-12,maxiter=4000,callback=count)
        ans.append(s*b);steps.append(it[0]);status.append(int(info))
    b=np.column_stack(ans)
    grad=G@b-rhs
    relative=float(np.max(abs(grad))/max(1.,np.max(abs(rhs))))
    ok=bool(np.isfinite(b).all() and relative<=1e-8)
    return b,dict(certified=ok,relative_gradient=relative,max_iterations=max(steps),
        cg_status=";".join(map(str,status)),train_weight_sum=float(w.sum()),parameters=int(b.size))

def fit_models(base,z,g,d,tr,weight,tests):
    w=row_weights(d.loc[tr],weight,True);y=z[:,-3:]
    A=z[:,:3];D=z[:,3:6]
    mats=(None,A,A+D,np.column_stack([A,D]))
    fit=[];diag=[];pred=[]
    for name,a in zip(MODELS,mats):
        X=base if a is None else sparse.hstack([base,climate_design(a,g,tr,w)],format="csr")
        b,rec=ridge(X[tr],y[tr],w)
        diag.append(dict(model=name,train_records=int(tr.sum()),train_taxa=len(np.unique(g[tr])),**rec))
        fit.append(b)
        pred.append(X[tests]@b if tests.any() and rec["certified"] else None)
        print("FIT",weight,name,rec,flush=True)
    return fit,diag,pred

def support_cases(g,block,fold,half,u):
    cases=[]
    for k in np.unique(fold):
        tr=[(fold!=k)&(half!=h) for h in (0,1)]
        eligible=[]
        for t in np.unique(g[fold==k]):
            if not all(len(np.unique(u[a&(g==t)]))>=20 and len(np.unique(block[a&(g==t)]))>=2 for a in tr):
                continue
            for b in np.unique(block[(fold==k)&(g==t)]):
                ix=(fold==k)&(g==t)&(block==b)
                if all((ix&(half==h)).sum()>=20 and len(np.unique(u[ix&(half==h)]))>=8 for h in (0,1)):
                    eligible.append((int(t),int(b)))
        keep=np.zeros(len(g),bool)
        for t,b in eligible:keep|=(g==t)&(block==b)&(fold==k)
        for h in (0,1):
            te=keep&(half==h)
            assert not set(u[tr[h]])&set(u[te]) and not set(block[tr[h]])&set(block[te])
            cases.append((int(k),h,tr[h],te))
    return cases

def contrasts(a):
    return np.concatenate([a,np.stack([a[:,i]-a[:,j] for i,j in CONTRASTS],axis=1)],axis=1)

def score_summary(loss,d,block,weight):
    assert len(d)==len(loss)==len(block)
    w=row_weights(d,weight)
    ids,iv=np.unique(block,return_inverse=True)
    a=contrasts(loss)
    sums=np.stack([np.einsum("i,ijk->jk",w[iv==j],a[iv==j]) for j in range(len(ids))])
    mass=np.bincount(iv,weights=w)
    point=sums.sum(0)
    if len(ids)>=8:
        rng=np.random.default_rng(SEED)
        q=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)
        res=np.einsum("ib,bjk->ijk",q,sums)/(q@mass)[:,None,None]
        ci=np.quantile(res,[.025,.975],axis=0)
    else:ci=np.full((2,len(LABELS),4),np.nan)
    np.testing.assert_allclose(point[:,0],point[:,1:].sum(1),atol=1e-10)
    return point,ci,len(ids)

def summarize_coeff(fit,diag,ng,weight):
    ans=[]
    for name,b,rec in zip(MODELS[1:],fit[1:],diag[1:]):
        axes=H.AXES if name!="annual_plus_deviation" else tuple("annual_"+a for a in H.AXES)+tuple("deviation_"+a for a in H.AXES)
        p=len(axes);c=b[-(2+ng)*p:]
        within,between=c[:p],c[p:2*p];dev=c[2*p:].reshape(ng,p,3)*.35
        for i,ax in enumerate(axes):
            for j,t in enumerate(H.TRAITS):
                local=within[i,j]+dev[:,i,j]
                ans.append(dict(weight=weight,model=name,axis=ax,trait=t,certified=rec["certified"],
                    within_common=within[i,j],among_taxon_mean=between[i,j],
                    taxon_slope_mean=float(local.mean()),taxon_slope_q05=float(np.quantile(local,.05)),
                    taxon_slope_q95=float(np.quantile(local,.95))))
    return ans

def extrapolation(z,g,tr,te):
    a=np.column_stack([z[:,:3],z[:,:3]+z[:,3:6]])
    out=np.zeros(te.sum(),bool)
    gt=g[te];b=a[te]
    for t in np.unique(gt):
        v=a[tr&(g==t)];take=gt==t
        assert len(v)
        out[take]=np.any((b[take]<v.min(0)-1e-10)|(b[take]>v.max(0)+1e-10),axis=1)
    return out

def run(d,z):
    geo=d[["latitude","longitude"]].to_numpy(float)
    g=pd.factorize(d.accepted_key,sort=True)[0];ng=len(np.unique(g))
    u=d.user_id.astype(str).to_numpy();block=F.block(geo);fold=F.folds(geo);half=obs_fold(u)
    base=base_design(geo,z,g);cases=support_cases(g,block,fold,half,u)
    out={k:[] for k in ("coefficients","scores","support","fit_diagnostics","fold_support")}
    for weight in WEIGHTS:
        full=np.ones(len(d),bool);none=~full
        b,di,_=fit_models(base,z,g,d,full,weight,none)
        out["coefficients"]+=summarize_coeff(b,di,ng,weight)
        out["fit_diagnostics"] += [dict(weight=weight,fold=-1,half=-1,**q) for q in di]
        all_loss=[];all_ix=[];all_extra=[]
        for k,h,tr,te in cases:
            n=int(te.sum())
            if not n:
                out["fold_support"].append(dict(weight=weight,fold=k,half=h,eligible_records=0,scored_records=0,status="no_support"))
                continue
            b,di,p=fit_models(base,z,g,d,tr,weight,te)
            out["fit_diagnostics"] += [dict(weight=weight,fold=k,half=h,**q) for q in di]
            ok=all(q["certified"] for q in di)
            out["fold_support"].append(dict(weight=weight,fold=k,half=h,eligible_records=n,
                scored_records=n if ok else 0,status="complete" if ok else "numerical_gate"))
            if not ok:continue
            e=np.stack([(v-z[te,-3:])**2 for v in p],axis=1)
            all_loss.append(np.concatenate([e.sum(2,keepdims=True),e],axis=2))
            all_ix.append(np.flatnonzero(te));all_extra.append(extrapolation(z,g,tr,te))
        if all_ix:
            ix=np.concatenate(all_ix);loss=np.concatenate(all_loss);extra=np.concatenate(all_extra)
            assert len(np.unique(ix))==len(ix)
            q=d.iloc[ix].copy();nb=len(np.unique(block[ix]));point,ci,_=score_summary(loss,q,block[ix],weight)
            w=row_weights(q,weight)
            nt=q.accepted_key.nunique();ne=int(extra.sum());ex=float(w@extra)
        else:
            ix=np.array([],int);nb=nt=ne=0;ex=np.nan
            point=np.full((len(LABELS),4),np.nan);ci=np.full((2,len(LABELS),4),np.nan)
        out["support"].append(dict(weight=weight,full_records=len(d),full_taxa=ng,
            prefit_eligible_records=sum(int(te.sum()) for _,_,_,te in cases),
            scored_records=len(ix),scored_taxa=nt,scored_blocks=nb,extrapolated_records=ne,
            weighted_extrapolated_fraction=ex))
        for j,name in enumerate(LABELS):
            for l,t in enumerate(TRAITS):
                out["scores"].append(dict(weight=weight,model_or_gain=name,trait=t,estimate=point[j,l],
                    lo=ci[0,j,l],hi=ci[1,j,l],records=len(ix),taxa=nt,blocks=nb,
                    status="conditional_pointwise" if nb>=8 else ("descriptive" if nb else "insufficient_support")))
    return out

def self_test():
    rng=np.random.default_rng(3);n=240;g=np.repeat(np.arange(4),60);a=rng.normal(size=(n,3))
    tr=np.arange(n)%3!=0;w=np.ones(tr.sum())
    D=climate_design(a,g,tr,w).toarray()
    assert np.allclose(D[:,:3]+D[:,3:6],a)
    q=rng.normal(size=(n,6));y=rng.normal(size=(n,3));w=rng.uniform(.1,2,n)
    b,rec=ridge(sparse.csr_matrix(q),y,w)
    ref=np.linalg.solve(q.T@(w[:,None]*q)+np.eye(6),q.T@(w[:,None]*y))
    np.testing.assert_allclose(b,ref,atol=1e-9);assert rec["certified"]
    d=pd.DataFrame(dict(accepted_key=g,user_id=np.arange(n),obs_id=np.arange(n)))
    wt=row_weights(d,"observer");np.testing.assert_allclose(np.bincount(g,weights=wt),.25)
    e=rng.random((n,4,3));loss=np.concatenate([e.sum(2,keepdims=True),e],axis=2)
    p,c,nb=score_summary(loss,d,np.arange(n)%12,"observer");assert nb==12 and np.isfinite(c).all()
    np.testing.assert_allclose(p[4],p[0]-p[1],atol=1e-10)
    # Independent observer halves, two training blocks and heldout support.
    gg=np.zeros(240,int);bl=np.repeat(np.arange(6),40);fo=bl%3;h=np.tile(np.repeat([0,1],20),6);u=np.arange(240)
    cases=support_cases(gg,bl,fo,h,u)
    assert sum(te.sum() for _,_,_,te in cases)==240
    print("PASS exact sparse ridge, train-only taxon centering, support and score identities")

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","metadata","out","climate-cache"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:self_test();return
    if any(v is None for v in (a.source,a.receipt,a.metadata,a.out,a.climate_cache)):p.error("source/receipt/metadata/out/climate-cache required")
    d,prov=H.load(a.source,a.receipt,a.metadata);d,x,m,y,coverage=H.climate(d,a.climate_cache)
    assert (len(d),d.accepted_key.nunique())==(157821,242)
    for actual,expected in zip(H.scale(d,x),SC):
        np.testing.assert_allclose(actual,expected,rtol=1e-9,atol=1e-9)
    z=H.values(d,x,m,y,SC);out=run(d,z)
    a.out.mkdir(parents=True,exist_ok=False)
    for k,rows in out.items():
        tab=pd.DataFrame(rows)
        assert not set(tab)&{"accepted_key","obs_id","user_id","latitude","longitude","block","cell"}
        tab.to_csv(a.out/(k+".csv"),index=False)
        if k in ("scores","support"):print(tab.to_string(index=False),flush=True)
    pd.DataFrame([coverage]).to_csv(a.out/"coverage.csv",index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=prov,coverage=coverage,
        S1_scale=[v.tolist() for v in SC],source_S1_artifact=16376480521,models=MODELS,
        bootstrap=BOOT,geographic_cell_aggregation=False,aggregate_only=True,
        all_fits_certified=all(v["certified"] for v in out["fit_diagnostics"]),
        estimand="point-level hierarchical regularized association and conditional heldout absolute prediction; not evolutionary or actual-weather response"),indent=2)+"\n")
if __name__=="__main__":main()
