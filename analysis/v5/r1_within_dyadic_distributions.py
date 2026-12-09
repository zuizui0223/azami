"""Within-taxon R1: weighted observed distributions on exact V19 local support.
Two-stage regional dyadic GLS and taxon-slope covariance meta-analysis.
"""
import argparse,json
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.ndimage import gaussian_filter
from scipy.special import ndtri
from scipy.stats import qmc,t as student_t
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from analysis.v5 import r1_dyadic_spatial_phylogenetic as A

D=A.D;N=A.N;F=A.F;J=A.J
K=16;MIN_H=1.;MAX_H=100.;MIN_EFFECTIVE=4.;MAX_CANDIDATES=128;MAX_ANCHORS=64
H=D.H;Q=D.Q
MIN_TAXON=40;MIN_ANCHORS=8;MIN_DF=8
SEED=20261209
METRICS=N.METRICS
def chord(km):return 2*np.sin(np.asarray(km)/(2*F.EARTH))
def arc(d):return 2*F.EARTH*np.arcsin(np.clip(np.asarray(d)/2,0,1))

def farthest_candidates(geo):
    """Fixed maximin geographic support; outcome-free, one center per distinct
    coordinate. No claim that anchor density represents occupied range area."""
    v=np.unique(geo,axis=0)
    xyz=F.unit(v)
    if not len(v):return v
    center=xyz.mean(0)
    k=int(np.argmax(xyz@center))
    nearest=np.full(len(v),np.inf)
    ids=[]
    for _ in range(min(len(v),MAX_CANDIDATES)):
        ids.append(k)
        nearest=np.minimum(nearest,np.sum((xyz-xyz[k])**2,axis=1))
        nearest[ids]=-1
        k=int(np.argmax(nearest))
    return v[ids]

def weighted_median(x,w):
    ans=[]
    for j in range(x.shape[1]):
        ix=np.argsort(x[:,j],kind="stable")
        a=np.cumsum(w[ix]);p=np.searchsorted(a,.5*a[-1])
        ans.append(x[ix[min(p,len(ix)-1)],j])
    return np.asarray(ans)

def anchors_for_taxon(geo,x,y,residual,fold):
    """Adaptive local Wendland empirical measure. Radius depends on the
    16th nearest observation, bounded to 1..100 km; effective support >=4.
    It is distinct from the fitted 900/2000-km spatial mean field.
    """
    xyz=F.unit(geo);tree=cKDTree(xyz);out=[]
    for a in farthest_candidates(geo):
        z=F.unit(a[None,:])[0]
        distance,_=tree.query(z,k=min(K,len(geo)))
        h=float(np.clip(1.5*arc(np.max(distance)),MIN_H,MAX_H))
        radius=float(chord(h))
        ix=np.asarray(tree.query_ball_point(z,radius),int)
        u=np.linalg.norm(xyz[ix]-z,axis=1)/radius
        use=u<1
        ix=ix[use];u=u[use]
        if len(ix)<4:continue
        w=(1-u)**4*(1+4*u);w=w/w.sum()
        eff=float(1/(w@w))
        if eff<MIN_EFFECTIVE:continue
        folds=np.unique(fold[ix])
        out.append(dict(ix=ix,w=w,h=h,eff=eff,geo=a,x=weighted_median(x[ix],w),
                        med=weighted_median(y[ix],w),rmed=weighted_median(residual[ix],w),
                        fold=int(folds[0]) if len(folds)==1 else -1))
        if len(out)==MAX_ANCHORS:break
    return out

def weighted_hdr(z,w0,step):
    # Trilinear deposition on a common feature-space lattice, then Gaussian smoothing.
    u=z/step; b=np.floor(u).astype(np.int64); f=u-b
    sig=H/step;pad=int(np.ceil(4*sig))+1
    lo=b.min(0)-pad;hi=b.max(0)+pad+2
    shape=tuple(hi-lo)
    if np.prod(shape,dtype=np.int64)>30_000_000:raise ValueError("feature lattice exceeds fixed memory gate")
    p=np.zeros(shape,dtype=np.float64)
    for o in product((0,1),repeat=3):
        o=np.array(o);idx=b+o-lo
        w=np.prod(np.where(o,f,1-f),axis=1)*w0
        np.add.at(p,tuple(idx.T),w)
    np.testing.assert_allclose(p.sum(),1.,atol=1e-10)
    p=gaussian_filter(p,sigma=sig,mode="constant",truncate=4.)
    np.testing.assert_allclose(p.sum(),1.,atol=1e-8)
    v=np.sort(p.ravel())[::-1];th=v[np.searchsorted(np.cumsum(v),Q)]
    mask=p>=th
    mass=float(p[mask].sum());assert mass>=Q-1e-10 and th>0
    return dict(lo=lo,hi=hi,p=p.astype(np.float32),mask=mask,n=int(mask.sum()),mass=mass)

def anchor_weights(anchors,n):
    rr=np.concatenate([np.full(len(a["ix"]),j) for j,a in enumerate(anchors)])
    cc=np.concatenate([a["ix"] for a in anchors]);vv=np.concatenate([a["w"] for a in anchors])
    W=sparse.csr_matrix((vv,(rr,cc)),shape=(len(anchors),n))
    np.testing.assert_allclose(np.asarray(W.sum(1)).ravel(),1,atol=1e-12)
    return W

def banks():
    return [ndtri(np.clip(qmc.Sobol(d=5,scramble=True,seed=s).random_base2(D.M),1e-12,1-1e-12))/(np.sqrt(2)*H)
            for s in D.SEEDS]

def weighted_gram(x,W,omega):
    # Accumulate all original weighted records in bounded memory.
    feat=np.zeros((W.shape[0],2*len(omega)))
    for j in range(0,len(x),256):
        z=x[j:j+256]@omega.T;w=W[:,j:j+256]
        feat[:,:len(omega)]+=w@np.cos(z)
        feat[:,len(omega):]+=w@np.sin(z)
    feat/=np.sqrt(len(omega))
    return feat@feat.T

def exact_weighted(a,b,x):
    d=cdist(x[a["ix"]],x[b["ix"]],"sqeuclidean")
    return float(a["w"]@np.exp(-d/(4*H*H))@b["w"])

def region_data(t,anchors,omega,rng):
    x=t["z"][:,:5];y=t["z"][:,5:];geo=t["geo"]
    W=anchor_weights(anchors,len(x));k=len(anchors)
    g1,g2=[weighted_gram(x,W,o) for o in omega]
    C,_,_=D.normalized((g1+g2)/2);C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2)
    coords=np.stack([a["geo"] for a in anchors]);h=np.array([a["h"] for a in anchors])
    i,j=np.triu_indices(k,1)
    km=arc(np.linalg.norm(F.unit(coords)[i]-F.unit(coords)[j],axis=1))
    valid=km>h[i]+h[j]+1e-8
    i,j,km=i[valid],j[valid],km[valid]
    if len(i)<MIN_DF+2 or len(np.unique(np.r_[i,j]))<MIN_ANCHORS:return None
    for a,b in zip(i,j,strict=True):
        assert not np.intersect1d(anchors[a]["ix"],anchors[b]["ix"]).size
    hdr=[weighted_hdr(y[a["ix"]],a["w"],.25) for a in anchors]
    Y=np.array([D.trait_pair(hdr[a],hdr[b])[:2] for a,b in zip(i,j,strict=True)])
    # Direct exact audit for a predetermined small sample of eligible pairs.
    small=np.flatnonzero([max(len(anchors[a]["ix"]),len(anchors[b]["ix"]))<=64 for a,b in zip(i,j)])
    sample=rng.choice(small,min(8,len(small)),replace=False)
    errors=[]
    for q in sample:
        a,b=anchors[i[q]],anchors[j[q]]
        true=exact_weighted(a,b,x)/np.sqrt(exact_weighted(a,a,x)*exact_weighted(b,b,x))
        errors.append(float(C[i[q],j[q]]-true))
    B1=W@F.field(geo);B2=W@J.fine_field(geo)
    sp=A.norm_kernel(.5*A.norm_kernel((B1@B1.T).toarray())+.5*A.norm_kernel((B2@B2.T).toarray()))
    L=W.multiply(1/np.sqrt(np.asarray(W.power(2).sum(1)).ravel())[:,None]).tocsr()
    share=(L@L.T).toarray()
    eff=np.array([a["eff"] for a in anchors])
    nuisance=np.column_stack([np.ones(len(i)),A.scale(np.log(np.minimum(eff[i],eff[j]))),
        A.scale(np.log(np.maximum(eff[i],eff[j]))),A.scale(np.log1p(km/100)),
        A.scale(np.log(np.minimum(h[i],h[j]))),A.scale(np.log(np.maximum(h[i],h[j])))])
    return dict(i=i,j=j,k=k,C=C[i,j],Y=Y,nuisance=nuisance,kernels=[np.eye(k),sp,share],
        errors=errors,bank_sum=float(np.abs(C1[i,j]-C2[i,j]).sum()),n_pairs=len(i))

def compress_graph(X,y,i,j,k):
    # Exact incidence compression on arbitrary (possibly disconnected) dyads.
    n,p=X.shape;Z=np.eye(k)[i]+np.eye(k)[j]
    eig,U=np.linalg.eigh(Z.T@Z);keep=eig>1e-10*max(1,eig[-1])
    U=U[:,keep];r=np.sqrt(eig[keep]);basis=(Z@U)/r
    T=np.column_stack([X,y]);u=basis.T@T;outside=T.T@T-u.T@u
    return dict(n=n,p=p,k=len(r),U=u,outside=(outside+outside.T)/2,half=r[:,None]*U.T)

def opt(fun,n):
    opts=[minimize(fun,np.full(n,s),jac=True,method="L-BFGS-B",bounds=[A.BOUNDS]*n,
        options=dict(maxiter=400,ftol=1e-12,gtol=1e-6,maxls=40)) for s in (-3.,-7.)]
    best=min(opts,key=lambda x:x.fun);val,g=fun(best.x);pg=g.copy()
    pg[(best.x<=A.BOUNDS[0]+1e-6)&(g>0)]=0;pg[(best.x>=A.BOUNDS[1]-1e-6)&(g<0)]=0
    gap=float(abs(opts[0].fun-opts[1].fun));pmax=float(np.max(abs(pg)))
    return best.x,dict(gate=bool(all(x.success for x in opts) and gap<=.05 and pmax<=.05),
        gap=gap,projected_gradient=pmax,boundary=bool(np.any((best.x<=A.BOUNDS[0]+1e-5)|(best.x>=A.BOUNDS[1]-1e-5))),
        iterations=int(sum(x.nit for x in opts)))

def common_fit(items):
    # Shared variance ratios; separate intercept, slope, nuisance and residual
    # variance for every taxon. Component rank screened on the common graph.
    vec=np.stack([np.concatenate([h[q].ravel() for _,h in items]) for q in range(3)])
    if np.linalg.matrix_rank(vec/np.linalg.norm(vec,axis=1)[:,None],tol=1e-9)<3:
        raise ValueError("local covariance rank failure")
    def fun(log):
        v=0.;g=np.zeros(3)
        for d,h in items:
            a,b=A.profile(d,h,log);v+=a;g+=b
        return v,g
    log,diag=opt(fun,3)
    o=[A.profile(d,h,log,True) for d,h in items]
    return log,diag,np.array([v["beta"][-1] for v in o]),np.array([v["se"]**2 for v in o])

def meta_fit(b,v,K):
    # Conditional known first-stage variances plus slope heterogeneity kernels.
    n=len(b);one=np.ones(n);scale=float(np.median(v));assert scale>0
    z=np.eye(n)-np.ones((n,n))/n
    C=[z@c@z for c in K]
    q=np.stack([c.ravel() for c in C])
    norms=np.linalg.norm(q,axis=1)
    if np.any(norms<=1e-12) or np.linalg.matrix_rank(q/norms[:,None],tol=1e-9)<len(K):
        raise ValueError("meta covariance rank failure")
    def profile(log,details=False):
        r=scale*np.exp(log);V=np.diag(v)
        for a,c in zip(r,K,strict=True):V+=a*c
        cf=cho_factor(V,lower=True);a=cho_solve(cf,one);den=one@a
        beta=float(a@b/den);e=b-beta;u=cho_solve(cf,e)
        val=float(np.log(np.diag(cf[0])).sum()+.5*np.log(den)+.5*e@u)
        if details:return beta,float(np.sqrt(1/den)),r
        P=cho_solve(cf,np.eye(n))-np.outer(a,a)/den
        return val,np.array([.5*s*(np.sum(P*c)-u@c@u) for s,c in zip(r,K,strict=True)])
    log,diag=opt(profile,len(K));beta,se,r=profile(log,True)
    return beta,se,r,diag

def meta_report(b,v,lab,space,pat,panel,metric):
    k=len(b);row=dict(panel=panel,metric=metric,taxa=k,mean_unweighted=float(b.mean()) if k else np.nan,
        positive_taxa=int((b>0).sum()),negative_taxa=int((b<0).sum()),status="insufficient_support")
    comps=[]
    if k<10:return row,comps
    S=A.section_kernel(lab);ks=["taxon","space"];K=[np.eye(k),A.norm_kernel(space)]
    if S is not None:ks.append("section");K.append(S)
    if pat is not None:ks.append("phylogeny");K.append(A.phy_kernel(pat))
    blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(lab)])
    groups=np.unique(blocks)
    row.update(mapped_taxa=int((lab!="unmapped").sum()),blocks=len(groups),components=";".join(ks))
    try:
        p,se,r,diag=meta_fit(b,v,K)
        row.update(beta=p,model_se=se,model_lo=p-1.96*se if diag["gate"] else np.nan,
            model_hi=p+1.96*se if diag["gate"] else np.nan,**diag)
        vals=[]
        if diag["gate"] and len(groups)>=8:
            for s in groups:
                use=blocks!=s
                if use.sum()<5:continue
                try:
                    # Keep kernel units; skip only covariance components that
                    # become identically zero on a deletion, not by outcome.
                    kk=[c[np.ix_(use,use)] for c in K]
                    kk=[c for c in kk if np.trace(c)>1e-12]
                    z,_,_,d=meta_fit(b[use],v[use],kk)
                    if d["gate"]:vals.append(z)
                except (ValueError,np.linalg.LinAlgError):pass
        row["valid_deletions"]=len(vals)
        if len(vals)==len(groups) and len(groups)>=8:
            a=np.array(vals);ss=np.sqrt((len(a)-1)/len(a)*np.sum((a-a.mean())**2))
            h=student_t.ppf(.975,len(a)-1)*ss
            row.update(block_lo=p-h,block_hi=p+h)
        row["status"]="conditional_model" if diag["gate"] else "numerical_gate_failed"
        comps=[dict(panel=panel,metric=metric,component=s,variance=float(x),gate=diag["gate"]) for s,x in zip(ks,r)]
    except (ValueError,np.linalg.LinAlgError) as e:row["status"]=str(e)
    return row,comps

def selftest():
    A.selftest()
    rng=np.random.default_rng(7);geo=np.column_stack([np.zeros(80),np.linspace(0,.08,80)])
    x=rng.normal(size=(80,5));y=rng.normal(size=(80,3))
    a=anchors_for_taxon(geo,x,y,y,np.zeros(len(x),int))
    assert a and all(z["eff"]>=4 for z in a)
    z=y[:8];w=np.ones(8)/8
    aa=weighted_hdr(z,w,.25);bb=D.hdr(z,.25)
    np.testing.assert_allclose(D.trait_pair(aa,bb)[:2],[1,1],atol=1e-7)
    k=12;i,j=np.triu_indices(k,1);use=rng.random(len(i))>.3;i,j=i[use],j[use]
    X=np.column_stack([np.ones(len(i)),rng.normal(size=len(i)),rng.normal(size=len(i))])
    y=rng.normal(size=len(i));d=compress_graph(X,y,i,j,k)
    C=np.eye(k);hh=d["half"]@C@d["half"].T;o=A.profile(d,[hh],np.array([-1.]),True)
    Z=np.eye(k)[i]+np.eye(k)[j];V=np.eye(len(i))+np.exp(-1)*Z@Z.T
    W=np.linalg.inv(V);b=np.linalg.solve(X.T@W@X,X.T@W@y)
    np.testing.assert_allclose(o["beta"],b,atol=1e-10)
    v=np.linspace(.02,.04,k);b=rng.normal(size=k)
    q,se,_,diag=meta_fit(b,v,[np.eye(k)])
    assert np.isfinite(q) and se>0
    print("PASS weighted KDE replay, arbitrary incidence GLS and slope meta-analysis",flush=True)

def run(source,receipt,out):
    selftest()
    d,prov=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mu,sd=D.B.prepare(d,"photo_equal");keys=list(d.groupby("accepted_key",sort=True).groups)
    raw=pd.read_csv(source,usecols=["accepted_key","taxon_name"],low_memory=False)
    names,_=N.source_names(raw,keys);panels=N.panels(names)
    table=pd.read_csv(D.S.MAP);lab=D.resolve(raw,keys,dict(zip(table.species,table.scheme+":"+table.section)))
    assert int((lab!="unmapped").sum())==100
    fold=F.folds(d[["latitude","longitude"]].to_numpy(float))
    # B.prepare iterates sorted accepted_key, preserving row order within taxon.
    g,_=pd.factorize(d.accepted_key,sort=True)
    omega=banks();rng=np.random.default_rng(SEED+17)
    eligible=[];data=[];anchors_count=0;covered=0;samefold=0
    for k,t0 in enumerate(taxa):
        if len(t0["z"])<MIN_TAXON:continue
        t=dict(t0,z=(t0["z"]-mu)/sd)
        x=t["z"][:,:5];y=t["z"][:,5:]
        a=anchors_for_taxon(t["geo"],x,y,y,fold[g==k])
        if len(a)<MIN_ANCHORS:continue
        count=len(np.unique(np.concatenate([v["ix"] for v in a])))
        if count<MIN_TAXON:continue
        eligible.append(k);anchors_count+=len(a);covered+=count;samefold+=sum(v["fold"]>=0 for v in a)
        r=region_data(t,a,omega,rng)
        if r is not None:r["id"]=k;data.append(r)
        if len(eligible)%10==0:print("REGIONAL_SUPPORT",len(eligible),len(data),flush=True)
    assert (len(eligible),anchors_count,covered,samefold)==(81,4898,49028,4568)
    errs=np.concatenate([np.array(r["errors"]) for r in data])
    qa=dict(exact_pairs=len(errs),rmse=float(np.sqrt(np.mean(errs**2))),
        bank_mean_abs=float(sum(r["bank_sum"] for r in data)/sum(r["n_pairs"] for r in data)))
    assert len(errs)>=30 and qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    # Fixed common scales using equal taxon weight among supported pair sets.
    def pooled_sd(seq):
        a=np.mean([v.mean(0) for v in seq],axis=0)
        return np.sqrt(np.mean([(v*v).mean(0) for v in seq],axis=0)-a*a)
    cx=float(pooled_sd([r["C"] for r in data]));sy=pooled_sd([r["Y"] for r in data])
    assert cx>0 and np.all(sy>0)
    ids=[];items=[[],[]];n_pairs=0;rank_fails=0
    for r in data:
        try:
            X,_,_=A.rank_design(np.column_stack([r["nuisance"],r["C"]/cx]),
                ["intercept","min_eff","max_eff","geo","min_h","max_h","climate"])
            if len(X)-X.shape[1]<MIN_DF:raise ValueError("residual df support")
            local=[]
            for m in range(2):
                ds=compress_graph(X,r["Y"][:,m]/sy[m],r["i"],r["j"],r["k"])
                hh=[ds["half"]@c@ds["half"].T for c in r["kernels"]]
                A.profile(ds,[],np.empty(0),True)
                local.append((ds,hh))
            for m in range(2):items[m].append(local[m])
            ids.append(r["id"]);n_pairs+=r["n_pairs"]
        except (ValueError,np.linalg.LinAlgError):rank_fails+=1
    ids=np.array(ids,int);assert len(ids)>=10
    G,_=A.spatial_kernel([taxa[k] for k in ids]);slopes=[];meta=[];components=[]
    for m,metric in enumerate(METRICS):
        log,diag,b,v=common_fit(items[m])
        assert np.isfinite(b).all() and np.isfinite(v).all() and (v>0).all()
        slopes.append(dict(metric=metric,taxa=len(ids),pairs=n_pairs,
            ratio_region=float(np.exp(log[0])),ratio_spatial=float(np.exp(log[1])),ratio_record_overlap=float(np.exp(log[2])),
            median_slope=float(np.median(b)),mean_slope=float(b.mean()),positive_taxa=int((b>0).sum()),
            negative_taxa=int((b<0).sum()),**diag))
        print("LOCAL_FIT",json.dumps(slopes[-1]),flush=True)
        pp=[("global",np.arange(len(ids)),None)]
        for panel,ix,p,*_ in panels:
            common,ia,ib=np.intersect1d(ids,ix,return_indices=True)
            pp.append((panel,ia,p[np.ix_(ib,ib)]))
        for panel,i,p in pp:
            if diag["gate"]:r,c=meta_report(b[i],v[i],lab[ids[i]],G[np.ix_(i,i)],p,panel,metric)
            else:r,c=dict(panel=panel,metric=metric,taxa=len(i),status="local_numerical_gate_failed"),[]
            meta.append(r);components.extend(c)
            print("META_FIT",json.dumps(r),flush=True)
    support=dict(source_records=len(d),candidate_taxa=len(taxa),eligible_taxa=len(eligible),
        eligible_anchors=anchors_count,eligible_unique_records=covered,same_fold_anchors=samefold,
        graph_supported_taxa=len(data),common_slope_taxa=len(ids),rank_or_df_failures=rank_fails,
        fitted_pairs=n_pairs,mapped_slope_taxa=int((lab[ids]!="unmapped").sum()),**qa)
    out.mkdir(parents=True,exist_ok=False)
    for name,rows in (("support",[support]),("local_models",slopes),("meta_models",meta),("meta_components",components)):
        tab=pd.DataFrame(rows);tab.to_csv(out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+tab.to_csv(index=False)+name.upper()+"_END",flush=True)
    rec=dict(status="R1_WITHIN_DISTRIBUTION_COMPLETE",records=157822,candidate_taxa=242,source=prov,
        original_V19_support_replayed=True,common_slope_taxa=len(ids),metrics=list(METRICS),
        interpretation="two-stage conditional working GLS; complete weighted local KDEs; no source-record refit, local shared variance ratios and first-stage slope variances fixed in meta deletion; no calibrated spatial or phylogenetic CI, no independent convergence or adaptation claim",aggregate_only=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.receipt,a.out)
