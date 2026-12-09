"""R1 whole-range overlap: dyadic GLS with spatial, section and real-tree kernels.
Original V18 KDE responses and affinities are unchanged. No geographic cells.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.stats import t as student_t
from analysis.v5 import r1_nuclear_distribution_audit as N
from analysis.v5 import phenotype_probability_field as F
from analysis.v5 import phenotype_joint_dependence_field as J
D=N.D
MODES=("fixed_only","shared_taxon","full_covariance")
BOUNDS=(-14.,8.)
MIN_BLOCKS=8

def scale(x):
    x=np.asarray(x,float);s=x.std()
    return (x-x.mean())/s if s>1e-12 else np.zeros_like(x)

def rank_design(X,names):
    # Preserve nuisance column space first, then require the focal coefficient.
    keep=[];drop=[]
    for j,name in enumerate(names):
        v=X[:,j]
        if keep:
            A=X[:,keep];v=v-A@np.linalg.lstsq(A,v,rcond=None)[0]
        if np.linalg.norm(v)>1e-9*max(np.linalg.norm(X[:,j]),1.):
            keep.append(j)
        else:drop.append(name)
    if names[-1] in drop:raise ValueError("climate affinity not identified in mean design")
    return X[:,keep],[names[j] for j in keep],drop

def design(n,ii,jj,aff,geo,lab,pat=None):
    base=N.nuisance(n,ii,jj,"count_adjusted")
    names=["intercept","log_min_n","log_max_n","log_min_n_sq","log_max_n_sq","log_n_product"]
    columns=[base[:,0],*[scale(base[:,k]) for k in range(1,base.shape[1])]]
    columns.append(scale(np.log1p(geo/100)));names.append("geographic_rms")
    known=lab!="unmapped"
    mapped=known[ii].astype(int)+known[jj].astype(int)
    columns.extend([scale(mapped==1),scale(mapped==2),scale((lab[ii]==lab[jj])&(mapped==2))])
    names.extend(["one_mapped","both_mapped","same_known_section"])
    if pat is not None:
        pos=pat[pat>0]
        assert len(pos)>0
        columns.append(scale(np.log1p(pat/np.median(pos))));names.append("patristic")
    columns.append(scale(aff));names.append("climate_affinity")
    return rank_design(np.column_stack(columns),names)

def norm_kernel(K):
    K=(np.asarray(K,float)+np.asarray(K,float).T)/2
    ev=np.linalg.eigvalsh(K)
    if ev[0]<-1e-8*max(1.,ev[-1]):raise ValueError("non-PSD kernel")
    d=np.trace(K)/len(K)
    if d<=1e-12:raise ValueError("empty kernel")
    return K/d

def section_kernel(lab):
    known=lab!="unmapped"
    S=((lab[:,None]==lab[None,:])&known[:,None]&known[None,:]).astype(float)
    # Without shared known sections this is not a section covariance component.
    return norm_kernel(S) if np.any(np.triu(S,1)>0) else None

def phy_kernel(pat):
    # For an additive tree metric, doubly centered -D/2 is the
    # centered Brownian shared-branch covariance; no root/grafting required.
    A=-.5*np.asarray(pat,float)
    C=A-A.mean(0)[None,:]-A.mean(1)[:,None]+A.mean()
    return norm_kernel(C)

def spatial_kernel(taxa):
    a=[];b=[];centers=[]
    for t in taxa:
        geo=t["geo"]
        a.append(np.asarray(F.field(geo).mean(0)).ravel())
        b.append(np.asarray(J.fine_field(geo).mean(0)).ravel())
        centers.append(F.unit(geo).mean(0))
    a=np.stack(a);b=np.stack(b);c=np.stack(centers)
    G=norm_kernel(.5*norm_kernel(a@a.T)+.5*norm_kernel(b@b.T))
    rms=F.EARTH*np.sqrt(2*np.maximum(0,1-c@c.T))
    return G,rms

def compress(X,y,ii,jj,k):
    n,p=X.shape
    assert n==k*(k-1)//2 and k>=3 and n>p
    # Complete unordered graph incidence Z, one unit at each endpoint.
    # Z'Z=(k-2)I+11'; U=Z(Z'Z)^(-1/2) is orthonormal.
    a=np.sqrt(k-2);b=np.sqrt(2*k-2)
    half=a*np.eye(k)+(b-a)/k*np.ones((k,k))
    invhalf=np.eye(k)/a+(1/b-1/a)/k*np.ones((k,k))
    T=np.column_stack([X,y]);s=np.zeros((k,p+1))
    np.add.at(s,ii,T);np.add.at(s,jj,T)
    u=invhalf@s
    outside=T.T@T-u.T@u
    return dict(n=n,p=p,k=k,U=u,outside=(outside+outside.T)/2,half=half)

def transformed(d,K):
    return d["half"]@K@d["half"]

def profile(d,H,logs,details=False):
    n,p,k=d["n"],d["p"],d["k"]
    U=d["U"];ux=U[:,:p];uy=U[:,p]
    v=np.exp(logs)
    A=np.eye(k)
    for h,s in zip(H,v,strict=True):A+=s*h
    cf=cho_factor(A,lower=True,check_finite=False)
    VU=cho_solve(cf,U,check_finite=False)
    T=d["outside"]+U.T@VU;T=(T+T.T)/2
    c=cho_factor(T[:p,:p],lower=True,check_finite=False)
    beta=cho_solve(c,T[:p,p],check_finite=False)
    sse=float(T[p,p]-T[:p,p]@beta)
    if not np.isfinite(sse) or sse<=0:raise ValueError("nonpositive residual sum of squares")
    nu=n-p;sigma=sse/nu
    value=float(np.log(np.diag(cf[0])).sum()+np.log(np.diag(c[0])).sum()+.5*nu*np.log(sigma))
    if details:
        C=cho_solve(c,np.eye(p),check_finite=False)*sigma
        q=VU[:,p]-VU[:,:p]@beta
        return dict(value=value,beta=beta,se=float(np.sqrt(C[-1,-1])),sigma=sigma,q=q,ratios=v)
    Ainv=cho_solve(cf,np.eye(k),check_finite=False)
    z=VU[:,:p]
    P=Ainv-z@cho_solve(c,z.T,check_finite=False)
    q=VU[:,p]-z@beta
    grad=np.array([.5*s*(np.sum(P*h)-(q@h@q)/sigma) for h,s in zip(H,v,strict=True)])
    return value,grad

def fit(d,K):
    H=[transformed(d,v) for v in K]
    if not H:
        out=profile(d,[],np.empty(0),True)
        out.update(gate=True,optimizer_success=True,objective_gap=0.,projected_gradient=0.,boundary=False,iterations=0,logs=np.empty(0))
        return out
    # Check component linear independence before fit; no outcome-based deletion.
    v=np.stack([x.ravel()/np.linalg.norm(x) for x in K])
    if np.linalg.matrix_rank(v,tol=1e-9)<len(K):raise ValueError("covariance component rank failure")
    opts=[]
    for start in (-3.,-7.):
        r=minimize(lambda a:profile(d,H,a),np.full(len(K),start),jac=True,method="L-BFGS-B",
            bounds=[BOUNDS]*len(K),options=dict(maxiter=400,ftol=1e-12,gtol=1e-6,maxls=40))
        opts.append(r)
    best=min(opts,key=lambda o:o.fun)
    val,grad=profile(d,H,best.x)
    pg=grad.copy()
    pg[(best.x<=BOUNDS[0]+1e-6)&(grad>0)]=0
    pg[(best.x>=BOUNDS[1]-1e-6)&(grad<0)]=0
    gap=float(abs(opts[0].fun-opts[1].fun))
    pgmax=float(np.max(abs(pg)))
    out=profile(d,H,best.x,True)
    out.update(gate=bool(all(r.success for r in opts) and gap<=.05 and pgmax<=.05),
        optimizer_success=bool(all(r.success for r in opts)),objective_gap=gap,
        projected_gradient=pgmax,boundary=bool(np.any((best.x<=BOUNDS[0]+1e-5)|(best.x>=BOUNDS[1]-1e-5))),
        iterations=int(sum(r.nit for r in opts)),logs=best.x)
    return out

def moran(r,W):
    r=np.asarray(r,float);r=r-r.mean();w=np.array(W,float,copy=True);np.fill_diagonal(w,0)
    den=float(r@r);s=w.sum()
    return float(len(r)*(r@w@r)/(s*den)) if s>1e-12 and den>1e-14 else np.nan

def residual_diagnostic(d,X,y,ii,jj,K,out,G):
    k=d["k"];r=y-X@out["beta"]
    before=(np.bincount(ii,weights=r,minlength=k)+np.bincount(jj,weights=r,minlength=k))/(k-1)
    u=np.zeros(k)
    for s,C in zip(out["ratios"],K,strict=True):u+=s*C@(d["half"]@out["q"])
    e=r-u[ii]-u[jj]
    after=(np.bincount(ii,weights=e,minlength=k)+np.bincount(jj,weights=e,minlength=k))/(k-1)
    return moran(before,G),moran(after,G)

def delete_blocks(X,y,ii,jj,k,names,blocks,K,out):
    vals=[];groups=np.unique(blocks)
    if len(groups)<MIN_BLOCKS or not out["gate"]:return vals,len(groups)
    for g in groups:
        keep=blocks!=g;ids=np.flatnonzero(keep);h=len(ids)
        if h<5:continue
        edge=keep[ii]&keep[jj];mapping=np.full(k,-1,int);mapping[ids]=np.arange(h)
        try:
            A,_,_=rank_design(X[edge],names)
            d=compress(A,y[edge],mapping[ii[edge]],mapping[jj[edge]],h)
            H=[transformed(d,C[np.ix_(ids,ids)]) for C in K]
            v=profile(d,H,out["logs"],True)
            vals.append(float(v["beta"][-1]))
        except (ValueError,np.linalg.LinAlgError):pass
    return vals,len(groups)

def selftest():
    rng=np.random.default_rng(12);k=12;i,j=np.triu_indices(k,1)
    X=np.column_stack([np.ones(len(i)),rng.normal(size=len(i)),rng.normal(size=len(i))])
    y=X@np.array([.1,.3,-.4])+rng.normal(size=len(i));d=compress(X,y,i,j,k)
    z=np.eye(k)[i]+np.eye(k)[j];a=rng.normal(size=(k,5))
    K=[np.eye(k),norm_kernel(a@a.T)]
    H=[transformed(d,v) for v in K];log=np.array([-2.,-1.])
    o=profile(d,H,log,True);V=np.eye(len(i))+sum(s*z@c@z.T for s,c in zip(np.exp(log),K))
    W=np.linalg.inv(V);C=X.T@W@X;b=np.linalg.solve(C,X.T@W@y)
    e=y-X@b;sigma=(e@W@e)/(len(y)-X.shape[1])
    np.testing.assert_allclose(o["beta"],b,atol=1e-10)
    np.testing.assert_allclose(o["sigma"],sigma,atol=1e-10)
    np.testing.assert_allclose(o["se"],np.sqrt(np.linalg.inv(C)[-1,-1]*sigma),atol=1e-10)
    val,grad=profile(d,H,log)
    eps=1e-5;fd=[]
    for h in range(len(log)):
        l=log.copy();r=log.copy();l[h]-=eps;r[h]+=eps
        fd.append((profile(d,H,r)[0]-profile(d,H,l)[0])/(2*eps))
    np.testing.assert_allclose(grad,fd,atol=1e-6)
    # Real-tree shared branch kernel PSD check on a star metric.
    p=2*(np.ones((k,k))-np.eye(k));assert np.linalg.eigvalsh(phy_kernel(p)).min()>-1e-10
    s=section_kernel(np.array(["a","a"]+["unmapped"]*(k-2)))
    assert s[0,1]>0 and s[2,3]==0 and s[2,2]==0
    f=fit(d,K);assert np.isfinite(f["beta"]).all()
    print("PASS dense GLS equivalence, analytic REML gradient, section and tree kernels",flush=True)

def run(source,receipt,out):
    selftest()
    d,prov=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mu,sd=D.B.prepare(d,"photo_equal");keys=list(d.groupby("accepted_key",sort=True).groups)
    z=[(t["z"]-mu)/sd for t in taxa];n=np.array([len(v) for v in z])
    raw=pd.read_csv(source,usecols=["accepted_key","taxon_name"],low_memory=False)
    names,stat=N.source_names(raw,keys);panels=N.panels(names)
    t=pd.read_csv(D.S.MAP);assert len(t)==174 and t.species.is_unique
    lab=D.resolve(raw,keys,dict(zip(t.species,t.scheme+":"+t.section)))
    assert int((lab!="unmapped").sum())==100
    clim=[v[:,:5] for v in z];g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C,_,_=D.normalized((g1+g2)/2);C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2)
    i,j=np.triu_indices(242,1)
    qa=D.validate_climate(clim,C);qa["bank_mean_abs"]=float(np.mean(abs(C1[i,j]-C2[i,j])))
    assert qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    hdr=[D.hdr(v[:,5:],.25) for v in z]
    V=np.array([D.trait_pair(hdr[a],hdr[b])[:2] for a,b in zip(i,j)])
    M=np.zeros((242,242,2));M[i,j]=V;M[j,i]=V
    replay=[]
    for m,metric in enumerate(N.METRICS):
        a=D.corr(C[i,j],V[:,m]);b,_=N.corrfit(C[i,j],V[:,m],N.nuisance(n,i,j,"count_adjusted"))
        np.testing.assert_allclose([a,b],N.REF[m],atol=1e-8,rtol=0)
        replay.append(dict(metric=metric,raw=a,count_partial=b))
    print("PASS four frozen V18 correlations",flush=True)
    G,rms=spatial_kernel(taxa)
    pp=[("global_section_spatial",np.arange(242),None)]+[(a,b,c) for a,b,c,*_ in panels]
    results=[];components=[];coverage=[]
    for panel,ix,pat in pp:
        k=len(ix);ii,jj=np.triu_indices(k,1);a,b=ix[ii],ix[jj]
        l=lab[ix];blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(l)])
        assert k>=10
        gg=norm_kernel(G[np.ix_(ix,ix)]);S=section_kernel(l)
        Pk=phy_kernel(pat) if pat is not None else None
        X,xnames,drop=design(n[ix],ii,jj,C[a,b],rms[a,b],l,None if pat is None else pat[ii,jj])
        allK={"taxon":np.eye(k),"space":gg}
        if S is not None:allK["section"]=S
        if Pk is not None:allK["phylogeny"]=Pk
        coverage.append(dict(panel=panel,taxa=k,pairs=len(a),records=int(n[ix].sum()),
            singletons=int((n[ix]==1).sum()),mapped_taxa=int((l!="unmapped").sum()),known_sections=len(set(l)-{"unmapped"}),
            modeled_blocks=len(np.unique(blocks)),phylogeny=pat is not None,section_covariance=S is not None,
            dropped_fixed_nuisance=";".join(drop),fixed_columns=";".join(xnames)))
        for m,metric in enumerate(N.METRICS):
            yr=M[a,b,m];y=scale(yr);dat=compress(X,y,ii,jj,k)
            for mode in MODES:
                ks=[] if mode=="fixed_only" else ["taxon"] if mode=="shared_taxon" else list(allK)
                K=[allK[q] for q in ks]
                row=dict(panel=panel,metric=metric,model=mode,taxa=k,pairs=len(a),
                    fixed_columns=X.shape[1],covariance_components=";".join(ks))
                try:
                    o=fit(dat,K);beta=float(o["beta"][-1])
                    r0,r1=residual_diagnostic(dat,X,y,ii,jj,K,o,gg)
                    vals,nb=delete_blocks(X,y,ii,jj,k,xnames,blocks,K,o)
                    lo=hi=se=np.nan
                    if len(vals)==nb and nb>=MIN_BLOCKS:
                        v=np.array(vals);se=float(np.sqrt((nb-1)/nb*np.sum((v-v.mean())**2)))
                        h=float(student_t.ppf(.975,nb-1)*se);lo=beta-h;hi=beta+h
                    row.update(status="conditional_model" if o["gate"] else "numerical_gate_failed",beta=beta,
                        model_lo=beta-1.96*o["se"] if o["gate"] else np.nan,
                        model_hi=beta+1.96*o["se"] if o["gate"] else np.nan,
                        block_lo=lo,block_hi=hi,block_se=se,valid_deletions=len(vals),planned_deletions=nb,
                        residual_spatial_index_fixed=r0,residual_spatial_index_after_blup=r1,
                        residual_variance=float(o["sigma"]),objective=float(o["value"]),
                        optimizer_success=o["optimizer_success"],objective_gap=o["objective_gap"],
                        projected_gradient=o["projected_gradient"],boundary=o["boundary"],iterations=o["iterations"])
                    for name,ratio in zip(ks,o["ratios"],strict=True):
                        components.append(dict(panel=panel,metric=metric,model=mode,component=name,
                            variance=float(ratio*o["sigma"]),ratio=float(ratio),gate=o["gate"]))
                except (ValueError,np.linalg.LinAlgError) as e:
                    row.update(status=str(e),beta=np.nan)
                results.append(row)
                print("DYADIC_FIT",panel,metric,mode,row,flush=True)
    assert len(results)==18 and len(coverage)==3
    out.mkdir(parents=True,exist_ok=False)
    for name,rows in (("associations",results),("components",components),("coverage",coverage),("replay",replay)):
        tab=pd.DataFrame(rows);tab.to_csv(out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+tab.to_csv(index=False)+name.upper()+"_END",flush=True)
    rec=dict(status="R1_DYADIC_COVARIANCE_COMPLETE",records=int(n.sum()),taxa=len(keys),pairs=29161,
        source=prov,climate_numerical=qa,planned_rows=18,global_phylogeny=False,space="mean spherical Wendland features per taxon, fixed 900/2000 km",
        uncertainty="Gaussian working dyadic REML, conditional model intervals and fixed-variance delete-section-or-unmapped-taxon block jackknife; not calibrated spatial/phylogenetic confidence",
        limitations="Observed climate and phenotype distributions fixed, sparse taxa retained, additive endpoint covariance not complete edge dependence; no historical convergence or adaptation claim",
        aggregate_only=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("RECEIPT",json.dumps(rec),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.receipt,a.out)
