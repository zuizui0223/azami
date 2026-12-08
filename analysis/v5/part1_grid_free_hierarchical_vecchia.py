"""All-record within/between Gaussian mixed regression, response-Vecchia GP.
No geographic aggregation, taxon cutoffs or phenotype-selected spatial scales.
Historical sections are grouping metadata, not a phylogeny.
"""
import argparse,hashlib,json
from pathlib import Path
from collections import defaultdict,OrderedDict
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.stats import t as student_t
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_integration import resolve

EARTH=6371.0088
P=12
Q=np.array([0,6,7,8,9,10])
PARAMS=("taxon_intercept","taxon_slope","section_intercept","section_slope")
RATIO_BOUNDS=(-14.,8.)
RANGE_BOUNDS=(np.log(5.),np.log(5000.))
NUGGET_BOUNDS=(np.exp(-9.),np.exp(5.))
M=15

def matern(d,scale):
    u=np.sqrt(3.)*d/scale
    return (1.+u)*np.exp(-u)

def predecessors(points,m):
    """m nearest previous observations; no geographic bins. Tie order arbitrary.
    Divide-and-conquer over the random observation ordering to bound memory.
    """
    n=len(points);m=min(m,max(0,n-1))
    ids=np.full((n,m),-1,dtype=np.int32)
    ds=np.full((n,m),np.inf)
    if not m:return ids
    def recurse(lo,hi):
        if hi-lo<=1:return
        mid=(lo+hi)//2
        k=min(m,mid-lo)
        d,j=cKDTree(points[lo:mid]).query(points[mid:hi],k=k,workers=1)
        d=np.asarray(d).reshape(hi-mid,k);j=np.asarray(j).reshape(hi-mid,k)+lo
        a=np.concatenate([ds[mid:hi],d],axis=1)
        b=np.concatenate([ids[mid:hi],j],axis=1)
        keep=np.argsort(a,axis=1,kind="stable")[:,:m]
        ds[mid:hi]=np.take_along_axis(a,keep,axis=1)
        ids[mid:hi]=np.take_along_axis(b,keep,axis=1)
        recurse(lo,mid);recurse(mid,hi)
    recurse(0,n)
    assert np.all((ids<0)|(ids<np.arange(n)[:,None]))
    np.testing.assert_array_equal((ids>=0).sum(1),np.minimum(np.arange(n),m))
    return ids

def prepare(taxa,lab,seed,m=M):
    out=[]
    for i,(t,s) in enumerate(zip(taxa,lab)):
        z=t["z"];n=len(z);mu=z[:,:5].mean(0);w=z[:,:5]-mu
        known=s!="unmapped"
        X=np.column_stack([np.ones(n),np.broadcast_to(mu,(n,5)),w,np.full(n,known)])
        np.testing.assert_allclose(X[:,1:6]+X[:,6:11],z[:,:5],atol=1e-10)
        order=np.random.default_rng(seed+i).permutation(n)
        A=np.column_stack([X,z[:,5]])[order]
        points=B.xyz(t["geo"])[order]
        nn=predecessors(points,m)
        # Precompute distances in bounded chunks; invalid padded neighbours are masked.
        chunks=[]
        for start in range(0,n,1024):
            end=min(n,start+1024);idx=nn[start:end];ok=idx>=0
            near=points[np.maximum(idx,0)]
            d=np.linalg.norm(points[start:end,None,:]-near,axis=-1)*EARTH
            dd=np.linalg.norm(near[:,:,None,:]-near[:,None,:,:],axis=-1)*EARTH
            chunks.append((start,end,idx,ok,d,dd))
        group=("known",str(s)) if known else ("unknown",i)
        out.append(dict(n=n,label=str(s),group=group,A=A,gram=A.T@A,chunks=chunks))
    return out

def vecchia_gram(t,ratio,scale):
    """Gram of whitened design & response and logdet of unit-nugget covariance."""
    if ratio==0:return t["gram"].copy(),0.
    n=t["n"];A=t["A"];Gm=np.zeros((P+1,P+1));ld=0.
    for start,end,idx,ok,d,dd in t["chunks"]:
        m=idx.shape[1];a=A[start:end]
        if m==0:
            v=np.full(len(a),1.+ratio);white=a/np.sqrt(v[:,None])
        else:
            K=ratio*matern(dd,scale)*ok[:,:,None]*ok[:,None,:]
            K[:,np.arange(m),np.arange(m)]+=1.
            c=ratio*matern(d,scale)*ok
            alpha=np.linalg.solve(K,c[:,:,None])[:,:,0]
            v=1.+ratio-np.sum(alpha*c,axis=1)
            if not np.isfinite(v).all() or np.any(v<=0):raise FloatingPointError("conditional covariance")
            white=(a-np.einsum("nm,nmp->np",alpha,A[np.maximum(idx,0)]))/np.sqrt(v[:,None])
        Gm+=white.T@white;ld+=float(np.log(v).sum())
    return (Gm+Gm.T)/2,ld

def integrate_random(A,ratios,q=Q):
    """Woodbury marginalization of a random intercept and isotropic slopes."""
    s=np.sqrt(np.r_[ratios[0],np.full(len(q)-1,ratios[1])])
    H=np.eye(len(q))+(s[:,None]*A[np.ix_(q,q)])*s[None,:]
    K=A[:,q]*s
    L=np.linalg.cholesky(H)
    T=np.linalg.solve(L,K.T)
    U=A-T.T@T
    return (U+U.T)/2,float(2*np.log(np.diag(L)).sum())

def mixed_grams(taxa,grams,ratios):
    groups=defaultdict(lambda:np.zeros((P+1,P+1)));ld=0.
    for t,(A,l) in zip(taxa,grams):
        H,inc=integrate_random(A,ratios[:2])
        ld+=l+inc
        groups[t["group"]]+=H
    blocks=[]
    for key,A in groups.items():
        if key[0]=="known":
            A,inc=integrate_random(A,ratios[2:4]);ld+=inc
        blocks.append(A)
    return np.stack(blocks),ld

def reml_details(blocks,ld,n):
    T=blocks.sum(0);A=T[:P,:P];b=T[:P,P]
    L=np.linalg.cholesky(A);beta=np.linalg.solve(L.T,np.linalg.solve(L,b))
    rss=float(T[P,P]-b@beta)
    if not np.isfinite(rss) or rss<=0:raise FloatingPointError("REML rss")
    dof=n-P;nugget=float(np.clip(rss/dof,*NUGGET_BOUNDS))
    objective=float(dof*np.log(nugget)+ld+2*np.log(np.diag(L)).sum()+rss/nugget)
    bread=np.linalg.solve(L.T,np.linalg.solve(L,np.eye(P)))
    score=blocks[:,:P,P]-blocks[:,:P,:P]@beta
    np.testing.assert_allclose(score.sum(0),0,atol=1e-5,rtol=0)
    cov_model=nugget*bread
    # Independent modeled blocks: known section; otherwise each unmapped taxon.
    g=len(blocks);cov_cluster=(g/(g-1))*((n-1)/(n-P))*bread@(score.T@score)@bread
    return dict(objective=objective,beta=beta,nugget=nugget,cov_model=cov_model,cov_cluster=cov_cluster,
                clusters=g,rss=rss)

class Model:
    def __init__(self,taxa,spatial):
        self.taxa=taxa;self.spatial=spatial;self.n=sum(t["n"] for t in taxa);self.cache=OrderedDict();self.calls=0
    def evaluate(self,theta):
        ratios=np.exp(theta[:4])
        ratio,scale=np.exp(theta[4:6]) if self.spatial else (0.,100.)
        key=(float(ratio),float(scale))
        if key not in self.cache:
            self.cache[key]=[vecchia_gram(t,ratio,scale) for t in self.taxa]
            self.calls+=1
            if self.calls%10==0:print("GP covariance evaluations",self.calls,flush=True)
            if len(self.cache)>24:self.cache.popitem(last=False)
        self.cache.move_to_end(key)
        blocks,ld=mixed_grams(self.taxa,self.cache[key],ratios)
        d=reml_details(blocks,ld,self.n)
        return d
    def obj(self,theta):
        try:
            return self.evaluate(theta)["objective"]/self.n
        except (FloatingPointError,np.linalg.LinAlgError,AssertionError,ValueError):
            return 1e20

def estimate(taxa,spatial,start=None):
    model=Model(taxa,spatial)
    if start is None:base=np.log([.3,.03,.2,.03])
    else:base=np.array(start[:4],float)
    if spatial:
        starts=[np.r_[base,np.log([.2,100.])],np.r_[base,np.log([1.,1000.])]]
        bounds=[RATIO_BOUNDS]*5+[RANGE_BOUNDS]
    else:
        starts=[base,np.log([1.,.1,.5,.1])]
        bounds=[RATIO_BOUNDS]*4
    fits=[]
    for j,x0 in enumerate(starts):
        f=minimize(model.obj,x0,bounds=bounds,method="L-BFGS-B",
                   options=dict(maxiter=150,ftol=1e-10,gtol=2e-6,maxls=30,eps=1e-4))
        fits.append(f)
        print("OPTIMIZER",j,"spatial",spatial,"success",bool(f.success),"nfev",int(f.nfev),"objective",float(f.fun),flush=True)
    f=min(fits,key=lambda f:f.fun)
    converged=[r for r in fits if r.success and np.isfinite(r.fun) and r.fun<1e19]
    if converged:f=min(converged,key=lambda r:r.fun)
    details=model.evaluate(f.x)
    ratio=np.exp(f.x[:4]);gp,scale=np.exp(f.x[4:6]) if spatial else (0.,np.nan)
    diag=dict(converged=bool(f.success),objective=details["objective"],iterations=int(f.nit),
        evaluations=int(sum(r.nfev for r in fits)),covariance_evaluations=model.calls,clusters=details["clusters"],
        start_objective_gap=float(abs(fits[0].fun-fits[1].fun)*model.n),
        both_starts_converged=bool(all(r.success for r in fits)),
        boundaries=int(sum(abs(v-lo)<1e-3 or abs(v-hi)<1e-3 for v,(lo,hi) in zip(f.x,bounds))))
    return f.x,details,diag,np.r_[ratio,gp]*details["nugget"],scale

def summaries(details,diagnostic,variances,scale,taxa,trait,spec,neighbors):
    b=details["beta"];cov=details["cov_cluster"];cm=details["cov_model"];df=details["clusters"]-1
    valid=diagnostic["converged"]
    rows=[];vs=[]
    for j,axis in enumerate(B.AXES):
        for level,coef in (("within_taxon",np.eye(P)[6+j]),("among_taxa",np.eye(P)[1+j]),
                           ("among_minus_within",np.eye(P)[1+j]-np.eye(P)[6+j])):
            val=float(coef@b);se=float(np.sqrt(max(coef@cov@coef,0)));ms=float(np.sqrt(max(coef@cm@coef,0)))
            p=2*student_t.sf(abs(val/se),df) if se>1e-12 and valid else np.nan
            t=student_t.ppf(.975,df)
            rows.append(dict(trait=trait,spec=spec,neighbors=neighbors,level=level,axis=axis,estimate=val if valid else np.nan,
                cluster_se=se if valid else np.nan,model_se=ms if valid else np.nan,
                lo=val-t*se if valid else np.nan,hi=val+t*se if valid else np.nan,p=p,clusters=details["clusters"]))
    n=np.array([t["n"] for t in taxa]);known=np.array([t["label"]!="unmapped" for t in taxa])
    within_sq=np.array([np.trace(t["gram"][6:11,6:11])/t["n"] for t in taxa])
    diag=np.column_stack([np.ones(len(n)),within_sq,known,known*within_sq,np.ones(len(n)),np.ones(len(n))])
    # Report nominal marginal GP variance, not exactly the diagonal of the Vecchia approximation.
    vv=np.r_[variances,details["nugget"]]
    for j,name in enumerate(PARAMS+("spatial_gp_nominal","observation_nugget")):
        vs.append(dict(trait=trait,spec=spec,neighbors=neighbors,component=name,
            variance_parameter=float(vv[j]),equal_taxon_nominal_variance=float(vv[j]*diag[:,j].mean()),
            equal_record_nominal_variance=float(vv[j]*np.average(diag[:,j],weights=n)),range_km=scale if j==4 else np.nan))
    return rows,vs

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    single,_=trait_cohorts(a.source)
    assert [(len(single[t]),single[t].accepted_key.nunique()) for t in G.TRAITS]==[(170066,244),(186439,244),(176048,243)]
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    rows=[];variance=[];diagnostics=[];coverage=[]
    for i,trait in enumerate(G.TRAITS):
        df=single[trait];taxa,tt=G.prepare(df,trait,mean,sd)
        lab=resolve(raw,list(df.groupby("accepted_key",sort=True).groups),mp)
        assert len(taxa)==len(lab)
        coverage.append(dict(trait=trait,taxa=len(taxa),records=len(df),mapped_taxa=int((lab!="unmapped").sum()),
            mapped_records=sum(t["n"] for t,s in zip(taxa,lab) if s!="unmapped"),sections=len(set(lab)-{"unmapped"}),
            singleton_taxa=sum(t["n"]==1 for t in taxa)))
        T=prepare(taxa,lab,20261208+10000*i,M)
        start=None
        for spec in ("nonspatial","vecchia15"):
            spatial=spec!="nonspatial"
            theta,det,diag,var,scale=estimate(T,spatial,start)
            start=theta
            r,v=summaries(det,diag,var,scale,T,trait,spec,M if spatial else 0)
            rows+=r;variance+=v;diagnostics.append(dict(trait=trait,spec=spec,**diag))
            print("PASS model attempted",trait,spec,"converged",diag["converged"],flush=True)
        del T
    f=pd.DataFrame(rows);mask=f.spec.eq("vecchia15")
    G.adjust(f,mask,45)
    # Only the prespecified spatial model is inferential; reference p values not exported.
    f.loc[~mask,"p"]=np.nan
    frames={"coverage":pd.DataFrame(coverage),"signed":f,"variance":pd.DataFrame(variance),"diagnostics":pd.DataFrame(diagnostics)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in frames.items():
        assert not set(v)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        v.to_csv(a.out/(k+".csv"),index=False)
        print(k.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="grid_free_hierarchical_vecchia15_initial",source=prov,map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),
        no_geographic_cells=True,no_taxon_cutoff=True,all_records=True,neighbors=M,range_bounds_km=[5,5000],
        random_order_outcome_independent=True,conditional_REML=True,section_unknown_no_group=True,
        primary_Holm_family=45,spatial_range_sensitivity_pending=True,continuous_scale_followup_pending=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS all-record hierarchical models; inspect convergence before interpretation",flush=True)
if __name__=="__main__":main()
