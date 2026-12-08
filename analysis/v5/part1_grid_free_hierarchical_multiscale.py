"""All-record, grid-free broad/local climate regression with nested mixed GP.
The fixed climate smoother uses coordinates and climate only, never phenotype.
Historical section labels are not a phylogeny; unmapped taxa are retained.
"""
import argparse,hashlib,json,gc,io
from collections import defaultdict,OrderedDict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.optimize import minimize
from scipy.stats import t as student_t
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v5.part1_section_integration import resolve

BANDS=(500,1000,2000)
REFERENCE=Path("analysis/v5/results/part1_grid_free_hierarchical_vecchia/RESULTS_JA.md")
BOUNDS=[H.RATIO_BOUNDS]*5+[H.RANGE_BOUNDS]

def smooth_climate(z,geo,chunk=128):
    """Exact sampled-support, row-normalized spherical Gaussian averages."""
    w=z[:,:5]-z[:,:5].mean(0);pts=B.xyz(geo)*H.EARTH;n=len(w)
    result=np.zeros((n,len(BANDS),5))
    V=np.column_stack([w,np.ones(n)])
    for start in range(0,n,chunk):
        end=min(n,start+chunk)
        d2=cdist(pts[start:end],pts,metric="sqeuclidean")
        for j,h in enumerate(BANDS):
            K=np.exp(d2*(-.5/(h*h)))
            q=K@V
            assert (q[:,5]>=1.-1e-10).all()
            result[start:end,j]=q[:,:5]/q[:,5,None]
    result-=result.mean(0,keepdims=True)
    np.testing.assert_allclose(result.mean(0),0,atol=1e-10)
    return result

def projection(band):
    """Full shared design: original 13 columns (incl y), three broad fields.
    Transform to fixed baseline or expanded fixed design; random slope
    design remains original five within-taxon deviations in both models.
    """
    nfull=13+5*len(BANDS)
    if band is None:
        T=np.eye(nfull)[:,:13];p=12
        J=np.eye(p+1)[:,[0,6,7,8,9,10]]
    else:
        p=17;T=np.zeros((nfull,p+1));j=BANDS.index(band)
        T[:6,:6]=np.eye(6)
        T[13+5*j:18+5*j,6:11]=np.eye(5)
        T[6:11,11:16]=np.eye(5)
        T[13+5*j:18+5*j,11:16]=-np.eye(5)
        T[11,16]=1.;T[12,17]=1.
        J=np.zeros((p+1,6));J[0,0]=1.
        J[6:11,1:]=np.eye(5);J[11:16,1:]=np.eye(5)
    np.testing.assert_allclose(T@J,np.eye(nfull)[:,[0,6,7,8,9,10]])
    return T,J

def make_geometry(taxa,lab,smooth,seed,m):
    data=H.prepare(taxa,lab,seed,m)
    for i,(t,s) in enumerate(zip(data,smooth)):
        order=np.random.default_rng(seed+i).permutation(t["n"])
        A=np.column_stack([t["A"],s[order].reshape(t["n"],-1)])
        t["A"]=A;t["gram"]=A.T@A
        for h in BANDS:
            T,J=projection(h)
            X=A@T
            np.testing.assert_allclose(X[:,6:11]+X[:,11:16],A[:,6:11],atol=1e-10)
            np.testing.assert_allclose(X[:,6:11].mean(0),0,atol=1e-10)
    return data

def whiten(t,ratio,scale):
    if ratio==0:return t["gram"].copy(),0.
    A=t["A"];gram=np.zeros((A.shape[1],A.shape[1]));ld=0.
    for start,end,idx,ok,d,dd in t["chunks"]:
        m=idx.shape[1];a=A[start:end]
        if m==0:
            v=np.full(len(a),1.+ratio);white=a/np.sqrt(v[:,None])
        else:
            K=ratio*H.matern(dd,scale)*ok[:,:,None]*ok[:,None,:]
            K[:,np.arange(m),np.arange(m)]+=1.
            c=ratio*H.matern(d,scale)*ok
            alpha=np.linalg.solve(K,c[:,:,None])[:,:,0]
            v=1.+ratio-np.sum(alpha*c,axis=1)
            if not np.isfinite(v).all() or np.any(v<=0):raise FloatingPointError("conditional covariance")
            white=(a-np.einsum("nm,nmp->np",alpha,A[np.maximum(idx,0)]))/np.sqrt(v[:,None])
        gram+=white.T@white;ld+=float(np.log(v).sum())
    return (gram+gram.T)/2,ld

def marginalize(A,ratios,J):
    U=J*np.sqrt(np.r_[ratios[0],np.full(5,ratios[1])])[None,:]
    V=A@U;M=np.eye(6)+U.T@V
    L=np.linalg.cholesky((M+M.T)/2)
    R=np.linalg.solve(L,V.T);res=A-R.T@R
    return (res+res.T)/2,float(2*np.log(np.diag(L)).sum())

def block_grams(taxa,grams,theta,band):
    T,J=projection(band);p=T.shape[1];groups=defaultdict(lambda:np.zeros((p,p)));ld=0.
    ratios=np.exp(theta[:4])
    for t,(A,l) in zip(taxa,grams):
        q,inc=marginalize(T.T@A@T,ratios[:2],J)
        ld+=l+inc;groups[t["group"]]+=q
    blocks=[]
    for key,A in groups.items():
        if key[0]=="known":
            A,inc=marginalize(A,ratios[2:4],J);ld+=inc
        blocks.append(A)
    return np.stack(blocks),ld

def reml_details(blocks,ld,n,uncertainty=False):
    p=blocks.shape[1]-1;T=blocks.sum(0);A=T[:p,:p];b=T[:p,p]
    L=np.linalg.cholesky(A)
    beta=np.linalg.solve(L.T,np.linalg.solve(L,b))
    rss=float(T[p,p]-b@beta)
    if not np.isfinite(rss) or rss<=0:raise FloatingPointError("REML residual")
    dof=n-p;sig=float(np.clip(rss/dof,*H.NUGGET_BOUNDS))
    objective=float(dof*np.log(sig)+ld+2*np.log(np.diag(L)).sum()+rss/sig)
    scale=np.sqrt(np.diag(A));cor=A/scale[:,None]/scale[None,:]
    cond=float(np.linalg.cond(cor))
    if not np.isfinite(cond) or cond>1e10:raise np.linalg.LinAlgError("ill-conditioned fixed design")
    out=dict(beta=beta,nugget=sig,objective=objective,condition=cond,clusters=len(blocks))
    if uncertainty:
        bread=np.linalg.solve(L.T,np.linalg.solve(L,np.eye(p)))
        score=blocks[:,:p,p]-blocks[:,:p,:p]@beta
        g=len(blocks)
        cr1=(g/(g-1))*((n-1)/(n-p))*bread@(score.T@score)@bread
        a=A[None]-blocks[:,:p,:p];bloo=b[None]-blocks[:,:p,p]
        loo=np.full((g,p),np.nan)
        for i in range(g):
            try:
                if np.linalg.cond(a[i]/scale[:,None]/scale[None,:])<1e10:
                    loo[i]=np.linalg.solve(a[i],bloo[i])
            except np.linalg.LinAlgError:pass
        if np.isfinite(loo).all():
            d=loo-loo.mean(0);jack=(g-1)/g*d.T@d
        else:jack=np.full((p,p),np.nan)
        out.update(model_cov=sig*bread,score_cov=cr1,jack_cov=jack,loo=loo,
                   valid_delete_blocks=int(np.isfinite(loo).all(1).sum()),
                   score_sum_max=float(np.max(abs(score.sum(0)))))
    return out

class Model:
    def __init__(self,taxa):
        self.taxa=taxa;self.n=sum(t["n"] for t in taxa);self.cache=OrderedDict();self.calls=0
    def get_grams(self,theta,spatial=True):
        ratio,scale=np.exp(theta[4:6]) if spatial else (0.,100.)
        key=(float(ratio),float(scale))
        if key not in self.cache:
            self.cache[key]=[whiten(t,ratio,scale) for t in self.taxa]
            self.calls+=1
            if self.calls%10==0:print("GP covariance evaluations",self.calls,flush=True)
            if len(self.cache)>12:self.cache.popitem(last=False)
        self.cache.move_to_end(key)
        return self.cache[key]
    def evaluate(self,theta,band,spatial=True,uncertainty=False):
        blocks,ld=block_grams(self.taxa,self.get_grams(theta,spatial),theta,band)
        return reml_details(blocks,ld,self.n,uncertainty)
    def obj(self,theta):
        try:return self.evaluate(theta,1000)["objective"]/self.n
        except (FloatingPointError,np.linalg.LinAlgError,ValueError):return 1e20

def reference_tables():
    raw=REFERENCE.read_text()
    def table(name):
        return pd.read_csv(io.StringIO(raw.split("### "+name+"\n```csv\n",1)[1].split("```",1)[0]))
    return table("SIGNED"),table("VARIANCE")

def reference_theta(v,trait,spec):
    q=v[(v.trait==trait)&(v.spec==spec)].set_index("component")
    sig=float(q.loc["observation_nugget","variance_parameter"])
    var=q.loc[list(H.PARAMS),"variance_parameter"].to_numpy(float)
    if spec=="nonspatial":return np.log(var/sig)
    gp=float(q.loc["spatial_gp_nominal","variance_parameter"])
    scale=float(q.loc["spatial_gp_nominal","range_km"])
    return np.log(np.r_[var/sig,gp/sig,scale])

def verify_baseline(det,table,trait):
    q=table[(table.trait==trait)&(table.spec=="vecchia15")]
    b=det["beta"];err=[]
    for j,axis in enumerate(B.AXES):
        for lev,v in (("among_taxa",b[1+j]),("within_taxon",b[6+j]),("among_minus_within",b[1+j]-b[6+j])):
            expected=float(q[(q.axis==axis)&(q.level==lev)].estimate.iloc[0])
            err.append(abs(v-expected))
    assert max(err)<5e-6,max(err)
    return max(err)

def optimize(model,theta0,trait):
    alt=theta0.copy();alt[4:]=np.log([.1,10. if trait=="outline" else 1000.])
    fits=[]
    for j,x in enumerate([theta0,alt]):
        f=minimize(model.obj,x,method="L-BFGS-B",bounds=BOUNDS,
                   options=dict(maxiter=180,ftol=1e-11,gtol=1e-7,maxls=40,eps=1e-5))
        grad=np.asarray(f.jac,float).copy()
        for i,(lo,hi) in enumerate(BOUNDS):
            if f.x[i]<=lo+1e-6 and grad[i]>0:grad[i]=0
            if f.x[i]>=hi-1e-6 and grad[i]<0:grad[i]=0
        pg=float(np.max(abs(grad)))
        ok=bool(f.success and f.fun<1e19 and np.isfinite(pg) and pg<5e-5)
        fits.append((f,ok,pg))
        print("OPTIMIZER multiscale",trait,j,"success",ok,"objective",float(f.fun*model.n),
              "projected_gradient",pg,"nfev",int(f.nfev),flush=True)
    good=[t for t in fits if t[1]]
    f,ok,pg=min(good or fits,key=lambda t:t[0].fun)
    det=model.evaluate(f.x,1000,uncertainty=True)
    diag=dict(converged=ok,both_starts_converged=all(t[1] for t in fits),objective_gap=float(abs(fits[0][0].fun-fits[1][0].fun)*model.n),
              max_projected_gradient=pg,iterations=int(f.nit),evaluations=int(sum(t[0].nfev for t in fits)),
              boundaries=int(sum(abs(v-lo)<1e-3 or abs(v-hi)<1e-3 for v,(lo,hi) in zip(f.x,BOUNDS))))
    return f.x,det,diag

def contrast_vectors(band,axis):
    p=12 if band is None else 17
    e=np.eye(p);a=e[1+axis];w=e[6+axis]
    if band is None:return (("among_taxa",a),("within_taxon",w),("among_minus_within",a-w))
    l=e[11+axis]
    return (("among_taxa",a),("broad_within_taxon",w),("local_within_taxon",l),
            ("broad_minus_local",w-l),("among_minus_broad",a-w))

def emit(det,theta,spatial,band,trait,spec,neighbors,valid,primary=False):
    rows=[];vs=[];g=det["clusters"];crit=student_t.ppf(.975,g-1)
    for j,axis in enumerate(B.AXES):
        for level,c in contrast_vectors(band,j):
            b=float(c@det["beta"]);se=float(np.sqrt(max(c@det["jack_cov"]@c,0)))
            se1=float(np.sqrt(max(c@det["score_cov"]@c,0)))
            sem=float(np.sqrt(max(c@det["model_cov"]@c,0)))
            p=2*student_t.sf(abs(b/se),g-1) if primary and valid and se>1e-12 else np.nan
            v=det["loo"]@c;v=v[np.isfinite(v)]
            rows.append(dict(trait=trait,spec=spec,bandwidth_km=band or 0,neighbors=neighbors,level=level,axis=axis,
                estimate=b if valid else np.nan,jackknife_se=se,score_se=se1,model_se=sem,
                lo=b-crit*se if valid else np.nan,hi=b+crit*se if valid else np.nan,p=p,
                delete_block_min=float(v.min()) if len(v) else np.nan,
                delete_block_max=float(v.max()) if len(v) else np.nan,clusters=g))
    sig=det["nugget"];gp,scale=np.exp(theta[4:6]) if spatial else (0.,np.nan)
    for name,v in zip(H.PARAMS+("spatial_gp_nominal","observation_nugget"),np.r_[np.exp(theta[:4])*sig,gp*sig,sig]):
        vs.append(dict(trait=trait,spec=spec,component=name,variance_parameter=float(v),
                       range_km=float(scale) if name=="spatial_gp_nominal" else np.nan))
    return rows,vs

def climate_support(taxa,smoothed,trait):
    rows=[];N=np.array([t["n"] for t in taxa])
    for i,h in enumerate(BANDS):
        M=[]
        for t,s in zip(taxa,smoothed):
            w=t["z"][:,:5]-t["z"][:,:5].mean(0)
            b=s[:,i];l=w-b
            M.append(np.stack([(w*w).mean(0),(b*b).mean(0),(l*l).mean(0),(2*b*l).mean(0)]))
        M=np.stack(M)
        for name,weight in (("equal_taxon",np.ones(len(N))),("equal_record",N)):
            v=np.average(M,axis=0,weights=weight)
            np.testing.assert_allclose(v[0],v[1:].sum(0),atol=1e-10)
            for j,axis in enumerate(B.AXES):
                d=v[0,j]
                rows.append(dict(trait=trait,bandwidth_km=h,weight=name,axis=axis,
                    total_within_variance=d,broad_variance=v[1,j],local_variance=v[2,j],twice_cross_covariance=v[3,j],
                    broad_fraction=v[1,j]/d if d>0 else np.nan,local_fraction=v[2,j]/d if d>0 else np.nan,
                    broad_local_correlation=v[3,j]/(2*np.sqrt(v[1,j]*v[2,j])) if v[1,j]*v[2,j]>0 else np.nan,
                    taxa_with_broad_variation=int((M[:,1,j]>1e-12).sum()),
                    taxa_with_local_variation=int((M[:,2,j]>1e-12).sum())))
    return rows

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
    old_s,old_v=reference_tables()
    rows=[];var=[];diag=[];support=[];coverage=[]
    for i,trait in enumerate(G.TRAITS):
        df=single[trait];taxa,_=G.prepare(df,trait,mean,sd)
        lab=resolve(raw,list(df.groupby("accepted_key",sort=True).groups),mp)
        seed=20261208+10000*i
        assert len(taxa)==len(lab)
        coverage.append(dict(trait=trait,taxa=len(taxa),records=len(df),mapped_taxa=int((lab!="unmapped").sum()),
            mapped_records=sum(t["n"] for t,s in zip(taxa,lab) if s!="unmapped"),sections=len(set(lab)-{"unmapped"}),
            singleton_taxa=sum(t["n"]==1 for t in taxa)))
        smooth=[]
        for j,t in enumerate(taxa):
            smooth.append(smooth_climate(t["z"],t["geo"]))
            if (j+1)%50==0:print("PASS exact climate smoother",trait,j+1,flush=True)
        support+=climate_support(taxa,smooth,trait)
        theta0=reference_theta(old_v,trait,"vecchia15");theta_non=reference_theta(old_v,trait,"nonspatial")
        model=Model(make_geometry(taxa,lab,smooth,seed,15))
        def collect(det,theta,spatial,band,spec,m,valid=True,extra=None,primary=False):
            r,v=emit(det,theta,spatial,band,trait,spec,m,valid,primary)
            rows.extend(r);var.extend(v)
            diag.append(dict(trait=trait,spec=spec,fit_valid=valid,objective=det["objective"],
                condition=det["condition"],clusters=det["clusters"],valid_delete_blocks=det["valid_delete_blocks"],
                score_sum_max=det["score_sum_max"],**(extra or {})))
            print("PASS conditional fit",trait,spec,"valid",valid,flush=True)
        det=model.evaluate(theta0,None,uncertainty=True)
        err=verify_baseline(det,old_s,trait)
        collect(det,theta0,True,None,"baseline15_replay",15,extra=dict(replay_max_error=err),primary=True)
        theta,det,optim=optimize(model,theta0,trait)
        ok=optim["converged"]
        collect(det,theta,True,1000,"multiscale1000_refit",15,ok,optim,primary=True)
        for h in (500,2000):
            det=model.evaluate(theta,h,uncertainty=True)
            collect(det,theta,True,h,"multiscale"+str(h)+"_fixed",15,ok)
        det=model.evaluate(theta_non,1000,spatial=False,uncertainty=True)
        collect(det,theta_non,False,1000,"multiscale1000_nonspatial_fixed",0)
        del model;gc.collect()
        for m,s,suffix in ((30,seed,"m30_fixed"),(15,seed+1000000,"alternate_order_fixed")):
            model=Model(make_geometry(taxa,lab,smooth,s,m))
            det=model.evaluate(theta0,None,uncertainty=True)
            collect(det,theta0,True,None,"baseline_"+suffix,m)
            det=model.evaluate(theta,1000,uncertainty=True)
            collect(det,theta,True,1000,"multiscale1000_"+suffix,m,ok)
            del model;gc.collect()
        print("PASS trait multiscale and sensitivity",trait,flush=True)
    f=pd.DataFrame(rows)
    G.adjust(f,f.spec.eq("baseline15_replay"),45)
    G.adjust(f,f.spec.eq("multiscale1000_refit"),75)
    frames={"coverage":pd.DataFrame(coverage),"signed":f,"variance":pd.DataFrame(var),
            "climate_support":pd.DataFrame(support),"diagnostics":pd.DataFrame(diag)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in frames.items():
        assert not set(v)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        v.to_csv(a.out/(k+".csv"),index=False)
        if k=="signed":v=v[v.spec.isin(["baseline15_replay","multiscale1000_refit"])|
            ((v.axis=="annual_rain")&(v.trait=="angle"))|((v.trait=="chroma")&v.axis.isin(["annual_rain","radiation","precipitation_seasonality"]))]
        if k=="climate_support":v=v[((v.trait=="angle")&(v.axis=="annual_rain"))|((v.trait=="chroma")&v.axis.isin(["annual_rain","radiation","precipitation_seasonality"]))]
        print(k.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="grid_free_hierarchical_multiscale",source=prov,map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),
        previous_run=47950946750,no_geographic_cells=True,all_records=True,no_taxon_cutoff=True,
        exact_sampled_support_gaussian_smoother=True,bandwidths_km=list(BANDS),primary_bandwidth_km=1000,
        primary_neighbors=15,conditional_neighbors_sensitivity=30,alternate_order_conditional=True,
        shared_original_within_random_slopes=True,primary_inference="conditional delete-modeled-block jackknife",
        holm_families=[45,75],predictive_validation_pending=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS grid-free multiscale analysis",flush=True)
if __name__=="__main__":main()
