"""Climate-free phenotype spatial structure on the existing eligible native roster.
Fixed taxon intercepts, shared Matérn 3/2 covariance per trait. No regional bins,
no trait-climate association or model/scale selection from such associations.
"""
import argparse, gc, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.optimize import brentq
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v4.s1_climate_trait_hypervolume import load_source

SEED=20261209
M=15
TRAITS=("angle","chroma","outline")
EXPECTED=(170064,186436,176047)
LOCATIONS=(167655,183712,173483)
BOUNDS=[(-14.,8.),(np.log(.1),np.log(5000.))]
# Chordal distance on a sphere, inherited from V18, not great-circle covariance.
EARTH=H.EARTH
PRACTICAL=brentq(lambda a:(1+a)*np.exp(-a)-.1,0.,20.)/np.sqrt(3.)

def points_and_ids(x):
    x=x.copy()
    x[x[:,1]==180,1]=-180
    x[np.abs(x[:,0])==90,1]=0
    loc,inv=np.unique(x,axis=0,return_inverse=True)
    return B.xyz(x),inv,len(loc)

def split_locations(inv,n,seed):
    if n<=1:return np.ones(len(inv),bool)
    rng=np.random.default_rng(seed)
    k=max(1,min(n-1,int(np.floor(.2*n))))
    held=rng.choice(n,k,replace=False)
    return ~np.isin(inv,held)

def prepare(groups,seed):
    # Taxon fixed intercepts remove among-taxon mean differences exactly.
    T=[]
    for i,g in enumerate(groups):
        y,geo=g["y"],g["points"]
        n=len(y)
        if n<2:continue
        order=np.random.default_rng(seed+i).permutation(n)
        pts=geo[order]
        A=np.column_stack([np.ones(n),y[order]])
        nn=H.predecessors(pts,M)
        chunks=[]
        for start in range(0,n,1024):
            end=min(n,start+1024);idx=nn[start:end];ok=idx>=0
            near=pts[np.maximum(idx,0)]
            d=np.linalg.norm(pts[start:end,None,:]-near,axis=-1)*EARTH
            dd=np.linalg.norm(near[:,:,None,:]-near[:,None,:,:],axis=-1)*EARTH
            chunks.append((start,end,idx,ok,d,dd))
        T.append(dict(n=n,A=A,chunks=chunks,gram=A.T@A,group=i))
    return T

def gram(t,ratio,scale):
    if ratio==0:return t["gram"],0.
    A=t["A"];G=np.zeros((2,2));ld=0.
    for start,end,idx,ok,d,dd in t["chunks"]:
        K=ratio*H.matern(dd,scale)*ok[:,:,None]*ok[:,None,:]
        m=idx.shape[1]
        K[:,np.arange(m),np.arange(m)]+=1.
        c=ratio*H.matern(d,scale)*ok
        alpha=np.linalg.solve(K,c[...,None])[...,0]
        v=1.+ratio-np.sum(alpha*c,axis=1)
        if np.any(v<=0) or not np.isfinite(v).all():raise FloatingPointError("innovation variance")
        w=(A[start:end]-np.einsum("nm,nmp->np",alpha,A[np.maximum(idx,0)]))/np.sqrt(v[:,None])
        G+=w.T@w;ld+=np.log(v).sum()
    return G,float(ld)

def evaluate(T,ratio,scale):
    rss=0.;ld=0.;df=0;mu={}
    for t in T:
        G,d=gram(t,ratio,scale)
        a,b,c=G[0,0],G[0,1],G[1,1]
        s=c-b*b/a
        if s < -1e-8:raise FloatingPointError("negative residual sum")
        rss+=max(0.,s);ld+=d+np.log(a);df+=t["n"]-1
        mu[t["group"]]=b/a
    if df<=0 or rss<=0:raise FloatingPointError("REML degrees of freedom")
    nugget=rss/df
    return dict(objective=float(df*(np.log(nugget)+1)+ld),nugget=float(nugget),df=df,mu=mu)

def fit(T):
    n=sum(t["n"] for t in T)
    def objective(q):
        try:return evaluate(T,*np.exp(q))["objective"]/n
        except (FloatingPointError,np.linalg.LinAlgError,ValueError):return 1e20
    runs=[minimize(objective,np.log(q),method="L-BFGS-B",bounds=BOUNDS,
                   options=dict(maxiter=120,ftol=1e-10,gtol=2e-6,eps=1e-4,maxls=30))
          for q in ((.2,10.),(1.,500.))]
    valid=[x for x in runs if x.success and np.isfinite(x.fun) and x.fun<1e19]
    f=min(valid or runs,key=lambda z:z.fun)
    ratio,scale=np.exp(f.x)
    det=evaluate(T,ratio,scale);null=evaluate(T,0.,1.)
    diag=dict(converged=bool(f.success),both_starts_converged=len(valid)==2,
        start_objective_gap=float(abs(runs[0].fun-runs[1].fun)*n),
        boundaries=int(sum(abs(v-lo)<1e-3 or abs(v-hi)<1e-3 for v,(lo,hi) in zip(f.x,BOUNDS))),
        optimizer_evaluations=sum(int(x.nfev) for x in runs),
        ratio=float(ratio),scale_chord_km=float(scale),
        correlation_01_great_circle_km=float(2*EARTH*np.arcsin(min(1.,scale*PRACTICAL/(2*EARTH)))),
        spatial_variance=det["nugget"]*ratio,nugget=det["nugget"],
        spatial_share=ratio/(1+ratio),reml_objective=det["objective"],
        nonspatial_objective=null["objective"],objective_gain=null["objective"]-det["objective"],
        residual_df=det["df"])
    return diag,det

def predict(train,held,ratio,scale,mu):
    k=min(M,len(train["y"]))
    tree=cKDTree(train["points"])
    q=held["points"];out=[];nearest=[]
    for start in range(0,len(q),1024):
        p=q[start:start+1024]
        ds,ix=tree.query(p,k=k,workers=1)
        ix=np.asarray(ix).reshape(len(p),k);ds=np.asarray(ds).reshape(len(p),k)
        near=train["points"][ix]
        dd=np.linalg.norm(near[:,:,None,:]-near[:,None,:,:],axis=-1)*EARTH
        K=ratio*H.matern(dd,scale)
        K[:,np.arange(k),np.arange(k)]+=1.
        c=ratio*H.matern(ds*EARTH,scale)
        w=np.linalg.solve(K,c[...,None])[...,0]
        out.append(mu+np.sum(w*(train["y"][ix]-mu),axis=1))
        nearest.append(2*EARTH*np.arcsin(np.clip(ds[:,0]/2,0,1)))
    return np.concatenate(out),np.concatenate(nearest)

def loc_mean(v,inv):
    k,iv,c=np.unique(inv,return_inverse=True,return_counts=True)
    return np.bincount(iv,weights=v)/c

def summarize_cv(groups,train,held,diag,det,unit):
    rows=[];counts=[]
    for i,(g,t,h) in enumerate(zip(groups,train,held,strict=True)):
        if not len(h["y"]):continue
        mu=det["mu"].get(i,float(t["y"].mean()))
        y=loc_mean(h["y"],h["inv"])
        if diag["converged"]:
            p,d=predict(t,h,diag["ratio"],diag["scale_chord_km"],mu)
            p=loc_mean(p,h["inv"]);d=loc_mean(d,h["inv"])
        else:
            p=np.full(len(y),np.nan);d=np.full(len(y),np.nan)
        baseline=loc_mean(t["y"],t["inv"]).mean()
        err0=(y-baseline)**2*unit**2
        err1=(y-mu)**2*unit**2
        err2=(y-p)**2*unit**2
        rows.append([err0.mean(),err1.mean(),err2.mean(),np.abs(y-p).mean()*unit,
                     np.abs(y-baseline).mean()*unit,float(np.median(d)),len(y)])
        counts.append(len(h["y"]))
    a=np.array(rows);w=a[:,6];base,gls,gp=a[:,:3].mean(0)
    return dict(taxa=len(a),held_records=sum(counts),held_locations=int(w.sum()),
        rmse_taxon_equal_mean=float(np.sqrt(base)),rmse_taxon_gls=float(np.sqrt(gls)),
        rmse_gp=float(np.sqrt(gp)),mse_skill_vs_equal_mean=float(1-gp/base) if base>0 else np.nan,
        mse_skill_vs_gls=float(1-gp/gls) if gls>0 else np.nan,
        fraction_taxa_improved=float(np.mean(a[:,2]<a[:,0])) if diag["converged"] else np.nan,
        mae_gp=float(a[:,3].mean()),mae_baseline=float(a[:,4].mean()),
        median_taxon_median_nearest_km=float(np.median(a[:,5])),
        location_weighted_mse_skill=float(1-np.average(a[:,2],weights=w)/np.average(a[:,0],weights=w)),
        **dict(zip(("p10_taxon_mse_improvement","median_taxon_mse_improvement","p90_taxon_mse_improvement"),
                   np.quantile(a[:,0]-a[:,2],[.1,.5,.9]))))

def subset(g,mask):
    return {k:g[k][mask] for k in ("y","points","inv")}

def selftest():
    pts,inv,n=points_and_ids(np.array([[0.,180.],[0.,-180.],[0.,0.],[0.,1.],[0.,2.]]))
    assert n==4 and inv[0]==inv[1]
    keep=split_locations(inv,n,SEED)
    assert not set(inv[keep])&set(inv[~keep])
    y=np.array([1.,2.,-.3,.7,.8])
    g=dict(y=y,points=pts,inv=inv)
    T=prepare([g],SEED)
    r,s=.6,150.
    G,ld=gram(T[0],r,s)
    K=np.eye(len(y))+r*H.matern(np.linalg.norm(pts[:,None,:]-pts[None,:,:],axis=2)*EARTH,s)
    A=np.column_stack([np.ones(len(y)),y])
    np.testing.assert_allclose(G,A.T@np.linalg.solve(K,A),atol=1e-9)
    np.testing.assert_allclose(ld,np.linalg.slogdet(K)[1],atol=1e-9)
    v=evaluate(T,r,s)
    assert v["df"]==4 and v["nugget"]>0
    p,d=predict(subset(g,keep),subset(g,~keep),r,s,0.)
    assert np.isfinite(p).all() and np.all(d>0)
    print("PASS full-predecessor dense covariance, fixed-intercept REML and whole-coordinate split",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    # Climate-complete eligibility is inherited, not used to predict or smooth phenotypes.
    joint,prov=load_source(a.source,a.receipt,B.EXTRA)
    assert len(joint)==157822 and joint.accepted_key.nunique()==242
    roster=set(joint.accepted_key);del joint
    single,_=trait_cohorts(a.source)
    estimates=[];validation=[];coverage=[]
    for k,trait in enumerate(TRAITS):
        df=single[trait];df=df[df.accepted_key.isin(roster)]
        assert len(df)==EXPECTED[k] and set(df.accepted_key)==roster
        raw=[]
        for i,(_,g) in enumerate(df.groupby("accepted_key",sort=True)):
            pts,inv,n=points_and_ids(g[["latitude","longitude"]].to_numpy(float))
            y=g[B.PHENOTYPE[k]].to_numpy(float)
            raw.append(dict(y=y,points=pts,inv=inv,locations=n,
                            keep=split_locations(inv,n,SEED+10000*k+i)))
        assert sum(g["locations"] for g in raw)==LOCATIONS[k]
        coverage.append(dict(trait=trait,taxa=len(raw),records=len(df),
            locations=sum(g["locations"] for g in raw),
            multi_location_taxa=sum(g["locations"]>=2 for g in raw),
            singleton_location_taxa=sum(g["locations"]==1 for g in raw)))
        for scope in ("full","training"):
            data=[subset(g,np.ones(len(g["y"]),bool) if scope=="full" else g["keep"]) for g in raw]
            all_y=np.concatenate([g["y"] for g in data]);center=float(all_y.mean());unit=float(all_y.std())
            assert unit>0
            groups=[dict(y=(g["y"]-center)/unit,points=g["points"],inv=g["inv"]) for g in raw]
            train=[subset(g,np.ones(len(g["y"]),bool) if scope=="full" else r["keep"]) for g,r in zip(groups,raw,strict=True)]
            T=prepare(train,SEED+10000*k)
            diag,det=fit(T)
            estimates.append(dict(trait=trait,scope=scope,records=len(all_y),scale_unit=unit,
                contributing_taxa=len(T),**diag,
                spatial_variance_raw=diag["spatial_variance"]*unit**2,nugget_raw=diag["nugget"]*unit**2))
            print("FIT",trait,scope,json.dumps(diag),flush=True)
            if scope=="training":
                held=[subset(g,~r["keep"]) for g,r in zip(groups,raw,strict=True)]
                validation.append(dict(trait=trait,**summarize_cv(groups,train,held,diag,det,unit)))
                print("VALIDATION",trait,json.dumps(validation[-1]),flush=True)
            del T,train,groups;gc.collect()
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in (("spatial_parameters",estimates),("location_holdout",validation),("coverage",coverage)):
        f=pd.DataFrame(rows);assert not set(f)&{"accepted_key","latitude","longitude","obs_id"}
        f.to_csv(a.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="TRAIT_ONLY_SPATIAL_PILOT_COMPLETE",
        source=prov,roster=242,climate_used_in_fit=False,climate_complete_eligibility_inherited=True,
        mean="fixed taxon intercepts",covariance="shared per trait Matérn 3/2 chordal Vecchia15; independent taxon fields",
        split="one fixed 20% distinct exact-coordinate holdout per multi-location taxon; at least one train and test location; all records at a coordinate together; training-only refit",
        scope="full and training fits; pooled REML common variance and scale, not taxon-specific hierarchical hyperparameters",
        validation="local 15-neighbor conditional mean around training GLS intercept vs training equal-location arithmetic mean and GLS intercept; equal taxon/equal held location MSE; no new P or scale selection",
        limitations="Same-source exploratory pilot; raw likelihood record-weighted, dense taxa dominate covariance; independent nugget assumed, not identified measurement error. Random coordinate holdout not geographic extrapolation or independent observer validation. No area mean, no new regional estimator or climate relationship. No individual taxon/coordinate exports. Practical correlation distance is model-derived, not a mandated aggregation radius."
        ),indent=2)+"\n")
if __name__=="__main__":main()
