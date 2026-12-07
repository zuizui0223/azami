"""Part II original observation-level screen: no geographic cell aggregation.
Spatial blocks are dependence clusters only; original climate reference is frozen.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from analysis.v5 import v143_part2_invasion_distance as base
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_raw_observations"
TRAITS=base.TRAITS
K=20
R=6371.0088
LOCAL=100.
DENSITY=50.
def unit(lat,lon):
    a,b=np.radians(lat),np.radians(lon)
    return np.column_stack((np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)))
def chord(km):return 2*np.sin(km/(2*R))
def km(d):return 2*R*np.arcsin(np.clip(d/2,0,1))
def weights(f):
    if f.empty:return {k:np.empty(0,float) for k in ("records","observer_balanced","local_density_balanced")}
    _,ix,cnt=np.unique(f.user_id.to_numpy(),return_inverse=True,return_counts=True)
    w1=1./cnt[ix]
    v=unit(f.latitude,f.longitude)
    cnt=cKDTree(v).query_ball_point(v,chord(DENSITY),return_length=True)
    w2=1./np.asarray(cnt,float)
    return {"records":np.ones(len(f)),"observer_balanced":w1,"local_density_balanced":w2}
def block(f):
    i=np.clip(np.floor((f.latitude.to_numpy()+90)/20),0,8).astype(int)
    j=np.floor(((f.longitude.to_numpy()+180)%360)/20).astype(int)
    return i*18+j
def region(f):return base.regions(f.latitude,f.longitude)
def masks(f):
    a=region(f);south=f.latitude.to_numpy()<0
    out={("destination",g):a==g for g in base.REGIONS}
    out.update({("hemisphere","north"):~south,("hemisphere","south"):south,("pooled","all"):np.ones(len(f),bool)})
    return out
def cols():return [n.COLS[n.NAMES.index(z)] for z in TRAITS]
def eligible(f):
    ok=np.isfinite(f[list(r.AXES)+cols()].to_numpy(float)).all(1)
    ok &= f[cols()[1]].between(0,180).to_numpy()
    return f.loc[ok].copy().reset_index(drop=True)
def classify(f,tr,edges,nat):
    q=tr(f)
    uv=np.column_stack([np.searchsorted(e,q[:,j],side="right")-1 for j,e in enumerate(edges)])
    for j,e in enumerate(edges):uv[q[:,j]==e[-1],j]=len(e)-2
    ok=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    label=np.full(len(f),-1,int)
    label[ok]=(~n._probability_content(nat,.95)[uv[ok,0],uv[ok,1]]).astype(int)
    return label
def center(a,g,w):
    a=np.asarray(a,float)
    one=a.ndim==1
    if one:a=a[:,None]
    _,ix=np.unique(g,return_inverse=True)
    mass=np.bincount(ix,weights=w)
    mean=np.column_stack([np.bincount(ix,weights=w*a[:,j])/mass for j in range(a.shape[1])])
    z=a-mean[ix]
    return z[:,0] if one else z
def meat(scores,g):
    ix,_=pd.factorize(g,sort=False)
    count=len(np.unique(ix))
    s=np.column_stack([np.bincount(ix,weights=scores[:,j]) for j in range(scores.shape[1])])
    return s.T@s,count
def fit(x,y,g,blocks,users,w,scale=None,standardize=True):
    x=center(x,g,w);y=center(y,g,w)
    if standardize:
        scale=np.sqrt(np.average(x*x,weights=w,axis=0)) if scale is None else scale
    else:scale=np.ones(x.shape[1])
    if not np.all(scale>1e-10):raise ValueError("constant predictor")
    x=x/scale
    cond=float(np.linalg.cond(x*np.sqrt(w[:,None])))
    if np.linalg.matrix_rank(x)<x.shape[1] or cond>30:raise ValueError("rank or condition")
    p=x.shape[1];ng=len(np.unique(g));N=len(y)
    if N<=ng+p:raise ValueError("no residual df")
    inv=np.linalg.inv(x.T@(w[:,None]*x))
    beta=inv@x.T@(w*y)
    scores=x*(w*(y-x@beta))[:,None]
    m1,g1=meat(scores,blocks);m2,g2=meat(scores,users)
    joint=pd.MultiIndex.from_arrays([blocks,users])
    m3,g3=meat(scores,joint)
    cov=None
    if min(g1,g2,g3)>=2:
        cf=(N-1)/(N-ng-p)
        cov=inv@(cf*(g1/(g1-1)*m1+g2/(g2-1)*m2-g3/(g3-1)*m3))@inv
        cov=(cov+cov.T)/2
    se=np.full(p,np.nan);pv=se.copy();lo=se.copy();hi=se.copy()
    if cov is not None and np.linalg.eigvalsh(cov).min()>=-1e-12 and min(g1,g2)>=10:
        se=np.sqrt(np.maximum(np.diag(cov),0));df=min(g1,g2)-1
        valid=se>1e-12
        pv[valid]=2*t.sf(abs(beta[valid]/se[valid]),df)
        lo[valid]=beta[valid]-t.ppf(.975,df)*se[valid];hi[valid]=beta[valid]+t.ppf(.975,df)*se[valid]
    return beta,se,pv,lo,hi,scale,cond

def fit_rows(sp,f,xx,ys,g,groups,w,terms,scope,out,allow_p=True,standardize=True):
    # f and supplied weights already restricted to the same fixed cohort.
    x=np.asarray(xx,float);bl=block(f);users=f.user_id.to_numpy()
    sc=None
    for name,y in ys.items():
        for weight,ww in w.items():
            info=dict(species=sp,scope=scope,endpoint=name,weight=weight,records=len(f),
                      blocks=len(np.unique(bl)),observers=len(np.unique(users)),groups=len(np.unique(g)))
            status="insufficient_support";fit0=None
            if len(f)>=60 and len(np.unique(g))>=groups and x.shape[0]==len(y):
                try:
                    fit0=fit(x,y,g,bl,users,ww,sc,standardize)
                    if weight=="records":sc=fit0[5]
                    status="estimated" if weight=="records" and allow_p and np.isfinite(fit0[2]).all() else "descriptive"
                except (ValueError,np.linalg.LinAlgError):pass
            for j,term in enumerate(terms):
                row=dict(**info,term=term,status=status)
                if fit0 is not None:
                    bb,ss,pv,lo,hi,_,cond=fit0
                    row.update(beta=bb[j],condition=cond)
                    if weight=="records" and allow_p and np.isfinite(pv[j]):
                        row.update(se=ss[j],p=pv[j],lo=lo[j],hi=hi[j])
                out.append(row)

def distance(sn,si):
    a=sn[list(r.AXES)].to_numpy(float);b=si[list(r.AXES)].to_numpy(float)
    mu=a.mean(0);sd=a.std(0);v=sn[cols()].to_numpy(float);u=si[cols()].to_numpy(float);ts=v.std(0)
    assert np.all(sd>0) and np.all(ts>0) and len(a)>=K
    dd,ix=cKDTree((a-mu)/sd).query((b-mu)/sd,k=K,workers=1)
    gd,_=cKDTree(unit(sn.latitude,sn.longitude)).query(unit(si.latitude,si.longitude),k=1,workers=1)
    delta=(u-v[ix].mean(1))/ts
    y={name:delta[:,j] for j,name in enumerate(TRAITS)}
    y["joint_rms"]=np.sqrt(np.mean(delta**2,axis=1))
    return np.column_stack((np.log1p(km(gd)),dd[:,0])),y
def local_support(f,lab):
    reg=region(f);v=unit(f.latitude,f.longitude);keep=np.zeros(len(f),bool)
    for g in np.unique(reg):
        for k in (0,1):
            a=np.flatnonzero((reg==g)&(lab==k));b=np.flatnonzero((reg==g)&(lab==1-k))
            if len(a) and len(b):
                d,_=cKDTree(v[b]).query(v[a],k=1)
                keep[a]=d<=chord(LOCAL)+1e-12
    return keep
def summarize(sp,sn,si,lab,x,y,out):
    v=sn[cols()].to_numpy(float);u0=si[cols()].to_numpy(float)
    q20,q80=np.quantile(v,[.2,.8],axis=0);lo=v.min(0);hi=v.max(0)
    low=u0<q20;high=u0>=q80
    outside=np.any((u0<lo)|(u0>hi),axis=1)
    for j,trait in enumerate(TRAITS):
        out["native_reference"].append(dict(species=sp,trait=trait,records=len(sn),observers=sn.user_id.nunique(),
            q20=q20[j],q80=q80[j],mean=v[:,j].mean(),sd=v[:,j].std()))
    w=weights(si);bl=block(si);reg=region(si)
    for (kind,label),sel in masks(si).items():
        for k in (-1,0,1):
            ix=sel&(lab==k)
            for mode,ww in w.items():
                row=dict(species=sp,group_type=kind,group=label,novel=k,weight=mode,records=int(ix.sum()),
                    blocks=len(np.unique(bl[ix])),observers=si.loc[ix,"user_id"].nunique())
                if ix.sum()>=5:
                    a=ww[ix]
                    row.update(geo_median_km=float(np.median(np.expm1(x[ix,0]))),
                       climate_distance_median=float(np.median(x[ix,1])),
                       joint_rms=float(np.average(y["joint_rms"][ix],weights=a)),
                       outside_native_raw_range=float(np.average(outside[ix],weights=a)))
                    for j,tr in enumerate(TRAITS):
                        z=u0[ix,j];m=np.average(z,weights=a)
                        row.update({f"{tr}_mean":m,f"{tr}_sd":np.sqrt(np.average((z-m)**2,weights=a)),
                                    f"{tr}_low":np.average(low[ix,j],weights=a),f"{tr}_high":np.average(high[ix,j],weights=a),
                                    f"{tr}_middle":1-np.average(low[ix,j]+high[ix,j].astype(int),weights=a)})
                out["regional"].append(row)
    for scope,sel in (("all",np.ones(len(si),bool)),("south",si.latitude.to_numpy()<0)):
        keep=np.zeros(len(si),bool)
        for g in np.unique(reg[sel]):
            ix=sel&(reg==g)
            if ix.sum()>=20 and len(np.unique(bl[ix]))>=2:keep|=ix
        fit_rows(sp,si.loc[keep],x[keep],{k:v[keep] for k,v in y.items()},reg[keep],2,
                 weights(si.loc[keep]),("log_geographic_distance","climate_distance"),scope,out["distance"],
                 allow_p=True)
    near=local_support(si,lab);g=np.array([f"{a}:{b}" for a,b in zip(reg,bl)])
    for (kind,label),sel in masks(si).items():
        keep=near&sel
        for a in np.unique(g[keep]):
            ix=keep&(g==a)
            if len(np.unique(lab[ix]))!=2:keep[ix]=False
        na=int((keep&(lab==0)).sum());nn=int((keep&(lab==1)).sum())
        ng=len(np.unique(g[keep]))
        out["local_support"].append(dict(species=sp,group_type=kind,group=label,analogous=na,novel=nn,strata=ng,
            observers=si.loc[keep,"user_id"].nunique(),blocks=len(np.unique(bl[keep]))))
        # Fit at least 20 per climate class, >=3 strata, >=60 total; no
        # geographic aggregation; descriptive destination-specific estimates.
        ix=keep if min(na,nn)>=20 and ng>=3 else np.zeros(len(si),bool)
        ww=weights(si.loc[ix])
        fit_rows(sp,si.loc[ix],lab[ix,None],{"low_chroma":low[ix,0].astype(float),"high_chroma":high[ix,0].astype(float)},
            g[ix],3,ww,("novel_vs_analogous",),label,out["local"],allow_p=kind!="destination",standardize=False)
def self_test():
    np.testing.assert_allclose(km(np.linalg.norm(unit([0],[179])-unit([0],[-179]),axis=1)),[222.390160467],rtol=1e-8)
    rng=np.random.default_rng(24);N=240;g=np.repeat(np.arange(12),20);b=np.repeat(np.arange(12),20);u=np.tile(np.arange(20),12)
    x=rng.normal(size=(N,2));y=.5*x[:,0]-.2*x[:,1]+g+rng.normal(size=N)*.1
    fit0=fit(x,y,g,b,u,np.ones(N),standardize=False)
    np.testing.assert_allclose(fit0[0],[.5,-.2],atol=.03)
    f=pd.DataFrame(dict(latitude=[0.,0.,0.],longitude=[179.8,-179.8,-170.],user_id=["a","b","a"]))
    assert list(weights(f)["observer_balanced"])==[.5,1.,.5]
    np.testing.assert_allclose(weights(f)["local_density_balanced"],[.5,.5,1.])
    print("geodesic, observation weights and two-way fixed-effect fit checks passed")
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Original balancing only to replay the fixed climate reference, never to
    # select observations for the raw phenotype analysis.
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("cohort","native_reference","regional","distance","local_support","local")}
    oldD={"Cirsium arvense":.47393796854546466,"Cirsium vulgare":.4424543915282124}
    for sp,f in wild.groupby("taxon_name",sort=True):
        f=f.sort_values("obs_id",kind="stable")
        original=f[f.obs_id.isin(ref_ids)].dropna(subset=list(r.AXES))
        rn,ri=[original.loc[original.range_state==z] for z in r.RANGES]
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],rn,ri,return_grid=True)
        D=1-abs(nat-inv).sum()/2;np.testing.assert_allclose(D,oldD[sp],atol=1e-5)
        sn,si=[eligible(f.loc[f.range_state==z]) for z in r.RANGES]
        for state,d in zip(r.RANGES,(sn,si)):
            out["cohort"].append(dict(species=sp,range=state,source_records=int((f.range_state==state).sum()),
                complete_raw_records=len(d),observers=d.user_id.nunique(),original_climate_reference_D=D))
        lab=classify(si,tr,edges,nat)
        x,y=distance(sn,si);summarize(sp,sn,si,lab,x,y,out)
        print(sp,"observation analysis complete",flush=True)
    for key,rows in out.items():
        df=pd.DataFrame(rows)
        if key in ("distance","local"):
            if "p" not in df:df["p"]=np.nan
            family=df.weight.eq("records")
            if key=="local":family &= df.scope.isin(["all","north","south"])
            size=32 if key=="distance" else 12
            assert family.sum()==size
            df.loc[family,"holm"]=multipletests(df.loc[family,"p"].fillna(1),method="holm")[1]
            df.loc[df.p.isna(),"holm"]=np.nan
        df.to_csv(OUT/(key+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",analysis_unit="original observation; no geographic cell aggregation or observer-cell dedup",
        planned_distance_tests=32,planned_local_chroma_tests=12,local_radius_km=LOCAL,density_radius_km=DENSITY,
        native_climate_neighbors=K,original_climate_reference_replayed=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
