"""Continuous-coordinate Part II comparison: raw pairs and Part I-style local TPD.
No geographic cell aggregation/weights, no model fitting, aggregate output only."""
import sys
from pathlib import Path
from itertools import product,combinations
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter
from scipy.stats import wasserstein_distance,spearmanr
from analysis.v5 import part2_simple_regional_tpd as S
from analysis.v5 import part2_regional_modules_isolation as J
T,R,F,A,N,D=S.T,S.R,S.F,S.A,S.N,S.D
OUT=A.ROOT/"part2_raw_coordinate_distance"
EARTH=6371.0088
H=.5
STEP=.25
K=16
MAX_CANDIDATES=128
MAX_ANCHORS=64
NPAIRS=2000000
BINS=np.array([0.,1.,10.,100.,900.,2000.,5000.,10000.,np.inf])
NB=len(BINS)-1
SUBS=tuple(combinations(range(3),1))+tuple(combinations(range(3),2))+((0,1,2),)
LABELS=tuple("+".join(S.TRAITS[i] for i in q) for q in SUBS)
MODES=("record","observer")

def coords(f):
    return canon(f[["latitude","longitude"]].to_numpy(float))
def canon(g):
    g=np.array(g,float,copy=True)
    g[:,1]=(g[:,1]+180)%360-180
    g[np.abs(g[:,0])==90,1]=0.
    return g
def unit(g):
    return R.unit(g[:,0],g[:,1])
def chord(km):
    return 2*np.sin(np.asarray(km)/(2*EARTH))
def km(v):
    return R.km(v)
def band(d):
    return np.searchsorted(BINS[1:],d,side="right")
def label(b):
    return f"{BINS[b]:g}-{BINS[b+1]:g}"
def weight(user,mode,base=None):
    w=np.ones(len(user)) if base is None else np.array(base,float,copy=True)
    if mode=="observer":
        _,iv,n=np.unique(user,return_inverse=True,return_counts=True)
        w/=n[iv]
    return w/w.sum()
def rho(x,y):
    x=np.asarray(x);y=np.asarray(y);q=np.isfinite(x)&np.isfinite(y)
    if q.sum()<8 or len(np.unique(x[q]))<2 or len(np.unique(y[q]))<2:return np.nan
    return float(spearmanr(x[q],y[q]).statistic)

def raw_pairs(sp,ra,f,x,y,mode,out):
    u=f.user_id.astype(str).to_numpy();_,uid=np.unique(u,return_inverse=True)
    n=len(y);w=weight(u,mode);z=unit(coords(f))
    var=w@((y-w@y)**2)
    varsub=np.array([var[list(q)].sum() for q in SUBS])
    rng=np.random.default_rng(S.stable_seed(sp,ra,mode,"raw_pairs"))
    # 2 fixed independent half streams; endpoint support tracked by band.
    counts=np.zeros((2,NB),np.int64)
    sums=np.zeros((2,NB,2+2*len(SUBS)))
    seen=np.zeros((NB,n),bool);excluded=0
    for h in range(2):
        for start in range(0,NPAIRS//2,100000):
            m=min(100000,NPAIRS//2-start)
            if mode=="record":a,b=rng.integers(n,size=(2,m))
            else:a,b=rng.choice(n,size=(2,m),p=w)
            ok=uid[a]!=uid[b];excluded+=int((~ok).sum());a=a[ok];b=b[ok]
            d=km(np.linalg.norm(z[a]-z[b],axis=1));j=band(d)
            cl=np.sqrt(np.mean((x[a]-x[b])**2,axis=1))
            sq=(y[a]-y[b])**2
            s=np.column_stack([sq[:,list(q)].sum(1) for q in SUBS])
            v=np.column_stack((d,cl,.5*s,np.exp(-s/(4*H*H))))
            counts[h]+=np.bincount(j,minlength=NB)
            for k in range(v.shape[1]):
                sums[h,:,k]+=np.bincount(j,weights=v[:,k],minlength=NB)
            seen[j,a]=True;seen[j,b]=True
    assert int(counts.sum())+excluded==NPAIRS
    out["raw_support"].append(dict(species=sp,range=ra,weight=mode,records=n,
        observers=len(np.unique(uid)),proposed=NPAIRS,rejected_same_observer=excluded,
        accepted=int(counts.sum()),sampled_unique_records=int(seen.any(0).sum())))
    for b in range(NB):
        cnt=int(counts[:,b].sum());nobs=len(np.unique(uid[seen[b]]))
        good=cnt>=20 and nobs>=10
        v=sums[:,b].sum(0)/cnt if cnt else np.full(sums.shape[-1],np.nan)
        vv=np.divide(sums[:,b],counts[:,b,None],out=np.full_like(sums[:,b],np.nan),where=counts[:,b,None]>0)
        for i,s in enumerate(LABELS):
            out["raw_distance"].append(dict(species=sp,range=ra,weight=mode,band=label(b),band_index=b,
                subset=s,pairs=cnt,unique_records=int(seen[b].sum()),observers=nobs,
                half1_pairs=int(counts[0,b]),half2_pairs=int(counts[1,b]),status="descriptive" if good else "insufficient_support",
                mean_km=float(v[0]),mean_annual_RMS=float(v[1]),
                semivariance=float(v[2+i]),relative_semivariance=float(v[2+i]/varsub[i]) if varsub[i]>0 else np.nan,
                range_variance=float(varsub[i]),kernel_similarity=float(v[2+len(SUBS)+i]),
                semivariance_half1=float(vv[0,2+i]),semivariance_half2=float(vv[1,2+i]),
                similarity_half1=float(vv[0,2+len(SUBS)+i]),similarity_half2=float(vv[1,2+len(SUBS)+i])))

def candidates(g):
    # The exact geographic rule used by Part I, PR206.
    v=np.unique(g,axis=0);z=unit(v)
    first=int(np.argmax(z@z.mean(0)));near=np.full(len(v),np.inf);ids=[]
    for _ in range(min(len(v),MAX_CANDIDATES)):
        ids.append(first)
        near=np.minimum(near,np.sum((z-z[first])**2,axis=1));near[ids]=-1.
        first=int(np.argmax(near))
    return v[ids]

def anchors(f):
    g=coords(f);xyz=unit(g);tree=cKDTree(xyz);out=[];n=0
    for a in candidates(g):
        n+=1;z=unit(a[None,:])[0]
        d,_=tree.query(z,k=min(K,len(g)))
        h=float(np.clip(1.5*km(np.max(d)),1.,100.))
        r=float(chord(h));ix=np.asarray(tree.query_ball_point(z,r),int)
        u=np.linalg.norm(xyz[ix]-z,axis=1)/r;use=u<1.
        ix=ix[use];u=u[use]
        if len(ix)<4:continue
        w=(1-u)**4*(1+4*u);w/=w.sum();eff=1/(w@w)
        if eff<4:continue
        out.append(dict(geo=a,xyz=z,ix=ix,w=w,h=h,eff=float(eff)))
        if len(out)==MAX_ANCHORS:break
    return out,n

def lattice(y,w):
    # Part I trilinear trait-space quadrature, not geographic cells.
    v=y/STEP;b=np.floor(v).astype(np.int64);f=v-b
    sigma=H/STEP;pad=int(np.ceil(4*sigma))+1
    lo=b.min(0)-pad;hi=b.max(0)+pad+2
    shape=tuple(hi-lo)
    if np.prod(shape,dtype=np.int64)>30000000:
        raise ValueError("Part I trait lattice memory gate")
    p=np.zeros(shape,float)
    for o in product((0,1),repeat=3):
        o=np.array(o);ix=b+o-lo
        np.add.at(p,tuple(ix.T),np.prod(np.where(o,f,1-f),axis=1)*w)
    np.testing.assert_allclose(p.sum(),1.,atol=1e-10)
    p=gaussian_filter(p,sigma=sigma,mode="constant",truncate=4.)
    np.testing.assert_allclose(p.sum(),1.,atol=1e-8)
    return [(lo[list(q)],hi[list(q)],p.sum(axis=tuple(i for i in range(3) if i not in q))) for q in SUBS]

def overlap(a,b):
    lo=np.maximum(a[0],b[0]);hi=np.minimum(a[1],b[1])
    if np.any(lo>=hi):return 0.
    ia=tuple(slice(int(l),int(h)) for l,h in zip(lo-a[0],hi-a[0]))
    ib=tuple(slice(int(l),int(h)) for l,h in zip(lo-b[0],hi-b[0]))
    val=float(np.minimum(a[2][ia],b[2][ib]).sum())
    assert -1e-10<=val<=1+1e-8
    return min(1.,max(0.,val))

def split(y,u,w):
    fold=np.array([S.M.fold(v) for v in u])
    ns=[len(np.unique(u[fold==h])) for h in (0,1)]
    if min(ns)<8:return None,ns
    vec=[]
    for h in (0,1):
        z=y[fold==h];v=w[fold==h];v=v/v.sum()
        row=[]
        for q in SUBS:
            ix=list(q);p=z[:,ix]@D.OMEGA[:,ix].T
            row.append(np.r_[v@np.cos(p),v@np.sin(p)]/np.sqrt(D.M))
        vec.append(row)
    return np.asarray(vec),ns

def isolation(wild,query):
    g=np.unique(coords(wild),axis=0);assert len(g)>=6
    d,_=cKDTree(unit(g)).query(unit(query),k=6)
    assert np.max(d[:,0])<1e-10
    return km(d[:,1]),km(d[:,5]),len(g)

def local(sp,ra,wild,f,x,y,out):
    iso1,iso5,nloc=isolation(wild,coords(f));u=f.user_id.astype(str).to_numpy()
    a,cand=anchors(f);cover=np.unique(np.concatenate([v["ix"] for v in a])) if a else np.empty(0,int)
    ok=len(a)>=8 and len(cover)>=40
    out["anchor_support"].append(dict(species=sp,range=ra,records=len(f),wild_records=len(wild),
        unique_wild_coordinates=nloc,candidates_examined=cand,anchors=len(a),covered_records=len(cover),
        covered_observers=len(np.unique(u[cover])),status="descriptive" if ok else "insufficient_range_support",
        all_record_mean_nearest_km=float(iso1.mean()),all_record_median_nearest_km=float(np.median(iso1)),
        all_record_mean_fifth_km=float(iso5.mean()),all_record_median_fifth_km=float(np.median(iso5)),
        covered_mean_fifth_km=float(iso5[cover].mean()) if len(cover) else np.nan))
    if not a:return
    q=np.stack([v["geo"] for v in a]);d1,d5,_=isolation(wild,q)
    for i,v in enumerate(a):
        v["iso1"]=d1[i];v["iso5"]=d5[i];v["users"]=u[v["ix"]]
        v["disp"],v["nobs"]=J.observer_dispersion(y[v["ix"]],v["users"])
    pairs=[]
    for i,j in combinations(range(len(a)),2):
        g=float(km(np.linalg.norm(a[i]["xyz"]-a[j]["xyz"])))
        if g<=a[i]["h"]+a[j]["h"]+1e-8:continue
        assert len(np.intersect1d(a[i]["ix"],a[j]["ix"]))==0
        pairs.append((i,j,g))
    for mode in MODES:
        for v in a:
            w=weight(v["users"],mode,v["w"]);ix=v["ix"]
            v["mw"]=w;v["meff"]=1/(w@w)
            p=y[ix];vv=w@((p-w@p)**2)
            v["var"]=np.r_[vv,vv.sum()]
            v["lattice"]=lattice(p,w)
            v["split"],v["halfobs"]=split(p,v["users"],w)
        for k,module in enumerate(("chroma","angle","outline","joint")):
            v=np.array([p["var"][k] for p in a])
            disp=np.array([np.nan if p["disp"] is None else p["disp"][k] for p in a])
            no=np.array([p["nobs"] for p in a]);radius=np.array([p["h"] for p in a])
            good=np.isfinite(disp);out["isolation_dispersion"].append(dict(species=sp,range=ra,weight=mode,module=module,
                anchors=len(a),eligible_dispersion_anchors=int(good.sum()),mean_variance=float(v.mean()),
                mean_observer_dispersion=float(disp[good].mean()) if good.any() else np.nan,
                median_anchor_fifth_km=float(np.median(d5)),mean_anchor_fifth_km=float(d5.mean()),
                rho_fifth_variance=rho(d5,v),rho_fifth_observer_dispersion=rho(d5,disp),
                rho_nearest_observer_dispersion=rho(d1,disp),rho_fifth_observers=rho(d5,no),
                rho_fifth_radius=rho(d5,radius),rho_dispersion_observers=rho(disp,no),
                status="descriptive" if ok else "insufficient_range_support"))
        rr=[]
        for i,j,g in pairs:
            p,q=a[i],a[j]
            W=float(np.mean([wasserstein_distance(x[p["ix"],k],x[q["ix"],k],u_weights=p["mw"],v_weights=q["mw"]) for k in range(x.shape[1])]))
            ov=np.array([overlap(v,w) for v,w in zip(p["lattice"],q["lattice"])])
            for k,v in enumerate(SUBS):
                for l,s in enumerate(SUBS):
                    if set(v)<set(s):assert ov[l]<=ov[k]+1e-7
            qp=None
            if p["split"] is not None and q["split"] is not None:
                zz=p["split"]-q["split"];qp=(zz[0]*zz[1]).sum(1)
            rr.append(dict(i=i,j=j,band=int(band(g)),km=g,climate=W,
                radius=.5*(p["h"]+q["h"]),ess=.5*(p["meff"]+q["meff"]),
                min_ess=min(p["meff"],q["meff"]),observers=.5*(p["nobs"]+q["nobs"]),tv=1-ov,q=qp))
        for b in range(NB):
            r=[v for v in rr if v["band"]==b];q=[v for v in r if v["q"] is not None]
            for support,t in (("all_pairs",r),("split_observer_pairs",q)):
                nodes={v[k] for v in t for k in ("i","j")};count=len(t)
                good=ok and count>=20 and len(nodes)>=8
                def avg(name):return float(np.mean([v[name] for v in t])) if t else np.nan
                for k,s in enumerate(LABELS):
                    vals=np.array([v["tv"][k] for v in t])
                    loo=[]
                    if good:
                        for node in nodes:
                            keep=np.array([v["i"]!=node and v["j"]!=node for v in t])
                            if keep.any():loo.append(float(vals[keep].mean()))
                    out["local_distance"].append(dict(species=sp,range=ra,weight=mode,band=label(b),band_index=b,
                       subset=s,support=support,pairs=count,anchors=len(nodes),status="descriptive" if good else "insufficient_support",
                       mean_km=avg("km"),mean_annual_W1=avg("climate"),mean_radius_km=avg("radius"),
                       mean_ess=avg("ess"),mean_min_ess=avg("min_ess"),mean_observers=avg("observers"),
                       TPD_TV=float(vals.mean()) if count else np.nan,
                       TPD_overlap=float(1-vals.mean()) if count else np.nan,
                       delete_anchor_min=min(loo) if loo else np.nan,delete_anchor_max=max(loo) if loo else np.nan,
                       split_crossproduct=float(np.mean([v["q"][k] for v in t])) if count and support=="split_observer_pairs" else np.nan))
        print(sp,ra,mode,"anchors",len(a),"pairs",len(rr),"split",sum(v["q"] is not None for v in rr),flush=True)
        for v in a:del v["lattice"],v["split"]

def comparisons(rows,kind):
    d=pd.DataFrame(rows);out=[]
    k=["species","weight","band","band_index","subset"]
    if kind=="local":k+=["support"]
    a=d[d.range=="native"].drop(columns="range");b=d[d.range=="introduced"].drop(columns="range")
    z=a.merge(b,on=k,suffixes=("_native","_introduced"),validate="one_to_one")
    z["status"]=np.where((z.status_native=="descriptive")&(z.status_introduced=="descriptive"),"shared_band_descriptive","insufficient_shared_support")
    metrics=["mean_km","semivariance","relative_semivariance","kernel_similarity","mean_annual_RMS"] if kind=="raw" else ["mean_km","TPD_TV","split_crossproduct","mean_annual_W1","mean_radius_km","mean_ess","mean_min_ess","mean_observers"]
    for m in metrics:z["delta_"+m]=z[m+"_introduced"]-z[m+"_native"]
    return z

def self_test():
    rng=np.random.default_rng(5);y=rng.normal(size=(40,3));w=np.ones(40)/40
    p=lattice(y,w)
    np.testing.assert_allclose([v[2].sum() for v in p],1.)
    np.testing.assert_allclose([overlap(v,v) for v in p],1.,atol=1e-10)
    q=lattice(y+1,w);v=[overlap(a,b) for a,b in zip(p,q)]
    assert v[-1]<=min(v[:3])+1e-8
    z=np.column_stack((np.zeros(80),np.linspace(0,.08,80)))
    f=pd.DataFrame({"latitude":z[:,0],"longitude":z[:,1],"user_id":np.arange(80).astype(str)})
    a,n=anchors(f);assert a and all(1<=v["h"]<=100 and v["eff"]>=4 for v in a)
    b,c,n=isolation(f,coords(f));assert n==80 and np.all(c>=b)
    np.testing.assert_array_equal(band(np.array([0.,.5,1.,10.,100.,10000.])),[0,0,1,2,3,7])
    v,n=J.observer_dispersion(y,np.arange(len(y)))
    np.testing.assert_allclose(v[:3],y.var(0,ddof=1),atol=1e-10)
    print("PASS Part I geographic anchor geometry, seven projected TPD identities, distance bands and isolation",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Original climate/source eligibility replay only; these cell keys are NOT
    # used to aggregate or weight the spatial differentiation endpoints.
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("raw_support","raw_distance","anchor_support","local_distance","isolation_dispersion")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si);y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        for ra,f,c,v in (("native",sn,x,y),("introduced",si,t,z)):
            for mode in MODES:raw_pairs(sp,ra,f,c,v,mode,out)
            local(sp,ra,g[g.range_state==ra],f,c,v,out)
            for key,rows in out.items():
                df=pd.DataFrame(rows)
                assert not set(df)&{"obs_id","user_id","latitude","longitude","anchor_id","coord","pair_id"}
                df.to_csv(OUT/(key+".csv"),index=False)
    assert total==161089
    for name,kind in (("raw_distance","raw"),("local_distance","local")):
        comparisons(out[name],kind).to_csv(OUT/(kind+"_native_introduced_comparison.csv"),index=False)
    T.receipt("receipt",dict(status="COMPLETE",cohort=total,raw_pairs_per_range_weight=NPAIRS,
        bandwidth=H,feature_quadrature=STEP,anchor_geometry="Part I PR206: maximin 128/64, 16th nearest, 1..100 km, ESS>=4",
        distance_bins=[str(v) for v in BINS],no_geographic_grid_weight_or_aggregation=True,
        no_raw_exports=True,conditional_descriptive_only=True))
    print(pd.DataFrame(out["anchor_support"]).to_string(index=False),flush=True)
    q=comparisons(out["raw_distance"],"raw")
    print(q.query("weight=='record' and subset=='chroma+angle+outline'")[["species","band","pairs_native","pairs_introduced","delta_mean_km","delta_kernel_similarity","delta_relative_semivariance","status"]].to_string(index=False),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
