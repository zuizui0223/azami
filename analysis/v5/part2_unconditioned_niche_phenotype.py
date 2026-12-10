"""Unselected whole occupancy: annual, observation-month and floral distributions.
All source observations retained; no geographic grid weighting or model fitting."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_raw_coordinate_distance as G
from analysis.v5.v143_part2_raw_regional_same_cohort import pca3

S,T,R,F,A,N,D=G.S,G.T,G.R,G.F,G.A,G.N,G.D
OUT=A.ROOT/"part2_unconditioned_niche_phenotype"
SPACES=("annual3","flowering3","trait3")
MODES=("record","observer")
HALF=8
REPS=4
P=.95
KEY=["species","comparison","scale","region","continent"]
METRICS=("overlap","TV","reference_HDR_mass","target_HDR_mass",
         "reference_HDR_cells","target_HDR_cells","intersection_cells",
         "target_shared_volume","reference_shared_volume","HDR_Jaccard",
         "volume_ratio","target_mass_in_reference_HDR","reference_mass_in_target_HDR",
         "target_unshared_volume","reference_unshared_volume")

def hdr(y,w):
    lo,hi,p=G.lattice(y,w)[-1]
    a=np.sort(p.ravel())[::-1]
    cut=a[np.searchsorted(np.cumsum(a),P)]
    m=p>=cut
    mass=float(p[m].sum());n=int(m.sum())
    assert cut>0 and n>0 and P-1e-10<=mass<=1+1e-8
    return (lo,hi,p,m,n,mass)

def geometry(a,b):
    an,bn=a[4],b[4]
    lo=np.maximum(a[0],b[0]);hi=np.minimum(a[1],b[1])
    inter=0;ov=0.;bm=0.;am=0.
    if np.all(lo<hi):
        ia=tuple(slice(int(l),int(h)) for l,h in zip(lo-a[0],hi-a[0]))
        ib=tuple(slice(int(l),int(h)) for l,h in zip(lo-b[0],hi-b[0]))
        pa,pb=a[2][ia],b[2][ib];ma,mb=a[3][ia],b[3][ib]
        inter=int((ma&mb).sum());ov=float(np.minimum(pa,pb).sum())
        bm=float(pb[ma].sum());am=float(pa[mb].sum())
    assert 0<=inter<=min(an,bn) and 0<=ov<=1+1e-8
    assert 0<=bm<=1+1e-8 and 0<=am<=1+1e-8
    ov=float(np.clip(ov,0,1))
    return dict(overlap=ov,TV=1-ov,reference_HDR_mass=a[5],target_HDR_mass=b[5],
        reference_HDR_cells=an,target_HDR_cells=bn,intersection_cells=inter,
        target_shared_volume=inter/bn,reference_shared_volume=inter/an,
        HDR_Jaccard=inter/(an+bn-inter),volume_ratio=bn/an,
        target_mass_in_reference_HDR=bm,reference_mass_in_target_HDR=am,
        target_unshared_volume=1-inter/bn,reference_unshared_volume=1-inter/an)

def group(ix,user,fold):
    ix=np.asarray(ix,int);u=user[ix]
    us,iv,cnt=np.unique(u,return_inverse=True,return_counts=True)
    by=np.argsort(iv,kind="stable")
    ends=np.r_[0,np.cumsum(cnt)]
    uf=[np.unique(u[fold[ix]==h]) for h in (0,1)]
    assert len(uf[0])+len(uf[1])==len(us)
    return dict(ix=ix,uid=u,users=us,uf=uf,
        locations={a:ix[by[ends[k]:ends[k+1]]] for k,a in enumerate(us)},
        weights={"record":np.ones(len(ix))/len(ix) if len(ix) else np.empty(0),
                 "observer":1/(len(us)*cnt[iv]) if len(ix) else np.empty(0)})

def sample(g,rng,exclude):
    out=[];chosen=[]
    for h in (0,1):
        available=np.setdiff1d(g["uf"][h],exclude,assume_unique=True)
        if len(available)<HALF:return None,None
        a=rng.choice(available,HALF,replace=False)
        chosen.extend(a.tolist())
        out.extend(int(rng.choice(g["locations"][v])) for v in a)
    assert len(set(chosen))==2*HALF
    return np.asarray(out,int),np.asarray(chosen)

def depth_draws(sp,meta,n,i):
    draws=[]
    for h in range(REPS):
        rng=np.random.default_rng(S.stable_seed(sp,meta["comparison"],meta["scale"],meta["region"],"same_depth",h))
        b,ub=sample(i,rng,np.empty(0,dtype=int))
        if b is None:return None
        a,ua=sample(n,rng,np.sort(ub))
        if a is None:return None
        assert not np.intersect1d(ua,ub).size
        draws.append((a,b))
    return draws

def half_embedding(y,g,w,fold):
    if min(map(len,g["uf"]))<HALF:return None
    omega=D.OMEGA;ans=[]
    for h in (0,1):
        keep=fold[g["ix"]]==h;ix=g["ix"][keep]
        v=w[keep];v=v/v.sum()
        a=np.zeros(len(omega));b=a.copy()
        for j in range(0,len(ix),1024):
            z=y[ix[j:j+1024]]@omega.T
            a+=v[j:j+1024]@np.cos(z);b+=v[j:j+1024]@np.sin(z)
        ans.append(np.r_[a,b]/np.sqrt(len(omega)))
    return np.stack(ans)

def compare_one(meta,n,i,spaces,fold,out,cache=None):
    sp=meta["species"]
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=HALF
    draws=depth_draws(sp,meta,n,i) if split else None
    supp=dict(**meta,reference_records=len(n["ix"]),target_records=len(i["ix"]),
        reference_observers=len(n["users"]),target_observers=len(i["users"]),
        shared_observers=len(np.intersect1d(n["users"],i["users"])),
        reference_half0=len(n["uf"][0]),reference_half1=len(n["uf"][1]),
        target_half0=len(i["uf"][0]),target_half1=len(i["uf"][1]),
        eligible=ok,split_eligible=split,depth16_eligible=draws is not None,
        status="descriptive" if ok else "insufficient_records_or_observers")
    out["support"].append(supp)
    if not ok:return
    for space,y in spaces.items():
        for mode in MODES:
            row=dict(**meta,space=space,weight=mode,split_crossproduct=np.nan)
            try:
                ck=(space,mode)
                if cache is not None and ck in cache:
                    a,sa=cache[ck]
                else:
                    a=hdr(y[n["ix"]],n["weights"][mode])
                    sa=half_embedding(y,n,n["weights"][mode],fold)
                    if cache is not None:cache[ck]=(a,sa)
                b=hdr(y[i["ix"]],i["weights"][mode])
                row.update(geometry(a,b),status="descriptive")
                if split:
                    sb=half_embedding(y,i,i["weights"][mode],fold)
                    assert sa is not None and sb is not None
                    v=sa-sb
                    row["split_crossproduct"]=float(v[0]@v[1])
            except ValueError as e:
                if "lattice memory gate" not in str(e):raise
                row.update(status="lattice_memory_gate")
            out["comparison"].append(row)
        if draws is None:continue
        row=dict(**meta,space=space,weight="depth16",split_crossproduct=np.nan)
        try:
            w=np.ones(2*HALF)/(2*HALF)
            vals=[geometry(hdr(y[a],w),hdr(y[b],w)) for a,b in draws]
            row.update({k:float(np.mean([v[k] for v in vals])) for k in METRICS},status="descriptive")
            for k in METRICS:
                row[k+"_rep_min"]=min(v[k] for v in vals)
                row[k+"_rep_max"]=max(v[k] for v in vals)
        except ValueError as e:
            if "lattice memory gate" not in str(e):raise
            row.update(status="lattice_memory_gate")
        out["comparison"].append(row)

def annual5(sp,a,b,n,i,out):
    for mode in MODES:
        w=n["weights"][mode];v=i["weights"][mode]
        rng=np.random.default_rng(S.stable_seed(sp,"annual5_complete",mode))
        qn=a[rng.choice(len(a),size=S.NQ,replace=True,p=w)]+rng.normal(0,S.H,(S.NQ,5))
        qi=b[rng.choice(len(b),size=S.NQ,replace=True,p=v)]+rng.normal(0,S.H,(S.NQ,5))
        q=np.vstack((qn,qi));p=S.FD.weighted_density(q,a,w);r=S.FD.weighted_density(q,b,v)
        val=S.tpd_stats(p,r);h=S.NQ//2
        j=np.r_[0:h,S.NQ:S.NQ+h];k=np.r_[h:S.NQ,S.NQ+h:2*S.NQ]
        x=S.tpd_stats(p[j],r[j]);y=S.tpd_stats(p[k],r[k])
        np.testing.assert_allclose(val["TPD_TV"],.5*(x["TPD_TV"]+y["TPD_TV"]),atol=1e-12)
        out["annual5"].append(dict(species=sp,weight=mode,reference_records=len(a),target_records=len(b),
             **val,TPD_TV_half1=x["TPD_TV"],TPD_TV_half2=y["TPD_TV"]))

def contrasts(rows,support):
    d=pd.DataFrame(rows);s=pd.DataFrame(support)
    q=d[d.status=="descriptive"]
    ids=KEY+["weight"]
    wide=q.pivot(index=ids,columns="space",values="overlap").reset_index()
    for k in SPACES:
        if k not in wide:wide[k]=np.nan
    wide=wide.dropna(subset=list(SPACES))
    wide=wide.merge(s,on=KEY,validate="many_to_one")
    wide["trait_minus_annual"]=wide.trait3-wide.annual3
    wide["trait_minus_flowering"]=wide.trait3-wide.flowering3
    wide["flowering_minus_annual"]=wide.flowering3-wide.annual3
    good=wide.groupby(KEY).weight.nunique().rename("complete_weights").reset_index()
    wide=wide.merge(good,on=KEY,validate="many_to_one")
    # All metrics are conditional on the same supported comparison set.
    # Report exact all-three-mode roster, not a different sample per weight.
    rows=[]
    for roster,f in (("all_complete",wide),("all_three_weights",wide[wide.complete_weights==3])):
        for k,g in f.groupby(["species","comparison","scale","weight"],sort=True):
            row=dict(zip(["species","comparison","scale","weight"],k),roster=roster,groups=len(g),
                     target_records=int(g.target_records.sum()))
            for name in (*SPACES,"trait_minus_annual","trait_minus_flowering","flowering_minus_annual"):
                row["mean_"+name]=float(g[name].mean())
                row["median_"+name]=float(g[name].median())
                row["min_"+name]=float(g[name].min())
                row["max_"+name]=float(g[name].max())
            row["positive_trait_minus_annual"]=int((g.trait_minus_annual>0).sum())
            row["positive_trait_minus_flowering"]=int((g.trait_minus_flowering>0).sum())
            rows.append(row)
    return wide,pd.DataFrame(rows)

def species(sp,sn,si,x,t,out):
    frame=pd.concat((sn,si),ignore_index=True);n=len(sn);m=len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    a,b,expl=pca3(x,t)
    exp,_=S.B.exposure(frame);assert np.isfinite(exp).all()
    s,u=F.zscale(exp[:n],exp[n:])
    spaces=dict(annual3=np.vstack((a,b)),flowering3=np.vstack((s,u)),trait3=np.vstack((y,z)))
    rawuser=frame.user_id.astype(str).to_numpy()
    user_names,user=np.unique(rawuser,return_inverse=True)
    hf=np.array([S.M.fold(v) for v in user_names]);fold=hf[user]
    native=np.arange(n);intro=np.arange(n,n+m)
    ng=group(native,user,fold);ig=group(intro,user,fold)
    out["cohort"].append(dict(species=sp,native=n,introduced=m,annual_PC3_fraction=expl,
        unique_observers=len(user_names)))
    cache={}
    for scale,region,continent,mask in S.groups(si):
        meta=dict(species=sp,comparison="introduced_vs_native",scale=scale,region=region,continent=continent)
        g=group(intro[mask],user,fold)
        compare_one(meta,ng,g,spaces,fold,out,cache)
    del cache
    annual5(sp,x,t,ng,ig,out)
    for scale,region,continent,mask in S.groups(sn):
        if scale!="TDWG3":continue
        meta=dict(species=sp,comparison="native_leave_region_out",scale=scale,region=region,continent=continent)
        compare_one(meta,group(native[~mask],user,fold),group(native[mask],user,fold),spaces,fold,out)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare_one(meta,group(native[fold[:n]==0],user,fold),group(native[fold[:n]==1],user,fold),spaces,fold,out)
    print(sp,"full and unconditioned regional comparisons complete",flush=True)

def self_test():
    rng=np.random.default_rng(6);y=rng.normal(size=(40,3));w=np.ones(40)/40
    a=hdr(y,w);v=geometry(a,a)
    np.testing.assert_allclose([v["overlap"],v["target_shared_volume"],v["reference_shared_volume"],v["HDR_Jaccard"],v["volume_ratio"]],1.,atol=1e-8)
    b=hdr(y+20,w);v=geometry(a,b)
    assert v["overlap"]==0 and v["intersection_cells"]==0
    u=np.arange(64);fold=u%2;g=group(np.arange(32),u,fold);h=group(np.arange(32,64),u,fold)
    x,ids=sample(g,rng,np.empty(0,dtype=int));z,js=sample(h,rng,np.sort(ids))
    assert len(x)==len(z)==16 and not np.intersect1d(ids,js).size
    np.testing.assert_allclose(g["weights"]["observer"].sum(),1)
    # Validate repeat-observer weight and no reuse across sample arms.
    u=np.repeat(np.arange(40),2);fold=u%2
    g=group(np.arange(80),u,fold)
    x,ids=sample(g,rng,np.empty(0,dtype=int));z,js=sample(g,rng,np.sort(ids))
    assert len(np.unique(u[x]))==len(np.unique(u[z]))==16 and not np.intersect1d(ids,js).size
    print("PASS unconditioned three-space density/HDR geometry and disjoint equal-observer depth",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Historical source/annual reference replay only. No cell-based selection or weighting of outcome rows.
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("cohort","support","comparison","annual5")};total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,out)
        for k,v in out.items():
            q=pd.DataFrame(v);assert not set(q)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
            q.to_csv(OUT/(k+".csv"),index=False)
    assert total==161089
    q=pd.DataFrame(out["comparison"])
    assert not q.duplicated(KEY+["weight","space"]).any()
    good=q[q.status=="descriptive"]
    np.testing.assert_allclose(good.overlap+good.TV,1.,atol=1e-10)
    z,summary=contrasts(out["comparison"],out["support"])
    z.to_csv(OUT/"paired_space_contrasts.csv",index=False);summary.to_csv(OUT/"summary.csv",index=False)
    T.receipt("receipt",dict(status="COMPLETE",cohort=total,spaces=SPACES,bandwidth=G.H,
        feature_quadrature=G.STEP,HDR_mass=P,depth_observers=2*HALF,depth_reps=REPS,
        annual5_MC_per_arm=S.NQ,no_annual_core_selection=True,no_geo_grid_weight=True,
        observed_occupancy_not_physiological_niche=True,aggregate_only=True,no_pvalues=True))
    print(z[(z.scale=="all")][["species","comparison","weight","annual3","flowering3","trait3","trait_minus_annual"]].to_string(index=False),flush=True)
    print(summary[(summary.scale=="TDWG3")&(summary.roster=="all_three_weights")][["species","comparison","weight","groups","mean_annual3","mean_flowering3","mean_trait3"]].to_string(index=False),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
