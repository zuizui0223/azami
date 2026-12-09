"""R3 density-rarity bridge: reconcile historic R-cell and observation results.
Fixed native Gaussian references; no new hypervolume thresholds or R4 tail search.
Only aggregate results leave the authorized runner.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from analysis.v5 import v143_gaussian_membership_bridge as G
from analysis.v5 import v143_part2_raw_observations as R
from analysis.v5 import v143_part2_raw_full_sequence as F
from analysis.v5 import part2_regional_niche_prepare as B
from analysis.v5 import part2_natural_control_audit as C
from analysis.v5.v143_core95_boundary_profile import load_ref,read,G_SHA
A,E=C.A,C.E
ROOT=G.ROOT
OUT=ROOT/"part2_rarity_distance"
REF=Path("work/gaussian_reference.zip")
SEED=20261209
BOOT=399
MIN_BLOCKS=8
MIN_RECORDS=20
DIMS=list(G.VARIABLES)+list(G.T)
GEO_EDGES=C.GEO_EDGES

def coords(f,native):
    return R.km(cKDTree(R.unit(native.latitude,native.longitude)).query(R.unit(f.latitude,f.longitude),k=1)[0])

def rank_score(z):
    return rankdata(z,method="average")/len(z)

def meta(f,native,raw):
    p=f[["latitude","longitude","tdwg1"]].copy().reset_index(drop=True)
    p["block"]=R.block(p)
    p["south"]=(p.latitude<0).astype(int)
    p["group"]=p.tdwg1.astype(str)+":"+p.block.astype(str)+":"+p.south.astype(str)
    p["geo_km"]=coords(p,native)
    p["geo"]=np.log1p(p.geo_km)
    p["observer"]=f.user_id.to_numpy() if raw else np.arange(len(f)).astype(str)
    return p

def weights(p,mode):
    w=np.empty(len(p));g=p.group.to_numpy()
    for s in np.unique(g):
        ii=np.flatnonzero(g==s)
        if mode=="observer":
            w[ii]=E.weights(p.observer.to_numpy()[ii])
        else:
            w[ii]=1./len(ii)
    return w/w.sum()

def density_scores(native,queries):
    # For rarity = log HDR threshold - log density, the threshold is a
    # reference-specific constant. It cancels from ranks, centering and
    # average-over-reference rank associations. No fresh MC cutoff needed.
    x=native[DIMS].to_numpy(float);mu=x.mean(0);sd=x.std(0)
    assert np.isfinite(x).all() and (sd>0).all()
    z=(x-mu)/sd
    out=[]
    for v in queries:
        t=(v-mu)/sd
        ld1,_=G.density(z[:,:5],t[:,:5])
        ld2,_=G.density(z[:,5:],t[:,5:])
        out.append(np.column_stack((-ld1,-ld2)))
    return out

def original_cell_region(f,cell):
    d=B.keys(f.loc[f[G.T[0]].between(0,180)].dropna(subset=G.T))
    g=d.groupby(["i","j"]).tdwg1.agg(["first","nunique"]).reset_index()
    c=cell.merge(g,on=["i","j"],validate="one_to_one",sort=False)
    assert len(c)==len(cell)
    assert np.array_equal(c[["i","j"]].to_numpy(),cell[["i","j"]].to_numpy())
    c["tdwg1"]=c["first"]
    assert (c["nunique"]==1).all(),"historical cross-destination cell changed"
    return c

def raw_cell_table(f):
    # Diagnostic only: same observations for mean-of-rarity and rarity-of-median.
    d=B.keys(f)
    d["block"]=R.block(d);d["south"]=(d.latitude<0).astype(int)
    g=d.groupby(["i","j","tdwg1","south","block"],sort=True)
    c=g[DIMS+["latitude","longitude"]].median().reset_index()
    d["cell_index"]=g.ngroup().to_numpy()
    assert len(c)==d.cell_index.nunique()
    return c,d.cell_index.to_numpy()

def weighted_fit(p,x,y,w):
    g=p.group.to_numpy();bl=p.block.to_numpy()
    xc=R.center(x,g,w);yc=R.center(y,g,w)
    ids=np.unique(bl);k=len(ids);n=len(p)
    result=dict(records=n,blocks=k,strata=p.group.nunique(),observers=p.observer.nunique(),status="insufficient_support")
    if n<MIN_RECORDS or k<3:return result,None,None,None
    a=np.stack([xc[bl==b].T@(w[bl==b,None]*xc[bl==b]) for b in ids])
    v=np.stack([xc[bl==b].T@(w[bl==b]*yc[bl==b]) for b in ids])
    aa=a.sum(0);vv=v.sum(0)
    sd=np.sqrt(np.diag(aa))
    if np.any(sd<1e-12):return result,None,None,None
    cond=float(np.linalg.cond(aa/sd[:,None]/sd[None,:]))
    result["condition"]=cond
    if not np.isfinite(cond) or cond>900:return result,None,None,None
    beta=np.linalg.solve(aa,vv);result["status"]="descriptive_only"
    lo=np.full(len(beta),np.nan);hi=lo.copy()
    if k>=MIN_BLOCKS:
        rng=np.random.default_rng(SEED)
        draw=rng.multinomial(k,np.ones(k)/k,size=BOOT)
        fit=[]
        for m in draw:
            q=np.einsum("i,ijk->jk",m,a);r=m@v
            ss=np.sqrt(np.diag(q))
            if np.any(ss<1e-12) or np.linalg.cond(q/ss[:,None]/ss[None,:])>900:continue
            fit.append(np.linalg.solve(q,r))
        result["valid_bootstrap"]=len(fit)
        if len(fit)>=.95*BOOT:
            lo,hi=np.quantile(fit,[.025,.975],axis=0)
            result["status"]="conditional_pointwise"
    return result,beta,lo,hi

def analyze_frame(sp,ref,cohort,p,scores,out,is_raw=False):
    p=p.copy();p["climate_rank"]=rank_score(scores[:,0]);p["trait_rank"]=rank_score(scores[:,1])
    # One common geographic unit across hemisphere subsets within each
    # reference/cohort/weight mode, fixed before any restriction.
    modes=("observer","records") if is_raw else ("records",)
    for mode in modes:
        w0=weights(p,mode);geo=p.geo.to_numpy()
        scale=np.sqrt(np.average(R.center(geo,p.group.to_numpy(),w0)**2,weights=w0))
        if scale<=1e-12:continue
        p["geo_z"]=geo/scale
        for scope,keep in (("all",np.ones(len(p),bool)),("north",p.south.to_numpy()==0),("south",p.south.to_numpy()==1)):
            a=p.loc[keep].reset_index(drop=True)
            if not len(a):continue
            w=weights(a,mode);y=a.trait_rank.to_numpy()
            for model,terms in (("climate_only",["climate_rank"]),("climate_geography",["climate_rank","geo_z"])):
                x=a[terms].to_numpy()
                m,b,l,h=weighted_fit(a,x,y,w)
                base=dict(species=sp,reference=ref,cohort=cohort,scope=scope,weight=mode,model=model,geo_log_km_scale=scale,**m)
                if b is None:
                    for term in terms:out["slopes"].append(dict(**base,term=term,estimate=np.nan,lo=np.nan,hi=np.nan))
                    continue
                # Original two-way cluster estimator on the raw-photo rows.
                tl=np.full(len(b),np.nan);th=tl.copy()
                if is_raw:
                    try:
                        q=R.fit(x,y,a.group.to_numpy(),a.block.to_numpy(),a.observer.to_numpy(),w,standardize=False)
                        np.testing.assert_allclose(q[0],b,atol=1e-9,rtol=1e-7)
                        tl,th=q[3],q[4]
                    except (ValueError,np.linalg.LinAlgError):pass
                for j,term in enumerate(terms):
                    out["slopes"].append(dict(**base,term=term,estimate=b[j],lo=l[j],hi=h[j],two_way_lo=tl[j],two_way_hi=th[j]))
        # The hemisphere test is meaningful only on common geographic/climate
        # support. Audit fixed historic km bins x fixed pooled climate quintiles.
        # Only one primary setting, not a search across different supports.
        if not (is_raw and ref=="geographic32" and mode=="observer"):continue
        gbin=np.searchsorted(GEO_EDGES,p.geo_km.to_numpy(),side="right")-1
        cbin=np.minimum((p.climate_rank.to_numpy()*5).astype(int),4)
        keys=gbin*5+cbin;eligible=[]
        for k in np.unique(keys):
            a=(keys==k)&(p.south==0);b=(keys==k)&(p.south==1)
            n1,n2=int(a.sum()),int(b.sum());b1,b2=p.loc[a,"block"].nunique(),p.loc[b,"block"].nunique()
            ok=min(n1,n2)>=MIN_RECORDS and min(b1,b2)>=2
            if ok:eligible.append(k)
            out["common_support"].append(dict(species=sp,geo_bin=int(k//5),climate_rank_quintile=int(k%5),
              north_records=n1,south_records=n2,north_blocks=b1,south_blocks=b2,common=ok))
        a=p.loc[np.isin(keys,eligible)].reset_index(drop=True)
        n1=int((a.south==0).sum());n2=int((a.south==1).sum())
        b1=a.loc[a.south==0,"block"].nunique();b2=a.loc[a.south==1,"block"].nunique()
        ok=min(n1,n2)>=MIN_RECORDS and min(b1,b2)>=MIN_BLOCKS
        out["hemisphere_support"].append(dict(species=sp,common_bins=len(eligible),north_records=n1,south_records=n2,
          north_blocks=b1,south_blocks=b2,status="eligible" if ok else "insufficient_common_support"))
        if ok:
            x=a[["climate_rank","geo_z"]].to_numpy()
            x=np.column_stack([x,x*a.south.to_numpy()[:,None]])
            terms=("climate_rank","geo_z","south_minus_north_climate","south_minus_north_geo")
            m,b,l,h=weighted_fit(a,x,a.trait_rank.to_numpy(),weights(a,mode))
            if b is not None:
                for j,term in enumerate(terms):out["hemisphere_slopes"].append(dict(species=sp,term=term,geo_log_km_scale=scale,**m,estimate=b[j],lo=l[j],hi=h[j]))

def analyze(sp,raw,old,oldrank,out):
    sn0=old.loc[(old.range_state=="native")].dropna(subset=list(G.VARIABLES))
    si0=old.loc[(old.range_state=="introduced")].dropna(subset=list(G.VARIABLES))
    n=G.make_joint_cells(sn0);i=original_cell_region(si0,G.make_joint_cells(si0))
    assert (len(n),len(i))==G.EXPECTED[sp][:2]
    sn,si=[R.eligible(raw.loc[raw.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    # Original measured T columns must agree with eligible scan values,
    # with the R-cell ordering angle,chroma,outline.
    for q in (sn,si):
        np.testing.assert_allclose(q[G.T].to_numpy(float),q[R.cols()].to_numpy(float)[:,[1,0,2]],rtol=0,atol=1e-10)
    rc,idx=raw_cell_table(si)
    counts=np.bincount(idx,minlength=len(rc));assert np.all(counts>0)
    queries=[i[DIMS].to_numpy(float),si[DIMS].to_numpy(float),rc[DIMS].to_numpy(float)]
    full=density_scores(n,queries)
    sums=[np.zeros_like(z) for z in full]
    splits=G.native_splits(n.block.to_numpy());assert len(splits)==32
    for j,(tr,cal) in enumerate(splits):
        assert not set(n.block.to_numpy()[tr])&set(n.block.to_numpy()[cal])
        q=density_scores(n.iloc[tr],queries)
        for v,z in zip(sums,q):v+=z/len(splits)
        if (j+1)%8==0:print(sp,"historical reference splits",j+1,flush=True)
    for ref,sc in (("full_native_cells",full),("geographic32",sums)):
        hist_scope="full_native" if ref=="full_native_cells" else "geographic_32_splits"
        r=G.rank_test(sp,hist_scope,sc[0][:,0],sc[0][:,1],i.block.to_numpy())
        oldrow=oldrank[(oldrank.species==sp)&(oldrank.scope==hist_scope)].iloc[0]
        assert r["status"]=="estimated"
        np.testing.assert_allclose([r["rho_within_region"],r["p"]],[oldrow.rho_within_region,oldrow.p],atol=1e-10)
        out["historical_replay"].append(dict(species=sp,reference=ref,**{k:r[k] for k in ("rho_within_region","p","cells","blocks")}))
        print("PASS historical rank replay",sp,ref,r["rho_within_region"],flush=True)
        raw_mean=np.column_stack([np.bincount(idx,weights=sc[1][:,j],minlength=len(rc))/counts for j in (0,1)])
        for cohort,frame,values,israw in (("historical_cell_medians",i,sc[0],False),
             ("all_observations",si,sc[1],True),
             ("same_raw_cells_median_then_rarity",rc,sc[2],False),
             ("same_raw_cells_rarity_then_mean",rc,raw_mean,False)):
            analyze_frame(sp,ref,cohort,meta(frame,n,israw),values,out,is_raw=israw)
    out["cohort"].append(dict(species=sp,native_original_cells=len(n),introduced_original_cells=len(i),
         native_raw=len(sn),introduced_raw=len(si),diagnostic_raw_cells=len(rc),raw_south=int((si.latitude<0).sum())))

def self_test():
    # Same-reference rarity is invariant to additive HDR threshold offsets.
    x=np.array([.1,.3,-.4,.5]);y=np.array([.4,.6,.1,.8])
    np.testing.assert_array_equal(rank_score(x),rank_score(x+10))
    np.testing.assert_array_equal(rank_score(y),rank_score(y-20))
    n=120;g=np.repeat(np.arange(12),10);rng=np.random.default_rng(9)
    p=pd.DataFrame(dict(group=g.astype(str),block=g,observer=np.arange(n).astype(str)))
    a=rng.normal(size=(n,2));z=a@np.array([.3,-.2])+g
    m,b,l,h=weighted_fit(p,a,z,weights(p,"records"))
    np.testing.assert_allclose(b,[.3,-.2],atol=1e-10)
    assert m["status"]=="conditional_pointwise"
    print("PASS rank-offset and weighted within-stratum projection identities",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=G.authority_source((ROOT/"private/authority350.zip").read_bytes())
    raw=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(raw)==297622 and raw.obs_id.is_unique and raw.user_id.notna().all()
    raw["_cell"]=G.angular_cells(raw.latitude,raw.longitude)
    land=G.background_mesh(auth)
    raw,land,_=G.apply_original_five_CHELSA(raw,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    m=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    raw=raw.drop(columns=[k for k in m if k!="obs_id"],errors="ignore").merge(m,on="obs_id",how="left",validate="one_to_one")
    raw=raw.sort_values("obs_id",kind="stable")
    old=raw.drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    assert len(old)==144178
    with load_ref(REF,G_SHA) as z:oldrank=read(z,"rank")
    out={k:[] for k in ("cohort","historical_replay","slopes","common_support","hemisphere_support","hemisphere_slopes")}
    for sp,f in raw.groupby("taxon_name",sort=True):
        analyze(sp,f,old.loc[old.taxon_name==sp],oldrank,out)
    assert len(out["historical_replay"])==4
    for k,rows in out.items():
        d=pd.DataFrame(rows)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","i","j","block","observer"}
        d.to_csv(OUT/(k+".csv"),index=False)
        if k=="slopes":print(d[(d.reference=="geographic32")&(d.model=="climate_geography")&(d.weight=="observer")].to_string(index=False),flush=True)
        elif k in ("historical_replay","hemisphere_support","hemisphere_slopes"):print(d.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",original_rank_replay=True,
      reference="original R cell native Gaussian h=.5; historical 32 native geographic splits; no cutoff refit",
      comparisons="original cell medians; all observations; same raw cells median-before-rarity versus mean-after-rarity",
      geographic="nearest sampled original native cell centroid, not introduction route; fixed within-stratum log1p km scale",
      support="historic geographic bins x pooled climate rarity quintiles; >=20/hemisphere and >=2 blocks/bin, >=8 blocks/hemisphere for direct slope difference",
      intervals="conditional block bootstrap; observer/block two-way check for raw; no new p-values",
      no_R4_fit=True,no_causal_claim=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
