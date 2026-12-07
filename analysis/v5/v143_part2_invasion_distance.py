"""Fixed exploratory Part II destination/distance screen; aggregate only."""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from analysis.v5 import v143_part2_unified_distribution as u
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT = r.ROOT / "part2_invasion_distance"
TRAITS = ("chroma", "angle", "outline")
REGIONS = ("north_america_prairie_proxy", "north_america_other",
           "australia_window", "new_zealand_window", "south_america_south",
           "africa_south", "other_north", "other_south")

def regions(lat, lon):
    lat, lon = np.asarray(lat), (np.asarray(lon)+180)%360-180
    a = np.where(lat < 0, "other_south", "other_north").astype("U32")
    na = (lat >= 0) & (lon >= -170) & (lon < -50)
    a[na] = "north_america_other"
    a[na & (lat >= 35) & (lat < 55) & (lon >= -105) & (lon < -85)] = "north_america_prairie_proxy"
    a[(lat < 0) & (lon >= -85) & (lon < -30)] = "south_america_south"
    a[(lat < 0) & (lon >= 10) & (lon < 45)] = "africa_south"
    a[(lat < 0) & (lon >= 110) & (lon < 155)] = "australia_window"
    a[(lat < 0) & ((lon >= 165) | (lon < -175)) & (lat <= -29) & (lat >= -55)] = "new_zealand_window"
    return a

def great_circle(a,b):
    def unit(x):
        lat,lon=np.radians(np.asarray(x)).T
        return np.column_stack((np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)))
    return 2*6371.0088*np.arcsin(np.clip(cdist(unit(a),unit(b))/2,0,1))

def group_masks(c):
    region=regions(c.latitude,c.longitude)
    result={("destination",k):region==k for k in REGIONS}
    result.update({("hemisphere","north"):c.latitude.to_numpy()>=0,
                   ("hemisphere","south"):c.latitude.to_numpy()<0,
                   ("pooled","all"):np.ones(len(c),bool)})
    return result

def attach_medians(c,v,ix):
    # make_cells contains legacy raw medians; use the actual joint eligible
    # scan values from the replayed observation cohort for all trait geometry.
    counts=np.bincount(ix,minlength=len(c))
    if len(counts)!=len(c) or np.any(counts==0):raise ValueError("empty joint cell")
    c=c.copy()
    c[n.COLS]=np.stack([np.median(v[ix==i],axis=0) for i in range(len(c))])
    return c

def cell_traits(c):
    return c[[n.COLS[n.NAMES.index(x)] for x in TRAITS]].to_numpy(float)

def geometry(native,c,ncl,icl):
    cm=ncl.mean(0);cs=ncl.std(0)
    nt=cell_traits(native);it=cell_traits(c);ts=nt.std(0)
    if not np.all(cs>0) or not np.all(ts>0):raise ValueError("degenerate native scale")
    cd=cdist((icl-cm)/cs,(ncl-cm)/cs)
    nn=np.argsort(cd,axis=1,kind="stable")[:,:5]
    gd=great_circle(c[["latitude","longitude"]],native[["latitude","longitude"]])
    diff=(it-nt[nn].mean(1))/ts
    result={"climate_distance":cd.min(1),"geo_km":gd.min(1),
            "joint_rms":np.sqrt(np.mean(diff**2,axis=1))}
    result.update({x:diff[:,i] for i,x in enumerate(TRAITS)})
    lat=native.latitude.to_numpy();lon=native.longitude.to_numpy()
    for key,lo,hi in (("western_europe_scenario_km",-12,15),("eastern_europe_scenario_km",15,45)):
        sel=(lat>=35)&(lat<=65)&(lon>=lo)&(lon<hi)
        result[key]=gd[:,sel].min(1) if sel.any() else np.full(len(c),np.nan)
    return result

def summarize_pairs(sp,c,left,right,h,kept,output):
    reg=regions(c.latitude,c.longitude)
    lat=c.latitude.to_numpy()
    labels={("destination",k):(reg[left]==k)&(reg[right]==k) for k in REGIONS}
    labels.update({("destination","cross_bin"):reg[left]!=reg[right],
                   ("hemisphere","north"):(lat[left]>=0)&(lat[right]>=0),
                   ("hemisphere","south"):(lat[left]<0)&(lat[right]<0),
                   ("hemisphere","cross_equator"):(lat[left]<0)!=(lat[right]<0),
                   ("pooled","all"):np.ones(len(left),bool)})
    for (kind,label),sel in labels.items():
        a,b=left[sel],right[sel]
        row=dict(species=sp,group_type=kind,group=label,pairs=len(a),
                 blocks=c.iloc[a].block.nunique(),analogous_records=int(kept[a].sum()),
                 novel_records=int(kept[b].sum()),status="descriptive" if len(a)>=5 else "sparse")
        if len(a)>=5:
            for j,trait in enumerate(n.NAMES):
                low=((np.arange(n.K)//(5**(2-j)))%5)==0
                high=((np.arange(n.K)//(5**(2-j)))%5)==4
                for tag,mask in (("low",low),("high",high)):
                    x=h[a][:,mask].sum(1);y=h[b][:,mask].sum(1)
                    row.update({f"{trait}_{tag}_analogous":x.mean(),f"{trait}_{tag}_novel":y.mean(),
                                f"{trait}_{tag}_delta":(y-x).mean()})
            for j,trait in enumerate(TRAITS):
                row[f"{trait}_median_delta"]=float((cell_traits(c)[b,j]-cell_traits(c)[a,j]).mean())
        output.append(row)

def within_center(x,reg):
    z=np.asarray(x,float).copy()
    for k in np.unique(reg):
        ix=reg==k
        z[ix]-=z[ix].mean(axis=0)
    return z

def distance_models(sp,c,d,output):
    reg=regions(c.latitude,c.longitude);block=c.block.to_numpy()
    rawx=np.column_stack((np.log1p(d["geo_km"]),d["climate_distance"]))
    for scope,mask in (("all",np.ones(len(c),bool)),("south",c.latitude.to_numpy()<0)):
        keep=np.zeros(len(c),bool)
        for g in np.unique(reg[mask]):
            ix=mask&(reg==g)
            if ix.sum()>=10 and len(np.unique(block[ix]))>=2:keep|=ix
        groups=reg[keep];blocks=block[keep];ids=np.unique(blocks);ng=len(np.unique(groups))
        xx=within_center(rawx[keep],groups) if keep.any() else np.zeros((0,2))
        scale=xx.std(0) if len(xx) else np.zeros(2)
        support=len(xx)>=60 and len(ids)>=10 and ng>=2 and np.all(scale>1e-10)
        x=xx/scale if np.all(scale>1e-10) else xx
        cond=float(np.linalg.cond(x)) if len(x)>=2 and np.linalg.matrix_rank(x)==2 else np.inf
        support=support and cond<=30
        for endpoint in (*TRAITS,"joint_rms"):
            base=dict(species=sp,scope=scope,endpoint=endpoint,cells=int(keep.sum()),blocks=len(ids),
                      regions=ng,condition_number=cond if np.isfinite(cond) else None)
            coef=se=p=lo=hi=None;signs=None
            if support:
                y=within_center(d[endpoint][keep],groups)
                inv=np.linalg.inv(x.T@x);coef=inv@x.T@y
                resid=y-x@coef
                scores=np.stack([x[blocks==g].T@resid[blocks==g] for g in ids])
                cov=inv@(scores.T@scores)@inv
                cov*=len(ids)/(len(ids)-1)*(len(y)-1)/(len(y)-ng-2)
                se=np.sqrt(np.maximum(np.diag(cov),0))
                crit=t.ppf(.975,len(ids)-1)
                p=np.where(se>1e-12,2*t.sf(abs(coef)/np.maximum(se,1e-12),len(ids)-1),np.nan)
                lo=coef-crit*se;hi=coef+crit*se
                lob=[]
                for g in ids:
                    a=blocks!=g
                    x0=within_center(x[a],groups[a]);y0=within_center(y[a],groups[a])
                    if np.linalg.matrix_rank(x0)==2:lob.append(np.linalg.lstsq(x0,y0,rcond=None)[0])
                signs=np.mean(np.sign(lob)==np.sign(coef),axis=0) if lob else np.full(2,np.nan)
            for j,term in enumerate(("log_geographic_distance","climate_distance")):
                row=dict(**base,term=term,status="estimated" if support and np.isfinite(p[j]) else "insufficient_support_or_degenerate_se")
                if row["status"]=="estimated":row.update(beta=coef[j],se=se[j],p=p[j],lo=lo[j],hi=hi[j],leave_block_sign_fraction=signs[j])
                output.append(row)

def species(sp,f,env,out):
    ex=u.EXPECTED[sp]
    sn,si=[f.loc[f.range_state==label].copy() for label in r.RANGES]
    tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    expected_d={"Cirsium arvense":.47393796854546466,"Cirsium vulgare":.4424543915282124}[sp]
    np.testing.assert_allclose(1-abs(nat-inv).sum()/2,expected_d,atol=1e-5)
    coords=tr(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy();lab["novel"]=(~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    native=n.make_cells(sn,True);full=n.make_cells(si,True)
    c=n.make_cells(lab);c=c.loc[c.novel!=.5].reset_index(drop=True)
    u.require((len(native),len(full),int((c.novel==0).sum()),int((c.novel==1).sum()))==ex[:4],"cell count drift")
    pairs=n.match_cells(c)
    left=np.concatenate([a for a,b in pairs]);right=np.concatenate([b for a,b in pairs])
    u.require(len(left)==len(right)==ex[7] and len(pairs)==ex[8],"pair drift")
    np.testing.assert_array_equal(c.iloc[left].block,c.iloc[right].block)
    nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
    fv,fi,fw=n.joint_records(n.eligible(si),full,n.COLS,False)
    # Replay the frozen cell-level estimand: lab determines cell classification,
    # but all eligible observations in each classified cell come from si.
    # Filtering individual records by PCA grid inclusion would change the estimand.
    iv,ii,iw=n.joint_records(n.eligible(si),c,n.COLS,False)
    lv,li,lw=n.joint_records(n.eligible(lab),c,n.COLS,False)
    u.require(len(lv)<=len(iv),"classified-record cohort larger than full cell cohort")
    u.require((len(nv),len(fv))==ex[4:6],"eligible observation drift")
    cuts,lo,hi=n.native_cuts(nv,1/np.bincount(ni)[ni])
    code,valid=n.rank_codes(nv,cuts,lo,hi)
    support=np.bincount(code,minlength=n.K)>0
    u.require(valid.all() and support.sum()==125,"native support drift")
    h,tot,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    j=n.NAMES.index("chroma");low=((np.arange(n.K)//(5**(2-j)))%5)==0
    a=h[left][:,low].sum(1);b=h[right][:,low].sum(1)
    ref=pd.read_csv("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
    old=ref[(ref.species==sp)&(ref.contrast=="novel_low_chroma")].iloc[0]
    np.testing.assert_allclose([a.mean(),b.mean(),cuts[j,0],kept[left].sum(),kept[right].sum()],
        [old.reference,old.comparison,old.reference_native_q20,old.reference_records,old.comparison_records],atol=1e-8)
    lh,lt,lk=n.cell_hist(lv,li,len(c),cuts,lo,hi,support)
    out["replay"].append(dict(species=sp,pairs=len(left),blocks=len(pairs),analogous=a.mean(),novel=b.mean(),
        analogous_kept=int(kept[left].sum()),novel_kept=int(kept[right].sum()),
        classified_only_analogous=float(lh[left][:,low].sum(1).mean()),
        classified_only_novel=float(lh[right][:,low].sum(1).mean()),
        classified_only_analogous_kept=int(lk[left].sum()),classified_only_novel_kept=int(lk[right].sum()),
        eligible_full_cell_records=len(iv),eligible_classified_only_records=len(lv),status="passed"))
    ncl=n.climate_cells(n.eligible(sn),native);icl=n.climate_cells(n.eligible(lab),c)
    native=attach_medians(native,nv,ni);c=attach_medians(c,iv,ii)
    d=geometry(native,c,ncl,icl)
    d["bio15"]=icl[:,list(n.VARIABLES).index("chelsa_bio15")]
    supported=(kept>0)
    d["joint_supported_low_chroma"]=np.where(supported,h[:,low].sum(1),np.nan)
    for (kind,label),mask in group_masks(full).items():
        out["coverage"].append(dict(species=sp,group_type=kind,group=label,full_cells=int(mask.sum()),
             full_records=int(full.loc[mask,"photos"].sum())))
    for (kind,label),mask in group_masks(c).items():
        for novelty in (0,1):
            ix=mask&(c.novel.to_numpy()==novelty)
            row=dict(species=sp,group_type=kind,group=label,novel=novelty,cells=int(ix.sum()),
                blocks=c.loc[ix,"block"].nunique(),observations=int(tot[ix].sum()),
                joint_supported_cells=int((ix&supported).sum()),status="descriptive" if ix.sum()>=5 else "sparse")
            if ix.sum()>=5:
                for key,val in d.items():
                    z=val[ix];z=z[np.isfinite(z)]
                    if len(z)>=5:
                        row[key]=np.mean(z) if key in (*TRAITS,"joint_rms","joint_supported_low_chroma") else np.median(z)
            out["regional"].append(row)
    summarize_pairs(sp,c,left,right,h,kept,out["pairs"])
    distance_models(sp,c,d,out["models"])

def self_test():
    assert list(regions([45,44,-30,-42,-35,-29,12],[-95,-120,145,173,-70,25,38]))==list(REGIONS[:6])+["other_north"]
    np.testing.assert_allclose(great_circle([[0,179]],[[0,-179]]),[[222.390160467]],rtol=1e-8)
    np.testing.assert_allclose(within_center([1.,3.,10.,14.],np.array(["a","a","b","b"])),[-1,1,-2,2])
    v=np.array([[1.,2.,3.],[3.,4.,5.],[7.,8.,9.]])
    c=attach_medians(pd.DataFrame({"latitude":[0,1],"longitude":[0,1]}),v,np.array([0,0,1]))
    np.testing.assert_allclose(c[n.COLS],[[2,3,4],[7,8,9]])
    print("destination, dateline, joint medians and within-region tests passed")

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    u.require(len(wild)==297622,"wild roster drift")
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    u.require(len(wild)==144178,"deduplication drift")
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("coverage","regional","pairs","models","replay")}
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.dropna(subset=list(r.AXES)).copy(),env,out)
    d=pd.DataFrame(out["models"]);u.require(len(d)==32,"model family drift")
    if "p" not in d:d["p"]=np.nan
    d["holm32"]=multipletests(d.p.fillna(1),method="holm")[1]
    d.loc[d.status!="estimated","holm32"]=np.nan
    for key,rows in out.items():
        (d if key=="models" else pd.DataFrame(rows)).to_csv(OUT/(key+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=2,planned_tests=32,
        estimated=int((d.status=="estimated").sum()),source_replays=2,
        scope="exploratory geographic bins, not genetic routes; aggregate-only"),indent=2)+"\n")
    print("aggregate outputs complete")

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
