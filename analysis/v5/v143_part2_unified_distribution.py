"""Post-feedback unified marginal distributions; same two species/three traits.
No source records, coordinates, cell arrays or identifiers are exported.
Primary: equal-cell weighted complete eligible observations, no truncation.
Sensitivity: medians of those same eligible observations within each cell.
Both contrasts use fixed existing matching and common endpoints.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part2_matched_continuous as r, phenotype_continuous_enrichment as n
from analysis.v5.v143_part2_marginal_replay import resample_block_weights
from analysis.v5.phenotype_redistribution import weighted_quantile
from analysis.v5.phenotype_within_species_enrichment import sign_patterns
from analysis.v5.novel_head_overlap import T

OUT=r.ROOT/"part2_unified_distribution"
B=3999
SEED=20261203
TRAITS=("chroma","angle","outline")
MODES=("equal_cell_observations","cell_median")
METRICS=("mean","sd","central80_width","low_native_q20","high_native_q80","cdf_sup")
EXPECTED={"Cirsium arvense":(1366,860,823,30,18505,22269,457,30,9),
          "Cirsium vulgare":(1113,1139,931,190,13115,25532,338,146,14)}


def require(x,msg):
    if not x:raise ValueError(msg)


def select(v,ix,ids):
    ids=np.asarray(ids,int)
    require(len(np.unique(ids))==len(ids),"duplicate cells in selection")
    mapping=np.full(int(ix.max())+1,-1,int)
    mapping[ids]=np.arange(len(ids))
    k=mapping[ix];ok=k>=0
    require(np.all(np.bincount(k[ok],minlength=len(ids))>0),"empty selected cell")
    return v[ok],k[ok],len(ids)


def represent(x,mode):
    v,ix,k=x
    require(len(v)==len(ix) and np.isfinite(v).all(),"invalid trait values")
    require(len(np.bincount(ix,minlength=k))==k and np.min(np.bincount(ix,minlength=k))>0,"invalid cell indices")
    if mode=="cell_median":
        v=np.array([np.median(v[ix==i],axis=0) for i in range(k)])
        ix=np.arange(k)
    return v,ix,k


def cell_weights(ix,k):
    return 1./np.bincount(ix,minlength=k)[ix]


def profiles(x,grid,lo,hi):
    """Each cell: moments, tail mass, and exact empirical CDF at pooled knots."""
    v,ix,k=x
    w=cell_weights(ix,k)
    # All distinct observed values, not a smoothing/bandwidth approximation.
    j=np.searchsorted(grid,v)
    require(np.array_equal(grid[j],v),"CDF support mismatch")
    hist=np.bincount(ix*len(grid)+j,weights=w,minlength=k*len(grid)).reshape(k,len(grid))
    cdf=np.cumsum(hist,axis=1)
    np.testing.assert_allclose(cdf[:,-1],1.,atol=1e-10)
    moments=np.column_stack([np.bincount(ix,weights=w*z,minlength=k)
        for z in (v,v*v,v<lo,v>=hi)])
    return moments,cdf


def values(m,cdf,grid):
    # Left inverse ECDF (small tolerance for floating-point mass at ties).
    m=np.asarray(m);cdf=np.asarray(cdf)
    q10=grid[np.argmax(cdf>=.1-1e-12,axis=-1)]
    q90=grid[np.argmax(cdf>=.9-1e-12,axis=-1)]
    sd=np.sqrt(np.maximum(m[...,1]-m[...,0]**2,0.))
    return np.stack([m[...,0],sd,q90-q10,m[...,2],m[...,3]],axis=-1)


def effects(ml,mr,fl,fr,grid):
    left=values(ml,fl,grid);right=values(mr,fr,grid)
    return np.concatenate([right-left,np.max(np.abs(fr-fl),axis=-1)[...,None]],axis=-1)


def blocksums(a,blocks,ids):
    return np.stack([a[blocks==g].sum(0) for g in ids])


def batches(a,b,wa,wb,grid,center=None):
    """Evaluate exact empirical-CDF statistics in bounded-memory chunks."""
    out=[];cdfnull=[]
    for start in range(0,len(wa),128):
        sl=slice(start,start+128)
        ma=wa[sl]@a[0];mb=wb[sl]@b[0]
        fa=wa[sl]@a[1];fb=wb[sl]@b[1]
        out.append(effects(ma,mb,fa,fb,grid))
        if center is not None:
            cdfnull.append(np.max(abs(fb-fa-center),axis=1))
    return np.concatenate(out),np.concatenate(cdfnull) if cdfnull else None


def paired_swaps(a,b,counts,signs,grid):
    # Both endpoints are in the same fixed geographical block.
    den=counts.sum()
    center=[(l+h).sum(0)/2/den for l,h in zip(a,b)]
    delta=[(h-l)/2/den for l,h in zip(a,b)]
    out=[]
    for start in range(0,len(signs),128):
        s=signs[start:start+128]
        m=s@delta[0];f=s@delta[1]
        out.append(effects(center[0]-m,center[0]+m,center[1]-f,center[1]+f,grid))
    return np.concatenate(out)


def test(left,right,gn,gi,threshold,design,meta):
    av,ai,ak=left;bv,bi,bk=right
    require(ak==bk==len(gn)==len(gi),"paired support changed")
    grid=np.unique(np.r_[av,bv])
    lo,hi=threshold
    a,b=profiles(left,grid,lo,hi),profiles(right,grid,lo,hi)
    ml,mr=a[0].mean(0),b[0].mean(0);fl,fr=a[1].mean(0),b[1].mean(0)
    obs=effects(ml,mr,fl,fr,grid)
    va,vb=values(ml,fl,grid),values(mr,fr,grid)
    rng=np.random.default_rng(SEED)
    if design=="range_climate_matched":
        w=np.array([resample_block_weights(gn,gi,rng) for _ in range(B)],float)
        w=w[w.sum(1)>0]
        require(len(w)>=.95*B,"endpoint bootstrap failed support")
        w/=w.sum(1,keepdims=True)
        boot,knull=batches(a,b,w,w,grid,center=fr-fl)
        null=np.column_stack([abs(boot[:,:5]-obs[:5]),knull])
        p=(1+(null>=abs(obs)-1e-12).sum(0))/(len(null)+1)
        method="joint_endpoint_centered_bootstrap_approximate"
        nnull=len(null)
    else:
        np.testing.assert_array_equal(gn,gi)
        ids=np.unique(gn)
        counts=np.array([(gn==g).sum() for g in ids])
        aa=tuple(blocksums(v,gn,ids) for v in a)
        bb=tuple(blocksums(v,gi,ids) for v in b)
        signs=sign_patterns(gn)
        null=paired_swaps(aa,bb,counts,signs,grid)
        np.testing.assert_allclose(null[0],obs,atol=1e-9)
        p=(abs(null)>=abs(obs)-1e-12).mean(0)
        mult=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=B)
        w=mult/(mult@counts)[:,None]
        boot,_=batches(aa,bb,w,w,grid)
        method="whole_region_paired_sign_reversal"
        nnull=len(signs)
    q=np.quantile(boot,[.0125,.025,.975,.9875],axis=0)
    native_sd=meta["native_sd"]
    scale=np.array([native_sd,native_sd,native_sd,1,1,1])
    return [dict(**meta,design=design,metric=k,reference=va[j] if j<5 else np.nan,
        comparison=vb[j] if j<5 else np.nan,estimate=obs[j],effect_native_sd_or_fraction=obs[j]/scale[j],
        relative_change=(obs[j]/va[j] if j<5 and abs(va[j])>1e-12 else np.nan),
        q0125=q[0,j],lo=q[1,j],hi=q[2,j],q9875=q[3,j],
        p=p[j],method=method,pairs=ak,reference_blocks=len(np.unique(gn)),
        comparison_blocks=len(np.unique(gi)),reference_values=len(av),comparison_values=len(bv),
        null_draws=nnull,bootstrap_draws=len(boot),
        interval_type="descriptive_nonnegative_distance" if j==5 else "pointwise_percentile")
        for j,k in enumerate(METRICS)]


def describe(x,threshold,meta,label,rows,curves):
    v,ix,k=x
    w=cell_weights(ix,k);lo,hi=threshold
    qq=weighted_quantile(v,w,[.1,.2,.5,.8,.9])
    mu=np.average(v,weights=w);sd=np.sqrt(np.average((v-mu)**2,weights=w))
    low=np.average(v<lo,weights=w);high=np.average(v>=hi,weights=w)
    rows.append(dict(**meta,group=label,cells=k,values=len(v),mean=mu,sd=sd,q10=qq[0],q20=qq[1],
        median=qq[2],q80=qq[3],q90=qq[4],central80_width=qq[4]-qq[0],
        low_native_q20=low,high_native_q80=high,outer_native_quintiles=low+high))
    # A fixed native-standardized grid permits like-for-like ECDF graphics.
    # Nothing is clipped or removed from the empirical distributions.
    center,scale=meta["native_median"],meta["native_sd"]
    order=np.argsort(v,kind="stable");vv=v[order];ww=np.r_[0.,np.cumsum(w[order])/w.sum()]
    for z in np.linspace(-5,5,201):
        t=center+z*scale
        j=np.searchsorted(vv,t,side="right")
        curves.append(dict(**meta,group=label,native_z=z,trait_value=t,cdf=float(np.clip(ww[j],0,1))))


def get_values(frame,c):
    v,ix,w=n.joint_records(n.eligible(frame),c,n.COLS,False)
    return v[:,[n.NAMES.index(t) for t in TRAITS]],ix,len(c)


def legacy_check(sp,nv,ni,iv,ii,c,left,right,rangea,rangeb,threshold,gn):
    """Keep original different-estimand chroma endpoints explicitly visible."""
    # Historical low-chroma analysis retained only joint native-supported
    # records. It was a different estimand from the present no-truncation tests.
    nv=nv[:,[TRAITS.index(t) for t in n.NAMES]]
    iv=iv[:,[TRAITS.index(t) for t in n.NAMES]]
    nw=cell_weights(ni,len(np.unique(ni)))
    cuts,lo,hi=n.native_cuts(nv,nw)
    code,valid=n.rank_codes(nv,cuts,lo,hi)
    require(valid.all(),"native support invalid")
    support=np.bincount(code,minlength=n.K)>0
    require(support.sum()==125,"historical support drift")
    h,tot,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    j=n.NAMES.index("chroma");low=((np.arange(n.K)//(5**(2-j)))%5)==0
    a=h[left][:,low].sum(1);b=h[right][:,low].sum(1)
    gs=np.unique(gn)
    s=np.array([(b[gn==g]-a[gn==g]).sum() for g in gs])
    null=sign_patterns(gn)@s/len(left)
    old_p=float(np.mean(abs(null)>=abs((b-a).mean())-1e-12))
    va,ia,ka=rangea;vb,ib,kb=rangeb
    qa=weighted_quantile(va[:,0],cell_weights(ia,ka),[.1,.9])
    qb=weighted_quantile(vb[:,0],cell_weights(ib,kb),[.1,.9])
    ref=pd.read_csv("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
    old=ref[(ref.species==sp)&(ref.contrast=="novel_low_chroma")].iloc[0]
    wref=ref[(ref.species==sp)&(ref.contrast=="range_width")].iloc[0]
    np.testing.assert_allclose([a.mean(),b.mean(),old_p,cuts[j,0],kept[left].sum(),kept[right].sum()],
        [old.reference,old.comparison,old.p,old.reference_native_q20,old.reference_records,old.comparison_records],atol=1e-8)
    np.testing.assert_allclose([qa[1]-qa[0],qb[1]-qb[0]],
        [wref.reference,wref.comparison],atol=1e-8)
    return [dict(species=sp,legacy_endpoint="range_chroma_width",reference=qa[1]-qa[0],
                 comparison=qb[1]-qb[0],difference=(qb[1]-qb[0])-(qa[1]-qa[0]),
                 legacy_p=np.nan,reference_records=len(va),comparison_records=len(vb),
                 support="all_eligible"),
            dict(species=sp,legacy_endpoint="novel_low_chroma",reference=a.mean(),comparison=b.mean(),
                 difference=(b-a).mean(),legacy_p=old_p,reference_records=int(kept[left].sum()),
                 comparison_records=int(kept[right].sum()),support="joint_native_support")]


def species(sp,f,env,out):
    ex=EXPECTED[sp]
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
    require((len(native),len(full),int((c.novel==0).sum()),int((c.novel==1).sum()))==ex[:4],"full cell count drift")
    pairs=n.match_cells(c)
    left=np.concatenate([a for a,b in pairs]);right=np.concatenate([b for a,b in pairs])
    require(len(left)==len(right)==ex[7] and len(pairs)==ex[8],"novel pair drift")
    gn=c.iloc[left].block.to_numpy();gi=c.iloc[right].block.to_numpy()
    np.testing.assert_array_equal(gn,gi)
    nv,ni,nk=get_values(sn,native);fv,fi,fk=get_values(si,full);iv,ii,ik=get_values(si,c)
    require((len(nv),len(fv))==ex[4:6],"full eligible observation drift")
    (a,va,ia),(b,vb,ib)=[r.cell_data(f.loc[f.range_state==label],1) for label in r.RANGES]
    ca=a[list(r.AXES)].to_numpy();cb=b[list(r.AXES)].to_numpy();mu=ca.mean(0);sd=ca.std(0)
    l,h=r.match_one((ca-mu)/sd,(cb-mu)/sd,tuple(range(5)))
    require(len(l)==len(h)==ex[6],"range matching drift")
    ga=a.block.to_numpy()[l];gb=b.block.to_numpy()[h]
    order=[r.NAMES.index(t) for t in TRAITS];va=va[:,order];vb=vb[:,order]
    rangea=select(va,ia,l);rangeb=select(vb,ib,h)
    novela=select(iv,ii,left);novelb=select(iv,ii,right)
    sources={"native":(nv,ni,nk),"introduced_all":(fv,fi,fk),
             "introduced_analogous":select(iv,ii,np.flatnonzero(c.novel.to_numpy()==0)),
             "introduced_novel":select(iv,ii,np.flatnonzero(c.novel.to_numpy()==1)),
             "matched_native":rangea,"matched_introduced":rangeb,
             "matched_analogous":novela,"matched_novel":novelb}
    # Preserve audit of the older, joint-supported low-chroma and width endpoints.
    out["legacy"].extend(legacy_check(sp,nv,ni,iv,ii,c,left,right,rangea,rangeb,None,gn))
    # Check medians against raw archived cell medians used for hypervolume.
    oldcols=[T[1],T[0],T[2]]
    for label,table,x in (("native",native,sources["native"]),("introduced_all",full,sources["introduced_all"]),
                          ("classified_introduced",c,(iv,ii,ik))):
        v,_,_=represent(x,"cell_median")
        raw=table[oldcols].to_numpy(float)
        for j,t in enumerate(TRAITS):
            delta=abs(v[:,j]-raw[:,j])
            out["median_audit"].append(dict(species=sp,group=label,trait=t,cells=len(v),
                changed_cells=int((delta>1e-8).sum()),max_absolute_difference=float(delta.max())))
    for mode in MODES:
        groups={key:represent(v,mode) for key,v in sources.items()}
        native_v,native_i,k=groups["native"];w=cell_weights(native_i,k)
        for j,trait in enumerate(TRAITS):
            v=native_v[:,j];q=weighted_quantile(v,w,[.2,.5,.8]);m=np.average(v,weights=w)
            sd=np.sqrt(np.average((v-m)**2,weights=w))
            require(sd>0 and q[0]<q[2],"degenerate native trait")
            meta=dict(species=sp,mode=mode,trait=trait,native_q20=q[0],native_q80=q[2],
                      native_median=q[1],native_sd=sd)
            xs={key:(a[:,j],i,k) for key,(a,i,k) in groups.items()}
            threshold=(q[0],q[2])
            for label,x in xs.items():
                describe(x,threshold,meta,label,out["summary"],out["cdf"])
            out["tests"].extend(test(xs["matched_native"],xs["matched_introduced"],ga,gb,threshold,"range_climate_matched",meta))
            out["tests"].extend(test(xs["matched_analogous"],xs["matched_novel"],gn,gi,threshold,"introduced_geographic_matched",meta))
            print(sp,mode,trait,"both contrasts finished",flush=True)


def self_test():
    # Exact pooled support, equal-cell weights, quantiles and block swaps.
    v=np.array([0.,2.,1.,3.,4.]);ix=np.array([0,0,1,1,1])
    a=(v,ix,2);b=(v+1,ix,2);grid=np.unique(np.r_[a[0],b[0]])
    p=profiles(a,grid,1,3);q=profiles(b,grid,1,3)
    for x,prof in ((a,p),(b,q)):
        z,i,k=x;w=cell_weights(i,k);qq=weighted_quantile(z,w,[.1,.9])
        vals=values(prof[0].mean(0),prof[1].mean(0),grid)
        np.testing.assert_allclose(vals[:3],[np.average(z,weights=w),
            np.sqrt(np.average((z-np.average(z,weights=w))**2,weights=w)),qq[1]-qq[0]])
    obs=effects(p[0].mean(0),q[0].mean(0),p[1].mean(0),q[1].mean(0),grid)
    flips=paired_swaps(p,q,np.ones(2),np.array([[1,1],[-1,-1],[1,-1],[-1,1]]),grid)
    np.testing.assert_allclose(flips[0],obs,atol=1e-12,rtol=1e-10)
    np.testing.assert_allclose(flips[1,:5],-obs[:5],atol=1e-12,rtol=1e-10)
    np.testing.assert_allclose(flips[1,5],obs[5],atol=1e-12,rtol=1e-10)
    print("Unified distribution synthetic tests passed.",flush=True)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    require(len(wild)==297622,"wild roster drift")
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    require(len(wild)==144178,"deduplication drift")
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("tests","summary","cdf","legacy","median_audit")}
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.dropna(subset=list(r.AXES)).copy(),env,out)
    d=pd.DataFrame(out["tests"])
    require(len(d)==144 and not d.duplicated(["species","mode","trait","design","metric"]).any(),"test family incomplete")
    # 36 per comparison and representation, 72 per representation, 144 overall.
    d["holm36_design_mode"]=d.groupby(["design","mode"]).p.transform(lambda p:multipletests(p,method="holm")[1])
    d["holm72_mode"]=d.groupby("mode").p.transform(lambda p:multipletests(p,method="holm")[1])
    d["holm144_all"]=multipletests(d.p,method="holm")[1]
    d.to_csv(OUT/"unified_tests.csv",index=False)
    for key in ("summary","cdf","legacy","median_audit"):
        pd.DataFrame(out[key]).to_csv(OUT/("unified_"+key+".csv"),index=False)
    require(len(out["summary"])==96 and len(out["cdf"])==19296 and len(out["legacy"])==4,"output family drift")
    receipt=dict(status="UNIFIED_PART2_DISTRIBUTIONS_COMPLETE",seed=SEED,bootstrap_draws=B,
        species=list(EXPECTED),traits=list(TRAITS),modes=list(MODES),metrics=list(METRICS),
        tests=144,primary_tests=72,sensitivity_tests=72,summary_rows=96,cdf_rows=19296,
        primary="equal-cell-weighted joint eligible observations, no native support truncation",
        sensitivity="cell medians recomputed from the same observations; raw archived median discrepancy audit supplied",
        planned_family="Holm72 within each representation, Holm144 conservative joint; Holm36 per fixed design additionally reported, not a replacement for primary correction",
        legacy="four original chroma endpoints replayed as separate scope audit; no frozen results replaced",
        intervals="percentile pointwise, distance intervals descriptive; range null centered bootstrap approximate; novel null whole-region paired sign reversal conditional on matching",
        scope="post-feedback exploratory extension, no selection inference, no individual or geographic-cell data exported")
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
