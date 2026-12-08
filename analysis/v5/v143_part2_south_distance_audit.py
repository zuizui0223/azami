"""Targeted post-result audit of the southern C. vulgare distance coefficient.
No new endpoint search, ancestry assignment, or record-level export.
"""
import sys
import json
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5 import v143_part2_invasion_distance as base
from analysis.v5 import v143_part2_unified_distribution as u
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_south_distance_audit"
SP="Cirsium vulgare"
EXPECTED=np.array([-.102236581341308,-.0011790358466115])
EXPECTED_SE=np.array([.0227207947958239,.0443131256441034])

def fit(x,y,g,blocks,scale=None):
    xx=base.within_center(x,g)
    scale=xx.std(0) if scale is None else scale
    if not np.all(scale>1e-10) or len(np.unique(blocks))<2:
        raise ValueError("insufficient fit support")
    x=xx/scale
    y=base.within_center(y,g)
    ids=np.unique(blocks);ng=len(np.unique(g))
    if np.linalg.matrix_rank(x)!=2 or len(y)<=ng+2:raise ValueError("rank")
    inv=np.linalg.inv(x.T@x);coef=inv@x.T@y
    resid=y-x@coef
    scores=np.stack([x[blocks==k].T@resid[blocks==k] for k in ids])
    cov=inv@(scores.T@scores)@inv*len(ids)/(len(ids)-1)*(len(y)-1)/(len(y)-ng-2)
    se=np.sqrt(np.maximum(np.diag(cov),0))
    return coef,se,scale,x,y

def audit(native,c,ncl,icl,d,out):
    reg=base.regions(c.latitude,c.longitude);block=c.block.to_numpy()
    south=c.latitude.to_numpy()<0
    keep=np.zeros(len(c),bool)
    for g in np.unique(reg[south]):
        ix=south&(reg==g)
        if ix.sum()>=10 and len(np.unique(block[ix]))>=2:keep|=ix
    g=reg[keep];blocks=block[keep];ids=np.unique(blocks)
    assert (keep.sum(),len(ids),len(np.unique(g)))==(248,10,3)
    x=np.column_stack((np.log1p(d["geo_km"][keep]),d["climate_distance"][keep]))
    y=d["joint_rms"][keep]
    coef,se,scale,xc,yc=fit(x,y,g,blocks)
    np.testing.assert_allclose(coef,EXPECTED,atol=1e-9,rtol=1e-8)
    np.testing.assert_allclose(se,EXPECTED_SE,atol=1e-9,rtol=1e-8)
    out["replay"].append(dict(cells=len(y),blocks=len(ids),regions=len(np.unique(g)),
        geo_beta=coef[0],climate_beta=coef[1],geo_se=se[0],climate_se=se[1],status="passed"))
    def report(family,spec,x0,y0,ix,sc=None):
        row=dict(family=family,spec=spec,cells=int(ix.sum()),blocks=len(np.unique(blocks[ix])),
            regions=len(np.unique(g[ix])))
        try:
            cb,ss,_,xx,yy=fit(x0[ix],y0[ix],g[ix],blocks[ix],sc)
            row.update(geo_beta=cb[0],climate_beta=cb[1],geo_se=ss[0],climate_se=ss[1],
                       condition=float(np.linalg.cond(xx)),status="descriptive")
        except (ValueError,np.linalg.LinAlgError):
            row.update(status="insufficient_support")
        out["sensitivity"].append(row)
    allcells=np.ones(len(y),bool)
    report("baseline","nearest_native_k5",x,y,allcells,scale)
    # Fixed full-cohort SD scaling for subsets to preserve units.
    for region in np.unique(g):
        report("destination_omission","omit_"+region,x,y,g!=region,scale)
        report("destination_only",region,x,y,g==region,scale)
    for label in ("western_europe_scenario_km","eastern_europe_scenario_km"):
        xx=np.column_stack((np.log1p(d[label][keep]),x[:,1]))
        if np.isfinite(xx).all():
            report("hypothetical_source_distance",label,xx,y,allcells)
        else:out["sensitivity"].append(dict(family="hypothetical_source_distance",spec=label,status="missing_reference"))
    # Recompute phenotype reference, holding original native standardization fixed.
    cm=ncl.mean(0);cs=ncl.std(0)
    nt=base.cell_traits(native);it=base.cell_traits(c)[keep];ts=nt.std(0)
    cd=cdist((icl[keep]-cm)/cs,(ncl-cm)/cs)
    gd=base.great_circle(c.loc[keep,["latitude","longitude"]],native[["latitude","longitude"]])
    nn=np.argsort(cd,axis=1,kind="stable")
    for k in (1,10,20):
        yy=np.sqrt(np.mean(((it-nt[nn[:,:k]].mean(1))/ts)**2,axis=1))
        report("reference_neighbors","k"+str(k),x,yy,allcells,scale)
    # Remove each native block once. Recalculate both nearest distance measures
    # and k=5 climate reference. Export only distribution across omissions,
    # never individual geographic block IDs or coordinates.
    nb=native.block.to_numpy();leave=[]
    for q in np.unique(nb):
        allowed=np.flatnonzero(nb!=q)
        j=allowed[np.argsort(cd[:,allowed],axis=1,kind="stable")[:,:5]]
        yy=np.sqrt(np.mean(((it-nt[j].mean(1))/ts)**2,axis=1))
        xx=np.column_stack((np.log1p(gd[:,allowed].min(1)),cd[:,allowed].min(1)))
        try:
            bb,_,_,_,_=fit(xx,yy,g,blocks,scale);leave.append(bb)
        except (ValueError,np.linalg.LinAlgError):pass
    a=np.asarray(leave)
    assert len(a)>0
    for j,term in enumerate(("geographic","climate")):
        out["native_omission"].append(dict(term=term,attempted=len(np.unique(nb)),estimated=len(a),
            min=float(a[:,j].min()),median=float(np.median(a[:,j])),max=float(a[:,j].max()),
            negative_fraction=float(np.mean(a[:,j]<0))))
    # Restricted wild cluster bootstrap-t, all Rademacher patterns, fixed
    # original endpoint. Approximate small-cluster sensitivity, not an exact
    # randomization test and not a substitute for the original Holm family.
    null=xc[:,1]*(xc[:,1]@yc)/(xc[:,1]@xc[:,1])
    residual=yc-null
    lookup=np.searchsorted(ids,blocks)
    tobs=coef[0]/se[0];vals=[]
    for signs in product((-1.,1.),repeat=len(ids)):
        yy=null+residual*np.asarray(signs)[lookup]
        bb,ss,_,_,_=fit(x,yy,g,blocks,scale)
        if ss[0]>1e-12:vals.append(bb[0]/ss[0])
    assert len(vals)==2**len(ids)
    p=float(np.mean(np.abs(vals)>=abs(tobs)-1e-10))
    out["wild"].append(dict(observed_t=tobs,patterns=len(vals),wild_p=p,
        conservative_32x_sensitivity=min(1.,32*p),status="conditional_approximate"))
    # Direct north-south slope contrast is not identified by original comparison;
    # report the north-only estimate descriptively on its own predictor scale.
    north=~south;nk=np.zeros(len(c),bool)
    for k in np.unique(reg[north]):
        ix=north&(reg==k)
        if ix.sum()>=10 and len(np.unique(block[ix]))>=2:nk|=ix
    xx=np.column_stack((np.log1p(d["geo_km"][nk]),d["climate_distance"][nk]))
    cb,ss,_,_,_=fit(xx,d["joint_rms"][nk],reg[nk],block[nk])
    out["north"].append(dict(cells=int(nk.sum()),regions=len(np.unique(reg[nk])),
        blocks=len(np.unique(block[nk])),geo_beta=cb[0],climate_beta=cb[1],geo_se=ss[0],climate_se=ss[1],
        status="descriptive_no_hemisphere_contrast"))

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
    out["cohort_replay"].append(dict(species=sp,pairs=len(left),blocks=len(pairs),analogous=a.mean(),novel=b.mean(),
        analogous_kept=int(kept[left].sum()),novel_kept=int(kept[right].sum()),
        classified_only_analogous=float(lh[left][:,low].sum(1).mean()),
        classified_only_novel=float(lh[right][:,low].sum(1).mean()),
        classified_only_analogous_kept=int(lk[left].sum()),classified_only_novel_kept=int(lk[right].sum()),
        eligible_full_cell_records=len(iv),eligible_classified_only_records=len(lv),status="passed"))
    ncl=n.climate_cells(n.eligible(sn),native);icl=n.climate_cells(n.eligible(lab),c)
    native=base.attach_medians(native,nv,ni);c=base.attach_medians(c,iv,ii)
    d=base.geometry(native,c,ncl,icl)
    audit(native,c,ncl,icl,d,out)

def self_test():
    rng=np.random.default_rng(77)
    g=np.repeat(["a","b","c"],12);blocks=np.repeat(np.arange(6),6)
    x=rng.normal(size=(36,2));y=x@np.array([-.3,.2])+np.repeat([2.,4.,6.],12)
    cb,ss,sc,_,_=fit(x,y,g,blocks)
    np.testing.assert_allclose(cb,[-.3*sc[0],.2*sc[1]],atol=1e-10)
    assert (ss<1e-10).all()
    # Regression test for the original failure: no local variable may shadow
    # the imported module used to build the climate-neighbor geometry.
    import dis
    assert "base" not in species.__code__.co_varnames
    assert any(i.opname=="LOAD_GLOBAL" and i.argval=="base" for i in dis.get_instructions(species))
    assert callable(base.attach_medians) and callable(base.geometry)
    print("fixed-effect fit, module-shadow regression and source-free checks passed")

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
    out={k:[] for k in ("cohort_replay","replay","sensitivity","native_omission","wild","north")}
    f=wild.loc[wild.taxon_name==SP].dropna(subset=list(r.AXES)).copy()
    env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),SP,land)
    species(SP,f,env,out)
    for key,rows in out.items():pd.DataFrame(rows).to_csv(OUT/(key+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",original_replay="passed",
        planned_new_p_values=1,scope="post-result conditional robustness, no direct hemisphere contrast or ancestry inference"),indent=2)+"\n")
    print("southern distance aggregate robustness outputs complete")

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
