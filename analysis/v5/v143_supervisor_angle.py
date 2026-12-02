"""C. vulgare orientation distributions on the frozen Part II cell cohorts.

Primary: one median angle per cell, matching the hypervolume unit. Sensitivity:
all eligible complete-three-trait observations, equal total weight per cell.
No trait is used to match. No raw angles or geographic identities are exported.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part2_matched_continuous as r, phenotype_continuous_enrichment as n
from analysis.v5.v143_part2_marginal_replay import resample_block_weights
from analysis.v5.phenotype_redistribution import weighted_quantile
from analysis.v5.phenotype_within_species_enrichment import sign_patterns
from analysis.v5.novel_head_overlap import T

OUT=r.ROOT/"supervisor_followup"
SP="Cirsium vulgare"
GRID=np.arange(181,dtype=float)
B=3999
SEED=20261203
METRICS=("mean_deg","sd_deg","outer_native_quintiles","cdf_max_abs")


def profile(v,ix,k,lo,hi):
    v=np.asarray(v,float);ix=np.asarray(ix,int)
    assert np.isfinite(v).all() and ((v>=0)&(v<=180)).all()
    cells=[]
    for i in range(k):
        a=np.sort(v[ix==i])
        if len(a)==0:raise ValueError("Empty eligible cell")
        cells.append(np.r_[a.mean(),(a*a).mean(),np.mean((a<lo)|(a>=hi)),
                           np.searchsorted(a,GRID,side="right")/len(a)])
    return np.stack(cells)


def medians(v,ix,k):
    return np.array([np.median(v[ix==i]) for i in range(k)])


def summaries(a):
    a=np.asarray(a)
    return np.stack([a[...,0],np.sqrt(np.maximum(a[...,1]-a[...,0]**2,0)),a[...,2]],axis=-1)


def difference(a,b):
    return np.concatenate([summaries(b)-summaries(a),
        np.max(abs(b[...,3:]-a[...,3:]),axis=-1)[...,None]],axis=-1)


def describe(label,mode,c,v,ix,thresholds,rows,curves):
    if mode=="cell_median":
        v=c[T[0]].to_numpy(float);ix=np.arange(len(c))
    lo,hi=thresholds
    x=profile(v,ix,len(c),lo,hi).mean(0)
    w=1/np.bincount(ix,minlength=len(c))[ix]
    q=weighted_quantile(v,w,[.1,.2,.5,.8,.9])
    mean,sd,outer=summaries(x)
    rows.append(dict(mode=mode,group=label,cells=len(c),values=len(v),mean_deg=mean,sd_deg=sd,
        q10=q[0],q20=q[1],median=q[2],q80=q[3],q90=q[4],central80_width=q[4]-q[0],
        native_q20=lo,native_q80=hi,outer_native_quintiles=outer,
        upper_tail=np.average(v>=hi,weights=w),lower_tail=np.average(v<lo,weights=w)))
    curves.extend(dict(mode=mode,group=label,angle_deg=g,cdf=f) for g,f in zip(GRID,x[3:]))


def contrast(a,b,gn,gi,design,mode):
    # 1-degree cells have one vote. Each pair contributes one cell per side.
    assert len(a)==len(b)==len(gn)==len(gi)
    obs=difference(a.mean(0),b.mean(0))
    rng=np.random.default_rng(SEED)
    if design=="range_climate_matched":
        # Same joint endpoint bootstrap as the adopted width analysis.
        w=np.array([resample_block_weights(gn,gi,rng) for _ in range(B)],float)
        w=w[w.sum(1)>0]
        assert len(w)>=.95*B
        w/=w.sum(1,keepdims=True)
        aa=w@a;bb=w@b
        boots=difference(aa,bb)
        # Centered bootstrap null approximation: do not describe as exact
        # exchangeability across native and introduced geographical regions.
        null=np.abs(boots[:,:3]-obs[:3])
        cdfnull=np.max(abs((bb[:,3:]-aa[:,3:])-(b[:,3:]-a[:,3:]).mean(0)),axis=1)
        null=np.column_stack([null,cdfnull])
        p=(1+(null>=abs(obs)[None,:]-1e-12).sum(0))/(len(null)+1)
        method="joint_endpoint_centered_bootstrap_approximate"
        permutations=len(w)
    else:
        np.testing.assert_array_equal(gn,gi)
        ids=np.unique(gn)
        l=np.stack([a[gn==g].sum(0) for g in ids])
        rr=np.stack([b[gn==g].sum(0) for g in ids])
        counts=np.array([(gn==g).sum() for g in ids])
        s=sign_patterns(gn)
        center=(l+rr).sum(0)/2
        offset=s@(rr-l)/2
        null=difference((center-offset)/len(a),(center+offset)/len(a))
        p=np.mean(abs(null)>=abs(obs)[None,:]-1e-12,axis=0)
        mult=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=B)
        den=mult@counts
        boots=difference(mult@l/den[:,None],mult@rr/den[:,None])
        method="whole_region_paired_sign_reversal"
        permutations=len(s)
    low,high=np.quantile(boots,[.025,.975],axis=0)
    x,y=summaries(a.mean(0)),summaries(b.mean(0))
    return [dict(mode=mode,design=design,metric=k,reference=x[j] if j<3 else np.nan,
        comparison=y[j] if j<3 else np.nan,estimate=obs[j],lo=low[j],hi=high[j],
        p=p[j],method=method,pairs=len(a),reference_blocks=len(np.unique(gn)),
        comparison_blocks=len(np.unique(gi)),null_draws=permutations,bootstrap_draws=len(boots))
        for j,k in enumerate(METRICS)]


def get_values(frame,c):
    v,ix,w=n.joint_records(n.eligible(frame),c,n.COLS,False)
    return v[:,n.NAMES.index("angle")],ix


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    f=wild.loc[wild.taxon_name==SP].dropna(subset=list(r.AXES)).copy()
    sn,si=[f.loc[f.range_state==label].copy() for label in r.RANGES]
    env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),SP,land)
    tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    np.testing.assert_allclose(1-abs(nat-inv).sum()/2,.4424543915282124,atol=1e-5)
    coords=tr(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy();lab["novel"]=(~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    native=n.make_cells(sn,True)
    full=n.make_cells(si,True)
    c=n.make_cells(lab);c=c.loc[c.novel!=.5].reset_index(drop=True)
    assert (len(native),len(full),int((c.novel==0).sum()),int((c.novel==1).sum()))==(1113,1139,931,190)
    pairs=n.match_cells(c)
    left=np.concatenate([l for l,h in pairs]);right=np.concatenate([h for l,h in pairs])
    assert len(left)==len(right)==146 and len(pairs)==14
    gn=c.iloc[left].block.to_numpy();gi=c.iloc[right].block.to_numpy()
    np.testing.assert_array_equal(gn,gi)
    v,ix=get_values(si,c)
    nv,ni=get_values(sn,native)
    fv,fi=get_values(si,full)
    # Fixed climate matching reproduces the 338 pairs, without phenotype filters.
    (a,va,ia),(b,vb,ib)=[r.cell_data(f.loc[f.range_state==label],1) for label in r.RANGES]
    ca=a[list(r.AXES)].to_numpy();cb=b[list(r.AXES)].to_numpy();mu=ca.mean(0);sd=ca.std(0)
    l,h=r.match_one((ca-mu)/sd,(cb-mu)/sd,tuple(range(5)))
    assert len(l)==len(h)==338
    ga=a.block.to_numpy()[l];gb=b.block.to_numpy()[h]
    assert (len(np.unique(ga)),len(np.unique(gb)))==(13,20)
    angle=r.NAMES.index("angle")
    va=va[:,angle];vb=vb[:,angle]
    rows=[];curves=[];tests=[]
    for mode in ("cell_median","equal_cell_observations"):
        if mode=="cell_median":
            ref=native[T[0]].to_numpy(float)
            w=np.ones(len(ref))
            lo,hi=weighted_quantile(ref,w,[.2,.8])
        else:
            w=1/np.bincount(ni,minlength=len(native))[ni]
            lo,hi=weighted_quantile(nv,w,[.2,.8])
        thresholds=(lo,hi)
        for label,table,z,ids in [("native",native,nv,ni),("introduced_all",full,fv,fi)]:
            describe(label,mode,table,z,ids,thresholds,rows,curves)
        for group,label in [(0,"introduced_analogous"),(1,"introduced_novel")]:
            k=np.flatnonzero(c.novel.to_numpy()==group)
            mapping=np.full(len(c),-1,int);mapping[k]=np.arange(len(k))
            keep=mapping[ix]>=0
            describe(label,mode,c.iloc[k],v[keep],mapping[ix[keep]],thresholds,rows,curves)
        if mode=="cell_median":
            aa=profile(medians(va,ia,len(a)),np.arange(len(a)),len(a),lo,hi)
            bb=profile(medians(vb,ib,len(b)),np.arange(len(b)),len(b),lo,hi)
            pp=profile(c[T[0]].to_numpy(float),np.arange(len(c)),len(c),lo,hi)
        else:
            aa=profile(va,ia,len(a),lo,hi);bb=profile(vb,ib,len(b),lo,hi)
            pp=profile(v,ix,len(c),lo,hi)
        tests.extend(contrast(aa[l],bb[h],ga,gb,"range_climate_matched",mode))
        tests.extend(contrast(pp[left],pp[right],gn,gi,"introduced_geographic_matched",mode))
    d=pd.DataFrame(tests)
    assert len(d)==16
    d["holm8_within_mode"]=d.groupby("mode").p.transform(lambda p:multipletests(p,method="holm")[1])
    d["holm16_all"]=multipletests(d.p,method="holm")[1]
    pd.DataFrame(rows).to_csv(OUT/"part2_angle_distribution_summary.csv",index=False)
    pd.DataFrame(curves).to_csv(OUT/"part2_angle_cdf.csv",index=False)
    d.to_csv(OUT/"part2_angle_distribution_tests.csv",index=False)
    (OUT/"part2_receipt.json").write_text(json.dumps(dict(status="original_cohort_gates_and_angle_distribution_tests_complete",
        species=SP,primary_unit="one 1-degree cell median",sensitivity_unit="equal cell weighted eligible observations",
        contrasts=["338 fixed five-climate matched native/introduced pairs","146 fixed within-introduced geographical pairs"],
        scope="Exploratory conditional geographic comparisons. No new record-level or cell-level data exported. CDF grid 0..180 degrees at 1 degree; max CDF gap nonnegative and its percentile interval descriptive; p uses centered bootstrap or whole-block sign reversal. No fitness or selection inference."),indent=2)+"\n")
    print("Part II aggregate orientation distributions and tests complete.",flush=True)


if __name__=="__main__":
    main()
