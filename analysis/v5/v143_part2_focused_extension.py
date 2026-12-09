"""Apply the original V14.3 marginal estimands symmetrically to all three traits.

The old two-species chroma endpoints are replay gates, not substituted by the
new family. The broader 144-test analysis is retained independently. No raw
or cell-level data are exported.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part2_matched_continuous as r, phenotype_continuous_enrichment as n
from analysis.v5.part2_direct_marginal import width,resample_block_weights,SEED,B,selftest
from analysis.v5.phenotype_within_species_enrichment import sign_patterns,group_sums

OUT=r.ROOT/"part2_focused_extension"
REF=Path("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
TRAITS=("chroma","angle","outline")
EXPECTED={"Cirsium arvense":(1366,860,457,30,9,813,167),
          "Cirsium vulgare":(1113,1139,338,146,14,2188,2071)}
Q=(.05/(2*6),.0125,.025,.5,.975,.9875,1-.05/(2*6))
QN=("q_bonf6_low","q0125","q025","bootstrap_median","q975","q9875","q_bonf6_high")


def check(ok,message):
    if not ok:raise ValueError(message)


def width_rows(sp,frame):
    (a,va,ia),(b,vb,ib)=[r.cell_data(frame.loc[frame.range_state==label],1) for label in r.RANGES]
    ca=a[list(r.AXES)].to_numpy();cb=b[list(r.AXES)].to_numpy()
    mu=ca.mean(0);sd=ca.std(0)
    l,h=r.match_one((ca-mu)/sd,(cb-mu)/sd,tuple(range(5)))
    expect=EXPECTED[sp][2]
    check(len(l)==len(h)==expect,"range pair count drift")
    gn=a.block.to_numpy()[l];gi=b.block.to_numpy()[h]
    data=[]
    for (c,v,ix),ids in zip(((a,va,ia),(b,vb,ib)),(l,h)):
        mapping=np.full(len(c),-1,int);mapping[ids]=np.arange(len(ids))
        keep=mapping[ix]>=0
        p=mapping[ix[keep]]
        w=1/c["count"].to_numpy()[ix[keep]]
        np.testing.assert_allclose(np.bincount(p,weights=w,minlength=expect),1,atol=1e-10)
        data.append((v[keep],w,p))
    rng=np.random.default_rng(SEED)
    weights=np.array([resample_block_weights(gn,gi,rng) for _ in range(B)])
    weights=weights[weights.sum(1)>0]
    check(len(weights)>=.95*B,"bootstrap support")
    rows=[]
    for trait in TRAITS:
        j=r.NAMES.index(trait)
        def calc(pairweights):
            return [width(v[:,j],w*pairweights[p]) for v,w,p in data]
        aa,bb=calc(np.ones(expect));base=bb[0]-aa[0]
        draws=[]
        for w in weights:
            x,y=calc(w);draws.append(y[0]-x[0])
        q=dict(zip(QN,np.quantile(draws,Q)))
        rows.append(dict(species=sp,trait=trait,contrast="range_width",pairs=expect,
            reference_regions=len(np.unique(gn)),comparison_regions=len(np.unique(gi)),
            reference=aa[0],comparison=bb[0],reference_q10=aa[1][0],reference_q90=aa[1][1],
            comparison_q10=bb[1][0],comparison_q90=bb[1][1],difference=base,
            relative_change=bb[0]/aa[0]-1,reference_values=len(data[0][0]),comparison_values=len(data[1][0]),
            resamples=len(draws),method="joint_endpoint_block_bootstrap_percentile_CI",**q))
    return rows


def tail_rows(sp,sn,si,env):
    tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    expected_d={"Cirsium arvense":.47393796854546466,"Cirsium vulgare":.4424543915282124}[sp]
    np.testing.assert_allclose(1-abs(nat-inv).sum()/2,expected_d,atol=1e-5)
    coords=tr(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy();lab["novel"]=(~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    c=n.make_cells(lab);c=c.loc[c.novel!=.5].reset_index(drop=True)
    native=n.make_cells(sn,True);full=n.make_cells(si,True)
    ex=EXPECTED[sp]
    check((len(native),len(full))==ex[:2],"full cohort drift")
    nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
    iv,ii,_=n.joint_records(n.eligible(si),c,n.COLS,False)
    cuts,lo,hi=n.native_cuts(nv,nw)
    nc,nvalid=n.rank_codes(nv,cuts,lo,hi)
    check(nvalid.all(),"native support invalid")
    support=np.bincount(nc,minlength=n.K)>0
    check(support.sum()==125,"native joint support drift")
    h,tot,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    pairs=n.match_cells(c)
    left=np.concatenate([l for l,r in pairs]);right=np.concatenate([r for l,r in pairs])
    blocks=c.iloc[left].block.to_numpy()
    np.testing.assert_array_equal(blocks,c.iloc[right].block.to_numpy())
    expect=ex[3]
    check(len(left)==len(right)==expect and len(pairs)==ex[4],"novel pair drift")
    check((kept[left].sum(),kept[right].sum())==ex[5:7],"legacy retained records drift")
    np.testing.assert_allclose(h[np.r_[left,right]].sum(1),1,atol=1e-10)
    counts=np.array([(blocks==k).sum() for k in np.unique(blocks)])
    signs=sign_patterns(blocks)
    rng=np.random.default_rng(SEED)
    mult=rng.multinomial(len(counts),np.full(len(counts),1/len(counts)),size=B)
    den=mult@counts
    rows=[]
    for trait in TRAITS:
        j=n.NAMES.index(trait)
        rank=((np.arange(n.K)//(5**(2-j)))%5)
        for tail,bin_id,cut_id in (("low",0,0),("high",4,3)):
            mask=rank==bin_id
            a=h[left][:,mask].sum(1);b=h[right][:,mask].sum(1)
            delta=b-a
            scores=group_sums(delta[:,None],blocks).ravel()
            null=signs@scores/expect
            obs=float(delta.mean())
            p=float(np.mean(abs(null)>=abs(obs)-1e-12))
            z=(mult@scores)/den
            q=np.quantile(z,[.0125,.025,.5,.975,.9875])
            rows.append(dict(species=sp,trait=trait,contrast="novel_"+tail,
                pairs=expect,reference_regions=len(counts),comparison_regions=len(counts),
                reference=float(a.mean()),comparison=float(b.mean()),difference=obs,
                native_threshold=float(cuts[j,cut_id]),reference_records=int(kept[left].sum()),
                comparison_records=int(kept[right].sum()),reference_total_records=int(tot[left].sum()),
                comparison_total_records=int(tot[right].sum()),p=p,permutations=len(null),
                q0125=q[0],q025=q[1],bootstrap_median=q[2],q975=q[3],q9875=q[4],resamples=B,
                method="whole_region_sign_reversal_and_paired_block_bootstrap"))
    return rows


def old_replay(w,t):
    x=w[w.trait=="chroma"].copy()
    y=t[(t.trait=="chroma")&(t.contrast=="novel_low")].copy()
    y["contrast"]="novel_low_chroma"
    y=y.rename(columns={"native_threshold":"reference_native_q20"})
    y["holm2"]=multipletests(y.p,method="holm")[1]
    ref=pd.read_csv(REF)
    cols=ref.columns
    d=pd.concat([x,y],ignore_index=True)
    d=d.reindex(columns=cols)
    keys=["species","contrast"]
    d=d.sort_values(keys).reset_index(drop=True)
    ref=ref.sort_values(keys).reset_index(drop=True)
    pd.testing.assert_frame_equal(d,ref,check_dtype=False,atol=1e-10,rtol=1e-8)
    for k in ("p","holm2"):np.testing.assert_array_equal(d[k],ref[k])
    return d


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    check(len(wild)==297622,"wild roster drift")
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    check(len(wild)==144178,"deduplication drift")
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    check(set(wild.taxon_name.unique())==set(EXPECTED),"species drift")
    widths=[];tails=[]
    for sp,frame in wild.groupby("taxon_name"):
        f=frame.dropna(subset=list(r.AXES)).copy()
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        widths.extend(width_rows(sp,f))
        tails.extend(tail_rows(sp,f[f.range_state=="native"],f[f.range_state=="introduced"],env))
        print(sp,"all focused endpoints complete",flush=True)
    w=pd.DataFrame(widths);t=pd.DataFrame(tails)
    check(len(w)==6 and len(t)==12,"endpoint family drift")
    check(not w.duplicated(["species","trait"]).any() and not t.duplicated(["species","trait","contrast"]).any(),"duplicate endpoint")
    old=old_replay(w,t)
    w["bonf6_interval_excludes_zero"]=(w.q_bonf6_low>0)|(w.q_bonf6_high<0)
    t["holm12_tail_extension"]=multipletests(t.p,method="holm")[1]
    w.to_csv(OUT/"range_width_all_traits.csv",index=False)
    t.to_csv(OUT/"novel_tail_all_traits.csv",index=False)
    old.to_csv(OUT/"original_chroma_replay.csv",index=False)
    receipt=dict(status="FOCUSED_PART2_EXTENSION_COMPLETE",seed=SEED,bootstrap_draws=B,
        width_endpoints=6,tail_endpoints=12,legacy_replayed=4,
        legacy_all_numeric_columns_match=True,legacy_exact_p_and_holm=True,
        width_family="six-endpoint Bonferroni 99.1667% percentile intervals; approximate coverage",
        tail_family="12 exact whole-region label reversals Holm-adjusted, conditional on matching",
        scope="post-feedback targeted extension; retain full 144-test exploratory results; no new source-level export; no inference of genetic selection or proof of equivalence")
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:
        selftest()
        assert np.isclose(Q[0],1-Q[-1])
        assert len(TRAITS)==3
    else:main()
