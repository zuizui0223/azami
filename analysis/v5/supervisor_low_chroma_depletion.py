"""Decompose frozen low-chroma tail depletion on original 146 CV pairs.
No new climate-axis search. Aggregate-only, post-result diagnostic.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5.supervisor_paired_chroma_direction import (
    w, ROOT, SP, AXES, SEED, BOOT, mass_rank, cellkeys, regression, heldout, block_summary,
)
OUT=ROOT/"supervisor_low_chroma_depletion"

def region_decomposition(y,g):
    """Positive response means depletion. No region identifiers exported."""
    y=np.asarray(y,float);g=np.asarray(g)
    ids,gi=np.unique(g,return_inverse=True)
    n=np.bincount(gi);s=np.bincount(gi,weights=y);m=s/n
    rng=np.random.default_rng(SEED)
    b=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT)
    q=np.quantile((b@m)/len(ids),[.025,.975])
    loo=(s.sum()-s)/(n.sum()-n)
    abs_total=np.abs(s).sum()
    return dict(**block_summary(y,g),
       negative_pairs=int((y<0).sum()),tied_pairs=int((y==0).sum()),
       negative_regions=int((s<0).sum()),tied_regions=int((s==0).sum()),
       equal_region_lo=float(q[0]),equal_region_hi=float(q[1]),
       loo_min=float(loo.min()),loo_max=float(loo.max()),loo_positive=int((loo>0).sum()),
       max_region_abs_contribution=float(np.abs(s).max()/abs_total) if abs_total>0 else 0.,
       cancellation=float(1-abs(s.sum())/abs_total) if abs_total>0 else 0.,
       max_region_pair_fraction=float(n.max()/n.sum()))

def partition_hist(h,k,K):
    rank=(np.arange(K)//(5**(2-k)))%5
    return np.column_stack([h[:,rank==0].sum(1),h[:,(rank>0)&(rank<4)].sum(1),h[:,rank==4].sum(1)])

def run(sn,si,transform,edges,nat,inv):
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    assert (len(n),len(full))==(1113,1139)
    coords=transform(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=si.loc[inside].copy()
    u,v=uv[inside].T
    lab["novel"]=(~w._probability_content(nat,.95)[u,v]).astype(int)
    rank=mass_rank(nat)
    lab["native_rarity"]=rank[u,v]
    c=w.make_cells(lab);c=c.loc[c.novel!=.5].reset_index(drop=True)
    pairs=w.match_cells(c)
    left=np.concatenate([a for a,b in pairs]);right=np.concatenate([b for a,b in pairs])
    g=c.iloc[left].block.to_numpy()
    np.testing.assert_array_equal(g,c.iloc[right].block.to_numpy())
    assert len(left)==len(right)==146 and len(np.unique(g))==14
    assert len(np.unique(np.r_[left,right]))==292
    # Exact frozen coefficient and native reference gate, plus independent
    # reproduction of the published marginal low-tail contrast.
    gate={};w.analyze(SP,"native_core95",n,c,pairs,fn,fi,gate)
    old=gate[(SP,"native_core95")]
    nv,ni,nw=w.joint_records(fn,n,w.COLS,False)
    iv,ii,_=w.joint_records(fi,c,w.COLS,False)
    assert len(nv)==13115
    k=w.NAMES.index("chroma")
    cuts,lo,hi=w.native_cuts(nv,nw)
    nc,valid=w.rank_codes(nv,cuts,lo,hi);assert valid.all()
    support=np.bincount(nc,minlength=w.K)>0;assert support.sum()==125
    h,tot,kept=w.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    low=((np.arange(w.K)//(5**(2-k)))%5)==0
    tail=[float(h[j][:,low].sum(1).mean()) for j in (left,right)]
    assert (kept[left].sum(),kept[right].sum())==(2188,2071)
    np.testing.assert_allclose(tail,[.2026,.1087],atol=.0001,rtol=0)

    # Marginal low/middle/high mass within the exact original native support.
    p=partition_hist(h,k,w.K)
    a,b=p[left],p[right]
    np.testing.assert_allclose(a.sum(1),1,atol=1e-10)
    np.testing.assert_allclose(b.sum(1),1,atol=1e-10)
    y=100*(a[:,0]-b[:,0])
    d=100*(b-a)
    np.testing.assert_allclose(d.sum(1),0,atol=1e-10)
    rows=[]
    for j,name in enumerate(("lowest_native_quintile","middle_three_quintiles","highest_native_quintile")):
        val=d[:,j]
        rows.append(dict(category=name,analogous_pct=100*a[:,j].mean(),novel_pct=100*b[:,j].mean(),**region_decomposition(val,g)))
    decomp=region_decomposition(y,g)
    # Distinguish a zero observed tail from inability to decrease further.
    # These are sample-presence descriptions, not biological extinction.
    decomp.update(analogous_tail_present=int((a[:,0]>0).sum()),
        novel_tail_present=int((b[:,0]>0).sum()),
        present_to_absent=int(((a[:,0]>0)&(b[:,0]==0)).sum()),
        absent_to_present=int(((a[:,0]==0)&(b[:,0]>0)).sum()),
        absent_both=int(((a[:,0]==0)&(b[:,0]==0)).sum()),
        mean_records_analogous=float(kept[left].mean()),mean_records_novel=float(kept[right].mean()))
    native_sd=old["native_climate"].std(0)
    assert np.all(native_sd>0)
    dx=(old["right"]-old["left"])/native_sd
    novelty=w.eligible(lab).groupby("cellkey").native_rarity.median().reindex(cellkeys(c)).to_numpy()
    assert np.isfinite(novelty[np.r_[left,right]]).all()
    dr=novelty[right]-novelty[left]
    dist=np.linalg.norm(dx,axis=1)
    # Only two new estimands; previous signed-climate tail tests retained.
    tests=[];cv=[]
    for name,X in [("native_rarity_change",dr[:,None]),("five_axis_distance",dist[:,None])]:
        tests.extend(dict(model=name,**r) for r in regression(X,y,g,[name]))
        cv.append(dict(model=name,**heldout(X,y,g)))
    tests=pd.DataFrame(tests)
    tests["holm2"]=multipletests(tests.p_score.fillna(1),method="holm")[1]
    # Descriptive climate profile across observed depletion/no depletion,
    # not a causal grouping or an independent test of climate slopes.
    climate=[]
    for label,mask in [("depletion",y>0),("no_depletion",y<=0)]:
        if not mask.any():continue
        for j,name in enumerate(AXES):
            climate.append(dict(group=label,axis=name,pairs=int(mask.sum()),regions=len(np.unique(g[mask])),
                standardized_mean_delta=float(dx[mask,j].mean()),standardized_median_delta=float(np.median(dx[mask,j]))))
    return pd.DataFrame([decomp]),pd.DataFrame(rows),tests,pd.DataFrame(cv),pd.DataFrame(climate)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=w.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=w.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=w.background_mesh(auth)
    wild,land,_=w.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=w.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    s=wild.loc[wild.taxon_name==SP].dropna(subset=AXES)
    sn=s.loc[s.range_state=="native"];si=s.loc[s.range_state=="introduced"]
    assert (len(sn),len(si))==(26161,49088)
    env,_=w._background_species_audit(auth,land.dropna(subset=AXES),SP,land)
    tr,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    assert abs(1-abs(nat-inv).sum()/2-frozen["species"][SP]["PCA_env_background_corrected_Schoener_D"])<1e-5

    for name,d in zip(("depletion","composition","tests","validation","climate_profile"),run(sn,si,tr,edges,nat,inv)):
        d.to_csv(OUT/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
       cohort="frozen 146 CV core95 geographical pairs, exact native three-trait supported records",
       response="100*(analogue minus novel lowest native quintile fraction)",
       composition="lowest/middle three/highest native quintiles partition one, no inference from mass conservation",
       regional="pair and region equal weight, region bootstrap, deletion range, absolute contribution and sign counts",
       new_tests="two fixed within-region slopes, rarity change and five-axis distance, Holm2",
       previous_signed_climate_tail_tests="not rerun",
       validation="held-out region within-region variation versus no-variation baseline",
       no_causal_inference=True,no_region_ids=True,figure_130_subset="not reconstructed"),indent=2)+"\n")
    print("PASS frozen 146 pairs and low-tail gates, regional contribution and two novelty tests",flush=True)

if __name__=="__main__":main()
