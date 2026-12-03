"""Decompose frozen novelty-pair tail contrasts by native Gaussian support.

Native HDR membership is evaluated on the original classified cell medians.
Observation-level five-bin joint support is the separate frozen V14.3 rule.
No rematching, threshold selection, new p-value search or raw exports.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from analysis.v5.v143_core95_boundary_profile import (
    ROOT,RZIP,R_SHA,GZIP,G_SHA,load_ref,read,aligned_core,classify,code,
    make_joint_cells,EXPECTED,VARIABLES,T,check)
from analysis.v5 import part2_matched_continuous as r,phenotype_continuous_enrichment as n
from analysis.v5.part2_direct_marginal import SEED,B
from analysis.v5.phenotype_within_species_enrichment import group_sums

OUT=ROOT/"shared_support_redistribution"
FOCUSED=Path("work/focused_reference.zip")
F_SHA="7871c0a76c1a6c0bc68b5750f9310165ffd205e5ec842d7cafee45e69d0a1a2e"
TRAITS=("chroma","angle","outline")

def blocks_ci(delta,blocks):
    ids=np.unique(blocks)
    sums=group_sums(delta[:,None],blocks).ravel()
    counts=np.array([(blocks==g).sum() for g in ids])
    rng=np.random.default_rng(SEED)
    mult=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=B)
    z=(mult@sums)/(mult@counts)
    return np.quantile(z,[.025,.975])

def describe(sp,trait,tail,method,subset,mask,a,b,blocks,keep,l,h,rows):
    count=int(mask.sum())
    ng=len(np.unique(blocks[mask]))
    ok=count>=5 and ng>=3
    d=b[mask]-a[mask]
    ci=blocks_ci(d,blocks[mask]) if ok else [np.nan,np.nan]
    rows.append(dict(species=sp,trait=trait,tail=tail,boundary=method,subset=subset,
        pairs=count,blocks=ng,status="descriptive" if ok else "limited_support",
        analogous=float(a[mask].mean()) if ok else np.nan,
        novel=float(b[mask].mean()) if ok else np.nan,
        difference=float(d.mean()) if ok else np.nan,
        ci025=float(ci[0]),ci975=float(ci[1]),
        analogous_records=int(keep[l[mask]].sum()) if ok else np.nan,
        novel_records=int(keep[h[mask]].sum()) if ok else np.nan))

def species(sp,sn,si,env,rz,gz,fz,out):
    # Same original classified cells; keep original ordered geographic matches.
    c=aligned_core(sn,si,env)
    native=make_joint_cells(sn);novel=c[c.novel==1]
    check(len(native)==EXPECTED[sp][0] and len(novel)==(30 if sp.endswith("arvense") else 190),"cohort drift")
    pairs=n.match_cells(c)
    l=np.concatenate([a for a,b in pairs]);h=np.concatenate([b for a,b in pairs])
    blocks=c.iloc[l].block.to_numpy()
    np.testing.assert_array_equal(blocks,c.iloc[h].block.to_numpy())
    check(len(l)==(30 if sp.endswith("arvense") else 146),"pair count drift")
    nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
    iv,ii,_=n.joint_records(n.eligible(si),c,n.COLS,False)
    cuts,lo,hi=n.native_cuts(nv,nw)
    nc,valid=n.rank_codes(nv,cuts,lo,hi)
    check(valid.all(),"native support drift")
    support=np.bincount(nc,minlength=n.K)>0
    check(support.sum()==125,"native joint bins drift")
    hist,tot,keep=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
    np.testing.assert_allclose(hist[np.r_[l,h]].sum(1),1,atol=1e-10)
    orig=read(fz,"novel_tail_all_traits")
    orig=orig[orig.species==sp]
    check(len(orig)==6,"focused reference drift")
    # Two fixed native trait density cutoffs; no refit after viewing results.
    y=native[list(T)].to_numpy(float)
    mu=y.mean(0);sd=y.std(0)
    ref=(y-mu)/sd;v=(c[list(T)].to_numpy(float)-mu)/sd
    rb=read(rz,"density_boundary")
    gb=read(gz,"thresholds")
    def one(d,sel,key):
        q=d.loc[sel,key]
        check(len(q)==1,"boundary missing")
        return float(q.iloc[0])
    cut_r=one(rb,(rb.species==sp)&(rb.space=="native_trait"),"log_density_floor")
    cut_g=one(gb,(gb.species==sp)&(gb.scope=="full_native")&(gb.space=="trait"),"density_log_cutoff")
    ar=classify(ref,v,cut_r);ag=classify(ref,v,cut_g)
    for method,inside in (("replayed_R",ar),("independent_Gaussian",ag)):
        codepair=2*(~inside[l]).astype(int)+(~inside[h]).astype(int)
        inpair=codepair==0
        # Gate exact earlier novel-cell classification; counts only.
        check(int((~inside[c.novel.to_numpy()==1]).sum())==(0 if sp.endswith("arvense") else 13),"novel-only count drift")
        for k,label in enumerate(("both_inside","analogous_inside_novel_outside","analogous_outside_novel_inside","both_outside")):
            m=codepair==k
            out["pair_membership"].append(dict(species=sp,boundary=method,category=label,pairs=int(m.sum()),
                blocks=len(np.unique(blocks[m])),total_pairs=len(l)))
        # Aggregate all six earlier tail endpoints and exact additive
        # contributions by whether both endpoint medians lie in native HDR.
        for trait in TRAITS:
            j=n.NAMES.index(trait)
            rank=(np.arange(n.K)//(5**(2-j)))%5
            for tail,bin_id in (("low",0),("high",4)):
                mask=rank==bin_id
                a=hist[l][:,mask].sum(1);b=hist[h][:,mask].sum(1)
                old=orig[(orig.trait==trait)&(orig.contrast=="novel_"+tail)].iloc[0]
                np.testing.assert_allclose([a.mean(),b.mean(),(b-a).mean(),keep[l].sum(),keep[h].sum()],
                    [old.reference,old.comparison,old.difference,old.reference_records,old.comparison_records],
                    atol=1e-10,rtol=1e-8)
                describe(sp,trait,tail,method,"all_pairs",np.ones(len(l),bool),a,b,blocks,keep,l,h,out["tails"])
                describe(sp,trait,tail,method,"both_inside",inpair,a,b,blocks,keep,l,h,out["tails"])
                describe(sp,trait,tail,method,"any_outside",~inpair,a,b,blocks,keep,l,h,out["tails"])
                d=b-a;total=float(d.mean())
                ci=float(d[inpair].sum()/len(d))
                co=float(d[~inpair].sum()/len(d))
                np.testing.assert_allclose(ci+co,total,atol=1e-12)
                ok=(inpair.sum()>=5 and (~inpair).sum()>=5 and
                    len(np.unique(blocks[inpair]))>=3 and len(np.unique(blocks[~inpair]))>=3)
                out["decomposition"].append(dict(species=sp,boundary=method,trait=trait,tail=tail,
                    total_difference=total,inside_pairs=int(inpair.sum()),outside_pairs=int((~inpair).sum()),
                    inside_contribution=ci if ok else np.nan,outside_contribution=co if ok else np.nan,
                    identity_checked=True,status="descriptive" if ok else "limited_support"))
    out["agreement"].append(dict(species=sp,cells=len(c),same_membership=int((ar==ag).sum()),
        pairs=len(l),same_pair_membership=int(((ar[l]&ar[h])==(ag[l]&ag[h])).sum())))
    print(sp,"original tail estimates and shared-support decomposition verified",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with load_ref(RZIP,R_SHA) as rz,load_ref(GZIP,G_SHA) as gz,load_ref(FOCUSED,F_SHA) as fz:
        auth=r.authority_source((ROOT/"private/authority350.zip").read_bytes())
        wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
        check(len(wild)==297622,"wild roster drift")
        wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
        wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
        check(len(wild)==144178,"dedup drift")
        land=r.background_mesh(auth)
        wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
        measured=r.load_three_axis(ROOT/"private/original-measured.csv.gz")
        wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
        out={k:[] for k in ("pair_membership","tails","decomposition","agreement")}
        for sp,f in wild.groupby("taxon_name"):
            env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
            f=f.dropna(subset=list(r.AXES))
            species(sp,f[f.range_state=="native"],f[f.range_state=="introduced"],env,rz,gz,fz,out)
        check(len(out["tails"])==72 and len(out["decomposition"])==24,"output count drift")
        for k,v in out.items():pd.DataFrame(v).to_csv(OUT/(k+".csv"),index=False)
        receipt=dict(status="SHARED_SUPPORT_REDISTRIBUTION_COMPLETE",
            reference_hashes=[R_SHA,G_SHA,F_SHA],counts={k:len(v) for k,v in out.items()},
            original_tail_replay=True,matching="original pairs without rematching",
            inference="descriptive conditional block-bootstrap intervals only; phenotype-conditioned subset is not independent confirmation",
            scope="observed native HDR support of cell medians, with legacy joint-bin supported observation frequencies; no selection or causal inference")
        (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("Shared-support aggregate diagnostics complete.",flush=True)

if __name__=="__main__":main()
