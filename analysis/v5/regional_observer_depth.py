"""Matched observer-depth audit on fixed V14.3 cells; no climate fits."""
import argparse,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.regional_observer_split import (
    SEED,REPEATS,TRAITS,KEYS,SCOPES,PHENOTYPE,B,
    check,clean_observers,region_frame,moments,selftest as prior_selftest,
    load_source,geo_aggregate,
)

DEPTHS=(1,2,4,8)

def depth_halves(f,bits,priority):
    # Same observer is globally assigned to one half. Random priority is
    # independent of trait and climate; nested ranks within each taxon-cell.
    obs=f[KEYS+["_observer_code"]].drop_duplicates().copy()
    oc=obs["_observer_code"].to_numpy()
    assert (oc>=0).all()
    obs["_half"]=bits[oc]
    obs["_priority"]=priority[oc]
    obs=obs.sort_values("_priority",kind="stable")
    obs["_rank"]=obs.groupby(KEYS+["_half"],sort=False,observed=True).cumcount()+1
    x=f[KEYS+["_observer_code",*PHENOTYPE]].merge(
        obs[KEYS+["_observer_code","_half","_rank"]],
        on=KEYS+["_observer_code"],how="left",validate="many_to_one",sort=False)
    assert len(x)==len(f) and x[["_half","_rank"]].notna().all().all()
    count=obs.groupby(KEYS+["_half"],sort=True,observed=True)["_rank"].max().unstack("_half").reindex(columns=[0,1]).fillna(0)
    cols=pd.MultiIndex.from_product([list(PHENOTYPE),[0,1]])
    out={}
    for k in DEPTHS:
        eligible=count.index[(count>=k).all(axis=1)]
        z=x[x["_rank"]<=k]
        h=z.groupby(KEYS+["_half"],sort=True,observed=True)[list(PHENOTYPE)].median().unstack("_half").reindex(columns=cols)
        h=h.reindex(eligible)
        assert h.notna().all().all()
        out[k]=h
    return out,count

def prediction(h,trait):
    # Predict other observer group's observed cell median, in both directions.
    # No held-out group's data are used in that direction's prediction.
    # Baseline = training half's mean of cell medians on the exact same cells.
    # Restrict this comparison to taxa with >=2 jointly supported cells.
    a=h.loc[:,[(trait,0),(trait,1)]].to_numpy(float)
    if not len(a):return dict(prediction_taxa=0,regional_mse=np.nan,taxon_mean_mse=np.nan,regional_skill=np.nan)
    code,_=pd.factorize(h.index.get_level_values("accepted_key"),sort=True)
    n=np.bincount(code)
    def avg(v):return np.bincount(code,weights=v)/n
    mu0=avg(a[:,0]);mu1=avg(a[:,1])
    ok=n>=2
    if not ok.any():return dict(prediction_taxa=0,regional_mse=np.nan,taxon_mean_mse=np.nan,regional_skill=np.nan)
    err0=avg((a[:,0]-a[:,1])**2)[ok].mean()
    err1=avg(((a[:,1]-mu0[code])**2+(a[:,0]-mu1[code])**2)/2)[ok].mean()
    return dict(prediction_taxa=int(ok.sum()),regional_mse=float(err0),taxon_mean_mse=float(err1),
                regional_skill=float(1-err0/err1) if err1>0 else np.nan)

def score(h,trait):
    return {**moments(h,trait),**prediction(h,trait)}

def selftest():
    prior_selftest()
    # One taxon, two cells, four distinct observers per cell, exact values.
    # All four observers split disjointly; exactly 2 per half supported.
    f=pd.DataFrame({"accepted_key":["a"]*8,"_latcell":[0]*8,"_loncell":[0]*4+[1]*4,
       "_observer_code":[0,1,2,3]*2,
       **{p:[1.,1.,3.,3.,7.,7.,9.,9.] for p in PHENOTYPE}})
    h,c=depth_halves(f,np.array([0,1,0,1]),np.arange(4))
    assert len(h[1])==len(h[2])==2 and len(h[4])==len(h[8])==0
    np.testing.assert_allclose(h[2].to_numpy(),[[2.]*6,[8.]*6])
    q=score(h[2],PHENOTYPE[0])
    np.testing.assert_allclose([q["half_rmse"],q["centered_concordance"],q["regional_skill"]],[0.,1.,1.])
    assert q["prediction_taxa"]==1
    print("PASS nested observer depths, matched cell support and held-observer prediction algebra",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out","metadata"):p.add_argument("--"+k,type=Path)
    a=p.parse_args();selftest()
    if a.self_test:return
    d,prov=load_source(a.source,a.receipt,B.EXTRA)
    check((len(d),d.accepted_key.nunique())==(157822,242),"joint cohort drift")
    # load_source returns the original pandas row index (not a reset index).
    # Recover metadata from the exact same authenticated source and explicitly
    # check taxon and coordinate alignment, without exporting observer IDs.
    cols=["obs_id","accepted_key","latitude","longitude"]
    raw=pd.read_csv(a.source,usecols=cols,dtype={"obs_id":str},low_memory=False)
    check(len(raw)==313350 and raw.obs_id.notna().all() and raw.obs_id.is_unique,"metadata source drift")
    # The immutable S1 prepared archive does not contain user_id. Restore the
    # independently authenticated original photo metadata (same source as the
    # successful V14.3 design audit), without changing the eligible cohort.
    from analysis.v4.native_introduced_opportunity import (
        decrypt_checked,source_photos,ORIGINAL_SHA,ORIGINAL_SEALED_SHA,ORIGINAL_AAD)
    clear=decrypt_checked(a.metadata.read_bytes(),os.environ["AZAMI_METADATA_KEY"],
                          ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    photos=source_photos(clear)
    del clear
    master=photos[["obs_id","user_id"]].drop_duplicates("obs_id").set_index("obs_id",verify_integrity=True)
    check(raw.obs_id.isin(master.index).all(),"native observation metadata coverage")
    raw["user_id"]=raw.obs_id.map(master.user_id)
    del master,photos
    print("PASS all 313350 original native observation IDs matched to authenticated metadata",flush=True)
    m=raw.loc[d.index]
    check(np.array_equal(m.accepted_key.to_numpy(),d.accepted_key.to_numpy()),"taxon alignment")
    np.testing.assert_array_equal(m[["latitude","longitude"]].to_numpy(),d[["latitude","longitude"]].to_numpy())
    d["user_id"]=clean_observers(m.user_id)
    d["_observer_code"],observers=pd.factorize(d.user_id,sort=True)
    check(len(observers)>1,"observer identities unavailable")
    del raw,m,observers
    ref={}
    for deg,expected in ((1,(63,7117,153843)),(5,(31,814,132998))):
        cell,_=geo_aggregate(d,deg,B.EXTRA)
        check((cell.accepted_key.nunique(),len(cell),int(cell.n_photos.sum()))==expected,"historical support drift")
        ref[deg]=set(cell.accepted_key)
    check(ref[5]<=ref[1],"historical roster drift")
    n_obs=int(d._observer_code.max())+1
    check((d._observer_code>=0).all(),"known observer coverage differs from completed audit")
    rng=np.random.default_rng(SEED)
    banks=[rng.integers(0,2,n_obs,dtype=np.int8) for _ in range(REPEATS)]
    prng=np.random.default_rng(SEED+1)
    priorities=[prng.permutation(n_obs) for _ in range(REPEATS)]
    result=[];support=[]
    for deg in (1,5):
        f=region_frame(d,deg)
        cells=f.groupby(KEYS,sort=True,observed=True).user_id.nunique()
        scopes={"all_candidates":set(d.accepted_key),"historical":ref[deg],"common31":ref[5]}
        for scope,keys in scopes.items():
            v=cells[cells.index.get_level_values("accepted_key").isin(keys)]
            for k in DEPTHS:
                support.append(dict(degrees=deg,scope=scope,depth=k,candidate_taxa=len(keys),total_cells=len(v),
                     cells_with_at_least_2k_observers=int((v>=2*k).sum())))
        for rep,(bits,priority) in enumerate(zip(banks,priorities,strict=True)):
            h,count=depth_halves(f,bits,priority)
            for scope,keys in scopes.items():
                total=next(x["total_cells"] for x in support if x["degrees"]==deg and x["scope"]==scope)
                for k in DEPTHS:
                    z=h[k][h[k].index.get_level_values("accepted_key").isin(keys)]
                    # Lower-depth comparison on exactly the higher-depth support.
                    one=h[1].reindex(z.index)
                    assert one.notna().all().all()
                    for name,trait in zip(TRAITS,PHENOTYPE,strict=True):
                        a0=score(one,trait);ak=score(z,trait)
                        assert a0["assessable_cells"]==ak["assessable_cells"] and a0["assessable_taxa"]==ak["assessable_taxa"]
                        def change(key):
                            return ak.get(key,np.nan)-a0.get(key,np.nan)
                        result.append(dict(degrees=deg,scope=scope,depth=k,trait=name,split=rep,
                              cell_fraction=ak["assessable_cells"]/total,
                              **ak,
                              one_observer_rmse=a0.get("half_rmse",np.nan),
                              one_observer_concordance=a0.get("centered_concordance",np.nan),
                              one_observer_skill=a0.get("regional_skill",np.nan),
                              delta_rmse=change("half_rmse"),
                              delta_concordance=change("centered_concordance"),
                              delta_skill=change("regional_skill")))
        print("PASS fixed grain",deg,"nested 1/2/4/8 observer depth comparisons",flush=True)
    out=pd.DataFrame(result)
    assert len(out)==2*3*4*3*REPEATS
    names=["assessable_taxa","assessable_cells","contrast_taxa","contrast_cells","cell_fraction","half_rmse",
           "centered_concordance","regional_skill","prediction_taxa","one_observer_rmse",
           "one_observer_concordance","one_observer_skill","delta_rmse","delta_concordance","delta_skill"]
    summary=[]
    for (deg,scope,k,trait),g in out.groupby(["degrees","scope","depth","trait"],sort=True):
        row=dict(degrees=deg,scope=scope,depth=k,trait=trait,splits=len(g),
                 valid_concordance_splits=int(g.centered_concordance.notna().sum()),
                 valid_prediction_splits=int(g.regional_skill.notna().sum()))
        for col in names:
            v=g[col].dropna().to_numpy(float)
            row[col+"_median"]=float(np.median(v)) if len(v) else np.nan
            if col in ("delta_rmse","delta_concordance","delta_skill","regional_skill"):
                row[col+"_q10"]=float(np.quantile(v,.1)) if len(v) else np.nan
                row[col+"_q90"]=float(np.quantile(v,.9)) if len(v) else np.nan
        summary.append(row)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,df in (("depth_support",pd.DataFrame(support)),("depth_summary",pd.DataFrame(summary)),("depth_replicates",out)):
        assert not set(df)&{"accepted_key","user_id","latitude","longitude","obs_id"}
        df.to_csv(a.out/(name+".csv"),index=False)
        if name!="depth_replicates":
            print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="MATCHED_OBSERVER_DEPTH_COMPLETE",source=prov,
        original_metadata_sha256=ORIGINAL_SHA,matched_native_observations=313350,
        grains=[1,5],scopes=list(SCOPES),depths=list(DEPTHS),repeats=REPEATS,seed=SEED,
        outcome_blind_depths=True,climate_fit=False,region_scale_selected=False,
        split="reuse 32 global observer partitions; independent fixed global random observer priority; exactly k observers per half per cell, all records of selected observers; nested 1 vs k on identical support",
        metrics="equal taxon/equal cell split median RMSE and within-taxon centered concordance; symmetric observer-heldout MSE skill of cell median versus training taxon mean of matched cell medians",
        limits="Depth-specific support changes across k; matched one-versus-k isolates observed sampling-depth difference on same cells, not causal manipulation or accuracy against true angle. Record-weighted medians retained; observer number is not record number or independent biological population size. Different observer groups can sample different dates/plants/sublocations. Repeated partitions are not confidence intervals. No minimum observer cutoff selected, no new climate relationship, no area representative claim. All outputs aggregate."
        ),indent=2)+"\n")
if __name__=="__main__":main()
