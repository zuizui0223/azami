"""Climate-outcome-blind audit of reproducibility of the original regional summaries.
No new regional scales, climate fits, trait-based exclusions, or hypothesis tests.
All rows in exports are aggregate; no observer, taxon or cell IDs.
"""
import argparse,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,PHENOTYPE
from analysis.v5 import part1_common_scale_bridge as B

SEED=20261209
REPEATS=32
TRAITS=("angle","chroma","outline")
KEYS=["accepted_key","_latcell","_loncell"]
SCOPES=("all_candidates","historical","common31")

def check(x,message):
    if not x:raise ValueError(message)

def clean_observers(x):
    u=x.astype("string").str.strip()
    return u.mask(u.str.lower().isin(["","nan","none","<na>","0"]))

def region_frame(d,deg):
    f=d.copy()
    f["_latcell"]=np.floor((f.latitude+90)/deg).astype("int64")
    f["_loncell"]=np.floor((f.longitude+180)/deg).astype("int64")
    return f

def observer_halves(f,bits):
    # Observer identity globally disjoint, not independently split per cell.
    keep=f["_observer_code"]>=0
    x=f.loc[keep,KEYS+list(PHENOTYPE)].copy()
    x["_half"]=bits[f.loc[keep,"_observer_code"].to_numpy()]
    halves=x.groupby(KEYS+["_half"],sort=True,observed=True)[list(PHENOTYPE)].median().unstack("_half")
    cols=pd.MultiIndex.from_product([list(PHENOTYPE),[0,1]])
    halves=halves.reindex(columns=cols).dropna()
    return halves

def moments(h,trait):
    # Equal cell mass within taxon, equal taxon mass. Regional contrasts
    # require >=2 jointly observed cells per taxon. Center separately per half.
    a=h.loc[:,[(trait,0),(trait,1)]].to_numpy(float)
    if not len(a):return dict(assessable_taxa=0,assessable_cells=0,contrast_taxa=0,contrast_cells=0)
    codes,_=pd.factorize(h.index.get_level_values("accepted_key"),sort=True)
    n=np.bincount(codes)
    def mean(v):
        return np.bincount(codes,weights=v)/n
    d=a[:,0]-a[:,1]
    means=np.column_stack([mean(a[:,0]),mean(a[:,1])])
    z=a-means[codes]
    v0=mean(z[:,0]**2);v1=mean(z[:,1]**2);cov=mean(z[:,0]*z[:,1])
    ok=n>=2
    out=dict(assessable_taxa=len(n),assessable_cells=len(a),
             contrast_taxa=int(ok.sum()),contrast_cells=int(n[ok].sum()),
             half_rmse=float(np.sqrt(mean(d*d).mean())),
             half_mae=float(mean(np.abs(d)).mean()),
             half_mean_difference=float(mean(d).mean()))
    if ok.any():
        va,vb,c=np.array([v0[ok],v1[ok],cov[ok]]).mean(1)
        out.update(within_var_half_a=va,within_var_half_b=vb,within_cross_covariance=c,
                   centered_concordance=2*c/(va+vb) if va+vb>0 else np.nan,
                   centered_correlation=c/np.sqrt(va*vb) if va*vb>0 else np.nan,
                   centered_rms_difference=np.sqrt(max(0.,va+vb-2*c)))
    return out

def selftest():
    idx=pd.MultiIndex.from_tuples([("a",0,0),("a",0,1),("b",1,1),("b",1,2)],names=KEYS)
    # Perfect matching up to a species-specific additive shift: after separate
    # within-taxon centering concordance=1, but raw half RMSE>0.
    h=pd.DataFrame({(PHENOTYPE[0],0):[1.,3.,9.,13.],(PHENOTYPE[0],1):[2.,4.,11.,15.]},index=idx)
    z=moments(h,PHENOTYPE[0])
    np.testing.assert_allclose(z["centered_concordance"],1.)
    np.testing.assert_allclose(z["half_rmse"],np.sqrt(2.5))
    check(z["contrast_taxa"]==2 and z["contrast_cells"]==4,"moment count")
    s=pd.Series(["x","x","y",None,"0"])
    check(clean_observers(s).notna().sum()==3,"observer missing")
    f=pd.DataFrame({"accepted_key":["a"]*4,"_latcell":[0]*4,"_loncell":[0,0,1,1],
                    "_observer_code":[0,1,0,1],**{p:[1.,2.,3.,4.] for p in PHENOTYPE}})
    q=observer_halves(f,np.array([0,1]))
    check(len(q)==2,"split cells")
    print("PASS disjoint-observer split and centered regional-contrast algebra",flush=True)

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
    rng=np.random.default_rng(SEED)
    # Use the identical global identity partitions at both grains and scopes.
    banks=[rng.integers(0,2,n_obs,dtype=np.int8) for _ in range(REPEATS)]
    support=[];split=[]
    for deg in (1,5):
        f=region_frame(d,deg)
        g=f.groupby(KEYS,sort=True,observed=True)
        cells=pd.DataFrame({"records":g.size(),"known_observers":g.user_id.nunique(),
                            "known_records":g.user_id.count()})
        scopes={"all_candidates":set(d.accepted_key),"historical":ref[deg],"common31":ref[5]}
        for scope,keys in scopes.items():
            z=cells[cells.index.get_level_values("accepted_key").isin(keys)]
            if scope=="historical":
                check(int((z.known_observers>=2).sum())=={1:5179,5:709}[deg],"historical observer support drift")
            support.append(dict(degrees=deg,scope=scope,taxa=len(keys),cells=len(z),records=int(z.records.sum()),
                                known_records=int(z.known_records.sum()),
                                singleton_cells=int((z.records==1).sum()),
                                cells_two_known_observers=int((z.known_observers>=2).sum()),
                                cells_two_known_observer_fraction=float((z.known_observers>=2).mean())))
        for rep,bits in enumerate(banks):
            h=observer_halves(f,bits)
            for scope,keys in scopes.items():
                z=h[h.index.get_level_values("accepted_key").isin(keys)]
                s=next(x for x in support if x["degrees"]==deg and x["scope"]==scope)
                for name,trait in zip(TRAITS,PHENOTYPE,strict=True):
                    v=moments(z,trait)
                    split.append(dict(degrees=deg,scope=scope,trait=name,split=rep,
                                      cell_fraction=v["assessable_cells"]/s["cells"],**v))
        print("PASS grain",deg,"global observer split and all three prespecified rosters",flush=True)
    f=pd.DataFrame(split)
    check(len(f)==2*3*3*REPEATS,"split inventory")
    # Distribution over predetermined partitions, not sampling confidence intervals.
    cols=["assessable_taxa","assessable_cells","contrast_taxa","contrast_cells","cell_fraction",
          "half_rmse","half_mae","half_mean_difference","within_var_half_a","within_var_half_b",
          "within_cross_covariance","centered_concordance","centered_correlation","centered_rms_difference"]
    summary=[]
    for (deg,scope,trait),g in f.groupby(["degrees","scope","trait"],sort=True):
        row=dict(degrees=deg,scope=scope,trait=trait,splits=len(g),
                 estimable_concordance_splits=int(g.centered_concordance.notna().sum()))
        for col in cols:
            v=g[col].dropna().to_numpy(float)
            row[col+"_median"]=float(np.median(v)) if len(v) else np.nan
            if col in ("centered_concordance","half_rmse","cell_fraction"):
                row[col+"_q10"]=float(np.quantile(v,.1)) if len(v) else np.nan
                row[col+"_q90"]=float(np.quantile(v,.9)) if len(v) else np.nan
        summary.append(row)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,df in (("regional_support",pd.DataFrame(support)),("split_summary",pd.DataFrame(summary)),
                    ("split_replicates",f)):
        check(not set(df)&{"accepted_key","user_id","latitude","longitude","obs_id"},"private column")
        df.to_csv(a.out/(name+".csv"),index=False)
        if name!="split_replicates":
            print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="REGIONAL_OBSERVER_SPLIT_COMPLETE",source=prov,
        grains=[1,5],scopes=list(SCOPES),repeats=REPEATS,seed=SEED,
        original_metadata_sha256=ORIGINAL_SHA,matched_native_observations=313350,
        climate_relationships_fit=False,region_scale_selected=False,
        observer_rule="32 global random disjoint observer partitions; unknown observer records excluded from split only; original historical cohorts unchanged",
        summary="median across fixed partitions, q10/q90 descriptive spread, equal taxon and equal jointly assessed cell weights",
        contrast="within taxon separately centered half medians; centered concordance 2 covariance/(variance A+variance B); covariance can be negative",
        limitations="Conditioned on cells with both observer halves; rare and poorly observed regions may be underrepresented. No iid confidence intervals from repeated partitions, no independent physical-angle reference, no area-representative sample. Observers may sample different real plants, sublocations and dates, systematic spatial imaging bias can persist. Common31 controls roster only, not identical geographic support. No claim optimal grid or restored climate result. All exports aggregate."
        ),indent=2)+"\n")
if __name__=="__main__":main()
