"""Read-only comparison of complete PR200 aggregate artifacts."""
import argparse
import itertools as it
import json
from pathlib import Path
import numpy as np
import pandas as pd

TRAITS=("angle","chroma","outline")
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
EP=(("continuous_mean_z",0),)+tuple(("exceedance_probability",q) for q in range(10,100,10))

def keys(d,cols,expected):
    assert not d.duplicated(cols).any(),cols
    assert set(d[cols].itertuples(index=False,name=None))==set(expected),cols

def prepare(d):
    d=d.copy()
    assert ((d.endpoint=="continuous_mean_z")==d["quantile"].isna()).all()
    d["q"]=np.rint(d["quantile"].fillna(0)*100).astype(int)
    assert np.allclose(d["quantile"].fillna(0),d.q/100,atol=1e-12,rtol=0)
    return d

def sign(x):
    return np.where(~np.isfinite(x),"unavailable",np.where(x>0,"positive",np.where(x<0,"negative","zero")))

def interval(lo,hi):
    return np.where(~(np.isfinite(lo)&np.isfinite(hi)),"unavailable",
                    np.where(lo>0,"positive",np.where(hi<0,"negative","includes_zero")))

def compare(models,matched):
    m=prepare(models);a=prepare(matched)
    m[["level","axis"]]=m.term.str.split(":",n=1,expand=True)
    keys(m,["trait","weight","level","axis","endpoint","q"],
         ((t,w,l,x,e,q) for t,w,l,x,(e,q) in it.product(TRAITS,("record","equal_taxon"),("within","among"),AXES,EP)))
    keys(a,["trait","weight","axis","endpoint","q"],
         ((t,w,x,e,q) for t,w,x,(e,q) in it.product(TRAITS,("equal_taxon","equal_pair"),AXES,EP)))
    assert np.isfinite(m.estimate).all()
    assert m.units.eq(np.where(m.q==0,"trait_SD_per_climate_SD","probability_per_climate_SD")).all()
    assert a.units.eq(np.where(a.q==0,"trait_SD","probability")).all()
    np.testing.assert_allclose(a.estimate,a.high-a.low,atol=1e-10,rtol=0,equal_nan=True)
    k=["trait","axis","endpoint","q"]
    j=m[(m.weight=="equal_taxon")&(m.level=="within")].merge(a[a.weight=="equal_taxon"],on=k,suffixes=("_model","_matched"),validate="one_to_one")
    assert len(j)==150
    np.testing.assert_allclose(j.cutoff_model,j.cutoff_matched,rtol=0,atol=1e-8,equal_nan=True)
    for name in ("model","matched"):
        j[name+"_direction"]=sign(j["estimate_"+name])
        j[name+"_pointwise"]=interval(j["lo_"+name],j["hi_"+name])
        j[name+"_envelope"]=interval(j["conditional_band_lo_"+name],j["conditional_band_hi_"+name])
    j["direction_agreement"]=np.where(j.matched_direction=="unavailable","unavailable",
        np.where(j.model_direction==j.matched_direction,"same","different"))
    return j.sort_values(k).reset_index(drop=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--model-root",type=Path,required=True)
    p.add_argument("--matched",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();m=[];scores=[];thresholds=[]
    for t in TRAITS:
        d=a.model_root/f"v143-r2-marginal-{t}"
        r=json.loads((d/"receipt.json").read_text())
        assert (r["status"],r["trait"],r["records"],r["taxa"])==("ALL_TRAIT_MARGINAL_R2_COMPLETE",t,157822,242)
        c=pd.read_csv(d/"certificates.csv")
        keys(c,["model","endpoint","fold"],it.product(("space_only","all_five"),("mean","distribution"),range(3)))
        assert c.gap_per_record.between(0,1e-4).all()
        e=pd.read_csv(d/"effects.csv");assert len(e)==200 and e.trait.eq(t).all()
        sc=pd.read_csv(d/"holdout_scores.csv")
        keys(sc,["weight","model","metric"],it.product(("record","equal_taxon"),("space_only","all_five","space_minus_all"),("mean_mse","ordinal_logloss","ranked_probability_score")))
        assert sc.trait.eq(t).all()
        th=pd.read_csv(d/"thresholds.csv");assert len(th)==9 and th.trait.eq(t).all()
        np.testing.assert_allclose(th["quantile"],np.arange(1,10)/10,atol=1e-12)
        for q,c0 in zip(th["quantile"],th.cutoff,strict=True):
            v=e.loc[np.isclose(e["quantile"],q),"cutoff"]
            assert len(v)==20
            np.testing.assert_allclose(v,c0,atol=1e-8,rtol=0)
        m.append(e);scores.append(sc);thresholds.append(th)
    r=json.loads((a.matched/"receipt.json").read_text())
    assert (r["status"],r["records"],r["taxa"])==("ALL_TRAIT_MATCHED_R2_COMPLETE",157822,242)
    assert r["replay"]["original_six_points_reproduced"] and r["replay"]["original_four_difference_limits_reproduced"]
    obs=pd.read_csv(a.matched/"effects.csv");support=pd.read_csv(a.matched/"support.csv")
    keys(support,["axis"],((x,) for x in AXES))
    mm=pd.concat(m,ignore_index=True);ss=pd.concat(scores,ignore_index=True)
    joined=compare(mm,obs)
    by=joined.groupby(["trait","endpoint","direction_agreement"]).size().rename("n").reset_index()
    a.out.mkdir(parents=True,exist_ok=False)
    for name,tab in (("within_equal_taxon_comparison",joined),("direction_counts",by),
        ("all_model_effects",mm),("all_model_scores",ss),("all_matched_effects",obs),
        ("matched_support",support),("native_thresholds",pd.concat(thresholds,ignore_index=True))):
        tab.to_csv(a.out/(name+".csv"),index=False)
    rec=dict(status="R2_DESCRIPTIVE_COMPARISON_COMPLETE",model_rows=len(mm),matched_rows=len(obs),
        comparable_rows=len(joined),score_rows=len(ss),
        interpretation="Common endpoints and signs, not comparable magnitudes. Different support; no formal method-difference or hierarchy test. Conditional intervals only.")
    (a.out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(by.to_string(index=False));print(json.dumps(rec))

if __name__=="__main__":main()
