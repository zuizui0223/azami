"""Verify the aggregate-only flowering-month matched comparison; no refitting."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5.part1_grid_free_chelsa_month import EXPECTED,SPECS,SOURCE_VARIABLES,SOURCE_TEMPLATE
from analysis.v5.part1_common_scale_bridge import AXES

LEVELS=("among_taxa","within_taxon","among_minus_within")

def audit(root):
    tables={k:[] for k in ("coverage","scales","signed","variance","diagnostics")}
    receipts=[];scale0=None
    for trait,(n,taxa) in EXPECTED.items():
        d=root/trait
        rec=json.loads((d/"receipt.json").read_text())
        assert rec["trait"]==trait and rec["status"]=="chelsa_observation_month_sensitivity"
        src=rec["climate_source"]
        assert src["source"]=="CHELSA-climatologies-v2.1" and src["reference_period"]=="1981-2010"
        assert src["source_template"]==SOURCE_TEMPLATE and len(src["layers"])==36
        assert {(x["variable"],x["month"]) for x in src["layers"]}=={(v,m) for v in SOURCE_VARIABLES.values() for m in range(1,13)}
        assert all(len(x["download_sha256"])==64 and x["download_bytes"]>=10000000 and x["sampled_from_original_raster_pixels"] and not x["interpolation_or_cell_averaging"] for x in src["layers"])
        assert "private_coordinate_order_sha256" not in src and "samples_sha256" not in src
        assert all(rec[k] is True for k in ("all_records_no_taxon_cutoff","no_geographic_cells",
            "monthly_normals_not_weather","common_derived_annual_scale","shared_original_trait_scale","no_raw_exports"))
        receipts.append(rec)
        c=pd.read_csv(d/"coverage.csv")
        assert len(c)==1 and c.trait.iloc[0]==trait
        assert int(c.original_records.iloc[0])==n and int(c.original_taxa.iloc[0])==taxa
        assert 0<int(c.matched_records.iloc[0])<=int(c.dated_records.iloc[0])<=n
        assert 0<int(c.matched_taxa.iloc[0])<=taxa
        assert int(c.matched_joint.iloc[0])==rec["matched_joint_records"]
        s=pd.read_csv(d/"scales.csv")
        assert len(s)==20 and not s.duplicated(["spec","axis"]).any()
        assert set(s.spec)==set(SPECS) and set(s.axis)==set(AXES)
        if scale0 is None:scale0=s
        else:pd.testing.assert_frame_equal(s,scale0,check_exact=True)
        f=pd.read_csv(d/"signed.csv")
        assert len(f)==60 and set(f.trait)=={trait}
        assert set(map(tuple,f[["spec","axis","level"]].to_numpy()))=={(a,b,c) for a in SPECS for b in AXES for c in LEVELS}
        assert not f.duplicated(["spec","axis","level"]).any()
        g=pd.read_csv(d/"diagnostics.csv")
        assert len(g)==4 and set(g.spec)==set(SPECS) and set(g.trait)=={trait}
        assert g.fit_valid.isin([True,False]).all()
        for _,q in g.iterrows():
            rows=f[f.spec.eq(q.spec)]
            if q.fit_valid:
                assert np.isfinite(rows[["estimate","lo","hi","jackknife_se"]].to_numpy()).all()
                assert ((rows.lo<=rows.estimate)&(rows.estimate<=rows.hi)).all()
                for axis in AXES:
                    b=rows[rows.axis.eq(axis)].set_index("level").estimate
                    np.testing.assert_allclose(b["among_taxa"]-b["within_taxon"],b["among_minus_within"],atol=1e-10)
            else:
                assert rows.estimate.isna().all() and rows.p.isna().all()
        v=pd.read_csv(d/"variance.csv")
        assert len(v)==24 and set(v.trait)=={trait}
        for k,df in zip(tables,(c,s,f,v,g)):tables[k].append(df)
    for key in ("source","map_sha256","matched_joint_records","climate_source"):
        assert all(r[key]==receipts[0][key] for r in receipts),key
    out={k:pd.concat(v,ignore_index=True) for k,v in tables.items() if k!="scales"}
    out["scales"]=scale0
    f=out["signed"].copy();f["holm_p"]=np.nan
    for spec in SPECS:
        ix=f.spec.eq(spec)
        assert ix.sum()==45
        p=f.loc[ix,"p"]
        q=multipletests(p.fillna(1).to_numpy(),method="holm")[1]
        f.loc[ix,"holm_p"]=np.where(p.notna(),q,np.nan)
    out["signed"]=f
    # Differences describe the common-cohort point estimates; not independent
    # estimates, and no difference significance is inferred from two intervals.
    w=f.pivot(index=["trait","axis","level"],columns="spec",values="estimate").reset_index()
    w["chelsa_month_minus_derived_annual"]=w["chelsa_derived_observation_month"]-w["chelsa_derived_annual"]
    w["chelsa_window_minus_month_annual_variability"]=w["chelsa_derived_antecedent_window"]-w["chelsa_derived_observation_month"]
    out["matched_point_estimate_comparison"]=w
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();r=audit(a.root)
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in r.items():
        assert not set(v)&{"accepted_key","taxon_name","obs_id","latitude","longitude"}
        v.to_csv(a.out/(k+".csv"),index=False)
        if k in ("coverage","scales","diagnostics","signed"):
            print(k.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    print("PASS all three matched trait aggregate receipts and four Holm45 families",flush=True)
if __name__=="__main__":main()
