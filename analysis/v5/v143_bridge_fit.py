"""Run the exact reduced V14.3 R2 estimator on the new adaptive support.
Executed from the pinned covariance implementation checkout. Aggregate output only.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from analysis.v5 import part1_v143_v18_regional_covariance as R
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v4 import s1_h3_climate_analogue_alignment as h

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--regions",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    out=a.output
    s=json.loads((out/"support_receipt.json").read_text())
    if s["status"]=="ADAPTIVE_NO_SUPPORT":
        (out/"fit_receipt.json").write_text(json.dumps(dict(status="NO_SUPPORT",fit_count=0))+"\n")
        return
    z=pd.read_csv(a.regions,low_memory=False)
    assert (len(z),z.accepted_key.nunique())==(s["eligible_regions"],s["eligible_taxa"])
    taxa=h.eligible_taxa(z);labels=[]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key) and g.section.nunique()==1
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy(float)])
        t["geo"]=g[["latitude","longitude"]].to_numpy(float)
        labels.append(g.section.iloc[0])
        if "sector" in g:
            assert g.sector.nunique()==1
            t["sector"]=int(g.sector.iloc[0])
    lab=np.asarray(labels)
    try:
        beta,L,sup=R.projection(taxa)
    except AssertionError:
        # Frozen support/rank gate failure is not a null result. No retuning.
        (out/"fit_receipt.json").write_text(json.dumps(dict(status="PROJECTION_GATE_FAILED",fit_count=0))+"\n")
        print("PROJECTION_GATE_FAILED: fixed support insufficient; no refit or relaxed rule",flush=True)
        return
    rows=[];diags=[]
    for k,trait in enumerate(R.TRAITS):
        seed=20261208+10000*k
        T=H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa],lab,seed,H.M)
        theta,det,diag,variances,scale=H.estimate(T,True)
        good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
        if good:
            cv,parts=R.projection_cov(T,L,theta,det["nugget"],seed)
            se=np.sqrt(np.maximum(np.diag(cv),0))
        else:
            se=np.full(5,np.nan)
        diags.append(dict(trait=trait,fitted_gp_scale_km=scale,estimated_nugget=det["nugget"],
            taxon_intercept_variance=variances[0],taxon_slope_variance=variances[1],
            section_intercept_variance=variances[2],section_slope_variance=variances[3],
            spatial_gp_nominal_variance=variances[4],**diag))
        for j,axis in enumerate(B.AXES):
            b=float(beta[j,k]);err=float(se[j])
            lo=b-norm.ppf(.975)*err;hi=b+norm.ppf(.975)*err
            rows.append(dict(trait=trait,axis=axis,beta=b,conditional_model_se=err,
                conditional_model_lo=lo,conditional_model_hi=hi,converged=good))
        del T
    df=pd.DataFrame(rows)
    assert len(df)==15 and not df[["trait","axis"]].duplicated().any()
    d=pd.DataFrame(diags)
    df.to_csv(out/"adaptive_r2.csv",index=False)
    d.to_csv(out/"adaptive_covariance_diagnostics.csv",index=False)
    receipt=dict(status="ADAPTIVE_R2_COMPLETE",eligible_taxa=len(taxa),eligible_regions=len(z),
        mapped_taxa=int((lab!="unmapped").sum()),fit_count=int(d.converged.sum()),**sup,
        covariance_reference="ab977d97a58dadb82f3554bb711a981ac05ff7a2",
        estimand="Reduced historical weighted within-taxon projection; scope-specific regional support, common scale when specified, and authority-backed section labels; all five axes and three responses. Not identical historical estimand.",
        uncertainty="Conditional model pointwise intervals only, not new multiplicity-adjusted inference, no independent biological validation.")
    (out/"fit_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("ADAPTIVE_R2_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+"ADAPTIVE_R2_END",flush=True)
    print("ADAPTIVE_DIAGNOSTICS_BEGIN\n"+d.to_csv(index=False,float_format="%.10g")+"ADAPTIVE_DIAGNOSTICS_END",flush=True)
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":
    main()
