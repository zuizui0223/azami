"""Reconstruct continuous mean shared/excess contributions from verified PR258 aggregate."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA="4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9"
KEY=["species","comparison","scale","region","continent","background","weight","adjustment","scenario"]
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"));assert r["status"]=="COMPLETE" and r["source"]==161089
        s=pd.read_csv(z.open("slopes.csv"));t=pd.read_csv(z.open("transport.csv"));b=pd.read_csv(z.open("strata.csv"));h=pd.read_csv(z.open("thresholds.csv"))
    assert (len(s),len(t),len(b),len(h))==(144,3456,1296,48)
    for tab,k in ((s,KEY+["trait"]),(t,KEY+["trait","level","floor","functional"]),(b,KEY+["trait","level","climate"]),(h,KEY)):
        assert not tab.duplicated(k).any()
    for arm in ("reference","target"):
        np.testing.assert_allclose(b[arm+"_climate_mass"]*b[arm+"_conditional_frequency"],b[arm+"_joint_mass"],atol=1e-10)
        p=b.groupby(KEY+["trait","climate"])
        np.testing.assert_allclose(p[arm+"_joint_mass"].sum(),p[arm+"_climate_mass"].first(),atol=1e-10)
        np.testing.assert_allclose(b.groupby(KEY+["trait"])[arm+"_joint_mass"].sum(),1,atol=1e-10)
    assert (t.predicted_lower<=t.predicted_upper+1e-10).all()
    np.testing.assert_allclose(t.actual-t.predicted_upper,t.residual_lower,atol=1e-10)
    np.testing.assert_allclose(t.actual-t.predicted_lower,t.residual_upper,atol=1e-10)
    u=t[t.functional.eq("full")].merge(b.groupby(KEY+["trait","level"]).target_joint_mass.sum().reset_index(),on=KEY+["trait","level"],validate="many_to_one")
    np.testing.assert_allclose(u.actual,u.target_joint_mass,atol=1e-10)
    u=s.merge(h,on=KEY,validate="many_to_one");np.testing.assert_allclose(u.common_mass,u.alpha,atol=1e-10)
    a=s.copy();a["observed_mean_delta"]=a.target_mean-a.reference_mean
    a["shared_conditional_mean_delta"]=a.common_target_mean-a.common_reference_mean
    a["shared_mean_contribution"]=a.common_mass*a.shared_conditional_mean_delta
    a["native_excess_mean"]=(a.reference_mean-a.common_mass*a.common_reference_mean)/(1-a.common_mass)
    a["intro_excess_mean"]=(a.target_mean-a.common_mass*a.common_target_mean)/(1-a.common_mass)
    a["excess_conditional_mean_delta"]=a.intro_excess_mean-a.native_excess_mean
    a["excess_mean_contribution"]=(1-a.common_mass)*a.excess_conditional_mean_delta
    err=float(abs(a.observed_mean_delta-a.shared_mean_contribution-a.excess_mean_contribution).max());assert err<1e-10
    out.mkdir(parents=True,exist_ok=True);a.to_csv(out/"bio15_continuous_mean_decomposition.csv",index=False)
    (out/"bio15_continuous_mean_decomposition_receipt.json").write_text(json.dumps(dict(status="COMPLETE",source_sha256=SHA,source=161089,rows=len(a),max_decomposition_error=err,all_original_event_replays=True,aggregate_only=True,no_new_fit=True,no_causal_inference=True),indent=2)+"\n")
    print(a.query('comparison=="introduced_vs_native" and weight=="record" and scenario=="full" and (adjustment=="common_availability" or background=="buffer200km") and trait=="chroma"').to_string(index=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();main(a.archive,a.out)
