"""Fail-closed verification of reduced R2 against the frozen aggregate.

No model change, selection, inference, or private records. Tolerances are
fixed before running the new code. Reference is the prior log-precision CSV.
"""
import argparse
import csv
import json
import math
from pathlib import Path

AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
EXPECTED={(d,t,a) for d in (1,5) for t in TRAITS for a in AXES}
TOL={"beta":1e-9,"original_bootstrap_lo":1e-9,"original_bootstrap_hi":1e-9,
     "conditional_model_se":1e-6,"conditional_model_lo":1e-6,"conditional_model_hi":1e-6,
     "residual_spatial_variance":1e-6,"taxon_slope_variance":1e-6,"section_slope_variance":1e-6}
SUPPORT={(1,"angle","annual_rain"),(5,"angle","annual_rain"),
         (1,"chroma","precipitation_seasonality"),(5,"chroma","precipitation_seasonality"),
         (1,"angle","radiation")}

def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        rows=list(csv.DictReader(f))
    out={(int(r["degrees"]),r["trait"],r["axis"]):r for r in rows}
    if len(rows)!=30 or set(out)!=EXPECTED:
        raise ValueError("Frozen 30-key inventory mismatch")
    return out

def supported(r):
    return float(r["conditional_model_lo"])>0 or float(r["conditional_model_hi"])<0

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    ref=read(args.reference)
    got=read(args.output/"r2_regional_intervals.csv")
    receipt=json.loads((args.output/"receipt.json").read_text())
    if not (receipt["status"]=="FROZEN_REGIONAL_PROJECTION_COVARIANCE_COMPLETE"
            and receipt["covariance_models_verified"]==6
            and receipt["covariance_fits"]==(0 if receipt["covariance_mode"]=="frozen_log_precision" else 6)
            and receipt["original_estimates_replayed"]==30
            and receipt["production_explicit_trait_dyads"] is False):
        raise ValueError("Reduced-fit receipt gate failed")
    errors={field:0. for field in TOL}
    failures=[]
    rows=[]
    for key in sorted(EXPECTED):
        old,new=ref[key],got[key]
        row=dict(degrees=key[0],trait=key[1],axis=key[2])
        if old["converged"]!="True" or new["converged"]!="True":
            failures.append([key,"convergence"])
        for field,tol in TOL.items():
            a,b=float(old[field]),float(new[field])
            if not (math.isfinite(a) and math.isfinite(b)):
                raise ValueError("Nonfinite aggregate value")
            err=abs(a-b)
            errors[field]=max(errors[field],err)
            row[field+"_absdiff"]=err
            if err>tol: failures.append([key,field,err,tol])
        row["reference_pointwise_support"]=supported(old)
        row["replay_pointwise_support"]=supported(new)
        rows.append(row)
    old_support={k for k in ref if supported(ref[k])}
    new_support={k for k in got if supported(got[k])}
    if old_support!=SUPPORT or new_support!=SUPPORT:
        failures.append(["pointwise support inventory",sorted(old_support),sorted(new_support)])
    result=dict(status="R2_REAL_REPLAY_EQUIVALENT" if not failures else "R2_REAL_REPLAY_MISMATCH",
                rows=30,covariance_fits=receipt["covariance_fits"],covariance_mode=receipt["covariance_mode"],
                covariance_models_verified=6,tolerances=TOL,max_abs_differences=errors,
                reference_support=sorted(old_support),replay_support=sorted(new_support),
                failures=failures,interpretation="Conditional numerical replay on same input; frozen mode reuses historical estimated covariance, not a new fit. Existing Holm and sensitivity results unchanged.")
    (args.output/"replay_equivalence.json").write_text(json.dumps(result,indent=2)+"\n")
    with (args.output/"replay_differences.csv").open("w",encoding="utf-8",newline="") as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
    print(json.dumps(result,indent=2),flush=True)
    if failures:
        raise SystemExit("Frozen result equivalence gate failed; do not replace reference")

if __name__=="__main__":
    main()
