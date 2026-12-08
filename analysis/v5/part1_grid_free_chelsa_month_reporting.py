"""Post-run aggregate audit for the frozen CHELSA observation-month sensitivity.

No source downloads, no original observation coordinates, no model fitting.
Requires complete verified pooled scales and signed estimates from the existing run.
"""
import argparse
import math
from pathlib import Path
import csv

AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
ORIGINAL="chelsa_annual_matched"
DERIVED="chelsa_derived_annual"
MONTH="chelsa_derived_observation_month"
WINDOW="chelsa_derived_antecedent_window"
SPECS=(ORIGINAL,DERIVED,MONTH,WINDOW)
TRAITS=("angle","chroma","outline")
LEVELS=("within_taxon","among_taxa","among_minus_within")
# CHELSA official BIO12 is sum, BIO01 is mean, BIO15 is 100*CV.
# Original annual RSDS has no explicit unit tag in the archived metadata;
# BIO04 unit label and scale convention require source audit. For those two,
# report the raw moment relationship, NOT a claimed physical RMSE.
CONVERSIONS={
    "annual_rain":(12.,"kg m-2 year-1"),
    "mean_temperature":(1.,"degree C"),
    "precipitation_seasonality":(100.,"CV percentage"),
}

def read(path):
    with path.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f))

def unique(rows,cols):
    out={}
    for r in rows:
        k=tuple(r[c] for c in cols)
        if k in out:raise ValueError("duplicate aggregate key")
        out[k]=r
    return out

def moment(row):
    mu=float(row["reference_mean"])+float(row["reference_sd"])*float(row["matched_mean_z"])
    sd=float(row["reference_sd"])*float(row["matched_sd_z"])
    if not math.isfinite(mu) or not math.isfinite(sd) or sd<=0:
        raise ValueError("invalid physical moments")
    return mu,sd

def rmse(mu_a,sd_a,mu_b,sd_b,r):
    if not math.isfinite(r) or abs(r)>1+1e-9:raise ValueError("invalid paired correlation")
    r=max(-1.,min(1.,r))
    # Equivalent to Var(A-B)+E(A-B)^2; stable when A and B coincide.
    return math.sqrt((mu_a-mu_b)**2+(sd_a-sd_b)**2+2*sd_a*sd_b*(1-r))

def source_comparison(scales):
    s=unique(scales,("spec","axis"))
    if set(s)!={(a,b) for a in SPECS for b in AXES}:raise ValueError("incomplete shared scale table")
    n={int(x["matched_joint"]) for x in scales}
    if len(n)!=1 or min(n)<=0:raise ValueError("matched joint support differs")
    rows=[]
    for axis in AXES:
        a=s[ORIGINAL,axis];b=s[DERIVED,axis]
        ma,sa=moment(a);mb,sb=moment(b)
        corr=float(a["corr_derived_annual"])
        if not math.isfinite(corr) or abs(corr)>1+1e-9:raise ValueError("invalid original/derived correlation")
        factor,unit=CONVERSIONS.get(axis,(None,None))
        # No inferred calibration factor; this numerical ratio is diagnostic.
        row=dict(axis=axis,matched_joint=next(iter(n)),original_mean_native=ma,
            original_sd_native=sa,derived_mean_native=mb,derived_sd_native=sb,
            original_over_derived_sd=sa/sb,correlation=corr,
            conversion_factor_derived=factor,comparison_unit=unit,
            derived_converted_mean=mb*factor if factor is not None else None,
            derived_converted_sd=sb*factor if factor is not None else None,
            paired_rmse=rmse(ma,sa,mb*factor,sb*factor,corr) if factor is not None else None,
            rmse_per_original_sd=rmse(ma,sa,mb*factor,sb*factor,corr)/sa if factor is not None else None,
            note="documented conversion, verify received raster metadata" if factor is not None else "annual unit convention unresolved; numeric correlation/scale ratio only")
        for name,label in ((MONTH,"observation_month"),(WINDOW,"antecedent_window")):
            r=s[name,axis];m,sd=moment(r)
            row[label+"_mean_native"]=m
            row[label+"_sd_native"]=sd
            row[label+"_sd_over_annual"]=sd/sb
            row[label+"_corr_annual"]=float(r["corr_derived_annual"])
        rows.append(row)
    return rows

def effect_comparison(signed):
    f=unique(signed,("trait","axis","level","spec"))
    if set(f)!={(t,a,l,s) for t in TRAITS for a in AXES for l in LEVELS for s in SPECS}:
        raise ValueError("incomplete four-spec coefficient table")
    def num(x):
        if x is None or x=="":return None
        v=float(x)
        return v if math.isfinite(v) else None
    rows=[]
    for trait in TRAITS:
        for axis in AXES:
            for level in LEVELS:
                row=dict(trait=trait,axis=axis,level=level)
                for spec,label in ((ORIGINAL,"original"),(DERIVED,"derived_annual"),(MONTH,"photo_month"),(WINDOW,"antecedent_window")):
                    q=f[trait,axis,level,spec]
                    for key in ("estimate","lo","hi","p","holm_p"):
                        row[label+"_"+key]=num(q[key])
                a=row["derived_annual_estimate"];b=row["photo_month_estimate"];c=row["antecedent_window_estimate"]
                row["photo_month_minus_derived_annual"]=b-a if a is not None and b is not None else None
                row["window_minus_photo_month"]=c-b if b is not None and c is not None else None
                row["comparison_note"]="paired design, descriptive coefficient differences only; original annual z-scale differs"
                rows.append(row)
    return rows

def write(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--pooled",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    for name,rows in (("source_consistency",source_comparison(read(a.pooled/"scales.csv"))),
                      ("effect_comparison",effect_comparison(read(a.pooled/"signed.csv")))):
        write(a.out/(name+".csv"),rows)
        print(name.upper()+"_BEGIN\n"+(a.out/(name+".csv")).read_text()+name.upper()+"_END")
    print("PASS aggregate annual source and observation-month comparison; no refit")
if __name__=="__main__":main()
