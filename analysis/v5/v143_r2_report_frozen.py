"""Read-only R2 reporting from the two frozen coefficient tables, no source or fit."""
import csv
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent/"results"
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
Z=1.959963984540054
TOL=1e-9

def read(path):
    with path.open(newline="",encoding="utf-8") as handle:
        return list(csv.DictReader(handle))

def key(row):
    return int(row["degrees"]),row["trait"],row["axis"]

def require(condition, message):
    if not condition:
        raise ValueError(message)

def indexed(rows):
    out={key(r):r for r in rows}
    expected={(d,t,a) for d in (1,5) for t in TRAITS for a in AXES}
    require(len(rows)==len(out)==30 and set(out)==expected,"R2 key inventory drift")
    return out

def main():
    original=indexed([r for r in read(ROOT/"native_seasonality/v5_signed_pairs_seasonal.csv")
                      if r["sample"]=="all_cells" and r["scale"]=="within_pair"])
    model=indexed(read(ROOT/"v143_regional_covariance_sensitivity/r2_regional_intervals_log_precision.csv"))
    diffs={"point":0.0,"bootstrap":0.0,"variance":0.0,"interval":0.0}
    positive=[]
    for k,r in model.items():
        o=original[k]
        b,se,lo,hi=(float(r[c]) for c in ("beta","conditional_model_se","conditional_model_lo","conditional_model_hi"))
        parts=[float(r[c]) for c in ("residual_spatial_variance","taxon_slope_variance","section_slope_variance")]
        require(r["converged"]=="True" and se>0 and all(v>=0 and math.isfinite(v) for v in parts),
                f"Invalid covariance at {k}")
        checks={"point":abs(b-float(o["beta"])),
                "bootstrap":max(abs(float(r["original_bootstrap_lo"])-float(o["lo"])),
                                abs(float(r["original_bootstrap_hi"])-float(o["hi"]))),
                "variance":abs(se*se-sum(parts)),
                "interval":max(abs(lo-(b-Z*se)),abs(hi-(b+Z*se)))}
        for label,value in checks.items():
            require(math.isfinite(value) and value<=TOL,f"Frozen {label} drift at {k}: {value}")
            diffs[label]=max(diffs[label],value)
        if lo>0 or hi<0:
            positive.append(k)
    require(set(positive)=={(1,"angle","annual_rain"),(5,"angle","annual_rain"),
                            (1,"chroma","precipitation_seasonality"),(5,"chroma","precipitation_seasonality"),
                            (1,"angle","radiation")},"Pointwise support inventory drift")
    print("FROZEN_R2_REPORT_VERIFIED 30 rows; point/interval/variance errors:",diffs)
    print("One regional analysis: 1° finer-support primary display; 5° coarse-support sensitivity.")
    print("Trait | Climate | 1° beta and Matérn 95% | 5° beta and Matérn 95% | 1° original 95% | 5° original 95%")
    def model_cell(r):
        return (f'{float(r["beta"]):+.6f} '
                f'[{float(r["conditional_model_lo"]):+.6f}, {float(r["conditional_model_hi"]):+.6f}]')
    def bootstrap_cell(r):
        return f'[{float(r["original_bootstrap_lo"]):+.6f}, {float(r["original_bootstrap_hi"]):+.6f}]'
    pairs=0
    for t in TRAITS:
        for a in AXES:
            fine,coarse=model[1,t,a],model[5,t,a]
            print(f"{t} | {a} | {model_cell(fine)} | {model_cell(coarse)} | {bootstrap_cell(fine)} | {bootstrap_cell(coarse)}")
            pairs+=1
    require(pairs==15,"Paired display row inventory drift")
    print("Different eligible taxon cohorts; not independent replicates or a pure scale-effect contrast.")
    print("Historical Holm30: 0/30 supported; rain-angle geographic-block intervals include zero.")
    print("Pointwise 5/30, including the 1-degree radiation-angle exception; exploratory only.")
    print("No new inference, data restore, bootstrap or covariance fit.")

if __name__=="__main__":
    main()
