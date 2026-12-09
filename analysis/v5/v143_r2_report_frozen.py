"""Read-only R2 reporting from the two frozen coefficient tables, no source or fit."""
import argparse
import csv
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent/"results"
HANDOFF=Path(__file__).resolve().parents[2]/"manuscripts/v5_two_part_20261126/V143_R2_COMPACT_METHODS_RESULTS.md"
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
    return model,diffs


INTRO = "# Result 2 — one regional workflow, two fixed spatial supports\n\nAuthor-side manuscript handoff. This document supersedes the earlier R2 reporting layout, not the frozen numerical results or the statistical testing family. The proposed 1° primary display and 5° coarse-support sensitivity are a retrospective reporting choice based on geographic detail and coverage, not a pre-registered optimum. R1, R3 and R4 are outside this update.\n\n## Methods\n\nFor the native-range analysis, we retained 157,822 observations representing 242 accepted taxon keys with all three photographic traits and five climatic variables. We summarized both climate and phenotype by the median within each taxon × geographic cell. We used 1° cells as the finer regional support (63 taxa, 7,117 occupied taxon-cells, 153,843 observations), with the same workflow applied to 5° cells as a coarser-support sensitivity (31 taxa, 814 taxon-cells, 132,998 observations). Eligibility required at least 40 observations and eight occupied cells per taxon at each grain. Angular cells vary in area with latitude, and eligible taxa differ between grains. The two grains follow a precedent in continental plant functional-trait biogeography (Swenson et al., 2012, doi:10.1111/j.1466-8238.2011.00727.x). A retrospective descriptive audit of 0.5°, 1°, 2° and 5° supports, without fitting trait–climate models, documented the trade-off: relative to 0.5°, 1° retained 90% of eligible taxa and 99.2% of observations while reducing singleton cells from 32.8% to 22.7%. At 5°, the median observations per cell increased from 5 to 20.5, but fewer taxa remained and sampled within-cell climate heterogeneity increased, including on the same 31-taxon cohort. We therefore retain the historical 1°/5° design to contrast finer and coarser regional support, not to identify an optimal grain.\n\nWe estimated standardized partial associations of annual precipitation, annual mean temperature, radiation, temperature seasonality and precipitation seasonality with image-referenced capitulum angle, photographic chroma and outline aspect ratio. To preserve the original matched-comparison design, we retained its grain-specific taxon-equal standardization, 24 draws of eight cells per taxon, climate-only cross-sector analogue eligibility and equal taxon-pair/draw weights. Centering all Cartesian cell differences within eligible taxon pairs removes between-taxon mean differences; an algebraically equivalent weighted within-taxon covariance calculation avoids constructing these differences explicitly. We propagated taxon- and known-section-level random intercept/slope covariance and within-taxon Matérn (3/2) spatial residual covariance (Vecchia approximation, 15 predecessors) through the fixed linear estimator. The covariance was estimated separately for each trait and grain; the resulting normal 95% intervals are conditional and pointwise. Original bootstrap intervals and the historical 30-comparison Holm assessment are retained.\n\n## Results\n\nThe two water-related associations were positive at both supports: annual precipitation with image-referenced capitulum angle (1°: β = 0.117, pointwise 95% interval [0.005, 0.229]; 5°: 0.183 [0.001, 0.365]) and precipitation seasonality with chroma (1°: 0.206 [0.090, 0.322]; 5°: 0.226 [0.063, 0.389]). Radiation–chroma intervals included zero at both grains. Radiation–angle was negative with a pointwise interval excluding zero at 1° only. Five of 30 conditional pointwise intervals excluded zero, but none of the historical 30 tests survived Holm correction. In the existing geographic-block sensitivity, rain–angle intervals included zero at both grains, whereas precipitation seasonality–chroma remained positive at the pointwise level. Thus these patterns are exploratory regional associations, not independently replicated effects or multiplicity-adjusted confirmation. Other support and observation-level analyses weakened the associations; the two grains should not be interpreted as a pure scale contrast or a universal climate response. The image-referenced angle is not independently validated as gravity-referenced posture, photographic chroma is not pigment concentration, and annual precipitation and its seasonality do not measure exposure during flowering.\n\n## Complete R2 coefficient table\n\nValues are standardized estimates with conditional Matérn pointwise 95% intervals and the historical bootstrap intervals, rounded to six decimal places. The full-precision source tables remain unchanged.\n\n| Trait | Climate axis | 1° estimate [Matérn 95%] | 5° estimate [Matérn 95%] | 1° historical bootstrap 95% | 5° historical bootstrap 95% |\n|---|---|---:|---:|---:|---:|\n"
FOOTER = "\nNo new fitting, resampling or testing was used to generate this table. All 15 trait–climate combinations, both historical grains and both uncertainty summaries are retained. The two grains share observations and are not independent replicates. The full refit did not pass the prespecified numerical-equivalence tolerance; conditional replay using the original fitted covariance did pass. Original coefficients and uncertainty tables are controlling. See the [R2 workflow lock](../../analysis/v5/V143_R2_FINAL_WORKFLOW_LOCK_20261209_JA.md) for implementation and limitations.\n"


def render(model):
    def model_cell(r):
        return (f'{float(r["beta"]):+.6f} '
                f'[{float(r["conditional_model_lo"]):+.6f}, {float(r["conditional_model_hi"]):+.6f}]')
    def bootstrap_cell(r):
        return f'[{float(r["original_bootstrap_lo"]):+.6f}, {float(r["original_bootstrap_hi"]):+.6f}]'
    lines=[]
    for t in TRAITS:
        for a in AXES:
            fine,coarse=model[1,t,a],model[5,t,a]
            lines.append(f"| {t} | {a} | {model_cell(fine)} | {model_cell(coarse)} | {bootstrap_cell(fine)} | {bootstrap_cell(coarse)} |")
    require(len(lines)==15,"Paired display row inventory drift")
    return INTRO+"\n".join(lines)+"\n"+FOOTER


def cli():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--write",action="store_true",help="Regenerate manuscript handoff from immutable aggregate tables.")
    group.add_argument("--check",action="store_true",help="Verify committed manuscript handoff, without writing.")
    a=p.parse_args()
    model,diffs=main()
    doc=render(model)
    if a.write:
        HANDOFF.write_text(doc,encoding="utf-8",newline="\n")
    elif a.check:
        require(HANDOFF.read_text(encoding="utf-8")==doc,"Manuscript handoff drift")
    else:
        print(doc,end="")
    if a.write or a.check:
        print("FROZEN_R2_REPORT_VERIFIED 30 coefficients, 15 paired rows; maximum errors:",diffs)
        print("No new inference, data restore, bootstrap or covariance fit.")


if __name__=="__main__":
    cli()
