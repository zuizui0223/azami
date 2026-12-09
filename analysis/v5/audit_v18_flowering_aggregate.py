"""Independent standard-library audit of V18 flowering aggregate outputs.

Usage: python analysis/v5/audit_v18_flowering_aggregate.py PATH_TO_EXTRACTED_ARTIFACT
Does not need raw records, re-fit models, or change any inference families.
"""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path

TRAITS=("angle","chroma","outline")
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
LEVELS=("among_taxa","within_taxon","among_minus_within")
UNCERTAINTY=("block_score","delete_modeled_block")
SPECS=("chelsa_annual_matched","chelsa_derived_annual","chelsa_derived_observation_month",
       "chelsa_derived_antecedent_window","chelsa_derived_all_antecedent_window")
EXPECTED_N=dict(zip(TRAITS,(170064,186436,176047)))
REFERENCE=SPECS[1]
KEYS=list(itertools.product(TRAITS,AXES,LEVELS))

def table(root,name,keys,expected):
    with (root/(name+".csv")).open(newline="") as f:
        rows=list(csv.DictReader(f))
    out={tuple(r[k] for k in keys):r for r in rows}
    assert len(out)==len(rows) and set(out)==set(expected),(name,len(rows),len(out))
    return out

def equal(a,b):
    return math.isclose(float(a),float(b),rel_tol=2e-8,abs_tol=2e-10)

def holm_check(rows):
    p=sorted((float(r["p"]),float(r["holm_p"])) for r in rows)
    assert len(p)==45
    prior=0.
    for i,(x,q) in enumerate(p):
        assert 0<=x<=1 and 0<=q<=1
        prior=max(prior,min(1.,(45-i)*x))
        assert equal(prior,q),(x,q,prior)

def interval_check(r,k):
    x,lo,hi=map(float,(r[k],r["lo"],r["hi"]))
    assert all(map(math.isfinite,(x,lo,hi))) and lo<=x<=hi
    assert equal(x-lo,hi-x),(k,x,lo,hi)
    assert int(r["records"])==EXPECTED_N[r["trait"]]
    assert int(r["clusters"])==152

def audit(root):
    receipt=json.loads((root/"receipt.json").read_text())
    for k in ("verified_V18_45","fixed_covariance_ratios_and_graph","monthly_hashes_match_47962914515",
              "common242","no_raw_exports","fixed_annual_scales_for_derived_specs","paired_conditional_delete_block"):
        assert receipt[k] is True,k
    # Random-slope covariance is conditional on the new design: the graph and
    # archived variance ratios are fixed, not the full marginal covariance matrix.
    rows=table(root,"signed",("spec","uncertainty","trait","axis","level"),
               [(s,u,*k) for s in SPECS for u in UNCERTAINTY for k in KEYS])
    differences=table(root,"paired_differences",("spec","trait","axis","level"),
                      [(s,*k) for s in SPECS[2:] for k in KEYS])
    scales=table(root,"scales",("spec","axis"),itertools.product(SPECS,AXES))
    diagnostics=table(root,"diagnostics",("trait","spec"),itertools.product(TRAITS,SPECS))
    for r in rows.values():interval_check(r,"beta")
    for r in differences.values():interval_check(r,"beta_difference")
    for (t,s),r in diagnostics.items():
        assert int(r["records"])==EXPECTED_N[t] and int(r["clusters"])==152 and int(r["taxa"])==242
        assert all(math.isfinite(float(r[k])) for k in ("condition","objective","nugget","fixed_gp_range_km"))
        assert float(r["nugget"])>0 and float(r["fixed_gp_range_km"])>0
        assert equal(r["fixed_gp_range_km"],diagnostics[(t,SPECS[0])]["fixed_gp_range_km"])
    for (s,a),r in scales.items():
        assert float(r["reference_sd"])>0 and float(r["weighted_sd_z"])>0
        assert abs(float(r["corr_derived_annual"]))<=1+1e-9
        if s!=SPECS[0]:
            for k in ("reference_mean","reference_sd"):
                assert equal(r[k],scales[(REFERENCE,a)][k])
    for s in SPECS:
        for u in UNCERTAINTY:
            holm_check([rows[(s,u,*k)] for k in KEYS])
        for k in KEYS:
            assert equal(rows[(s,UNCERTAINTY[0],*k)]["beta"],rows[(s,UNCERTAINTY[1],*k)]["beta"])
    for s in SPECS[2:]:
        holm_check([differences[(s,*k)] for k in KEYS])
        for k in KEYS:
            a,b=(float(rows[(x,UNCERTAINTY[0],*k)]["beta"]) for x in (s,REFERENCE))
            r=differences[(s,*k)]
            assert r["reference"]==REFERENCE and equal(r["beta_difference"],a-b)
    assert [sum(float(rows[(SPECS[0],u,*k)]["holm_p"])<.05 for k in KEYS) for u in UNCERTAINTY]==[8,5]
    print("PASS 450 coefficients, 135 paired differences, 25 scales, 15 diagnostics, 13 Holm45 families")
    print("spec,block_score_support,delete_block_support,both_support,paired_difference_support")
    for s in SPECS:
        supported=[{k for k in KEYS if float(rows[(s,u,*k)]["holm_p"])<.05} for u in UNCERTAINTY]
        delta="NA" if s not in SPECS[2:] else sum(float(differences[(s,*k)]["holm_p"])<.05 for k in KEYS)
        print(s,len(supported[0]),len(supported[1]),len(supported[0]&supported[1]),delta,sep=",")
    # Retain all planned contrasts; pooled-SD effects are descriptive, not
    # separately standardized within- or between-taxon slopes or difference tests.
    fields=("trait","axis","level","spec","annual_reference_beta","beta_per_pooled_spec_sd",
            "block_score_holm","delete_block_holm","paired_delta","paired_delta_lo","paired_delta_hi","paired_delta_holm")
    print("ALL_COMPARISONS_BEGIN")
    print(",".join(fields))
    for t,a,l in KEYS:
        for s in SPECS:
            x=rows[(s,UNCERTAINTY[0],t,a,l)]
            y=rows[(s,UNCERTAINTY[1],t,a,l)]
            d=differences.get((s,t,a,l),{})
            beta=float(x["beta"])
            print(t,a,l,s,beta,beta*float(scales[(s,a)]["weighted_sd_z"]),x["holm_p"],y["holm_p"],
                  d.get("beta_difference","NA"),d.get("lo","NA"),d.get("hi","NA"),d.get("holm_p","NA"),sep=",")
    print("ALL_COMPARISONS_END")

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    audit(ap.parse_args().root)
