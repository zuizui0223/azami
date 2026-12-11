"""Fixed public TTT common-support audit; no climate-trait effects."""
import argparse, io, json
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from analysis.v5.itv_external_source_audit import get, sha

COMMIT="3c45bd4494b65a0407b2b165ea9fa6bf154155d8"
SHA="30d3a39303ffe92004c4ca4da7ee143dd7c37a667e3dc85ec9413fcc530552c5"
URL="https://raw.githubusercontent.com/TundraTraitTeam/TraitHub/"+COMMIT+"/data_final/TTT_cleaned_dataset_v1.csv"
TRAITS={
 "SLA":("Leaf area per leaf dry mass (specific leaf area, SLA)","mm2/mg"),
 "LDMC":("Leaf dry mass per leaf fresh mass (Leaf dry matter content, LDMC)","g/g"),
 "leaf_area":("Leaf area","mm2"),
 "leaf_N":("Leaf nitrogen (N) content per leaf dry mass","mg/g"),
 "height_veg":("Plant height, vegetative","m"),
 "height_rep":("Plant height, reproductive","m"),
 "seed_mass":("Seed dry mass","mg"),
 "SSD":("Stem dry mass per stem fresh volume (stem specific density, SSD)","mg/mm3")
}
def main(out):
    raw=get(URL); assert sha(raw)==SHA
    d=pd.read_csv(io.BytesIO(raw),low_memory=False)
    assert len(d)==91970
    for c in ("Latitude","Longitude","Value"):d[c]=pd.to_numeric(d[c],errors="coerce")
    keep=d.Latitude.between(-90,90)&d.Longitude.between(-180,180)&np.isfinite(d.Value)&(d.Value>0)&d.AccSpeciesName.notna()&d.IndividualID.notna()&d.DataContributor.notna()
    d=d.loc[keep].copy()
    # Name labels are not yet accepted species; no taxonomy harmonization.
    d["y"]=d.Latitude.round(1);d["x"]=d.Longitude.round(1)
    d["treatment_label"]=d.Treatment.fillna("[missing]").astype(str)
    print("TTT_TREATMENT_COUNTS",json.dumps({str(k):int(v) for k,v in d.treatment_label.value_counts().items()}),flush=True)
    # Do not assume missing treatment = control. Inventory both the broad single
    # measurements and source-explicit controls, before selecting any fit.
    records=[];pair_rows=[]
    for mode,subset in (("single_all_treatments",d.loc[d.ValueKindName.eq("Single")]),
                        ("single_explicit_control",d.loc[d.ValueKindName.eq("Single")&d.treatment_label.str.strip().str.casefold().eq("control")])):
        sets={}
        for name,(tr,unit) in TRAITS.items():
            q=subset.loc[subset.Trait.eq(tr)&subset.Units.eq(unit)].copy()
            # Individual IDs can be local to contributor. Count distinct
            # contributor-ID pairs, not repeat rows on the same individual.
            u=q[["AccSpeciesName","y","x","DataContributor","IndividualID"]].drop_duplicates()
            n=u.groupby(["AccSpeciesName","y","x"]).size()
            sets[name]=n[n>=4].index
            z=n[n>=4].groupby(level=0).size()
            records.append(dict(mode=mode,trait=name,records=len(q),individual_site_records=len(u),
                                qualifying_taxon_sites=len(sets[name]),taxa_four=int((z>=4).sum()),
                                taxa_eight=int((z>=8).sum())))
        for a,b in combinations(TRAITS,2):
            ix=sets[a].intersection(sets[b])
            n=ix.to_frame(index=False).groupby("AccSpeciesName").size()
            pair_rows.append(dict(mode=mode,trait_a=a,trait_b=b,common_taxon_sites=len(ix),
                                  taxa_four=int((n>=4).sum()),taxa_eight=int((n>=8).sum())))
    out.mkdir(parents=True,exist_ok=False)
    for fn,rows in (("single_support.csv",records),("matched_support.csv",pair_rows)):
        pd.DataFrame(rows).to_csv(out/fn,index=False)
    rec=dict(status="COMPLETE_SUPPORT_ONLY",source_commit=COMMIT,source_sha256=SHA,source_rows=91970,
             individual_rows=len(records),pair_rows=len(pair_rows),
             treatment_counts={str(k):int(v) for k,v in d.treatment_label.value_counts().items()})
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    for row in records:print("TTT_SINGLE",json.dumps(row),flush=True)
    for row in pair_rows:print("TTT_PAIR",json.dumps(row),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();main(a.out)
