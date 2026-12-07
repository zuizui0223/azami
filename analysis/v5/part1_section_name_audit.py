"""Audit remaining section names against previously published species roster.

Export only public binomial names to focus literature searches; no accepted
identifiers, per-name sample counts, trait values or locations. Names not in the
public roster remain unexported. Do not choose section labels using outcomes.
"""
import argparse,json
from pathlib import Path
import pandas as pd
import numpy as np
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate
from analysis.v5.part1_community_context import EXTRA,EXPECTED
from analysis.v5.part1_section_sensitivity import binomial
from analysis.v5.part1_section_integration import resolve,MAP

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    names=raw.groupby("accepted_key").taxon_name.agg(lambda v:set(v.dropna().astype(str)))
    public=set(pd.read_csv("analysis_outputs/v2_full27_environment_atlas_2026-08-27/secondary/pca/geb_v2_taxon_morphospace_scores.csv").taxon_name.map(binomial).dropna())
    t=pd.read_csv(MAP)
    mp=dict(zip(t.species,t.scheme+":"+t.section))
    priority=set();rows=[]
    for deg in (1,5):
        c,_=geo_aggregate(d,deg,EXTRA)
        keys=sorted(c.accepted_key.unique())
        assert (len(keys),len(c))==EXPECTED[deg]
        lab=resolve(raw,keys,mp)
        shown=0;hidden=0;multi=0;exact=0
        for k,section in zip(keys,lab):
            if section!="unmapped":continue
            s=binomial(k)
            bs={binomial(v) for v in names.get(k,set())}
            bs.discard(None)
            if s is not None:bs.add(s)
            if len(bs)>1:multi+=1
            if s is not None:exact+=1
            keep=bs&public
            priority.update(keep)
            shown+=int(bool(keep));hidden+=int(not keep)
        rows.append(dict(degrees=deg,taxa=len(keys),mapped=int((lab!="unmapped").sum()),
            unmapped=int((lab=="unmapped").sum()),unmapped_with_public_names=shown,
            unmapped_without_public_names=hidden,multiple_source_binomials=multi,
            unmapped_scientific_key=exact))
    a.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(a.out/"coverage.csv",index=False)
    pd.DataFrame({"public_name":sorted(priority)}).to_csv(a.out/"public_literature_search_names.csv",index=False)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)
    print("PUBLIC_LITERATURE_NAMES_BEGIN\n"+"\n".join(sorted(priority))+"\nPUBLIC_LITERATURE_NAMES_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(source=prov,public_roster_source="analysis_outputs/v2_full27_environment_atlas_2026-08-27/secondary/pca/geb_v2_taxon_morphospace_scores.csv",n_public_query_names=len(priority),no_private_name_or_identifier_export=True,no_phenotype_or_location_export=True),indent=2)+"\n")
if __name__=="__main__":main()
