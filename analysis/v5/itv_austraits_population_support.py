"""Audit repeated local population ITV, for an independent occurrence target.

Distinct estimand from failed nested geographic holdout. No climate or trait
effect estimates; thresholds fixed in docs/ITV_AUSTRAITS_GEOGRAPHIC_SUPPORT_20261210.md.
"""
import argparse,json
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from analysis.v5 import itv_austraits_support as A

P=["dataset_id","taxon_name","population_id","location_id"]
IND=A.I+["location_id"]
COORD=["lat_cell","lon_cell"]
MIN_POP=2
MIN_INDIV=4
MIN_TAXA=25

def frame(q):
    b=q.loc[q.entity_type.eq("individual")&q.basis_of_record.eq("field")&
          q.basis_of_value.eq("measurement")&q.life_stage.eq("adult")&
          q.value_type.isin(["raw","mean"])].copy()
    for c in IND:b=b.loc[A.valid_id(b[c])]
    b=A.coordinates(b)
    b["lat_cell"]=b.lat.round(2)
    b["lon_cell"]=b.lon.round(2)
    # Drop population keys with ambiguous coordinates or individual IDs linked
    # to multiple locations. Do not silently invent population coordinates.
    p=b[P+COORD].drop_duplicates()
    amb=p.groupby(P).size();amb=amb[amb>1].index
    b=b.loc[~pd.MultiIndex.from_frame(b[P]).isin(amb)].copy()
    loc=b[A.I+["location_id"]].drop_duplicates()
    ambi=loc.groupby(A.I).size();ambi=ambi[ambi>1].index
    b=b.loc[~pd.MultiIndex.from_frame(b[A.I]).isin(ambi)].copy()
    return b,len(amb),len(ambi)

def pop_set(g):
    ids=g[IND+COORD].drop_duplicates()
    n=ids.groupby(P+COORD).size()
    return n[n>=MIN_INDIV].index,len(ids)

def counts(idx):
    d=idx.to_frame(index=False)
    if d.empty:return dict(populations=0,taxa_any=0,taxa_two=0,taxa_three=0)
    by="taxon_name"
    n=d.groupby(by).size()
    locations=d[["taxon_name","dataset_id","location_id"]].drop_duplicates().groupby(by).size()
    geo=d[[by]+COORD].drop_duplicates().groupby(by).size()
    valid=pd.concat([n,locations,geo],axis=1).min(axis=1)
    return dict(populations=len(d),taxa_any=len(n),taxa_two=int((valid>=2).sum()),
                taxa_three=int((valid>=3).sum()))

def analyze(q):
    b,amb,ambi=frame(q)
    rows=[];pairs=[]
    for mode in ("raw_or_mean","raw_only"):
        x=b if mode=="raw_or_mean" else b.loc[b.value_type.eq("raw")]
        sets={}
        for tr,domain in A.TRAITS.items():
            g=x.loc[x.trait_name.eq(tr)]
            uc=g.unit.dropna().astype(str).unique()
            ok=len(uc)==1 and g.unit.notna().all()
            if not ok:g=g.iloc[:0]
            ix,n=pop_set(g);sets[tr]=ix
            rows.append(dict(mode=mode,trait=tr,domain=domain,records=len(g),
                distinct_individual_population_records=n,unit_gate=bool(ok),**counts(ix)))
        for a,c in combinations(A.TRAITS,2):
            ix=sets[a].intersection(sets[c])
            v=counts(ix)
            pairs.append(dict(mode=mode,trait_a=a,trait_b=c,
                domain_a=A.TRAITS[a],domain_b=A.TRAITS[c],
                cross_domain=A.TRAITS[a]!=A.TRAITS[c],**v,
                support_gate=bool(v["taxa_two"]>=MIN_TAXA)))
    return rows,pairs,dict(eligible_records=len(b),ambiguous_population_coords=amb,
                           ambiguous_individual_locations=ambi)

def selftest():
    f=[]
    for p in range(3):
        for i in range(4):
            for tr in ("leaf_mass_per_area","plant_height"):
                f.append(dict(dataset_id="s",taxon_name="synthetic",trait_name=tr,value="1",unit="u",
                 entity_type="individual",value_type="raw",basis_of_value="measurement",basis_of_record="field",
                 life_stage="adult",population_id=str(p),individual_id=str(i),location_id=str(p),
                 observation_id=f"{p}-{i}",**{"latitude (deg)":str(-35+p),"longitude (deg)":"140"}))
    q=pd.DataFrame(f)
    rows,pairs,rec=analyze(q)
    p=[r for r in pairs if r["trait_a"]=="leaf_mass_per_area" and r["trait_b"]=="plant_height"]
    assert len(p)==2 and all(r["populations"]==3 and r["taxa_two"]==1 and r["taxa_three"]==1 for r in p)
    _,p2,_=analyze(pd.concat([q,q],ignore_index=True))
    assert p2==pairs
    q["latitude (deg)"]="-35"
    _,p3,_=analyze(q)
    p=[r for r in p3 if r["trait_a"]=="leaf_mass_per_area" and r["trait_b"]=="plant_height"]
    assert all(r["taxa_two"]==0 for r in p)
    print("PASS distinct-population/site/coordinate support and repeat-row noninflation",flush=True)

def execute(out):
    out.mkdir(parents=True,exist_ok=False)
    p=out.parent/"austraits_population_source.parquet"
    n=A.download(p)
    pf=pq.ParquetFile(p)
    assert pf.metadata.num_rows==2450777 and set(A.C)<=set(pf.schema_arrow.names)
    q=pq.read_table(p,columns=A.C,filters=[("trait_name","in",list(A.TRAITS))]).to_pandas()
    assert len(q)==602398
    rows,pairs,base=analyze(q)
    for name,data in (("single_population_support",rows),("paired_population_support",pairs)):
        pd.DataFrame(data).to_csv(out/(name+".csv"),index=False)
    rec=dict(status="COMPLETE_POPULATION_SUPPORT_ONLY",release="8.0.0",md5=A.MD5,bytes=n,
             source_selected_rows=len(q),**base,single_rows=len(rows),pair_rows=len(pairs),
             minimum_individuals=MIN_INDIV,minimum_populations=MIN_POP,minimum_common_taxa=MIN_TAXA,
             independent_occurrence_target_acquired=False)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("AUSTRAITS_POP_RECEIPT",json.dumps(rec),flush=True)
    for r in rows:print("AUSTRAITS_POP_SINGLE",json.dumps(r),flush=True)
    for r in pairs:print("AUSTRAITS_POP_PAIR",json.dumps(r),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:selftest()
    else:execute(a.out)
