"""AusTraits 8.0.0: source-fixed, effect-free common support audit.

No climate regression; no occurrence inference from trait sampling. The release
and definition sources: https://zenodo.org/records/24543275 ,
https://traitecoevo.github.io/traits.build-book/content/database_structure.html .
Cite Falster, Gallagher et al. 2021 DOI 10.1038/s41597-021-01006-6 and
the contributing datasets if used. All exported tables are aggregate.
"""
import argparse, hashlib, json
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests

URL="https://zenodo.org/records/24543275/files/austraits-8.0.0-flattened.parquet?download=1"
MD5="77de5e8d10b87daedcea85211ee303c3"
TRAITS={
 "leaf_mass_per_area":"leaf_economics",
 "leaf_dry_matter_content":"leaf_economics",
 "leaf_N_per_dry_mass":"leaf_economics",
 "leaf_area":"leaf_size",
 "wood_density":"stem_economics",
 "plant_height":"plant_size",
 "plant_height_reproductive":"reproductive_size",
 "seed_dry_mass":"seed",
 "flower_petal_length":"floral_size",
 "inflorescence_diameter":"floral_size",
 "inflorescence_length":"floral_size",
 "fruit_dry_mass":"fruit"
}
MIN_INDIV=4
MIN_TAXA=25
C=["dataset_id","taxon_name","trait_name","value","unit","entity_type","value_type","basis_of_value","basis_of_record","life_stage","population_id","individual_id","location_id","observation_id","latitude (deg)","longitude (deg)"]
I=["dataset_id","taxon_name","population_id","individual_id"]
# 1 degree cell, 5 degree parent, same historical origin as Azami.
def coordinates(q):
    q=q.copy()
    q["lat"]=pd.to_numeric(q["latitude (deg)"],errors="coerce")
    q["lon"]=pd.to_numeric(q["longitude (deg)"],errors="coerce")
    q["number"]=pd.to_numeric(q.value,errors="coerce")
    return q.loc[q.lat.between(-90,90)&q.lon.between(-180,180)&np.isfinite(q.number)&(q.number>0)].copy()

def valid_id(x):
    return x.notna()&~x.astype(str).str.strip().str.casefold().isin(["",".na","na","nan","none","unknown","<na>"])

def support_summary(idx,study):
    cols=["taxon_name"]+(["dataset_id"] if study else [])
    if len(idx)==0:return dict(cells=0,taxa_four=0,taxa_eight=0,taxa_nested_potential=0)
    f=idx.to_frame(index=False)
    n=f.groupby(cols).size()
    f["by"]=f.cy//5;f["bx"]=f.cx//5
    m=f.groupby(cols+["by","bx"]).size()
    b=m[m>=2].groupby(level=list(range(len(cols)))).size()
    def nt(s):
        return int(s.index.get_level_values("taxon_name").nunique())
    return dict(cells=len(f),taxa_four=nt(n[n>=4]),taxa_eight=nt(n[n>=8]),
                taxa_nested_potential=nt(b[b>=4]))

def audited_set(q,study):
    # Within a dataset the individual ID is unique only within taxon/population.
    # First collapse row duplicates on the complete identity within a cell.
    ids=q[I+["cy","cx"]].drop_duplicates()
    group=["taxon_name"]+(["dataset_id"] if study else [])+["cy","cx"]
    n=ids.groupby(group).size()
    return n[n>=MIN_INDIV].index, len(ids)

def analyze(q):
    rows=[];pairs=[];units=[]
    # Primary field adult, no experimental, expert or aggregate population rows.
    # Raw or within-individual mean; keep raw-only as fixed measurement sensitivity.
    base=q.loc[q.entity_type.eq("individual")&q.basis_of_record.eq("field")&
         q.basis_of_value.eq("measurement")&q.life_stage.eq("adult")&
         q.value_type.isin(["raw","mean"])].copy()
    for c in I+["location_id"]:base=base.loc[valid_id(base[c])]
    base=coordinates(base)
    base["cy"]=np.floor(base.lat+90).astype(int)
    base["cx"]=np.floor(base.lon+180).astype(int)
    # If one individual occurs in more than one cell within its identity, exclude it
    # rather than count an ambiguous coordinate identity as independent individuals.
    cells=base[I+["cy","cx"]].drop_duplicates()
    bad=cells.groupby(I).size();bad=bad[bad>1].index
    if len(bad):
        base=base.loc[~pd.MultiIndex.from_frame(base[I]).isin(bad)]
    for mode in ("individual_raw_or_mean","individual_raw_only"):
        x=base if mode=="individual_raw_or_mean" else base.loc[base.value_type.eq("raw")]
        sets={}
        for tr,domain in TRAITS.items():
            g=x.loc[x.trait_name.eq(tr)]
            uc=g.unit.dropna().astype(str).value_counts()
            units.append(dict(mode=mode,trait=tr,units={k:int(v) for k,v in uc.items()},missing_units=int(g.unit.isna().sum())))
            # No numerical pooling across incompatible units; for support audit
            # reject traits with multiple units or missing units entirely.
            ok=len(uc)==1 and g.unit.notna().all()
            if not ok:g=g.iloc[:0]
            for study in (False,True):
                ix,ni=audited_set(g,study)
                sets[tr,study]=ix
                rows.append(dict(mode=mode,study="within_dataset" if study else "pooled_datasets",
                                 trait=tr,domain=domain,raw_records=len(g),individual_cell_records=ni,
                                 unit_gate=bool(ok),datasets=int(g.dataset_id.nunique()),**support_summary(ix,study)))
        for a,b in combinations(TRAITS,2):
            for study in (False,True):
                ix=sets[a,study].intersection(sets[b,study])
                r=support_summary(ix,study)
                pairs.append(dict(mode=mode,study="within_dataset" if study else "pooled_datasets",
                                  trait_a=a,trait_b=b,domain_a=TRAITS[a],domain_b=TRAITS[b],
                                  cross_domain=TRAITS[a]!=TRAITS[b],**r,
                                  gate_potential=bool(r["taxa_nested_potential"]>=MIN_TAXA)))
    return rows,pairs,units,dict(eligible_records=len(base),ambiguous_individual_ids_removed=len(bad))

def download(path):
    h=hashlib.md5();n=0
    with requests.get(URL,stream=True,timeout=(20,120),headers={"User-Agent":"AzamiResearch-PublicDataAudit/1.0"}) as r:
        r.raise_for_status()
        with path.open("wb") as f:
            for chunk in r.iter_content(1024*1024):
                n+=len(chunk)
                if n>100_000_000:raise ValueError("PUBLIC_SOURCE_SIZE_LIMIT")
                h.update(chunk);f.write(chunk)
    if h.hexdigest()!=MD5:raise ValueError("PUBLIC_RELEASE_MD5_MISMATCH")
    return n

def execute(out):
    out.mkdir(parents=True,exist_ok=False)
    p=out.parent/"austraits_source.parquet"
    n=download(p)
    pf=pq.ParquetFile(p)
    schema=pf.schema_arrow.names
    inv=dict(release="8.0.0",record=24543275,source_url=URL,md5=MD5,bytes=n,
             parquet_rows=pf.metadata.num_rows,columns=schema,
             missing_required=sorted(set(C)-set(schema)))
    (out/"inventory.json").write_text(json.dumps(inv,indent=2)+"\n")
    print("AUSTRAITS_INVENTORY",json.dumps(inv),flush=True)
    if inv["missing_required"]:raise ValueError("SCHEMA_GATE")
    q=pq.read_table(p,columns=C,filters=[("trait_name","in",list(TRAITS))]).to_pandas()
    rows,pairs,units,base=analyze(q)
    for name,data in (("single_support",rows),("pair_support",pairs)):
        pd.DataFrame(data).to_csv(out/(name+".csv"),index=False)
    (out/"units.json").write_text(json.dumps(units,indent=2)+"\n")
    receipt=dict(status="COMPLETE_SUPPORT_ONLY",source=inv,source_selected_rows=len(q),
                 present_traits=sorted(q.trait_name.unique()),**base,
                 single_rows=len(rows),pair_rows=len(pairs),min_taxa=MIN_TAXA,
                 note="Nested potential requires >=4 coarse blocks each >=2 eligible fine cells; not actual random split or climate support.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("AUSTRAITS_RECEIPT",json.dumps(receipt),flush=True)
    for row in rows:print("AUSTRAITS_SINGLE",json.dumps(row),flush=True)
    for row in pairs:print("AUSTRAITS_PAIR",json.dumps(row),flush=True)

def selftest():
    f=[]
    for b in range(4):
        for c in range(2):
            for i in range(4):
                for tr in ("leaf_mass_per_area","plant_height"):
                    f.append(dict(dataset_id="s",taxon_name="synthetic",trait_name=tr,value="1",unit="u",
                     entity_type="individual",value_type="raw",basis_of_value="measurement",basis_of_record="field",
                     life_stage="adult",population_id=f"{b}-{c}",individual_id=str(i),location_id=f"{b}-{c}",
                     observation_id=f"{b}-{c}-{i}",**{"latitude (deg)":str(-45+5*b+c+.25),"longitude (deg)":"130"}))
    q=pd.DataFrame(f)
    rows,pairs,units,base=analyze(q)
    p=[r for r in pairs if r["trait_a"]=="leaf_mass_per_area" and r["trait_b"]=="plant_height"]
    assert len(p)==4 and all(r["cells"]==8 and r["taxa_nested_potential"]==1 for r in p)
    assert all(not r["gate_potential"] for r in p)
    q=pd.concat([q,q],ignore_index=True)
    _,p2,_,_=analyze(q)
    assert p2==pairs
    print("PASS fixed nested support and repeated-row noninflation",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:selftest()
    else:execute(a.out)
