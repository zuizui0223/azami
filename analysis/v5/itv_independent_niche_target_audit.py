"""Independent niche-target feasibility: public metadata only, no effect fits.

Use already-fixed AusTraits population gates. Name-only audit, not taxonomic
reconciliation or proof of independent individual occurrences.
"""
from __future__ import annotations
import argparse, hashlib, io, json, re
from itertools import combinations
from pathlib import Path
from urllib.parse import quote, urlparse
from zipfile import ZipFile

import pandas as pd
import pyarrow.parquet as pq
import requests
from analysis.v5 import itv_austraits_support as A
from analysis.v5 import itv_austraits_population_support as P

TREE_RECORD=13132613
TREE_NAME="TreeGOER_Taxonomy.txt"
TREE_MD5="0342656bfcc2166b5cec7c115797f31f"
NATIVE_RECORD=23901323
NATIVE_NAME="species_native.csv"
MAX=60_000_000
TRAIT_EXTRA=["taxon_rank","taxonomic_status","aligned_name","aligned_name_taxonomic_status","binomial","family","establishment_means"]
NAME_COLS=("species_name","scientific_name","scientificname","species","name","taxon_name","taxonname","accepted_name","acceptedname","binomial")
BINOMIAL=re.compile(r"^[A-Z][a-z-]+ [a-z][a-z-]+$")
S=requests.Session()
S.headers.update({"User-Agent":"AzamiResearch-PublicDataAudit/1.0"})


def norm(x):
    return x.astype("string").str.replace(r"\s+"," ",regex=True).str.strip()


def read_public(url,cap=MAX):
    with S.get(url,stream=True,timeout=(15,100)) as r:
        r.raise_for_status()
        a=bytearray()
        for b in r.iter_content(262144):
            a.extend(b)
            if len(a)>cap:
                raise ValueError("PUBLIC_SOURCE_SIZE_LIMIT")
    return bytes(a)


def md5(raw,expected):
    assert hashlib.md5(raw).hexdigest()==expected,"RELEASE_MD5_MISMATCH"


def normalize_header(s):
    return re.sub(r"[^a-z0-9]","",s.lower())


def choose_col(d,options):
    cols={normalize_header(c):[] for c in d.columns}
    for c in d.columns:cols[normalize_header(c)].append(c)
    hits=[]
    for k in options:
        hits.extend(cols.get(normalize_header(k),[]))
    hits=list(dict.fromkeys(hits))
    if not hits:return None
    first=hits[0]
    # If two documented name-like columns differ, don't automatically choose
    # between original versus accepted taxonomy.
    for c in hits[1:]:
        if not norm(d[first]).equals(norm(d[c])):
            return None
    return first


def load_target(kind,out):
    if kind=="treegoer":
        url=f"https://zenodo.org/records/{TREE_RECORD}/files/{TREE_NAME}?download=1"
        raw=read_public(url)
        md5(raw,TREE_MD5)
        d=pd.read_csv(io.BytesIO(raw),sep="\t",low_memory=False)
        receipt=dict(record=TREE_RECORD,filename=TREE_NAME,md5=TREE_MD5,bytes=len(raw),
                     sha256=hashlib.sha256(raw).hexdigest(),rows=len(d),columns=list(d.columns),
                     interpretation="global GBIF occurrence-derived tree taxonomy only")
    else:
        rec=json.loads(read_public(f"https://zenodo.org/api/records/{NATIVE_RECORD}"))
        files=rec.get("files",[])
        inventory=[dict(key=f["key"],size=f.get("size"),checksum=f.get("checksum")) for f in files]
        (out/"zenodo_file_inventory.json").write_text(json.dumps(inventory,indent=2)+"\n")
        print("NICHE_FILE_INVENTORY",json.dumps(inventory),flush=True)
        hit=[f for f in files if f["key"].rsplit("/",1)[-1]==NATIVE_NAME]
        if len(hit)==1:
            f=hit[0]
            raw=read_public(f["links"]["self"])
            ck=f["checksum"]
            assert ck.startswith("md5:")
            md5(raw,ck.split(":")[1])
            assert len(raw)==int(f["size"])
            d=pd.read_csv(io.BytesIO(raw),low_memory=False)
        else:
            z=[f for f in files if f["key"].lower().endswith(".zip") and 0<int(f["size"])<=MAX]
            if len(z)!=1:
                raise ValueError("NATIVE_SPECIES_FILE_NOT_SEPARATELY_ACCESSIBLE_WITHIN_SIZE_LIMIT")
            f=z[0];archive=read_public(f["links"]["self"])
            ck=f["checksum"];assert ck.startswith("md5:")
            md5(archive,ck.split(":")[1]);assert len(archive)==int(f["size"])
            with ZipFile(io.BytesIO(archive)) as zz:
                names=[n for n in zz.namelist() if n.rsplit("/",1)[-1]==NATIVE_NAME]
                assert len(names)==1
                assert zz.getinfo(names[0]).file_size<=MAX
                raw=zz.read(names[0])
            d=pd.read_csv(io.BytesIO(raw),low_memory=False)
        receipt=dict(record=NATIVE_RECORD,filename=f["key"],file_checksum=ck,
                     extracted_sha256=hashlib.sha256(raw).hexdigest(),rows=len(d),columns=list(d.columns),
                     interpretation="native polygon-based climate niche summaries, not occurrence records")
    receipt["candidate_name_columns"]=[c for c in d.columns if normalize_header(c) in
                                       {normalize_header(x) for x in NAME_COLS}]
    print("TARGET_SCHEMA",json.dumps(receipt),flush=True)
    (out/"target_schema.json").write_text(json.dumps(receipt,indent=2)+"\n")
    return d,receipt


def supported(idx):
    d=idx.to_frame(index=False)
    if d.empty:return set()
    by="taxon_name"
    n=d.groupby(by).size()
    location=d[[by,"dataset_id","location_id"]].drop_duplicates().groupby(by).size()
    geo=d[[by]+P.COORD].drop_duplicates().groupby(by).size()
    ok=pd.concat([n,location,geo],axis=1).min(axis=1)>=2
    return set(norm(pd.Series(ok[ok].index)).dropna())


def trait_rosters(q):
    base,amb,ambi=P.frame(q)
    assert len(base)==75746 and amb==ambi==0
    # Exact binomial names only. Strict source-reported species and accepted status
    # are a second gate; do not synthesize synonym matches.
    tax=base[["taxon_name",*TRAIT_EXTRA]].drop_duplicates()
    tax["normalized"]=norm(tax.taxon_name)
    status={}
    for c in ("taxon_rank","taxonomic_status","aligned_name_taxonomic_status","establishment_means"):
        status[c]={str(k):int(v) for k,v in tax[c].fillna("[missing]").astype(str).value_counts().items()}
    ok=tax.taxon_rank.fillna("").astype(str).str.lower().eq("species") & tax.taxonomic_status.fillna("").astype(str).str.lower().eq("accepted")
    strict=set(tax.loc[ok,"normalized"])-set(tax.loc[~ok,"normalized"])
    roster=[]
    for mode,x in (("raw_or_mean",base),("raw_only",base.loc[base.value_type.eq("raw")])):
        sets={}
        for tr in A.TRAITS:
            g=x.loc[x.trait_name.eq(tr)]
            if len(g.unit.dropna().astype(str).unique())!=1 or not g.unit.notna().all():
                g=g.iloc[:0]
            sets[tr]=P.pop_set(g)[0]
        for a,b in combinations(A.TRAITS,2):
            k=supported(sets[a].intersection(sets[b]))
            if len(k)<25:continue
            names={n for n in k if isinstance(n,str) and BINOMIAL.fullmatch(n)}
            roster.append(dict(mode=mode,trait_a=a,trait_b=b,original_names=len(k),
                               binomials=names,strict=names&strict))
    assert len(roster)==6 and max(r["original_names"] for r in roster)==173
    return roster,status


def compare(roster,target,kind):
    name=choose_col(target,NAME_COLS)
    if name is None:
        return [],dict(status="NAME_COLUMN_REQUIRES_DOCUMENTED_REVIEW",
                       candidate_columns=[c for c in target.columns if normalize_header(c) in {normalize_header(x) for x in NAME_COLS}])
    t=target.copy();t["_name"]=norm(t[name])
    if kind=="native":
        g=choose_col(t,("group",))
        tier=choose_col(t,("tier","reliability_tier"))
        if g is None or tier is None:
            return [],dict(status="NATIVE_TIER_OR_GROUP_COLUMN_UNRESOLVED",name_column=name,group_column=g,tier_column=tier)
        groups={str(k):int(v) for k,v in t[g].fillna("[missing]").astype(str).value_counts().items()}
        tiers={str(k):int(v) for k,v in t[tier].fillna("[missing]").astype(str).value_counts().items()}
        t=t.loc[t[g].astype(str).str.casefold().isin(["plant","plants"])].copy()
        masks={"native_plant_all_tiers":pd.Series(True,index=t.index),
               "native_plant_AB":t[tier].astype(str).str.strip().str.upper().isin(["A","B"])}
        meta=dict(group_column=g,tier_column=tier,groups=groups,tiers=tiers)
    else:
        masks={"global_tree_taxonomy":pd.Series(True,index=t.index)}
        meta={}
    # Ambiguous name matches never count as supported. Strict unique source row.
    dup=t["_name"].duplicated(keep=False)
    rows=[]
    for scope,m in masks.items():
        names=set(t.loc[m&~dup,"_name"].dropna())
        for a in roster:
            overlap=a["binomials"]&names
            ss=a["strict"]&names
            rows.append(dict(scope=scope,mode=a["mode"],trait_a=a["trait_a"],trait_b=a["trait_b"],
                             original_names=a["original_names"],exact_binomial_source_names=len(a["binomials"]),
                             exact_unique_target_names=len(overlap),strict_source_species_accepted_matches=len(ss),
                             exact_name_support_gate=len(overlap)>=25,
                             strict_support_gate=len(ss)>=25))
    return rows,dict(status="COMPLETE_NAME_SUPPORT_ONLY",name_column=name,duplicate_name_rows=int(dup.sum()),**meta)


def execute(kind,out):
    out.mkdir(parents=True,exist_ok=False)
    # Retrieve independent metadata first; preserve schema-only results even if no
    # unambiguous join can be made. No credentials or alternative access routes.
    target,tmeta=load_target(kind,out)
    p=out.parent/"austraits_join_source.parquet"
    A.download(p)
    assert pq.ParquetFile(p).metadata.num_rows==2450777
    q=pq.read_table(p,columns=A.C+TRAIT_EXTRA,filters=[("trait_name","in",list(A.TRAITS))]).to_pandas()
    assert len(q)==602398
    roster,status=trait_rosters(q)
    rows,meta=compare(roster,target,kind)
    if rows:pd.DataFrame(rows).to_csv(out/"matched_target_support.csv",index=False)
    rec=dict(kind=kind,aggregate_only=True,effects_estimated=False,target=tmeta,**meta,
             trait_taxonomy_schema_counts=status,roster_pairs=len(roster),match_rows=len(rows),
             note="Exact name join only; no accepted-name reconciliation or source-record independence established.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("ITV_TARGET_RECEIPT",json.dumps(rec),flush=True)
    for row in rows:print("ITV_TARGET_MATCH",json.dumps(row),flush=True)


def selftest():
    d=pd.DataFrame({"species_name":["Acacia alba","Acacia beta","Acacia beta"],"group":["plants"]*3,
                    "tier":["A","A","B"]})
    r=[dict(mode="raw_or_mean",trait_a="a",trait_b="b",original_names=2,
            binomials={"Acacia alba","Acacia beta"},strict={"Acacia alba"})]
    rows,meta=compare(r,d,"native")
    assert len(rows)==2 and all(x["exact_unique_target_names"]==1 for x in rows)
    d["name"]=["Acacia zeta"]*3
    assert choose_col(d,NAME_COLS) is None
    print("PASS exact unique name match, duplicate refusal and ambiguous name-column gate",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",choices=["treegoer","native"])
    p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:selftest()
    else:execute(a.source,a.out)
