"""Public-only date readiness of the pinned original GloBI bee archive."""
import argparse
from collections import Counter
from datetime import date, datetime
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

URL="https://zenodo.org/records/17957582/files/globi-bees-filtered_file.tsv.gz?download=1"
MD5="012b5c92a49db1ce4a9cd2ab5778d707"
SHA256="aa22fc6e1f58ab28c02c114c654afa362296809d7830d7e1e520882ed15ab7e6"
FAMILIES={"Anthophila","Andrenidae","Apidae","Colletidae","Halictidae","Megachilidae","Melittidae","Stenotritidae"}
ALIASES={
    "source_name":("sourceTaxonName",),
    "target_name":("targetTaxonName",),
    "source_path":("sourceTaxonPathNames","sourceTaxonPath"),
    "target_path":("targetTaxonPathNames","targetTaxonPath"),
    "type":("interactionTypeName","interactionType"),
    "lat":("latitude","decimalLatitude"),
    "lon":("longitude","decimalLongitude"),
    "date":("eventDate",),
    "reference":("referenceCitation","studyCitation"),
    "source":("sourceCitation","studySourceCitation"),
    "archive":("sourceArchiveURI","studySourceArchiveURI"),
    "source_occ":("sourceOccurrenceId","sourceSpecimenOccurrenceId"),
    "target_occ":("targetOccurrenceId","targetSpecimenOccurrenceId"),
}
REQUIRED=("source_name","target_name","source_path","target_path","type","lat","lon","date","reference","source")
SCOPES=("bee_cirsium_association","flower_visit_or_pollinates","pollinates_only")

def norm(x):
    return re.sub(r"[^a-z0-9]","",str(x).lower())

def digest(path,method):
    h=hashlib.new(method)
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()

def resolve(columns):
    m={};unresolved={}
    for key,aliases in ALIASES.items():
        hits=[c for c in columns if norm(c) in {norm(s) for s in aliases}]
        if len(hits)==1:m[key]=hits[0]
        elif len(hits)>1 or key in REQUIRED:unresolved[key]=hits
    return m,unresolved

def species(s):
    s=str(s).strip()
    if "×" in s or re.search(r"\s[xX]\s",s):return ""
    m=re.match(r"^(Cirsium [a-z][a-z-]+)(?:\s|$)",s)
    return m.group(1) if m else ""

def is_cirsium(s,p):
    return s.strip()=="Cirsium" or s.strip().startswith("Cirsium ") or "Cirsium" in {x.strip() for x in p.split("|")}

def is_bee(p):
    return bool(FAMILIES.intersection(x.strip() for x in p.split("|")))

def when(s):
    s=str(s).strip()
    if not s or s.lower() in {"na","nan","none","null","unknown"}:return "missing",None,None
    if "/" in s:return "interval",None,None
    if re.fullmatch(r"\d{4}",s):return "year_only",None,None
    try:
        if re.fullmatch(r"\d{4}-\d{2}",s):
            d=date.fromisoformat(s+"-01");return "month",d.year,d.month
        if re.fullmatch(r"\d{4}-\d{2}-\d{2}",s):
            d=date.fromisoformat(s);return "day",d.year,d.month
        if re.fullmatch(r"\d{4}-\d{2}-\d{2}T.+",s):
            d=datetime.fromisoformat(s.replace("Z","+00:00"))
            return "timestamp",d.year,d.month
    except ValueError:pass
    return "unparsed",None,None

def pair(r):
    src=is_cirsium(r.source_name,r.source_path)
    dst=is_cirsium(r.target_name,r.target_path)
    f=dst and is_bee(r.source_path)
    b=src and is_bee(r.target_path)
    if f==b:return None
    typ=norm(r.type)
    if f:
        plant,bee,direction,occ=r.target_name,r.source_name,"bee_to_plant",r.source_occ
        visit=typ in {"visitsflowersof","pollinates"};poll=typ=="pollinates"
    else:
        plant,bee,direction,occ=r.source_name,r.target_name,"plant_to_bee",r.target_occ
        visit=typ in {"flowersvisitedby","pollinatedby"};poll=typ=="pollinatedby"
    status,yr,month=when(r.date)
    lat=pd.to_numeric(r.lat,errors="coerce");lon=pd.to_numeric(r.lon,errors="coerce")
    valid=bool(np.isfinite(lat) and np.isfinite(lon) and -90<=lat<=90 and -180<=lon<=180)
    zero=bool(valid and lat==0 and lon==0)
    return dict(plant=plant,binomial=species(plant),bee=bee,direction=direction,raw_type=r.type,
        visit=visit,pollinates=poll,date_status=status,year=yr,month=month,
        lat=lat,lon=lon,georef=valid and not zero,zero_zero=zero,reference=r.reference,
        source=r.source,archive=r.archive,bee_occ=occ)

def known(v):
    s=v.astype(str).str.strip()
    return s.ne("")&~s.str.lower().isin({"na","nan","null","none","unknown"})

def unique(v):
    return int(v.loc[known(v)].nunique())

def scope_rows(d,lab):
    loc=d[d.georef];tim=d[d.month.notna()]
    both=d[d.georef&d.month.notna()]
    return dict(scope=lab,records=len(d),species_named_records=int(d.binomial.ne("").sum()),
        plant_binomials=unique(d.binomial),bee_names=unique(d.bee),
        georeferenced_records=len(loc),month_resolved_records=len(tim),
        both_georef_month=len(both),zero_zero=int(d.zero_zero.sum()),
        reference_strings=unique(d.reference),source_strings=unique(d.source),
        dated_source_strings=unique(both.source),dated_reference_strings=unique(both.reference),
        bee_occurrence_ids=unique(d.bee_occ),records_with_bee_occurrence_id=int(known(d.bee_occ).sum()),
        **{"date_"+k:int(d.date_status.eq(k).sum()) for k in ("missing","interval","year_only","month","day","timestamp","unparsed")})

def geographic(d,scope,degree):
    q=d.loc[d.georef&d.binomial.ne("")].copy()
    q["row"]=np.floor((q.lat+90)/degree).astype(int)
    q["col"]=np.floor((q.lon+180)/degree).astype(int)
    keys=["binomial","row","col"]
    cells=q.groupby(keys,sort=False).size()
    t=q[q.month.notna()].copy()
    m=t.groupby(keys).month.nunique()
    refs=t.groupby(keys).reference.agg(unique)
    sources=t.groupby(keys).source.agg(unique)
    signatures=t.drop_duplicates(["binomial","bee","lat","lon","year","month","source","reference"])
    return dict(scope=scope,degrees=degree,species_cells=len(cells),
        species_with_georef_cells=q.binomial.nunique(),
        species_cells_with_dated_links=len(m),dated_species=t.binomial.nunique(),
        dated_species_cell_months=t.groupby(keys+["month"]).ngroups,
        cells_with_2plus_months=int((m>=2).sum()),cells_with_2plus_references=int((refs>=2).sum()),
        cells_with_2plus_sources=int((sources>=2).sum()),
        dated_records=len(t),unique_dated_signatures=len(signatures),
        repeated_signature_rows=len(t)-len(signatures))

def selftest():
    # Actual authenticated v7.0 header from stopped run 48722169602.
    header=["sourceTaxonName","targetTaxonName","sourceTaxonPathNames",
        "targetTaxonPathNames","interactionTypeName","decimalLatitude",
        "decimalLongitude","eventDate","referenceCitation","sourceCitation",
        "sourceArchiveURI","sourceOccurrenceId","targetOccurrenceId"]
    field_mapping,unresolved=resolve(header)
    assert not unresolved and len(field_mapping)==len(ALIASES)
    assert field_mapping["source_path"]=="sourceTaxonPathNames"
    assert field_mapping["target_path"]=="targetTaxonPathNames"
    assert field_mapping["source_occ"]=="sourceOccurrenceId"
    assert field_mapping["target_occ"]=="targetOccurrenceId"
    _,ambiguous=resolve(header+["sourceTaxonPath"])
    assert "source_path" in ambiguous
    assert when("2020-02-29")==("day",2020,2)
    assert when("2019-02-29")[0]=="unparsed"
    assert when("2020-06")==("month",2020,6)
    assert when("2020")[0]=="year_only"
    assert when("2020-01-01/2020-02-01")[0]=="interval"
    assert when("2020-03-01T00:30:00+09:00")==("timestamp",2020,3)
    assert species("Cirsium vulgare (Savi) Ten.")=="Cirsium vulgare"
    assert not species("Cirsium × hybrid")
    from types import SimpleNamespace
    x=dict(source_name="Bombus test",target_name="Cirsium foo",
        source_path="Animalia|Apidae|Bombus",target_path="Plantae|Cirsium",
        type="visitsFlowersOf",lat="12",lon="34",date="2020-05",
        reference="a",source="b",archive="",source_occ="id1",target_occ="")
    assert pair(SimpleNamespace(**x))["visit"]
    y=x.copy()
    for a,b in (("source_name","target_name"),("source_path","target_path"),("source_occ","target_occ")):
        y[a],y[b]=y[b],y[a]
    y["type"]="pollinatedBy"
    assert pair(SimpleNamespace(**y))["pollinates"]
    y["type"]="visitsFlowersOf"
    assert not pair(SimpleNamespace(**y))["visit"]
    print("PASS explicit calendar parsing and directional interaction gates",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    ap.add_argument("--source",type=Path);ap.add_argument("--out",type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert a.source is not None and a.out is not None
    assert digest(a.source,"md5")==MD5
    assert a.source.stat().st_size==161799263
    assert digest(a.source,"sha256")==SHA256
    a.out.mkdir(parents=True,exist_ok=False)
    columns=pd.read_csv(a.source,sep="\t",nrows=0,compression="gzip",encoding="utf-8").columns.tolist()
    m,unresolved=resolve(columns)
    receipt=dict(url=URL,md5=MD5,sha256=digest(a.source,"sha256"),bytes=a.source.stat().st_size,
        columns=columns,field_mapping=m,unresolved=unresolved,
        expected_description_rows=1868619,article_input_rows=1868618,
        limitations="Public raw-name date readiness only; overlapping sources, not independent studies, complete pollination, effort, abundance, actual phenology or causal evidence.")
    def save(status):
        receipt["status"]=status
        (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    if unresolved:
        save("SCHEMA_NOT_READY")
        print("SCHEMA_NOT_READY",unresolved,flush=True)
        return
    n=0;candidate_count=0;data=[];types=Counter()
    use=list(m.values())
    for q in pd.read_csv(a.source,sep="\t",compression="gzip",usecols=use,
        dtype=str,keep_default_na=False,encoding="utf-8",chunksize=100000,on_bad_lines="error"):
        n+=len(q);q=q.rename(columns={v:k for k,v in m.items()})
        for key in ALIASES:
            if key not in q:q[key]=""
        # Literal taxon name/path screen before the precise partner checks.
        can=q.source_name.str.startswith("Cirsium")|q.target_name.str.startswith("Cirsium")|q.source_path.str.contains("Cirsium",regex=False)|q.target_path.str.contains("Cirsium",regex=False)
        candidate_count+=int(can.sum())
        for r in q.loc[can,list(ALIASES)].itertuples(index=False):
            p=pair(r)
            if p is not None:
                data.append(p);types[(p["direction"],p["raw_type"])]+=1
    receipt.update(total_rows=n,cirsium_candidate_rows=candidate_count,verified_bee_cirsium_rows=len(data))
    assert n in (1868618,1868619),("Authenticated source row count outside documented alternatives",n)
    pd.DataFrame([dict(direction=a,raw_type=b,records=n) for (a,b),n in sorted(types.items())],
        columns=["direction","raw_type","records"]).to_csv(a.out/"interaction_types.csv",index=False)
    if not data:
        save("NO_VERIFIED_BEE_CIRSIUM_LINKS")
        return
    d=pd.DataFrame(data)
    groups={"bee_cirsium_association":d,"flower_visit_or_pollinates":d[d.visit],"pollinates_only":d[d.pollinates]}
    summary=[];geo=[];by_species=[];by_source=[]
    for name,q in groups.items():
        summary.append(scope_rows(q,name))
        for deg in (1,5):geo.append(geographic(q,name,deg))
        for p,z in q[q.binomial.ne("")].groupby("binomial"):
            by_species.append(dict(recorded_binomial=p,**scope_rows(z,name)))
        for p,z in q.groupby("source",dropna=False):
            by_source.append(dict(source_citation=p,**scope_rows(z,name)))
    pd.DataFrame(summary).to_csv(a.out/"coverage.csv",index=False)
    pd.DataFrame(geo).to_csv(a.out/"regional_support.csv",index=False)
    pd.DataFrame(by_species).to_csv(a.out/"public_species_coverage.csv",index=False)
    pd.DataFrame(by_source).to_csv(a.out/"public_source_coverage.csv",index=False)
    save("PUBLIC_DATED_BEE_LINK_AUDIT_COMPLETE")
    print(pd.DataFrame(summary).to_csv(index=False),flush=True)
    print(pd.DataFrame(geo).to_csv(index=False),flush=True)

if __name__=="__main__":main()
