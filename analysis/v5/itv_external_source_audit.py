"""Public external ITV sources: schema/support audit before any outcome fitting.

Cite Cao Pinna et al. 2025 (10.1111/gcb.70379; Dryad 10.5061/dryad.cc2fqz6gc)
and Bjorkman et al. 2018 (10.1111/geb.12821). No private inputs or credentials.
"""
import argparse, hashlib, io, json, subprocess
from pathlib import Path
from urllib.parse import urljoin, quote
import pandas as pd
import numpy as np
import requests

DOI="doi:10.5061/dryad.cc2fqz6gc"
ROOT="https://datadryad.org"
TTT="https://github.com/TundraTraitTeam/TraitHub.git"
TTT_PATH="data_final/TTT_cleaned_dataset_v1.csv"
WANTED={"dataset_0103.csv","Sup._Mat._data_submitted_to_Dryad.csv","README.md"}
MAX=30_000_000
S=requests.Session()
S.headers["User-Agent"]="AzamiResearch-PublicDataAudit/1.0"

def get(url,limit=MAX):
    with S.get(url,timeout=(15,90),stream=True) as r:
        r.raise_for_status()
        data=bytearray()
        for chunk in r.iter_content(131072):
            data.extend(chunk)
            if len(data)>limit: raise ValueError("FILE_SIZE_LIMIT")
        return bytes(data)

def api(url):
    return json.loads(get(url))

def link(d,key):
    x=d.get("_links",{}).get(key)
    return urljoin(ROOT,x["href"]) if isinstance(x,dict) and "href" in x else None

def collect(url,key):
    rows=[]
    seen=set()
    while url:
        if url in seen:raise ValueError("PAGING_LOOP")
        seen.add(url)
        obj=api(url)
        rows+=obj["_embedded"][key]
        url=link(obj,"next")
    return rows

def sha(raw):return hashlib.sha256(raw).hexdigest()

def dryad(out):
    url=ROOT+"/api/v2/datasets/"+quote(DOI,safe="")
    info=api(url)
    vu=link(info,"stash:versions")
    if not vu:vu=url+"/versions"
    vs=collect(vu,"stash:versions")
    assert vs
    version=max(vs,key=lambda d:int(d.get("versionNumber",0)))
    fu=link(version,"stash:files")
    if not fu:
        v=link(version,"self")
        if not v:raise ValueError("NO_VERSION_FILE_LINK")
        fu=v.rstrip("/")+"/files"
    files=collect(fu,"stash:files")
    names={f.get("path"):f for f in files}
    assert WANTED<=set(names),f"EXPECTED_FILES_MISSING {sorted(names)}"
    inventory=[]
    for name in sorted(WANTED):
        f=names[name]
        size=int(f.get("size",0))
        assert 0<size<=1_000_000
        u=link(f,"stash:download")
        if not u:
            self_url=link(f,"self")
            if not self_url:raise ValueError("NO_FILE_DOWNLOAD_LINK")
            u=self_url.rstrip("/")+"/download"
        raw=get(u,1_000_000)
        assert len(raw)==size
        digest=f.get("digest");dt=str(f.get("digestType","")).lower().replace("-","")
        if isinstance(digest,str) and dt in ("sha256","sha1","md5"):
            assert hashlib.new(dt,raw).hexdigest().lower()==digest.lower()
        q={"name":name,"bytes":len(raw),"sha256":sha(raw),"file_url":u,"source_digest":digest,"digest_type":dt}
        if name.endswith(".csv"):
            # delimiter detection for the public supplementary tables
            d=pd.read_csv(io.BytesIO(raw),sep=None,engine="python")
            assert 1<len(d.columns)<1000 and 0<len(d)<10000
            q.update(rows=len(d),columns=list(d.columns),nonmissing={str(k):int(v) for k,v in d.notna().sum().items()})
        inventory.append(q)
        # These are public published source files, but do not republish the rows:
        # keep small README excerpts about schema and documented provenance only.
        if name=="README.md":
            text=raw.decode("utf-8",errors="replace")
            relevant=[s for s in text.splitlines() if any(k in s.lower() for k in
                      ("dataset_0103","sup._mat","itv","seed mass","niche expansion","unfilling"))]
            (out/"dryad_readme_schema.txt").write_text("\n".join(relevant)[:24000])
    res={"status":"COMPLETE","doi":DOI,"version":version.get("versionNumber"),"version_url":link(version,"self"),"files":inventory}
    (out/"dryad_inventory.json").write_text(json.dumps(res,indent=2)+"\n")
    print("DRYAD_INVENTORY",json.dumps(res),flush=True)

def tundra(out):
    commit=subprocess.check_output(["git","ls-remote",TTT,"refs/heads/master"],text=True,timeout=30).split()[0]
    assert len(commit)==40 and all(x in "0123456789abcdef" for x in commit)
    raw=get("https://raw.githubusercontent.com/TundraTraitTeam/TraitHub/"+commit+"/"+TTT_PATH)
    d=pd.read_csv(io.BytesIO(raw),low_memory=False)
    required={"AccSpeciesName","IndividualID","Latitude","Longitude","Trait","Value","Units","ValueKindName"}
    assert required<=set(d.columns),str(list(d.columns))
    # Schema/measurement-grain only; no associations or climate model here.
    x=d.copy()
    x["Latitude"]=pd.to_numeric(x.Latitude,errors="coerce")
    x["Longitude"]=pd.to_numeric(x.Longitude,errors="coerce")
    x["Value"]=pd.to_numeric(x.Value,errors="coerce")
    valid=x.Latitude.between(-90,90)&x.Longitude.between(-180,180)&np.isfinite(x.Value)&(x.Value>0)&x.AccSpeciesName.notna()&x.IndividualID.notna()
    y=x.loc[valid].copy()
    y["site_y"]=y.Latitude.round(1);y["site_x"]=y.Longitude.round(1)
    rows=[]
    for (tr,unit,kind),g in y.groupby(["Trait","Units","ValueKindName"],dropna=False):
        site=g.groupby(["AccSpeciesName","site_y","site_x"]).IndividualID.nunique()
        eligible=site[site>=4].groupby(level=0).size()
        rows.append(dict(trait=str(tr),unit=str(unit),value_kind=str(kind),records=len(g),taxa=g.AccSpeciesName.nunique(),sites=g[["site_y","site_x"]].drop_duplicates().shape[0],
                     taxa_at_least_four_sites_four_individual_ids=int((eligible>=4).sum()),
                     taxa_at_least_eight_sites_four_individual_ids=int((eligible>=8).sum())))
    pd.DataFrame(rows).to_csv(out/"ttt_grain_support.csv",index=False)
    res={"status":"COMPLETE","commit":commit,"path":TTT_PATH,"sha256":sha(raw),"bytes":len(raw),"rows":len(d),"taxa":int(d.AccSpeciesName.nunique()),"columns":list(d.columns),"valid_positive_geo_individual_id_records":len(y),"value_kinds":{str(k):int(v) for k,v in d.ValueKindName.value_counts(dropna=False).items()},"trait_grain_rows":len(rows)}
    (out/"ttt_inventory.json").write_text(json.dumps(res,indent=2)+"\n")
    print("TTT_INVENTORY",json.dumps(res),flush=True)
    for row in rows:print("TTT_SUPPORT",json.dumps(row),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",choices=["dryad","ttt"],required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    (dryad if a.source=="dryad" else tundra)(a.out)
