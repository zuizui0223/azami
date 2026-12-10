"""Independent public bee and ecoregion support inventory. No private inputs."""
import hashlib
import json
from pathlib import Path
import re
import sys
import zipfile
import numpy as np
import pandas as pd
import requests
from analysis.v5 import v19_resolve_context as ECO

ROOT=Path("work/biotic_discontinuity")
OUT=ROOT/"aggregate"
ROSTER=ROOT/"original_roster.zip"
MD5="a8e280aad62f2f6d99ff00f84ef30cd1"
OLD_SHA="abd0a010fb105746f30e00900d64bfc7159b0f7edbb41ac9a05baeb3a03c5a18"
URL="https://zenodo.org/records/18303036/files/GloBI_Curated.csv?download=1"
BEE_RECORD="https://zenodo.org/api/records/20525240"
SP=("Cirsium arvense","Cirsium vulgare")
FIELDS=("plant_species","bee_species","interactionTypeName","x","y","referenceCitation","sourceCitation","referenceDoi","plant_level")
OPTIONAL=("bee_genus","bee_family","bee_tribe")
SCOPES=("all_associations","flower_visit_or_pollinates","pollinates_only")
def norm(s):
    return re.sub("[^a-z]","",str(s).lower())
def digest(path,name):
    h=hashlib.new(name)
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def known(x):
    return x.astype(str).str.strip().ne("")&~x.astype(str).str.strip().str.lower().isin(["nan","null","none"])
def metadata():
    r=dict(record_url=BEE_RECORD,status="NOT_VERIFIED")
    try:
        resp=requests.get(BEE_RECORD,timeout=(30,120));resp.raise_for_status();j=resp.json()
        title=j["metadata"]["title"];assert "bee bioregions" in title.lower()
        r.update(status="METADATA_VERIFIED",title=title,doi=j.get("doi"),version=j["metadata"].get("version"),
            files=[{k:f.get(k) for k in ("key","size","checksum","links")} for f in j["files"]])
    except Exception as ex:r.update(status="METADATA_UNAVAILABLE",error=type(ex).__name__+": "+str(ex)[:350])
    (OUT/"bee_bioregion_metadata.json").write_text(json.dumps(r,indent=2)+"\n")
    print("Bee bioregion asset inventory",r,flush=True)
def roster():
    assert digest(ROSTER,"sha256")==OLD_SHA
    with zipfile.ZipFile(ROSTER) as z:
        assert z.testzip() is None
        r=pd.read_csv(z.open("ecoregion_roster.csv"),dtype={"context":str},keep_default_na=False)
        c=pd.read_csv(z.open("context.csv"))
    for sp in SP:
        z=r[(r.species==sp)&(r.level=="ecoregion")&(r.context!=ECO.MISSING)]
        assert set(z[z.range=="native"].context).isdisjoint(set(z[z.range=="introduced"].context))
    r.to_csv(OUT/"original_context_roster.csv",index=False)
    c[(c.comparison=="actual_introduced")&(c.source=="native_all")&(c.scope=="all")].to_csv(OUT/"original_context_summary.csv",index=False)
    return r
def download():
    f=ROOT/"GloBI_Curated.csv"
    with requests.get(URL,stream=True,timeout=(30,180)) as r:
        r.raise_for_status()
        with f.open("wb") as h:
            for chunk in r.iter_content(1024*1024):
                if chunk:h.write(chunk)
    h=digest(f,"md5")
    receipt=dict(url=URL,md5=h,expected_md5=MD5,bytes=f.stat().st_size,
        status="HASH_VERIFIED" if h==MD5 else "HASH_MISMATCH")
    (OUT/"interaction_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    assert h==MD5
    return f,receipt
def scope_mask(f,scope):
    if scope==SCOPES[0]:return np.ones(len(f),bool)
    t=f.interactionTypeName.map(norm)
    return t.isin(["visitsflowersof","pollinates"]).to_numpy() if scope==SCOPES[1] else t.eq("pollinates").to_numpy()
def inventory(f,r,receipt):
    columns=pd.read_csv(f,nrows=0,encoding="latin-1").columns.tolist()
    # Strict UTF-8 failed on authenticated byte 0xfa in run 48329925910.
    # Latin-1 is a reversible byte mapping, not a claim about the intended
    # text encoding. Use ASCII exact focal names/types, numeric coordinates,
    # and byte-preserving reference-string identities, not citation text.
    receipt["columns"]=columns
    receipt["encoding_policy"]="latin-1 reversible byte mapping; strict UTF-8 failed; no replacement or skipped records"
    (OUT/"interaction_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    if not set(FIELDS)<=set(columns):
        receipt.update(status="SCHEMA_UNVERIFIED",missing_columns=sorted(set(FIELDS)-set(columns)))
        (OUT/"interaction_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
        raise ValueError("Source schema differs from published author script; inspect before interpreting")
    use=list(FIELDS)+[k for k in OPTIONAL if k in columns]
    rows=[];n=0;bees=set();plants=set()
    for q in pd.read_csv(f,usecols=use,dtype=str,keep_default_na=False,chunksize=100000,encoding="latin-1",on_bad_lines="error"):
        n+=len(q);bees.update(q.bee_species);plants.update(q.plant_species)
        rows.append(q[q.plant_species.isin(SP)].copy())
    d=pd.concat(rows,ignore_index=True)
    # The published v3.1 schema is authenticated by MD5. Older author scripts
    # used scientificName and ref; preserve the new explicit provenance fields.
    d=d.rename(columns={"bee_species":"scientificName","referenceCitation":"ref"})
    receipt.update(rows=n,unique_bee_names=len(bees),unique_plant_names=len(plants),focal_rows=len(d),
                   provenance_mapping={"scientificName":"bee_species","ref":"referenceCitation"},
                   focal_plant_levels=d.plant_level.value_counts(dropna=False).to_dict())
    if n!=981982:
        receipt.update(status="ROW_COUNT_MISMATCH")
        (OUT/"interaction_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
        raise ValueError("Unexpected archived interaction count")
    d["longitude"]=pd.to_numeric(d.x,errors="coerce");d["latitude"]=pd.to_numeric(d.y,errors="coerce")
    valid=d.longitude.between(-180,180)&d.latitude.between(-90,90)
    ctx=np.full((len(d),3),ECO.MISSING,dtype=object)
    if valid.any():
        v,src=ECO.assign(d.loc[valid],ROOT/"resolve2017")
        assert src["status"]=="SOURCE_GATE_PASSED"
        ctx[valid.to_numpy()]=v
    d[["ecoregion","biome","realm"]]=ctx
    d["valid_coordinates"]=valid
    d["observed_plant_context"]="unrepresented"
    d.loc[d.ecoregion==ECO.MISSING,"observed_plant_context"]="unassigned"
    for sp in SP:
        for label in ("native","introduced"):
            ids=set(r[(r.species==sp)&(r.range==label)&(r.level=="ecoregion")&(r.context!=ECO.MISSING)].context)
            ix=(d.plant_species==sp)&d.ecoregion.isin(ids)
            assert (d.loc[ix,"observed_plant_context"]=="unrepresented").all()
            d.loc[ix,"observed_plant_context"]="observed_"+label
    summary=[];coverage=[];taxa=[];raw_types=[]
    for sp in SP:
        z=d[d.plant_species==sp]
        for typ,q in z.groupby("interactionTypeName",dropna=False):
            raw_types.append(dict(species=sp,raw_type=typ,records=len(q),bee_names=q.scientificName.nunique(),
                assigned=int(q.ecoregion.ne(ECO.MISSING).sum())))
        for scope in SCOPES:
            q=z.loc[scope_mask(z,scope)]
            for context in ("all","observed_native","observed_introduced","unrepresented","unassigned"):
                a=q if context=="all" else q[q.observed_plant_context==context]
                for realm in ("all",*sorted(a.realm.unique())):
                    b=a if realm=="all" else a[a.realm==realm]
                    summary.append(dict(species=sp,scope=scope,context=context,realm=realm,records=len(b),
                        valid_coordinates=int(b.valid_coordinates.sum()),assigned=int(b.ecoregion.ne(ECO.MISSING).sum()),
                        ecoregions=b.loc[b.ecoregion.ne(ECO.MISSING),"ecoregion"].nunique(),
                        bee_names=b.loc[known(b.scientificName),"scientificName"].nunique(),
                        distinct_reference_strings=b.loc[known(b.ref),"ref"].nunique(),
                        distinct_source_citation_strings=b.loc[known(b.sourceCitation),"sourceCitation"].nunique(),
                        distinct_reference_dois=b.loc[known(b.referenceDoi),"referenceDoi"].nunique()))
                    if realm=="all":continue
                    for bee,t in b.loc[known(b.scientificName)].groupby("scientificName",sort=True):
                        taxa.append(dict(species=sp,scope=scope,context=context,realm=realm,bee_name=bee,
                            records=len(t),ecoregions=t.loc[t.ecoregion.ne(ECO.MISSING),"ecoregion"].nunique(),
                            distinct_reference_strings=t.loc[known(t.ref),"ref"].nunique()))
            for label in ("native","introduced"):
                a=r[(r.species==sp)&(r.range==label)&(r.level=="ecoregion")&(r.context!=ECO.MISSING)]
                b=q[q.observed_plant_context=="observed_"+label]
                hit=a.context.isin(set(b.ecoregion))
                coverage.append(dict(species=sp,scope=scope,observed_range_roster=label,
                    occupied_ecoregions=len(a),ecoregions_with_link=int(hit.sum()),
                    plant_photo_records=int(a.records.sum()),plant_photo_records_in_link_ecoregions=int(a.loc[hit,"records"].sum()),
                    bee_link_records=len(b),bee_names=b.loc[known(b.scientificName),"scientificName"].nunique()))
    for name,rows in (("focal_type_inventory",raw_types),("focal_context_summary",summary),
                      ("focal_taxon_context_inventory",taxa),("plant_roster_coverage",coverage)):
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False)
    receipt.update(status="COMPLETE",focal_names=list(SP),valid_coordinates=int(valid.sum()),
        assigned=int((d.ecoregion!=ECO.MISSING).sum()),
        limitation="Presence-only archived links and coverage; not observed interaction strength, abundance, complete species pool or actual donor origin")
    (OUT/"interaction_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(pd.DataFrame(summary).query("realm == 'all'").to_string(index=False),flush=True)
    print(pd.DataFrame(coverage).to_string(index=False),flush=True)
def self_test():
    z=pd.DataFrame(dict(interactionTypeName=["visits flowers of","pollinates","interacts with","visitsFlowersOf"]))
    np.testing.assert_array_equal(scope_mask(z,SCOPES[1]),[True,True,False,True])
    np.testing.assert_array_equal(scope_mask(z,SCOPES[2]),[False,True,False,False])
    print("PASS fixed interaction type scope distinction")
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    metadata()
    r=roster()
    ECO.acquire(ROOT/"resolve2017")
    src=json.loads((ROOT/"resolve2017/source_receipt.json").read_text())
    (OUT/"ecoregion_source_receipt.json").write_text(json.dumps(src,indent=2)+"\n")
    assert src["status"]=="SOURCE_GATE_PASSED"
    f,receipt=download()
    inventory(f,r,receipt)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
