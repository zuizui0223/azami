"""Geometry-only replay of the checksummed eight original count archives.
GBIF November 2026 vocabulary migration PRESENT -> DETECTED. Both mean the
same positive detection; official release notes confirm filter compatibility.
Raw status is kept in the source fingerprint. No counts are re-fitted or
resampled, no threshold changes. All years must replay exactly.
"""
import argparse,csv,hashlib,io,json,math,subprocess,zipfile
from collections import Counter
from pathlib import Path
from part2_historical_herbarium_spread import (
    APIClient,params,get_records,geometry,write_csv,COUNTRIES,SPECIES,
    BACKBONE,PROJECT,WINDOWS,DEPTH,self_test as original_self_test,
)

OUT=Path("work/public_herbarium_geometry_replay")
PINNED={
"US":(16372765934,"32deee545213c63fffd07c9ad763453a1e7de11e0b452484ae19510ef321a1c4"),
"CA":(16371812643,"6be7d206054b849c8536f8db817bc442355131312efb4234c6e22c5c23014059"),
"AU":(16373110060,"d5769383f775f352538df12c8b1512dc9055b9cd8abb2fe37bdb6cf6ec41bbea"),
"NZ":(16373005801,"80aa3a6823198edd13045ef13452f4afa46c9c9c586f56a4e613c32cf1b0106d"),
"ZA":(16372760980,"f938f74f621377f8fb2ae5f769cdc30ce05e148374edc0cad5eb6af1c0e79119"),
"CL":(16371876802,"20ed4e84c83a58a5e8262be21cdbc73b15d38dc70aa4dfb9e52917beb5a90c03"),
"GB":(16373030759,"7e457db907f4f7078955d0ebd28de7fc5e9aeb7cc3d000e2afacfb033eb39d40"),
"DE":(16372556439,"c8b678f0d850bb216f07005cb8dadf08bca3f1fd1c60311141d614259374726f"),
}

def prepare_replay(records,spkey,country):
    # approximate duplicate collection events; known uncertainty sensitivity
    # uses only events with a known <=25 km record.
    reasons=Counter();datasets=Counter();licences=Counter();names=Counter();events={}
    fp=hashlib.sha256()
    for r in sorted(records,key=lambda x:x["key"]):
        datasets[str(r.get("datasetKey") or "(missing)")]+=1
        licences[str(r.get("license") or "(missing)")]+=1
        names[str(r.get("species") or "(missing)")]+=1
        # hash the minimal source snapshot, not collector or personal details.
        fp.update(json.dumps([r.get(k) for k in ("key","datasetKey","speciesKey","countryCode","year","month","day",
                   "decimalLatitude","decimalLongitude","coordinateUncertaintyInMeters","basisOfRecord","occurrenceStatus")],
                   separators=(",",":"),ensure_ascii=True).encode()+b"\n")
        if (r.get("speciesKey")!=spkey or r.get("countryCode")!=country or
            r.get("basisOfRecord")!="PRESERVED_SPECIMEN" or r.get("occurrenceStatus") not in ("PRESENT","DETECTED")):
            reasons["predicate_or_taxon_mismatch"]+=1;continue
        y=r.get("year");lat=r.get("decimalLatitude");lon=r.get("decimalLongitude")
        if not isinstance(y,int) or not 1800<=y<=2024:
            reasons["year_invalid"]+=1;continue
        if (not isinstance(lat,(int,float)) or not isinstance(lon,(int,float)) or
            not math.isfinite(lat) or not math.isfinite(lon) or abs(lat)>86 or abs(lon)>180 or
            (lat==0 and lon==0) or r.get("hasGeospatialIssues") is True):
            reasons["coordinate_invalid_or_flagged"]+=1;continue
        unc=r.get("coordinateUncertaintyInMeters")
        if unc is not None and (not isinstance(unc,(float,int)) or not math.isfinite(unc) or unc<0 or unc>25000):
            reasons["known_uncertainty_invalid_or_above_25km"]+=1;continue
        if unc is None:reasons["eligible_unknown_uncertainty_records"]+=1
        key=(y,r.get("month") or 0,r.get("day") or 0,round(lat,2),round(lon,2))
        old=events.get(key,False)
        events[key]=old or unc is not None
        reasons["eligible_record_rows"]+=1
    if reasons["predicate_or_taxon_mismatch"]:raise ValueError("Record predicates or species key mismatch")
    result=[]
    for (y,m,d,lat,lon),known in sorted(events.items()):
        x,z=PROJECT.transform(lon,lat)
        if not (math.isfinite(x) and math.isfinite(z)):raise ValueError("Nonfinite projection")
        result.append((y,m,d,x,z,known))
    assert len(result)<=reasons["eligible_record_rows"]<=len(records)
    meta={"source_rows":len(records),"event_rows":len(result),
          "known_accuracy_event_rows":sum(x[-1] for x in result),
          "approximate_duplicates_removed":reasons["eligible_record_rows"]-len(result),
          "quality_counts":dict(reasons),"dataset_counts":dict(datasets),
          "license_counts":dict(licences),"species_name_counts":dict(names),
          "snapshot_sha256":fp.hexdigest()}
    return result,meta

def read_inventory(country):
    aid,sha=PINNED[country]
    # Existing private job authorization is not required: these are previous
    # public aggregate outputs of this repository, read by the workflow token.
    raw=subprocess.check_output(["gh","api",f"repos/zuizui0223/azami/actions/artifacts/{aid}/zip"],timeout=120)
    assert hashlib.sha256(raw).hexdigest()==sha
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"))
        t=json.loads(z.read("taxonomy.json"))
        rows=list(csv.DictReader(io.StringIO(z.read("annual_counts.csv").decode("utf-8"))))
    assert r["country"]==country and r["checklist"]==BACKBONE
    return r,t,rows

def run(country):
    OUT.mkdir(parents=True,exist_ok=True)
    r,t,annual=read_inventory(country)
    api=APIClient();results=[];meta={};status={}
    for sp in SPECIES:
        src=r["sources"][sp+"|georeferenced"]
        if src["status"]!="counts_complete" or not src["complete"]:
            status[sp]={"status":"original_support_unavailable"};continue
        total=int(src["count"]);key=int(t[sp]["accepted_key"])
        yr={int(a["year"]):int(a["count"]) for a in annual if a["taxon"]==sp and a["scope"]=="georeferenced"}
        assert set(yr)==set(range(1800,2025)) and sum(yr.values())==total
        try:
            records,state=get_records(api,params(key,country,True),total)
            if records is None:status[sp]={"status":state};continue
            hist=Counter(x.get("year") for x in records)
            if hist!=Counter({y:n for y,n in yr.items() if n}):
                raise ValueError("Original annual counts changed; no geometry estimate")
            ev,v=prepare_replay(records,key,country)
            v["source_status_counts"]=dict(Counter(str(x.get("occurrenceStatus")) for x in records))
            v["earliest_eligible_documented_year"]=min((e[0] for e in ev),default=None)
            v["events_in_earliest_year"]=sum(e[0]==v["earliest_eligible_documented_year"] for e in ev)
            meta[sp]=v
            results.extend(dict(taxon=sp,**a) for a in geometry(ev))
            status[sp]={"status":"complete","original_georeferenced_count":total,"exact_annual_count_replay":True}
        except Exception as e:
            status[sp]={"status":"failed","error":type(e).__name__+": "+str(e)}
    write_csv(OUT/"geography.csv",results,["taxon","quality","grain_km","start","end","events","documented_cells",
        "new_documented_cells","cumulative_documented_cells","rarefied_cells_n30"])
    for name,data in [("record_inventory",meta),("queries",api.log),
        ("receipt",dict(country=country,original_artifact=PINNED[country][0],original_sha256=PINNED[country][1],
         occurrence_status_compatibility="GBIF November 2026: PRESENT -> DETECTED",sources=status,
         first_collection_not_arrival=True,spatial_effort_correction=False,phenotype_analysis=False))]:
        (OUT/(name+".json")).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    print(json.dumps(status,ensure_ascii=False),flush=True)

def self_test():
    original_self_test()
    r=dict(key=1,datasetKey="a",speciesKey=123,species="Cirsium arvense",countryCode="US",
           year=1900,month=7,day=1,decimalLatitude=40.,decimalLongitude=-80.,
           basisOfRecord="PRESERVED_SPECIMEN",occurrenceStatus="PRESENT")
    a,v=prepare_replay([r],123,"US")
    b,w=prepare_replay([dict(r,occurrenceStatus="DETECTED")],123,"US")
    assert a==b and v["snapshot_sha256"]!=w["snapshot_sha256"]
    for bad in ("ABSENT","NOT_DETECTED",None):
        try:prepare_replay([dict(r,occurrenceStatus=bad)],123,"US")
        except ValueError:pass
        else:raise AssertionError("Non-detection must not pass")
    print("PASS documented positive-detection aliases and original raw-status fingerprint")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--country",choices=COUNTRIES)
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.country:run(a.country)
    else:p.error("--country required")
