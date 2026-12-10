"""Bounded public GBIF specimen geography audit, no protected photo records.
Complete queries only; documented cells and depth diagnostics, not invasion rates.
"""
import argparse
import csv
import hashlib
import json
import math
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import requests
from pyproj import Transformer

API="https://api.gbif.org/v1/"
BACKBONE="d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
SPECIES=("Cirsium arvense","Cirsium vulgare")
COUNTRIES=("US","CA","AU","NZ","ZA","CL","GB","DE")
WINDOWS=[(y,y+24) for y in range(1800,2025,25)]
EXTRA=[(1500,1799),(2025,2025),(2026,2026)]
MAX_RECORDS=20000
DEPTH=30
OUT=Path("work/public_herbarium_history")
PROJECT=Transformer.from_crs("EPSG:4326","EPSG:6933",always_xy=True)

class APIClient:
    def __init__(self):
        self.s=requests.Session()
        self.s.headers.update({"User-Agent":"Cirsium-historical-specimen-research/1.0"})
        self.log=[]
    def get(self,path,params=None):
        for retry in range(3):
            try:
                r=self.s.get(API+path,params=params,timeout=(15,60))
                self.log.append({"url":r.url,"status":r.status_code,
                                 "utc":datetime.now(timezone.utc).isoformat()})
                if r.status_code==429 or r.status_code>=500:
                    if retry==2:r.raise_for_status()
                    try:delay=float(r.headers.get("Retry-After",2**retry+1))
                    except ValueError:delay=2**retry+1
                    if delay>60:raise RuntimeError("server requests retry beyond bounded wait")
                    time.sleep(max(delay,1));continue
                r.raise_for_status()
                time.sleep(.12)
                return r.json()
            except (requests.Timeout,requests.ConnectionError):
                if retry==2:raise
                time.sleep(2**retry+1)
        raise RuntimeError("request retries exhausted")

def resolve(api,name,rank):
    m=api.get("species/match",{"name":name,"rank":rank,"kingdom":"Plantae","strict":"true"})
    if m.get("matchType")!="EXACT" or int(m.get("confidence",0))<90:
        raise ValueError(f"Nonexact backbone match for {name}: {m.get('matchType')}")
    key=m.get("acceptedUsageKey",m.get("usageKey"))
    if not isinstance(key,int):raise ValueError(f"No numeric accepted key for {name}")
    a=api.get(f"species/{key}")
    if a.get("rank")!=rank or a.get("kingdom")!="Plantae":
        raise ValueError(f"Rank/kingdom mismatch for {name}")
    if a.get("taxonomicStatus") not in ("ACCEPTED","DOUBTFUL") or a.get("taxonomicStatus")=="DOUBTFUL":
        raise ValueError(f"Nonaccepted concept for {name}")
    canonical=a.get("canonicalName")
    if canonical!=name:
        if not (rank=="SPECIES" and m.get("synonym") and m.get("canonicalName")==name):
            raise ValueError(f"Unexpected accepted name {canonical} for {name}")
    return key,{"input":name,"rank":rank,"accepted_key":key,"accepted_name":canonical,
                "match":m,"accepted_usage":{k:a.get(k) for k in
                ("key","canonicalName","scientificName","taxonomicStatus","rank","family","familyKey","speciesKey","kingdom")}}

def params(key,country,geo=False,family=False):
    p={"checklistKey":BACKBONE,"familyKey" if family else "taxonKey":key,
       "country":country,"basisOfRecord":"PRESERVED_SPECIMEN","occurrenceStatus":"PRESENT"}
    if geo:p.update(hasCoordinate="true",hasGeospatialIssue="false")
    return p

def dateparam(a,b):return str(a) if a==b else f"{a},{b}"

def period_counts(api,p):
    q=api.get("occurrence/search",dict(p,year="1800,2024",limit=0,facet="year",facetLimit=300))
    total=int(q["count"]);ys={}
    f=[v for v in q.get("facets",[]) if v.get("field","").upper()=="YEAR"]
    if len(f)==1:
        for v in f[0].get("counts",[]):
            y=int(v["name"])
            if y in ys or not 1800<=y<=2024:raise ValueError("Invalid year facet")
            ys[y]=int(v["count"])
    rows=[]
    complete=sum(ys.values())==total
    for a,b in WINDOWS:
        n=sum(ys.get(y,0) for y in range(a,b+1)) if complete else int(
            api.get("occurrence/search",dict(p,year=dateparam(a,b),limit=0))["count"])
        rows.append(dict(start=a,end=b,count=n,method="complete_year_facet" if complete else "period_count"))
    if sum(r["count"] for r in rows)!=total:
        raise ValueError("Period counts do not reproduce total (snapshot drift)")
    for a,b in EXTRA:
        n=int(api.get("occurrence/search",dict(p,year=dateparam(a,b),limit=0))["count"])
        rows.append(dict(start=a,end=b,count=n,method="period_count"))
    annual=[dict(year=y,count=ys.get(y,0)) for y in range(1800,2025)] if complete else []
    return total,rows,annual,{"count":total,"year_facet_sum":sum(ys.values()),"complete":complete}

def get_records(api,p,total):
    if total>MAX_RECORDS: return None,"support_only_above_cap"
    seen=set();rows=[]
    q=dict(p,year="1800,2024",limit=300)
    for offset in range(0,total,300):
        v=api.get("occurrence/search",dict(q,offset=offset))
        if int(v["count"])!=total:raise ValueError("Page count drift")
        data=v.get("results",[])
        if len(data)!=min(300,total-offset):raise ValueError("Short or overfull page")
        for r in data:
            k=r.get("key")
            if not isinstance(k,int) or k in seen:raise ValueError("Duplicate/missing GBIF key")
            seen.add(k);rows.append(r)
        if offset+len(data)==total and v.get("endOfRecords") is not True:
            raise ValueError("Last-page marker not complete")
    if len(rows)!=total:raise ValueError("Incomplete paging")
    return rows,"complete"

def prepare(records,spkey,country):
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
            r.get("basisOfRecord")!="PRESERVED_SPECIMEN" or r.get("occurrenceStatus")!="PRESENT"):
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

def cell(e,size):
    return math.floor(e[3]/size),math.floor(e[4]/size)

def rarefy(counts,n=DEPTH):
    N=sum(counts.values())
    if N<n:return None
    total=0.
    for k in counts.values():
        if N-k<n:total+=1.
        else:
            p=1.
            for i in range(n):p*= (N-k-i)/(N-i)
            total+=1-p
    assert -1e-10<=total<=min(n,len(counts))+1e-9
    return total

def geometry(events):
    rows=[]
    for quality in ("all_eligible","known_accuracy"):
        v=[e for e in events if quality=="all_eligible" or e[-1]]
        for grain in (100000,200000):
            cumulative=set()
            for a,b in WINDOWS:
                s=[e for e in v if a<=e[0]<=b]
                counts=Counter(cell(e,grain) for e in s)
                n=len(cumulative);cumulative.update(counts)
                rows.append(dict(quality=quality,grain_km=grain//1000,start=a,end=b,
                     events=len(s),documented_cells=len(counts),new_documented_cells=len(cumulative)-n,
                     cumulative_documented_cells=len(cumulative),rarefied_cells_n30=rarefy(counts)))
    return rows

def write_csv(path,rows,columns):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=columns)
        w.writeheader();w.writerows(rows)

def run(country):
    OUT.mkdir(parents=True,exist_ok=True)
    api=APIClient();receipt={"country":country,"checklist":BACKBONE,"sources":{},
        "historical_arrival_inferred":False,"lag_estimated":False,
        "historical_phenotypes_measured":False,"effort_proxy_only":True}
    rows=[];annual=[];geos=[];ratios=[];records_meta={}
    taxonomy={}
    # Query each source separately; preserve failures without treating them as zeros.
    for name,rank in [("Asteraceae","FAMILY"),*((s,"SPECIES") for s in SPECIES)]:
        try:
            key,match=resolve(api,name,rank);taxonomy[name]=match
        except Exception as e:
            receipt["sources"][name]={"status":"taxonomy_failed","error":type(e).__name__+": "+str(e)}
            continue
        for geo in (False,True):
            quality="georeferenced" if geo else "all"
            source_id=name+"|"+quality
            try:
                p=params(key,country,geo,rank=="FAMILY")
                total,q,y,diag=period_counts(api,p)
                rows.extend(dict(taxon=name,scope=quality,**a) for a in q)
                annual.extend(dict(taxon=name,scope=quality,**a) for a in y)
                receipt["sources"][source_id]={"status":"counts_complete",**diag}
                if geo and rank=="SPECIES":
                    try:
                        r,status=get_records(api,p,total)
                        receipt["sources"][source_id]["geometry_status"]=status
                        if r is not None:
                            events,meta=prepare(r,key,country)
                            records_meta[name]=meta
                            if events:
                                meta["earliest_eligible_documented_year"]=min(e[0] for e in events)
                                meta["events_in_earliest_year"]=sum(e[0]==meta["earliest_eligible_documented_year"] for e in events)
                            geos.extend(dict(taxon=name,**z) for z in geometry(events))
                    except Exception as e:
                        receipt["sources"][source_id]["geometry_status"]="failed"
                        receipt["sources"][source_id]["geometry_error"]=type(e).__name__+": "+str(e)
            except Exception as e:
                receipt["sources"][source_id]={"status":"counts_failed","error":type(e).__name__+": "+str(e)}
    counts={(r["taxon"],r["scope"],r["start"],r["end"]):r["count"] for r in rows}
    for sp in SPECIES:
        for a,b in WINDOWS:
            for quality in ("all","georeferenced"):
                num=counts.get((sp,quality,a,b));den=counts.get(("Asteraceae",quality,a,b))
                if num is not None and den is not None and num>den:raise ValueError("Focal count exceeds family count")
                ratios.append(dict(taxon=sp,scope=quality,start=a,end=b,focal_count=num,family_count=den,
                                   focal_per_1000_family=1000*num/den if num is not None and den is not None and den>=100 else None))
    write_csv(OUT/"period_counts.csv",rows,["taxon","scope","start","end","count","method"])
    write_csv(OUT/"annual_counts.csv",annual,["taxon","scope","year","count"])
    write_csv(OUT/"geography.csv",geos,["taxon","quality","grain_km","start","end","events","documented_cells",
              "new_documented_cells","cumulative_documented_cells","rarefied_cells_n30"])
    write_csv(OUT/"effort_proxy.csv",ratios,["taxon","scope","start","end","focal_count","family_count","focal_per_1000_family"])
    for name,data in [("taxonomy",taxonomy),("record_inventory",records_meta),("queries",api.log),("receipt",receipt)]:
        (OUT/(name+".json")).write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print(json.dumps({"country":country,"sources":receipt["sources"],"geography_rows":len(geos)},ensure_ascii=False),flush=True)

def self_test():
    assert rarefy(Counter({"a":40}))==1.
    assert math.isclose(rarefy(Counter({i:1 for i in range(40)})),30.,rel_tol=0.,abs_tol=1e-10)
    assert rarefy(Counter({"a":29})) is None
    r=dict(key=1,datasetKey="a",speciesKey=123,species="Cirsium arvense",countryCode="US",year=1900,
           month=7,day=1,decimalLatitude=40.,decimalLongitude=-80.,basisOfRecord="PRESERVED_SPECIMEN",occurrenceStatus="PRESENT")
    v=[r,dict(r,key=2,coordinateUncertaintyInMeters=20),dict(r,key=3,year=1925,coordinateUncertaintyInMeters=30000),
       dict(r,key=4,year=1950,decimalLongitude=-90.)]
    ev,meta=prepare(v,123,"US")
    assert len(ev)==2 and meta["known_accuracy_event_rows"]==1 and meta["approximate_duplicates_removed"]==1
    z=geometry(ev)
    assert len(z)==36
    for q in ("all_eligible","known_accuracy"):
        for k in (100,200):
            rows=[r for r in z if r["quality"]==q and r["grain_km"]==k]
            assert rows[-1]["cumulative_documented_cells"]==sum(r["new_documented_cells"] for r in rows)
    print("PASS complete-event thinning, accuracy sensitivity, rarefaction and cumulative identities")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--country",choices=COUNTRIES)
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.country:run(a.country)
    else:p.error("--country required")
