"""Global public GBIF pre-2018 specimen clock; no contemporary private inputs.
API client and accepted-name resolution inherited from verified PR230.
"""
import argparse
from collections import Counter,defaultdict
from datetime import datetime,timezone
import hashlib,json,math,time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
API="https://api.gbif.org/v1/"
BACKBONE="d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
ROOT=Path("work/submission")
OUT=ROOT/"public_specimen_clock"
GRAINS=(100,200)
QUALITIES=("all_eligible","known_accuracy")
WINDOWS=tuple((a,min(a+24,2017)) for a in range(1800,2018,25))
PROJECT=Transformer.from_crs("EPSG:4326","EPSG:6933",always_xy=True)
BACK=Transformer.from_crs("EPSG:6933","EPSG:4326",always_xy=True)
MAX_PER_WINDOW=20000
MAX_TOTAL=100000
MAX_REFERENCE_CELLS=1500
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


def params(key,geo=True,family=False):
    p={"checklistKey":BACKBONE,"familyKey" if family else "taxonKey":key,
       "basisOfRecord":"PRESERVED_SPECIMEN","occurrenceStatus":"PRESENT"}
    if geo:p.update(hasCoordinate="true",hasGeospatialIssue="false")
    return p

def fetch(api,key):
    rows=[];seen=set();counts=[]
    for a,b in WINDOWS:
        date=f"{a},{b}"
        all_n=int(api.get("occurrence/search",dict(params(key,False),year=date,limit=0))["count"])
        p=dict(params(key),year=date)
        n=int(api.get("occurrence/search",dict(p,limit=0))["count"])
        assert 0<=n<=all_n
        counts.append(dict(start=a,end=b,total=all_n,coordinate_filtered=n))
        if n>MAX_PER_WINDOW or len(rows)+n>MAX_TOTAL:
            raise ValueError("fixed global record budget exceeded; no partial snapshot")
        for offset in range(0,n,300):
            page=api.get("occurrence/search",dict(p,limit=300,offset=offset))
            assert int(page["count"])==n,"page count drift"
            data=page["results"]
            assert len(data)==min(300,n-offset),"incomplete page"
            for x in data:
                k=x.get("key")
                assert isinstance(k,int) and k not in seen
                assert x.get("speciesKey")==key and x.get("basisOfRecord")=="PRESERVED_SPECIMEN"
                assert x.get("occurrenceStatus") in ("PRESENT","DETECTED")
                assert isinstance(x.get("year"),int) and a<=x["year"]<=b
                seen.add(k)
                # Do not retain collector name, catalogue details or media.
                rows.append({k:x.get(k) for k in ("key","datasetKey","license","speciesKey","year","month","day",
                    "decimalLatitude","decimalLongitude","coordinateUncertaintyInMeters","hasGeospatialIssues",
                    "basisOfRecord","occurrenceStatus","countryCode","establishmentMeans","degreeOfEstablishment")})
            if offset+len(data)==n:assert page.get("endOfRecords") is True
        print("complete public window",a,b,n,flush=True)
    assert len(rows)==sum(x["coordinate_filtered"] for x in counts)
    return rows,counts

def clock(years):
    a=sorted(set(years))
    if len(a)<3:return "insufficient"
    if a[2]<1950:return "early"
    if a[0]>=1950:return "late"
    return "ambiguous"

def public_events(rows,name,authority):
    from analysis.v4.native_range_status import classify_roster
    reason=Counter();events={};fingerprint=hashlib.sha256()
    dataset=Counter();license=Counter()
    for r in sorted(rows,key=lambda x:x["key"]):
        fingerprint.update(json.dumps(r,sort_keys=True,separators=(",",":")).encode()+b"\n")
        dataset[str(r.get("datasetKey") or "(missing)")]+=1
        license[str(r.get("license") or "(missing)")]+=1
        lat,lon=r["decimalLatitude"],r["decimalLongitude"]
        if not all(isinstance(z,(float,int)) and math.isfinite(z) for z in (lat,lon)) or abs(lat)>86 or abs(lon)>180 or (lat==0 and lon==0) or r["hasGeospatialIssues"] is True:
            reason["coordinate_invalid"]+=1;continue
        if any(str(r.get(k) or "").upper() in ("CULTIVATED","CAPTIVE","MANAGED") for k in ("establishmentMeans","degreeOfEstablishment")):
            reason["explicit_cultivation"]+=1;continue
        u=r["coordinateUncertaintyInMeters"]
        if u is not None and (not isinstance(u,(float,int)) or not math.isfinite(u) or not 0<=u<=25000):
            reason["uncertainty_invalid_or_above_25km"]+=1;continue
        k=(r["year"],r["month"] or 0,r["day"] or 0,round(lat,2),round(lon,2))
        events[k]=events.get(k,False) or u is not None
        reason["eligible_record_rows"]+=1
    data=[]
    for i,((y,m,d,lat,lon),known) in enumerate(sorted(events.items())):
        data.append(dict(obs_id=str(i),taxon_name=name,latitude=lat,longitude=lon,year=y,
                         known=known,coordinate_usable_for_environment=True,obscured=False,captive=False))
    if not data:raise ValueError("no eligible public specimen events")
    f=classify_roster(pd.DataFrame(data),authority)
    # Use only geometry/range labels, never classify specimen wildness by placeholder flags.
    f=f.rename(columns={"native_range_status":"range_state","tdwg_level3_code":"region"})
    x,y=PROJECT.transform(f.longitude.to_numpy(),f.latitude.to_numpy())
    assert np.isfinite(x).all() and np.isfinite(y).all()
    f["x"]=x;f["y"]=y
    receipt=dict(source_rows=len(rows),event_rows=len(f),known_accuracy_events=int(f.known.sum()),
                 duplicates_removed=reason["eligible_record_rows"]-len(f),
                 quality_counts=dict(reason),dataset_counts=dict(dataset),license_counts=dict(license),
                 snapshot_sha256=fingerprint.hexdigest(),
                 range_events={str(k):int(v) for k,v in f.range_state.value_counts().items()})
    assert sum(receipt["range_events"].values())==len(f)
    return f,receipt

def grid(f):
    out=[];regions=[]
    for quality in QUALITIES:
        g=f if quality=="all_eligible" else f[f.known]
        for (rs,reg),z in g.groupby(["range_state","region"],dropna=False):
            for a,b in WINDOWS:
                q=z[z.year.between(a,b)]
                regions.append(dict(quality=quality,range_state=rs,region=reg,start=a,end=b,
                                    events=len(q),distinct_years=q.year.nunique()))
        for grain in GRAINS:
            z=g.copy()
            z["gx"]=np.floor(z.x/(grain*1000)).astype(int)
            z["gy"]=np.floor(z.y/(grain*1000)).astype(int)
            for (rs,reg,gx,gy),v in z.groupby(["range_state","region","gx","gy"],dropna=False):
                years=sorted(set(v.year));q=clock(years)
                out.append(dict(quality=quality,grain=grain,range_state=rs,region=reg,gx=gx,gy=gy,
                                events=len(v),distinct_years=len(years),first=years[0],
                                third=years[2] if len(years)>=3 else None,last=years[-1],
                                documentation=q,parent_x=int(gx)//(200//grain),parent_y=int(gy)//(200//grain)))
    return pd.DataFrame(out),pd.DataFrame(regions)

def polygon(k):
    a,b=k;size=200000
    x0,y0=a*size,b*size;x1,y1=x0+size,y0+size
    wx,_=PROJECT.transform(180.,0.);_,wy=PROJECT.transform(0.,89.99999)
    x0=max(-wx,x0);x1=min(wx,x1);y0=max(-wy,y0);y1=min(wy,y1)
    lo,la=BACK.transform(x0,y0);hi,ha=BACK.transform(x1,y1)
    lo=max(-180.,lo);hi=min(180.,hi)
    assert -180<=lo<hi<=180 and -90<=la<ha<=90
    return "POLYGON (("+", ".join(f"{a:.10f} {b:.10f}" for a,b in ((lo,la),(hi,la),(hi,ha),(lo,ha),(lo,la)))+"))"

def collecting_reference(api,key,tab):
    q=tab[tab.documentation.isin(["early","late"])&tab.range_state.isin(["native","introduced"])]
    ids=sorted(set(zip(q.parent_x,q.parent_y)))
    result=[]
    if len(ids)>MAX_REFERENCE_CELLS:
        return pd.DataFrame(columns=["parent_x","parent_y","family_pre1950","family_post1949"]),"budget_exceeded"
    for j,(a,b) in enumerate(ids):
        p=dict(params(key,family=True),geometry=polygon((a,b)),year="1800,2017",limit=0,facet="year",facetLimit=300)
        z=api.get("occurrence/search",p);n=int(z["count"])
        f=[v for v in z.get("facets",[]) if v.get("field","").upper()=="YEAR"]
        assert len(f)==1 or n==0
        ys={}
        for v in f[0].get("counts",[]) if f else []:
            y=int(v["name"]);assert 1800<=y<=2017 and y not in ys
            ys[y]=int(v["count"])
        assert sum(ys.values())==n,"incomplete family year facet"
        early=sum(v for y,v in ys.items() if y<1950)
        result.append(dict(parent_x=a,parent_y=b,family_pre1950=early,family_post1949=n-early))
        if (j+1)%50==0:print("family reference",j+1,len(ids),flush=True)
    return pd.DataFrame(result,columns=["parent_x","parent_y","family_pre1950","family_post1949"]),"complete"

def run(species):
    from analysis.v4.native_introduced_opportunity import authority_source
    auth=authority_source((ROOT/"temp/authority350.zip").read_bytes())
    api=APIClient();name="Cirsium "+species
    key,tax=resolve(api,name,"SPECIES")
    fam,family=resolve(api,"Asteraceae","FAMILY")
    rows,counts=fetch(api,key)
    events,receipt=public_events(rows,name,auth)
    tab,regions=grid(events)
    # Full global public-only counts, all status/clock classes retained.
    family_counts,status=collecting_reference(api,fam,tab)
    tab=tab.merge(family_counts,on=["parent_x","parent_y"],how="left",validate="many_to_one")
    tab["family_support"]=(tab.family_pre1950>=30)&(tab.family_post1949>=30)
    OUT.mkdir(parents=True,exist_ok=True)
    for name_,v in (("clock_cells",tab),("regional_chronology",regions),("query_counts",pd.DataFrame(counts)),("family_reference",family_counts)):
        v.to_csv(OUT/(name_+".csv"),index=False)
    rec=dict(species=species,query_scope="global 1800-2017 before current photo period",taxonomy=tax,family_taxonomy=family,
             source=receipt,family_reference_status=status,family_cells=len(family_counts),request_log=api.log,
             rows=dict(clock_cells=len(tab),regional_chronology=len(regions),query_counts=len(counts)),
             limitations="documented specimen geography only; unknown cultivation, collection bias and historical taxonomic change")
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in rec.items() if k not in ("request_log","taxonomy","family_taxonomy","source")}),flush=True)

def self_test():
    assert clock([1900,1920,1949,2000])=="early"
    assert clock([1950,1960,1970])=="late"
    assert clock([1940,1950,1960])=="ambiguous"
    assert clock([1800,1800,1801])=="insufficient"
    f=pd.DataFrame(dict(range_state=["native"]*4,region=["X"]*4,year=[1900,1920,1949,1960],
                       x=[-1.,-1.,-1.,-1.],y=[-1.,-1.,-1.,-1.],known=[True,False,True,True]))
    g,r=grid(f)
    assert len(g)==4 and set(g.parent_x)=={-1} and set(g.parent_y)=={-1}
    assert set(g[g.quality=="all_eligible"].documentation)=={"early"}
    assert set(g[g.quality=="known_accuracy"].documentation)=={"ambiguous"}
    assert polygon((0,0)).startswith("POLYGON")
    print("PASS public clock, uncertainty, parent nesting and geographic rectangle")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--species",choices=("arvense","vulgare"));p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.species:run(a.species)
    else:p.error("species required")
