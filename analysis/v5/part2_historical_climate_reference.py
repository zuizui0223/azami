"""Fixed historical climatology and spatial collecting-reference comparison.
All calculations are conditional on the documented focal-location frame.
No historical weather, abundance, arrival dates, or phenotype model.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import subprocess
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.spatial.distance import cdist

from analysis.v5.native_pca_env_fullcoverage import acquire_verified_source, sample_original_pixels
from analysis.v4.native_cached_climate import VARIABLES
from part2_historical_herbarium_spread import (
    APIClient, params, get_records, SPECIES, BACKBONE, PROJECT, cell, write_csv,
)
from part2_historical_herbarium_geometry_replay import (
    read_inventory, prepare_replay,
)

OUT=Path("work/public_historical_climate")
WORK=Path("work/temporary_historical_climate")
GRAIN=200000
MAX_CELLS=450
MIN_FAMILY=20
MIN_EVENTS=30
MIN_CELLS=8
H=.5
BACK=Transformer.from_crs("EPSG:6933","EPSG:4326",always_xy=True)
GEOMETRY={
    "US":(16372586178,"b1b4560df4d28f2a22945227bb10812e198fccfdd4900a3e3df3d8e608e46d8c"),
    "AU":(16372766650,"6284a691e8f20a4e233d08871ad465f7488c997b6017583c3db3a307acafcf05"),
}
SCOPE={"US":SPECIES,"AU":(SPECIES[1],)}
START={"US":1875,"AU":1900}

def require(test,reason):
    if not bool(test):raise ValueError(reason)

def norm(w):
    w=np.asarray(w,float)
    require(np.isfinite(w).all() and (w>=0).all() and w.sum()>0,"invalid mass")
    return w/w.sum()

def ess(w):
    w=norm(w);return float(1/(w@w))

def read_geometry(country):
    aid,sha=GEOMETRY[country]
    raw=subprocess.check_output(["gh","api",f"repos/zuizui0223/azami/actions/artifacts/{aid}/zip"],timeout=120)
    require(hashlib.sha256(raw).hexdigest()==sha,"geometry archive digest mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,"geometry CRC mismatch")
        rec=json.loads(z.read("receipt.json"));meta=json.loads(z.read("record_inventory.json"))
        tab=pd.read_csv(z.open("geography.csv"))
    require(rec["country"]==country,"wrong geometry country")
    return rec,meta,tab

def source(api,country):
    r,t,annual=read_inventory(country)
    old,met,tab=read_geometry(country)
    events={};audit={}
    for sp in SPECIES:
        q=r["sources"][sp+"|georeferenced"]
        require(q["status"]=="counts_complete" and q["complete"],"original annual support absent")
        require(old["sources"][sp]["status"]=="complete","original geometry incomplete")
        total=int(q["count"]);key=int(t[sp]["accepted_key"])
        yr={int(a["year"]):int(a["count"]) for a in annual if a["taxon"]==sp and a["scope"]=="georeferenced"}
        require(set(yr)==set(range(1800,2025)) and sum(yr.values())==total,"original year roster changed")
        raw,status=get_records(api,params(key,country,True),total)
        require(status=="complete" and raw is not None,"focal coordinates unavailable")
        require(Counter(x["year"] for x in raw)==Counter({y:n for y,n in yr.items() if n}),"annual counts changed")
        ev,m=prepare_replay(raw,key,country)
        require(m["snapshot_sha256"]==met[sp]["snapshot_sha256"],"historical source fingerprint changed")
        for k in ("event_rows","known_accuracy_event_rows","source_rows","approximate_duplicates_removed"):
            require(m[k]==met[sp][k],"historical event roster changed")
        for qual in ("all_eligible","known_accuracy"):
            v=[e for e in ev if qual=="all_eligible" or e[-1]]
            for grain in (100,200):
                oldn=tab[(tab.taxon==sp)&(tab.quality==qual)&(tab.grain_km==grain)&(tab.end==2024)]
                require(len(oldn)==1 and len({cell(e,grain*1000) for e in v})==int(oldn.cumulative_documented_cells.iloc[0]),"historical cell roster changed")
        events[sp]=ev
        audit[sp]={k:m[k] for k in ("source_rows","event_rows","known_accuracy_event_rows","snapshot_sha256")}
    return events,int(t["Asteraceae"]["accepted_key"]),audit,annual

def polygon(key):
    a,b=key
    xmin,ymin=a*GRAIN,b*GRAIN;xmax,ymax=xmin+GRAIN,ymin+GRAIN
    wx,_=PROJECT.transform(180.,0.);_,wy=PROJECT.transform(0.,89.99999)
    xmin=max(-wx,xmin);xmax=min(wx,xmax)
    ymin=max(-wy,ymin);ymax=min(wy,ymax)
    require(xmin<xmax and ymin<ymax,"degenerate reference rectangle")
    lo,la=BACK.transform(xmin,ymin);hi,ha=BACK.transform(xmax,ymax)
    lo=max(-180.,lo);hi=min(180.,hi)
    require(-180<=lo<hi<=180 and -90<=la<ha<=90,"invalid inverse rectangle")
    points=((lo,la),(hi,la),(hi,ha),(lo,ha),(lo,la))
    return "POLYGON (("+", ".join(f"{x:.10f} {y:.10f}" for x,y in points)+"))"

def reference(api,country,key,ids,starts,annual):
    require(0<len(ids)<=MAX_CELLS,"reference cell count exceeds fixed budget")
    counts=np.zeros((len(starts),len(ids)),dtype=np.int64)
    fingerprint=hashlib.sha256()
    for j,c in enumerate(ids):
        p=params(key,country,True,True)
        p.update(geometry=polygon(c),year="1800,2024",limit=0,facet="year",facetLimit=300)
        q=api.get("occurrence/search",p)
        f=[v for v in q.get("facets",[]) if v.get("field","").upper()=="YEAR"]
        require(len(f)==1 or int(q["count"])==0,"reference year facet absent")
        ys={}
        for v in f[0].get("counts",[]) if f else []:
            y=int(v["name"])
            require(1800<=y<=2024 and y not in ys,"reference year facet malformed")
            ys[y]=int(v["count"])
        require(sum(ys.values())==int(q["count"]),"incomplete reference year facet")
        for i,a in enumerate(starts):counts[i,j]=sum(ys.get(y,0) for y in range(a,a+25))
        fingerprint.update(json.dumps([c,sorted(ys.items())],separators=(",",":")).encode())
        if (j+1)%50==0:print(country,"verified family-cell queries",j+1,"/",len(ids),flush=True)
    original={int(a["year"]):int(a["count"]) for a in annual if a["taxon"]=="Asteraceae" and a["scope"]=="georeferenced"}
    require(set(original)==set(range(1800,2025)),"original family counts unavailable")
    # A sanity bound, not a claim of disjoint API polygon-edge treatment.
    country_counts=np.array([sum(original[y] for y in range(a,a+25)) for a in starts])
    require((counts.sum(1)<=country_counts).all(),"reference cell totals exceed original country totals")
    return counts,{"reference_cells":len(ids),"query_count":len(ids),"reference_counts_by_period":counts.sum(1).tolist(),
        "original_country_counts_by_period":country_counts.tolist(),"reference_fingerprint_sha256":fingerprint.hexdigest()}

def climate(events,ids):
    keys=sorted({(e[3],e[4]) for v in events.values() for e in v})
    require(len(keys)>0,"no focal locations")
    xy=np.array(keys)
    lon,lat=BACK.transform(xy[:,0],xy[:,1])
    # Recover the rounded .01-degree coordinate used by the archived event.
    lon=np.round(lon,2);lat=np.round(lat,2)
    x0,y0=PROJECT.transform(lon,lat)
    np.testing.assert_allclose(np.column_stack([x0,y0]),xy,rtol=0,atol=.001)
    sites=pd.DataFrame(dict(latitude=lat,longitude=lon))
    src=json.loads(Path("analysis/v4/environment_source_metadata.json").read_text())
    WORK.mkdir(parents=True,exist_ok=True);audit={}
    for var in VARIABLES:
        path,receipt=acquire_verified_source(var,src[var],WORK)
        try:
            z=sample_original_pixels(path,sites)*float(src[var]["scale"])+float(src[var]["offset"])
            sites[var]=z
            audit[var]={**receipt,"finite_unique_locations":int(np.isfinite(z).sum())}
        finally:path.unlink(missing_ok=True)
    x=sites[list(VARIABLES)].to_numpy(float)
    good=np.isfinite(x).all(1);pos={k:i for i,k in enumerate(keys)}
    ci={c:i for i,c in enumerate(ids)}
    group=np.array([ci[(math.floor(a/GRAIN),math.floor(b/GRAIN))] for a,b in keys])
    desc=np.full((len(ids),len(VARIABLES)),np.nan)
    for i in range(len(ids)):
        mask=good&(group==i)
        if mask.any():desc[i]=x[mask].mean(0)
    valid=np.isfinite(desc).all(1)
    require(valid.sum()>=MIN_CELLS,"too few complete climatic cell descriptors")
    mu=desc[valid].mean(0);sd=desc[valid].std(0)
    require(np.isfinite(sd).all() and (sd>1e-8).all(),"degenerate climatology scaling")
    return x,pos,desc,valid,mu,sd,dict(unique_locations=len(keys),complete_locations=int(good.sum()),
        complete_cells=int(valid.sum()),climate_source=audit,climatology_period="1981–2010")

def profiles(family,focal,common):
    e=np.asarray(family[:,common],float);f=np.asarray(focal[:,common],float)
    require(len(e.shape)==2 and len(e)==len(f) and e.shape==f.shape,"reference shape")
    require((e>=MIN_FAMILY).all() and e.shape[1]>0,"invalid common frame")
    e=e/e.sum(1,keepdims=True);q=norm(e.min(0))
    p=[];std=[];g=[]
    for x,y in zip(f,e):
        if x.sum()>0:
            a=norm(x);b=norm(q*x/y)
            p.append(a);std.append(b)
            g.append(bool(len(x)>0 and x.sum()>=MIN_EVENTS and (x>0).sum()>=MIN_CELLS and ess(q)>=MIN_CELLS and ess(b)>=MIN_CELLS))
        else:
            p.append(None);std.append(None);g.append(False)
    return e,q,p,std,g

def moments(x,w,mu,sd):
    w=norm(w);m=w@x;var=w@((x-m)**2);trace=float((var/(sd*sd)).sum())
    out=dict(trace_standardized=trace,expected_squared_distance=2*trace,effective_mass=ess(w))
    for j,v in enumerate(VARIABLES):
        out[v+"_mean"]=float(m[j]);out[v+"_sd"]=float(np.sqrt(var[j]))
    return out

def discrepancy(a,b,K):
    d=a-b;z=float(d@K@d)
    require(z>=-1e-10,"negative kernel discrepancy beyond roundoff")
    return max(0.,z)

def evaluate(country,events,ids,starts,family,x,pos,desc,valid,mu,sd):
    ci={c:i for i,c in enumerate(ids)}
    common=valid&(family>=MIN_FAMILY).all(0)
    effects=[];comparisons=[];support=[];gates=[]
    for sp in SCOPE[country]:
        for quality in ("all_eligible","known_accuracy"):
            ev=[e for e in events[sp] if quality=="all_eligible" or e[-1]]
            focal=np.zeros_like(family)
            for i,a in enumerate(starts):
                q=[e for e in ev if a<=e[0]<=a+24]
                for e in q:focal[i,ci[cell(e,GRAIN)]]+=1
                v=np.array([pos[(e[3],e[4])] for e in q],int)
                z=x[v];z=z[np.isfinite(z).all(1)]
                info=dict(taxon=sp,quality=quality,start=a,end=a+24)
                support.append(dict(**info,events=len(q),complete_point_climate=len(z),
                    complete_cell_events=int(focal[i,valid].sum()),common_frame_events=int(focal[i,common].sum()),
                    common_focal_cells=int((focal[i,common]>0).sum()),common_reference_cells=int(common.sum())))
                if len(z):effects.append(dict(**info,profile="point_raw",**moments(z,np.ones(len(z)),mu,sd)))
                if focal[i,valid].sum():effects.append(dict(**info,profile="cell_raw_full",**moments(desc[valid],focal[i,valid],mu,sd)))
            # Full-frame cell comparison without standardization, separately labelled.
            z=desc[valid];k=np.exp(-cdist((z-mu)/sd,(z-mu)/sd,"sqeuclidean")/(2*H*H))
            mass=[norm(v) if v.sum()>0 else None for v in focal[:,valid]]
            for a,b,label in [(i,i+1,"adjacent") for i in range(len(starts)-1)]+[(0,len(starts)-1,"first_last")]:
                u,v=mass[a],mass[b]
                if u is None or v is None:continue
                comparisons.append(dict(taxon=sp,quality=quality,profile="cell_raw_full",comparison=label,
                    first_start=starts[a],second_start=starts[b],mmd2=discrepancy(u,v,k),
                    geographic_mass_overlap=float(np.minimum(u,v).sum()),
                    trace_difference=moments(z,v,mu,sd)["trace_standardized"]-moments(z,u,mu,sd)["trace_standardized"]))
            if not common.any():
                gates.append(dict(taxon=sp,quality=quality,status="no_common_frame",common_reference_cells=0))
                continue
            e,q,raw,std,passed=profiles(family,focal,common)
            gate=all(passed);Z=desc[common];K=np.exp(-cdist((Z-mu)/sd,(Z-mu)/sd,"sqeuclidean")/(2*H*H))
            gates.append(dict(taxon=sp,quality=quality,status="complete" if gate else "insufficient_support",
                common_reference_cells=int(common.sum()),reference_ess=ess(q),period_gates=passed,
                standardized_ess_by_period=[ess(v) if v is not None else None for v in std]))
            modes={"family_reference":list(e),"cell_raw_common":raw}
            if gate:modes["cell_effort_standardized"]=std
            for mode,mass in modes.items():
                for i,(a,w) in enumerate(zip(starts,mass)):
                    if w is None:continue
                    effects.append(dict(taxon=sp,quality=quality,start=a,end=a+24,profile=mode,**moments(Z,w,mu,sd)))
                pairs=[(i,i+1,"adjacent") for i in range(len(starts)-1)]+[(0,len(starts)-1,"first_last")]
                for a,b,label in pairs:
                    u,v=mass[a],mass[b]
                    if u is None or v is None:continue
                    comparisons.append(dict(taxon=sp,quality=quality,profile=mode,comparison=label,
                        first_start=starts[a],second_start=starts[b],mmd2=discrepancy(u,v,K),
                        geographic_mass_overlap=float(np.minimum(u,v).sum()),
                        trace_difference=moments(Z,v,mu,sd)["trace_standardized"]-moments(Z,u,mu,sd)["trace_standardized"]))
    return effects,comparisons,support,gates

def self_test():
    # Only collection effort changes: true relative specimen share constant.
    n=10
    e=np.array([[100]*n,[200]*5+[400]*5])
    f=e//10
    v,q,p,s,g=profiles(e,f,np.ones(n,bool))
    np.testing.assert_allclose(s[0],s[1],atol=1e-12)
    require(not np.allclose(p[0],p[1]),"synthetic raw signal absent")
    require(all(g),"synthetic gate")
    z=np.arange(n)[:,None].astype(float);K=np.exp(-cdist(z,z,"sqeuclidean")/(2*H*H))
    require(discrepancy(s[0],s[1],K)<1e-12,"reference-only null failed")
    f[0]=0
    require(not profiles(e,f,np.ones(n,bool))[-1][0],"zero support passed")
    require(polygon((-10,10)).startswith("POLYGON"),"rectangle invalid")
    print("PASS reference composition null, missing support, climate kernel and polygon contracts")

def main(country):
    OUT.mkdir(parents=True,exist_ok=True)
    api=APIClient();events,key,src,annual=source(api,country)
    ids=sorted({cell(e,GRAIN) for v in events.values() for e in v})
    starts=list(range(START[country],2025,25))
    family,ref=reference(api,country,key,ids,starts,annual)
    x,pos,desc,valid,mu,sd,cl=climate(events,ids)
    e,c,s,g=evaluate(country,events,ids,starts,family,x,pos,desc,valid,mu,sd)
    for name,rows in (("effects",e),("comparisons",c),("support",s)):
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False)
    rec=dict(country=country,status="COMPLETE_DESCRIPTIVE",source=src,reference=ref,climate=cl,
        gates=g,period_starts=starts,grain_km=200,api_response_count=len(api.log),
        rows=dict(effects=len(e),comparisons=len(c),support=len(s)),
        historical_weather=False,causal_effort_correction=False,phenotype_analysis=False,
        frame="ever-documented focal 200km cells",aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print(json.dumps(dict(country=country,gates=g,rows=rec["rows"]),ensure_ascii=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--country",choices=list(SCOPE))
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.country:main(a.country)
    else:p.error("--country required")
