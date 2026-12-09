"""Outcome-blind public RESOLVE 2017 source and local polygon assignment.
No observation coordinates sent to external endpoints. No nearest-polygon
imputation. A failed source gate leaves climate/geographic controls intact.
"""
import argparse,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import shapely
from shapely.strtree import STRtree
URL="https://storage.googleapis.com/teow2016/Ecoregions2017.zip"
CITATION="Dinerstein et al. 2017, doi:10.1093/biosci/bix014, RESOLVE Ecoregions 2017, CC BY 4.0"
COLS=("ECO_ID","BIOME_NUM","REALM")
REALMS={"AN","AT","AU","IM","NA","NT","OC","PA"}
MISSING="UNASSIGNED"

def load(path):
    import geopandas as gp
    f=gp.read_file(path)
    cols={str(c).upper():c for c in f.columns}
    if not set(COLS)<=set(cols):raise ValueError("missing RESOLVE schema columns")
    if f.crs is None:raise ValueError("missing polygon CRS")
    f=f.to_crs(4326)
    f=f.rename(columns={cols[k]:k for k in COLS})
    f["BIOME_NUM"]=pd.to_numeric(f.BIOME_NUM,errors="coerce")
    f["ECO_ID"]=pd.to_numeric(f.ECO_ID,errors="coerce")
    f["REALM"]=f.REALM.astype(str).str.strip().str.upper()
    # Non-terrestrial special polygons (water, ice, undefined) are not
    # assigned to the 14 terrestrial biomes. Count them explicitly.
    ok=f.BIOME_NUM.between(1,14)&f.ECO_ID.notna()&f.REALM.isin(REALMS)
    d=f.loc[ok,[*COLS,"geometry"]].copy()
    n=int(d.ECO_ID.nunique());b=int(d.BIOME_NUM.nunique());r=int(d.REALM.nunique())
    meta=dict(source_rows=len(f),terrestrial_rows=len(d),excluded_special_rows=int((~ok).sum()),
              eco_ids=n,biomes=b,realms=r,source_columns=list(cols))
    if n!=846 or b!=14 or r<7 or r>8:
        raise ValueError("RESOLVE terrestrial count gate: "+json.dumps(meta))
    d["ECO_ID"]=d.ECO_ID.astype(int).astype(str)
    d["BIOME_NUM"]=d.BIOME_NUM.astype(int).astype(str)
    d["geometry"]=shapely.make_valid(d.geometry.to_numpy())
    if d.geometry.is_empty.any() or d.geometry.isna().any():raise ValueError("empty polygon")
    if d.groupby("ECO_ID")[["BIOME_NUM","REALM"]].nunique().max().max()!=1:
        raise ValueError("nonunique hierarchy per ecoregion")
    return d,meta

def acquire(root):
    root.mkdir(parents=True,exist_ok=True)
    receipt=dict(url=URL,citation=CITATION,status="NOT_AVAILABLE")
    try:
        dest=root/"Ecoregions2017.zip"
        with requests.get(URL,stream=True,timeout=(30,180)) as r:
            r.raise_for_status()
            with dest.open("wb") as f:
                for chunk in r.iter_content(1024*1024):
                    if chunk:f.write(chunk)
        h=hashlib.sha256()
        with dest.open("rb") as f:
            for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
        receipt.update(sha256=h.hexdigest(),bytes=dest.stat().st_size)
        with zipfile.ZipFile(dest) as z:
            if z.testzip() is not None:raise ValueError("CRC mismatch")
            shapes=[x for x in z.namelist() if x.lower().endswith(".shp")]
            if len(shapes)!=1:raise ValueError("expected one shapefile")
            # Extract only components of that public shapefile, flatten path.
            base=Path(shapes[0]).stem
            for name in z.namelist():
                p=Path(name)
                if p.stem==base and p.suffix.lower() in (".shp",".dbf",".shx",".prj",".cpg"):
                    (root/p.name).write_bytes(z.read(name))
            shp=root/Path(shapes[0]).name
        d,meta=load(shp)
        receipt.update(meta,status="SOURCE_GATE_PASSED",shapefile=shp.name,
                       source_identity="downloaded public version; SHA recorded, not prior pinned hash")
    except Exception as ex:
        receipt.update(status="SOURCE_GATE_FAILED",error=type(ex).__name__+": "+str(ex)[:400])
    (root/"source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("ecoregion source gate",receipt,flush=True)

def assign(frame,root):
    p=root/"source_receipt.json"
    receipt=json.loads(p.read_text()) if p.exists() else dict(status="NOT_AVAILABLE")
    result=np.full((len(frame),3),MISSING,dtype=object)
    if receipt["status"]!="SOURCE_GATE_PASSED":return result,receipt
    d,meta=load(root/receipt["shapefile"])
    tree=STRtree(d.geometry.to_numpy())
    attrs=d[list(COLS)].astype(str).to_numpy()
    ambiguous=0;matched=0
    for j in range(0,len(frame),20000):
        f=frame.iloc[j:j+20000]
        pts=shapely.points(f.longitude.to_numpy(float),f.latitude.to_numpy(float))
        a,b=tree.query(pts,predicate="within")
        if len(a)==0:continue
        ix=np.argsort(a,kind="stable");a,b=a[ix],b[ix]
        u,start,count=np.unique(a,return_index=True,return_counts=True)
        for k,h,n in zip(u,start,count):
            rows=np.unique(attrs[b[h:h+n]],axis=0)
            if len(rows)==1:result[j+k]=rows[0];matched+=1
            else:ambiguous+=1
    return result,dict(**receipt,observations=len(frame),assigned=matched,
                       ambiguous=ambiguous,unassigned=len(frame)-matched,
                       assignment="within polygons, no nearest imputation")

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--acquire",type=Path,required=True)
    a=ap.parse_args();acquire(a.acquire)
