"""Public-only access gate for ETH Global Canopy Height 2020.

No occurrence data or secret is read. Fixed public test sites selected before
any outcome is seen. A 200 response to Range is not treated as range support.
No alternate credentials or endpoint if access is denied.
"""
import hashlib,json,re,sys
from pathlib import Path
from urllib.parse import urlparse,parse_qs
import numpy as np
import requests
import rasterio
from rasterio.windows import Window

INDEX="https://langnico.github.io/globalcanopyheight/assets/tile_index.html"
DOI="10.3929/ethz-b-000609802"
SITES=(("central_europe",15.5,48.5),("great_plains",-100.5,40.5),("southern_australia",147.5,-35.5))
OUT=Path("work/public/eth_canopy_readiness")
MAX_INDEX=25_000_000

def parse_index(raw):
    text=raw.decode("utf-8")
    # The official Leaflet map embeds a GeoJSON FeatureCollection in its JS.
    match=re.search(r'geo_json_[a-z0-9]+_add\((\{"bbox":.*?\})\);',text,re.S)
    assert match,"missing official GeoJSON"
    data=json.loads(match.group(1));assert data["type"]=="FeatureCollection"
    features=data["features"];assert 500<len(features)<7000
    tiles={}
    for f in features:
        x,y,X,Y=f["bbox"]
        assert X-x==3 and Y-y==3
        assert f["geometry"]["type"]=="Polygon"
        p=f["properties"];url=p["href_canopy_height"];u=urlparse(url)
        assert u.scheme=="https" and u.hostname=="libdrive.ethz.ch"
        q=parse_qs(u.query);name=p["tile_name"]
        assert q["path"]==["/3deg_cogs"] and q["files"]==[name]
        assert re.fullmatch(r"ETH_GlobalCanopyHeight_10m_2020_[NS]\d{2}[EW]\d{3}_Map\.tif",name)
        assert (x,y) not in tiles
        tiles[(x,y)]=(url,name)
    return tiles

def locate(tiles,x,y):
    k=(int(np.floor(x/3))*3,int(np.floor(y/3))*3)
    return tiles.get(k)

def probe(url):
    # Explicit range before using GDAL; stream prevents accidental full download.
    with requests.get(url,headers={"Range":"bytes=0-65535","Accept-Encoding":"identity"},
                      stream=True,timeout=(20,60)) as r:
        status=r.status_code
        if status!=206:return {"status":"range_not_available","http_status":status}
        cr=r.headers.get("Content-Range","")
        m=re.fullmatch(r"bytes 0-(\d+)/(\d+)",cr)
        if not m:return {"status":"invalid_content_range","http_status":status}
        n=int(m[1])+1;size=int(m[2])
        if not (4<=n<=65536 and size>=n):return {"status":"invalid_size"}
        b=r.raw.read(n+1)
        if len(b)!=n or b[:4] not in (b"II*\x00",b"MM\x00*",b"II+\x00",b"MM\x00+"):
            return {"status":"invalid_tiff_header","http_status":status}
        return {"status":"range_verified","http_status":status,"bytes":size,
          "prefix_sha256":hashlib.sha256(b).hexdigest(),"etag":r.headers.get("ETag"),"content_range":cr}

def read_site(url,x,y):
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",
                      GDAL_HTTP_MAX_RETRY="0",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=""):
        with rasterio.open("/vsicurl/"+url) as z:
            assert z.count==1 and z.crs and z.crs.to_epsg()==4326
            assert 0.00005<=abs(z.res[0])<=.0002 and 0.00005<=abs(z.res[1])<=.0002
            assert z.bounds.left<=x<z.bounds.right and z.bounds.bottom<y<=z.bounds.top
            rr,cc=z.index(x,y)
            arr=z.read(1,window=Window(cc-5,rr-5,11,11),masked=True)
            raw=arr.compressed().astype(float)
            return {"crs":str(z.crs),"resolution":list(z.res),"dtype":z.dtypes[0],
              "shape":[z.height,z.width],"nodata":None if z.nodata is None or not np.isfinite(z.nodata) else float(z.nodata),
              "scale":float(z.scales[0]),"offset":float(z.offsets[0]),"unit":z.units[0],
              "valid_pixels":int(len(raw)),"raw_min":float(raw.min()) if len(raw) else None,
              "raw_max":float(raw.max()) if len(raw) else None,
              "raw_median":float(np.median(raw)) if len(raw) else None}

def self_test():
    t={(15,48):("public","tile")}
    assert locate(t,15.5,48.5)==("public","tile")
    assert locate(t,14.9,48.5) is None
    assert locate({(-102,39):("a","b")},-100.5,40.5)==("a","b")
    print("PASS fixed tile lookup")

def main():
    self_test();OUT.mkdir(parents=True,exist_ok=False)
    report={"doi":DOI,"index":INDEX,"private_data_used":False,"results":[]}
    try:
        with requests.get(INDEX,stream=True,timeout=(20,60)) as r:
            r.raise_for_status();chunks=[];n=0
            for b in r.iter_content(262144):
                n+=len(b);assert n<=MAX_INDEX;chunks.append(b)
        raw=b"".join(chunks);tiles=parse_index(raw)
        report.update(index_sha256=hashlib.sha256(raw).hexdigest(),tile_count=len(tiles))
        for name,x,y in SITES:
            row={"site":name}
            report["results"].append(row)
            item=locate(tiles,x,y)
            if item is None:row["status"]="tile_missing";continue
            url,tile=item;row["tile"]=tile;row.update(probe(url))
            if row["status"]!="range_verified":
                if row.get("http_status") in (401,403,429):break
                continue
            try:
                row.update(read_site(url,x,y))
                row["status"]="sample_read" if row["valid_pixels"] else "sample_all_missing"
            except Exception as e:
                row["status"]="raster_read_failed";row["error_type"]=type(e).__name__
        report["status"]="public_samples_complete" if len(report["results"])==len(SITES) and all(x["status"]=="sample_read" for x in report["results"]) else "public_readiness_incomplete"
    except Exception as e:
        report["status"]="public_readiness_incomplete";report["error_type"]=type(e).__name__
        # Do not output an arbitrary exception containing access URLs or tokens.
    (OUT/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
