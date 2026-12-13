"""Fixed public-only GLAD 2020 forest-height availability test.
No occurrence data, authentication, or alternate route. 30 m woody height, not
understory or full vertical structure. Published directory + bytes/geometry receipt.
"""
import hashlib,json,re,time
from pathlib import Path
import requests
import numpy as np
import rasterio
from rasterio.windows import Window

BASE="https://gladxfer.umd.edu/users/Potapov/GLCLUC2020/Forest_height_2020/"
SITES=(("central_europe","2020_50N_010E.tif",15.5,48.5),
       ("great_plains","2020_50N_110W.tif",-100.5,40.5),
       ("southern_australia","2020_30S_140E.tif",147.5,-35.5))
OUT=Path("work/public/glad_height_readiness")
CAP=450_000_000

def fetch_tile(name,path):
    h=hashlib.sha256();n=0;start=time.monotonic()
    with requests.get(BASE+name,stream=True,headers={"Accept-Encoding":"identity"},timeout=(30,90)) as r:
        if r.status_code!=200:return {"status":"http_failure","http_status":r.status_code}
        size=int(r.headers.get("Content-Length",0))
        if size>CAP:return {"status":"size_cap","bytes":size}
        with path.open("wb") as f:
            for b in r.iter_content(1024*1024):
                n+=len(b)
                if n>CAP or time.monotonic()-start>240:raise ValueError("bounded_download_gate")
                h.update(b);f.write(b)
        if size and n!=size:raise ValueError("length_mismatch")
        return {"status":"downloaded","bytes":n,"sha256":h.hexdigest(),"etag":r.headers.get("ETag"),
                "last_modified":r.headers.get("Last-Modified")}

def sample(path,x,y):
    with rasterio.open(path) as z:
        assert z.count==1 and z.crs.to_epsg()==4326
        assert z.dtypes[0]=="uint8"
        np.testing.assert_allclose(z.res,[.00025,.00025],rtol=0,atol=1e-8)
        assert z.bounds.left<=x<z.bounds.right and z.bounds.bottom<y<=z.bounds.top
        row,col=z.index(x,y)
        a=z.read(1,window=Window(col-5,row-5,11,11),masked=True)
        raw=a.compressed().astype(float)
        # Record the raw code distribution. Do not assume every non-height code
        # is missing; exact product codebook required before empirical sampling.
        values,counts=np.unique(raw,return_counts=True)
        return {"shape":[z.height,z.width],"resolution":list(z.res),"bounds":list(z.bounds),
           "crs":str(z.crs),"dtype":z.dtypes[0],"nodata":None if z.nodata is None else float(z.nodata),
           "valid_pixels":int(len(raw)),"raw_codes":{str(int(v)):int(c) for v,c in zip(values,counts)}}

def main():
    OUT.mkdir(parents=True,exist_ok=False)
    report={"source":BASE,"reference":"10.3389/frsen.2022.856903","private_data_used":False,"results":[]}
    try:
        r=requests.get(BASE,timeout=(20,60));r.raise_for_status()
        assert len(r.content)<2_000_000
        names=set(re.findall(r'href="(2020_\d{2}[NS]_\d{3}[EW]\.tif)"',r.text))
        assert 150<len(names)<700
        report.update(index_sha256=hashlib.sha256(r.content).hexdigest(),tile_count=len(names))
        for site,name,x,y in SITES:
            row={"site":site,"tile":name};report["results"].append(row)
            assert name in names
            path=OUT/"temp.tif"
            try:
                row.update(fetch_tile(name,path))
                if row["status"]=="downloaded":
                    row.update(sample(path,x,y));row["status"]="sample_read" if row["valid_pixels"] else "sample_all_missing"
                elif row.get("http_status") in (401,403,429):break
            except Exception as e:row.update(status="sample_failed",error_type=type(e).__name__)
            finally:path.unlink(missing_ok=True)
        report["status"]="public_samples_complete" if len(report["results"])==3 and all(v["status"]=="sample_read" for v in report["results"]) else "public_readiness_incomplete"
    except Exception as e:report.update(status="public_readiness_incomplete",error_type=type(e).__name__)
    (OUT/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False),flush=True)

if __name__=="__main__":main()
