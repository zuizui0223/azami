"""Public-only grids; source acquisition reused from PR302 and PR295 pinned heads."""
import hashlib,json,re,shutil
from pathlib import Path
from zipfile import ZipFile
import numpy as np
ROOT=Path("work/submission")
SOIL_TEMP=ROOT/"temp"/"forest_soil"
LAND_TEMP=ROOT/"temp"/"forest_land"
PUBLIC=ROOT/"forest_public_environment"
BASE="https://files.isric.org/Soilgrids/former/2017-03-10/aggregated/5km/"
FILES={"ph":("PHIHOX_M_sl3_5km_ll.tif",10.),"clay":("CLYPPT_M_sl3_5km_ll.tif",1.)}
CROP="https://glad.geog.umd.edu/Potapov/Global_Crop/Data/Global_cropland_3km_2019.tif"
BUILT="https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/GHS_BUILT_S_GLOBE_R2023A/GHS_BUILT_S_E2020_GLOBE_R2023A_54009_1000/V1-0/GHS_BUILT_S_E2020_GLOBE_R2023A_54009_1000_V1_0.zip"
PIN={"ph":"70a3adadd57c01827d1daf177790ad0880bfd6f9de64d33279641b9a32eb1c58",
"clay":"21f5b3eb47bfdf4048f320956763e1fb02a4a0e85304361edf618940619c5c41",
"crop":"8c816f54d856c3d130e2d761f17725dea858972bd265e71cc6534ea2833bd89f",
"built":"d61ce2e88cf7441b062c0fbd9624c98618c682f4f6bee5522663669d4cd11fe0"}
TOL=1e-8
def soil_prepare():
    import requests,rasterio
    from rasterio.transform import from_origin
    from rasterio.warp import reproject,Resampling
    SOIL_TEMP.mkdir(parents=True,exist_ok=True)
    # The official inventory is a gate, not an outcome-dependent choice of source.
    r=requests.get(BASE+"checksum.sha256.txt",timeout=(25,120));r.raise_for_status()
    manifest=r.content
    assert len(manifest)<1_000_000
    table={}
    for line in manifest.decode("utf-8-sig").splitlines():
        m=re.match(r"^([a-fA-F0-9]{64})\s+\*?(.+?)\s*$",line)
        if m:
            name=Path(m[2]).name
            if name in table:assert table[name]==m[1].lower()
            table[name]=m[1].lower()
    rec=dict(source="SoilGrids 2017-03-10 aggregated 5km standard depth 15cm",manifest_url=BASE+"checksum.sha256.txt",
             manifest_sha256=hashlib.sha256(manifest).hexdigest(),layers={})
    grids=[]
    for key,(name,div) in FILES.items():
        assert name in table,("missing official hash",name)
        q=SOIL_TEMP/name
        r=requests.get(BASE+name,timeout=(30,180));r.raise_for_status()
        assert 100_000<len(r.content)<100_000_000
        sha=hashlib.sha256(r.content).hexdigest()
        assert sha==table[name]==PIN[key],("pinned or official checksum mismatch",name)
        q.write_bytes(r.content)
        with rasterio.open(q) as src:
            assert src.count==1 and src.crs is not None and src.crs.to_epsg()==4326
            assert 0.03<=src.res[0]<=0.06 and 0.03<=src.res[1]<=0.06
            assert src.nodata is not None
            a=src.read(1,masked=True).astype(float)
            x=a.compressed()
            assert len(x)>100_000 and np.isfinite(x).all()
            assert (x.min()>=0 and x.max()<= (140 if key=="ph" else 100))
            # Official legacy pH index is pH*10, clay is mass percent.
            if key=="ph":assert 30<=np.median(x)<=90 and x.max()>14
            else:assert 0<np.median(x)<60
            dest=np.full((360,720),np.nan,dtype=np.float32)
            reproject(source=rasterio.band(src,1),destination=dest,src_transform=src.transform,src_crs=src.crs,
                src_nodata=src.nodata,dst_transform=from_origin(-180,90,.5,.5),dst_crs="EPSG:4326",
                dst_nodata=np.nan,resampling=Resampling.average,num_threads=2)
            dest=dest.astype(float)/div
            ok=np.isfinite(dest)
            assert ok.sum()>10000 and np.min(dest[ok])>=0 and np.max(dest[ok])<=(14 if key=="ph" else 100)
            rec["layers"][key]=dict(url=BASE+name,sha256=sha,official_sha256=table[name],bytes=q.stat().st_size,
                crs=str(src.crs),resolution=list(src.res),shape=[src.height,src.width],nodata=float(src.nodata),
                source_range=[float(x.min()),float(x.max())],source_median=float(np.median(x)),unit_divisor=div,
                valid_source_pixels=int(len(x)),grid_valid_cells=int(ok.sum()),grid_range=[float(dest[ok].min()),float(dest[ok].max())])
        grids.append(dest)
    rec["joint_grid_valid_cells"]=int(np.isfinite(grids[0]+grids[1]).sum())
    assert rec["joint_grid_valid_cells"]>10000
    np.savez_compressed(SOIL_TEMP/"soil_grid.npz",ph=grids[0],clay=grids[1])
    rec["grid_sha256"]=hashlib.sha256((SOIL_TEMP/"soil_grid.npz").read_bytes()).hexdigest()
    (SOIL_TEMP/"source_receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(json.dumps(rec),flush=True)


def download(url,path,limit):
    import requests
    h=hashlib.sha256();n=0
    with requests.get(url,stream=True,timeout=(30,180)) as r:
        r.raise_for_status()
        with path.open("wb") as f:
            for c in r.iter_content(1024*1024):
                n+=len(c);assert n<=limit
                h.update(c);f.write(c)
        final=r.url
    assert n>10000
    return dict(url=url,final_url=final,bytes=n,sha256=h.hexdigest())

def aggregate(path,kind):
    import rasterio
    from rasterio.warp import reproject,Resampling
    from rasterio.transform import from_origin
    with rasterio.open(path) as s:
        assert s.count==1 and s.crs is not None
        if kind=="crop":
            assert s.crs.to_epsg()==4326 and np.allclose(s.res,[.025,.025],atol=1e-6)
            scale=100.
        else:
            assert s.crs.is_projected and np.allclose(s.res,[1000,1000],atol=.1)
            assert s.nodata==4294967295
            scale=1e6
        # Check actual raster values across every block, excluding metadata nodata.
        low=np.inf;high=-np.inf;valid=0
        for _,win in s.block_windows(1):
            a=s.read(1,window=win,masked=True).compressed()
            if a.size:
                low=min(low,float(a.min()));high=max(high,float(a.max()));valid+=a.size
        assert valid>0 and 0<=low<=high<=scale
        v=np.full((360,720),np.nan,dtype=np.float32)
        with rasterio.Env(CHECK_WITH_INVERT_PROJ="YES",GDAL_CACHEMAX=256*1024*1024):
            reproject(source=rasterio.band(s,1),destination=v,src_transform=s.transform,src_crs=s.crs,
                src_nodata=s.nodata,dst_transform=from_origin(-180,90,.5,.5),dst_crs="EPSG:4326",
                dst_nodata=np.nan,resampling=Resampling.average,num_threads=2,warp_mem_limit=256)
        v=v.astype(float)/scale
        ok=np.isfinite(v);assert ok.sum()>10000 and v[ok].min()>=-TOL and v[ok].max()<=1+TOL
        return v,dict(crs=str(s.crs),shape=[s.height,s.width],resolution=list(s.res),nodata=s.nodata,
            dtype=s.dtypes[0],valid_source_pixels=int(valid),raw_range=[low,high],
            valid_grid_cells=int(ok.sum()),aggregated_range=[float(v[ok].min()),float(v[ok].max())],
            transform=list(s.transform),unit_divisor=scale)

def land_prepare():
    LAND_TEMP.mkdir(parents=True,exist_ok=True)
    crop=LAND_TEMP/"crop.tif";built=LAND_TEMP/"built.zip";tif=LAND_TEMP/"built.tif"
    rec={"crop":download(CROP,crop,400_000_000),"built":download(BUILT,built,600_000_000)}
    for key in ("crop","built"):
        assert rec[key]["sha256"]==PIN[key],("pinned source mismatch",key)
    with ZipFile(built) as z:
        assert z.testzip() is None
        names=[n for n in z.namelist() if n.lower().endswith(".tif")]
        assert len(names)==1 and "GHS_BUILT_S_E2020" in names[0]
        info=z.getinfo(names[0]);assert info.file_size<5_000_000_000
        with z.open(info) as src,tif.open("wb") as dst:shutil.copyfileobj(src,dst)
        rec["built"]["member"]=names[0];rec["built"]["member_crc32"]=f"{info.CRC:08x}"
    c,cr=aggregate(crop,"crop");b,br=aggregate(tif,"built")
    rec["crop"]["raster"]=cr;rec["built"]["raster"]=br
    # Hash the numerical analysis input, not just the downloaded archive.
    np.savez_compressed(LAND_TEMP/"grid.npz",crop=c,built=b)
    rec["grid_sha256"]=hashlib.sha256((LAND_TEMP/"grid.npz").read_bytes()).hexdigest()
    rec["joint_valid_cells"]=int((np.isfinite(c)&np.isfinite(b)).sum())
    assert rec["joint_valid_cells"]>10000
    (LAND_TEMP/"source_receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(json.dumps(rec),flush=True)


def verify():
    rec=json.loads((PUBLIC/"receipt.json").read_text())
    assert rec["pinned_source_sha256"]==PIN
    assert hashlib.sha256((PUBLIC/"grids.npz").read_bytes()).hexdigest()==rec["grid_sha256"]
    with np.load(PUBLIC/"grids.npz",allow_pickle=False) as z:
        grids=np.stack([z[k] for k in PIN])
    assert grids.shape==(4,360,720)
    assert not np.isinf(grids).any()
    for v,hi in zip(grids,[14,100,1,1]):
        assert np.isfinite(v).sum()>10000 and np.nanmin(v)>=-TOL and np.nanmax(v)<=hi+TOL
    return grids,rec

def prepare():
    import rasterio
    soil_prepare();land_prepare()
    sr=json.loads((SOIL_TEMP/"source_receipt.json").read_text())
    lr=json.loads((LAND_TEMP/"source_receipt.json").read_text())
    PUBLIC.mkdir(parents=True,exist_ok=True)
    with np.load(SOIL_TEMP/"soil_grid.npz") as s,np.load(LAND_TEMP/"grid.npz") as l:
        np.savez_compressed(PUBLIC/"grids.npz",ph=s["ph"],clay=s["clay"],crop=l["crop"],built=l["built"])
    rec=dict(pinned_source_sha256=PIN,soil=sr,land=lr,grid_sha256=hashlib.sha256((PUBLIC/"grids.npz").read_bytes()).hexdigest(),
             rasterio_version=rasterio.__version__,gdal_version=rasterio.__gdal_version__,
             prior_soil_head="d064ae858211685fe80aa5dd069d213f19ef8e5a",prior_land_head="ed5e093318c3a1831e604a4f41d526932ec1494b")
    (PUBLIC/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    grids,_=verify()
    print("public grid coverage",np.isfinite(grids).sum((1,2)).tolist(),flush=True)

def assign(lat,lon,grids):
    lat=np.asarray(lat,float);lon=np.asarray(lon,float)
    ok=np.isfinite(lat)&np.isfinite(lon)&(abs(lat)<=90)&(abs(lon)<=180)
    out=np.full((len(lat),4),np.nan)
    row=np.clip(np.floor((90-lat[ok])*2).astype(int),0,359)
    col=np.clip(np.floor(((lon[ok]+180)%360)*2).astype(int),0,719)
    out[ok]=grids[:,row,col].T
    return out

if __name__=="__main__":prepare()
