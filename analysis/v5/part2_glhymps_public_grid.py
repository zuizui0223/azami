"""Public-only GLHYMPS2 source verification and fixed cell-center extraction.

No observations, private inputs, or secrets. Original data DOI 10.5683/SP2/TTJNIU.
The publisher dictionary defines near-surface permeability, not an independent
deep-layer column. Output is sampled polygons at fixed geographic grid centers;
it is NOT an area-weighted mean, observed root-zone water, or higher resolution
measurement than the source. All ambiguous overlapping centers are masked.
"""
import argparse,hashlib,json,shutil,urllib.request,urllib.parse,zipfile
from pathlib import Path,PurePosixPath
import numpy as np

DOI="10.5683/SP2/TTJNIU"
ARCHIVE_ID=71909
ARCHIVE_BYTES=2595563951
ARCHIVE_MD5="cf80bc7a21e3ee3191cec7f3cad621e4"
DICT_ID=71773
DICT_BYTES=4375
DICT_MD5="848d528b91485faa74f4b03566338cae"
DICT_SHA="769f35d8695da03467aad5351a6708ee63a8dbd81cece6766bfc3335dd3088d8"
SOURCE="https://borealisdata.ca/api/access/datafile/"
# Full dictionary names; ESRI Shapefile permits at most ten field-name characters.
FIELDS={"log10_k_no_permafrost":"logK_Ferr_x100_INT",
        "log10_k_permafrost":"logK_Ice_x100_INT",
        "porosity":"Porosity_x100","source_flag":"GUM_K",
        "permafrost_flag":"Prmfrst","depth_to_bedrock_m":"MEAN"}

def acquire(id,path,n_expected,md5_expected):
    req=urllib.request.Request(SOURCE+str(id),headers={"User-Agent":"azami-public-hydrogeology/1.0","Accept-Encoding":"identity"})
    n=0;h=hashlib.sha256();m=hashlib.md5()
    with urllib.request.urlopen(req,timeout=90) as r,path.open("wb") as f:
        final=r.url
        while True:
            b=r.read(8*1024**2)
            if not b:break
            n+=len(b);assert n<=n_expected,"publisher size exceeded"
            h.update(b);m.update(b);f.write(b)
            if id==ARCHIVE_ID and (n-len(b))//(256*1024**2)!=n//(256*1024**2):print("public bytes acquired",n,flush=True)
    assert n==n_expected and m.hexdigest()==md5_expected,"publisher byte count or MD5 changed"
    u=urllib.parse.urlsplit(final)
    return dict(file_id=id,bytes=n,md5=m.hexdigest(),sha256=h.hexdigest(),source=SOURCE+str(id),resolved_host=u.netloc)

def field_map(names):
    out={}
    for key,long in FIELDS.items():
        candidates=[s for s in names if s.casefold() in (long.casefold(),long[:10].casefold())]
        assert len(candidates)==1,(key,long,"ambiguous or absent documented field",candidates)
        out[key]=candidates[0]
    assert len(set(out.values()))==len(FIELDS)
    return out

def unpack_shapefile(path,folder):
    with zipfile.ZipFile(path) as z:
        info=z.infolist();assert len(info)<=200 and len({m.filename for m in info})==len(info)
        for m in info:
            p=PurePosixPath(m.filename)
            assert not p.is_absolute() and ".." not in p.parts and "\\" not in m.filename
        shp=[m for m in info if not m.is_dir() and PurePosixPath(m.filename).suffix.lower()==".shp"]
        assert len(shp)==1,"require one original polygon layer"
        stem=str(PurePosixPath(shp[0].filename).with_suffix("")).casefold()
        members={PurePosixPath(m.filename).suffix.lower():m for m in info if not m.is_dir() and str(PurePosixPath(m.filename).with_suffix("")).casefold()==stem}
        assert {".shp",".shx",".dbf",".prj"}<=members.keys()
        members={ext:m for ext,m in members.items() if ext in (".shp",".shx",".dbf",".prj",".cpg")}
        total=sum(m.file_size for m in members.values())
        assert total+2*1024**3<=shutil.disk_usage(folder.parent).free,("insufficient disk for exact source",total,shutil.disk_usage(folder.parent).free)
        folder.mkdir()
        for ext,m in members.items():
            # ZipExtFile validates member CRC on complete extraction.
            with z.open(m) as f,(folder/("GLHYMPS"+ext)).open("wb") as g:shutil.copyfileobj(f,g,8*1024**2)
            assert (folder/("GLHYMPS"+ext)).stat().st_size==m.file_size
        return folder/"GLHYMPS.shp",[dict(name=m.filename,bytes=m.file_size,crc32=format(m.CRC,"08x")) for m in info],list(members)

def raster(shp,out,rec):
    from osgeo import gdal,ogr,osr
    gdal.UseExceptions();ogr.UseExceptions()
    ds=ogr.Open(str(shp),0);assert ds is not None and ds.GetLayerCount()==1
    layer=ds.GetLayer(0);srs=layer.GetSpatialRef();assert srs is not None
    target=osr.SpatialReference();target.ImportFromEPSG(4326)
    srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);target.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    rec["crs_wkt"]=srs.ExportToWkt();assert srs.IsSame(target),"unexpected source CRS; do not guess reprojection"
    definition=layer.GetLayerDefn();names=[definition.GetFieldDefn(i).GetName() for i in range(definition.GetFieldCount())]
    rec["source_fields"]=names;rec["feature_count"]=layer.GetFeatureCount();assert rec["feature_count"]>1000
    rec["source_extent"]=list(layer.GetExtent());assert ogr.GT_Flatten(layer.GetGeomType()) in (ogr.wkbPolygon,ogr.wkbMultiPolygon)
    fmap=field_map(names);rec["field_mapping"]=fmap
    for name in fmap.values():
        d=definition.GetFieldDefn(definition.GetFieldIndex(name))
        assert d.GetType() in (ogr.OFTInteger,ogr.OFTInteger64,ogr.OFTReal),(name,d.GetTypeName())
    # Use actual polygon values at centers on a 0.1-degree WGS84 grid.
    h,w=1800,3600;gt=(-180.,.1,0.,90.,0.,-.1);driver=gdal.GetDriverByName("MEM")
    def burn(field=None):
        mem=driver.Create("",w,h,1,gdal.GDT_Float64)
        mem.SetGeoTransform(gt);mem.SetProjection(target.ExportToWkt());band=mem.GetRasterBand(1)
        if field is None:
            layer.SetAttributeFilter(None);layer.ResetReading();band.Fill(0)
            ret=gdal.RasterizeLayer(mem,[1],layer,burn_values=[1],options=["MERGE_ALG=ADD"])
        else:
            # Null never becomes a legitimate zero property.
            layer.SetAttributeFilter('"'+field+'" IS NOT NULL');layer.ResetReading()
            band.Fill(-999999.);ret=gdal.RasterizeLayer(mem,[1],layer,options=["ATTRIBUTE="+field])
        assert ret==0,("rasterization failed",field,ret)
        arr=band.ReadAsArray();mem=None
        if field is None:return arr
        arr[arr==-999999.]=np.nan
        return arr
    count=burn();assert np.all(count>=0) and np.all(count==np.floor(count))
    unique=count==1
    rec["center_census"]={"total":h*w,"unique_polygon":int(unique.sum()),"overlap":int((count>1).sum()),"uncovered":int((count==0).sum())}
    raw={k:burn(v) for k,v in fmap.items()}
    layer.SetAttributeFilter(None)
    support=unique & np.isin(raw["source_flag"],[1,2])
    arrs={}
    valid= support & np.isfinite(raw["log10_k_no_permafrost"]) & (raw["log10_k_no_permafrost"]<0) & (raw["log10_k_no_permafrost"]>=-3000)
    assert valid.sum()>100000,"implausibly sparse validated terrestrial permeability support"
    for key,v in raw.items():
        if key.startswith("log10_k"):
            ok=valid&np.isfinite(v)&(v<0)&(v>=-3000);scaled=v/100
        elif key=="porosity":
            ok=valid&np.isfinite(v)&(v>=0)&(v<=100);scaled=v/100
        elif key=="depth_to_bedrock_m":
            ok=valid&np.isfinite(v)&(v>=0);scaled=v/100
        elif key=="source_flag":
            ok=valid;scaled=v
        else:
            ok=valid&np.isin(v,[0,1]);scaled=v
        a=np.full((h,w),np.nan,np.float32);a[ok]=scaled[ok]
        assert np.isfinite(a[ok]).all()
        arrs[key]=a
        print("grid",key,int(ok.sum()),flush=True)
    rec["gdal_version"]=gdal.VersionInfo()
    rec["grid"]={"shape":[h,w],"geotransform":list(gt),"crs":"EPSG:4326","method":"original polygon at cell center, reject overlap and absent source flag; no interpolation","nodata":"NaN","layers":{k:{"finite":int(np.isfinite(v).sum()),"min":float(np.nanmin(v)) if np.isfinite(v).any() else None,"max":float(np.nanmax(v)) if np.isfinite(v).any() else None} for k,v in arrs.items()}}
    q=out/"glhymps2_center_0p1deg.npz";np.savez_compressed(q,**arrs)
    rec["grid_sha256"]=hashlib.sha256(q.read_bytes()).hexdigest()
    rec["status"]="VERIFIED_PUBLIC_GRID"

def self_test():
    names=[v[:10] for v in FIELDS.values()]
    assert field_map(names)=={k:v[:10] for k,v in FIELDS.items()}
    for bad in (names[:-1],names+[FIELDS["porosity"]]):
        try:field_map(bad)
        except AssertionError:pass
        else:raise AssertionError("missing or ambiguous source field accepted")
    print("PASS strict documented field resolution and ambiguous-field rejection")

def run(work,out):
    work.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
    rec=dict(status="STARTED",doi=DOI,version="1.0",public_only=True,license="CC BY 4.0",source_layer_semantics="near-surface permeability; permafrost variants, porosity, mapped depth-to-bedrock; no independently defined deep-permeability field")
    receipt=out/"receipt.json"
    try:
        dic=out/"Readme_GLHYMPS2_0.txt"
        rec["dictionary"]=acquire(DICT_ID,dic,DICT_BYTES,DICT_MD5)
        assert rec["dictionary"]["sha256"]==DICT_SHA
        text=dic.read_text(encoding="utf-8-sig")
        assert all(v in text for v in FIELDS.values()) and "k = 10^(k/100)" in text
        rec["archive"]=acquire(ARCHIVE_ID,work/"GLHYMPS.zip",ARCHIVE_BYTES,ARCHIVE_MD5)
        shp,inventory,crc=unpack_shapefile(work/"GLHYMPS.zip",work/"source")
        rec["archive_members"]=inventory;rec["extracted_crc_checked_extensions"]=crc
        raster(shp,out,rec)
    except Exception as e:
        rec["status"]="SOURCE_OR_GRID_GATE_FAILED";rec["error"]=type(e).__name__+": "+str(e)[:800]
        # Do not preserve an unverified output grid.
        (out/"glhymps2_center_0p1deg.npz").unlink(missing_ok=True)
        raise
    finally:
        receipt.write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
        print(json.dumps(rec,indent=2,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--work",type=Path,default=Path("work/public_hydrogeology"));p.add_argument("--out",type=Path,default=Path("public-hydrogeology"));a=p.parse_args()
    if a.self_test:self_test()
    else:run(a.work,a.out)
