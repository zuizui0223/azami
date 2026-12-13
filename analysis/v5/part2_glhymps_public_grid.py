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
ARCHIVE_SHA="ef28bfaeefcadf35e3bc6eb6450d0023110a88bcad380767ee450aa66714bf58"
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

def native_centers(srs,target):
    """Original CEA coordinates of geographic 0.1-degree centers.

    Exact documented projection, not a nearest-pixel or vertex reprojection.
    """
    from osgeo import osr
    expected=osr.SpatialReference()
    assert expected.ImportFromProj4("+proj=cea +lat_ts=0 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")==0
    for q in (srs,target,expected):q.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    assert srs.IsProjected() and srs.IsSame(expected),"source is not the verified WGS84 CEA definition"
    tr=osr.CoordinateTransformation(target,srs)
    lon=-179.95+.1*np.arange(3600);lat=89.95-.1*np.arange(1800)
    x=np.asarray(tr.TransformPoints([(float(v),0.) for v in lon]))[:,0]
    y=np.asarray(tr.TransformPoints([(0.,float(v)) for v in lat]))[:,1]
    # Independent analytical ellipsoidal CEA validation, including the poles.
    a=6378137.;f=1/298.257223563;e=np.sqrt(f*(2-f));z=np.sin(np.deg2rad(lat))
    q=(1-e*e)*(z/(1-e*e*z*z)+np.arctanh(e*z)/e)
    np.testing.assert_allclose(x,a*np.deg2rad(lon),atol=1e-6,rtol=0)
    np.testing.assert_allclose(y,a*q/2,atol=1e-6,rtol=0)
    dx=float(np.mean(np.diff(x)));assert dx>0 and (np.diff(y)<0).all()
    np.testing.assert_allclose(np.diff(x),dx,atol=1e-6,rtol=0)
    ix=np.arange(0,len(x),73);iy=np.arange(0,len(y),47)
    test=np.asarray(tr.TransformPoints([(float(lon[i]),float(lat[j])) for j in iy for i in ix]))
    np.testing.assert_allclose(test[:,:2],np.column_stack([np.tile(x[ix],len(iy)),np.repeat(y[iy],len(ix))]),atol=1e-6,rtol=0)
    back=osr.CoordinateTransformation(srs,target)
    check=np.asarray(back.TransformPoints([(float(x[i]),float(y[j])) for j in iy for i in ix]))
    np.testing.assert_allclose(check[:,:2],np.column_stack([np.tile(lon[ix],len(iy)),np.repeat(lat[iy],len(ix))]),atol=1e-7,rtol=0)
    return x,y,dx,dict(analytic_max_error_m=float(max(np.max(abs(x-a*np.deg2rad(lon))),np.max(abs(y-a*q/2)))),
        separability_checked=int(len(test)),roundtrip_max_error_deg=float(np.max(abs(check[:,:2]-np.column_stack([np.tile(lon[ix],len(iy)),np.repeat(lat[iy],len(ix))])))),
        native_dx_m=dx,latitude_row_spacing_m=[float(abs(np.diff(y)).min()),float(abs(np.diff(y)).max())])

def rasterize_rows(layer,srs,x,y,dx,id_field):
    """GDAL pixel-center scanlines in the ORIGINAL source CRS.

    Every 1-row raster is symmetric about its true projected latitude center.
    The latitude centers are nonuniform. The separate additive count preserves
    ambiguity detection; do not interpolate IDs or mapped attributes.
    """
    from osgeo import gdal
    h,w=len(y),len(x);assert h>=2 and dx>0
    spacing=np.abs(np.diff(y));assert (spacing>0).all()
    heights=np.r_[spacing[0],np.minimum(spacing[:-1],spacing[1:]),spacing[-1]]
    driver=gdal.GetDriverByName("MEM")
    count=np.zeros((h,w),np.int32);ids=np.full((h,w),-1,np.int32)
    left=float(x[0]-dx/2);right=left+w*dx
    for j,(yc,dy) in enumerate(zip(y,heights)):
        top=float(yc+dy/2);bottom=float(yc-dy/2)
        layer.SetSpatialFilterRect(left,bottom,right,top)
        ds=driver.Create("",w,1,2,gdal.GDT_Int32)
        ds.SetGeoTransform((left,dx,0.,top,0.,-float(dy)))
        ds.SetProjection(srs.ExportToWkt())
        ds.GetRasterBand(1).Fill(0);ds.GetRasterBand(2).Fill(-1)
        layer.ResetReading()
        assert gdal.RasterizeLayer(ds,[1],layer,burn_values=[1],options=["MERGE_ALG=ADD"])==0
        layer.ResetReading()
        assert gdal.RasterizeLayer(ds,[2],layer,options=["ATTRIBUTE="+id_field])==0
        count[j]=ds.GetRasterBand(1).ReadAsArray()[0]
        ids[j]=ds.GetRasterBand(2).ReadAsArray()[0]
        ds=None
        if j%180==179:print("native projected scanlines complete",j+1,"/",h,flush=True)
    layer.SetSpatialFilter(None);layer.ResetReading()
    assert (count>=0).all() and (ids[count==1]>=0).all() and (ids[count==0]==-1).all()
    return count,ids

def master_attributes(layer,names,id_field,fmap):
    """Read master polygon IDs and documented numeric attributes once."""
    keep={id_field,*fmap.values()}
    assert layer.SetIgnoredFields([s for s in names if s not in keep]+["OGR_GEOMETRY"])==0
    layer.ResetReading();n=layer.GetFeatureCount();assert n>0
    key=np.empty(n,np.int64);data=np.full((n,len(fmap)),np.nan)
    i=0
    for f in layer:
        k=f.GetField(id_field)
        assert k is not None and int(k)==k and 0<=k<=2147483647
        key[i]=int(k)
        for j,v in enumerate(fmap.values()):
            z=f.GetField(v)
            if z is not None:data[i,j]=float(z)
        i+=1
    assert i==n
    order=np.argsort(key);key=key[order];data=data[order]
    assert (np.diff(key)>0).all(),"master polygon identifier not unique"
    assert layer.SetIgnoredFields([])==0;layer.ResetReading()
    return key,data

def check_point_samples(layer,x,y,count,ids,id_field):
    """Independently check native coordinates against actual polygon interiors."""
    from osgeo import ogr
    rng=np.random.default_rng(20261213);flat=count.ravel();picks=[]
    for mask in (flat==1,flat==0,flat>1):
        a=np.flatnonzero(mask)
        if len(a):picks.extend(rng.choice(a,min(192,len(a)),replace=False).tolist())
    boundary=0;checked=0
    for k in picks:
        j,i=divmod(k,len(x));xx,yy=float(x[i]),float(y[j])
        pt=ogr.Geometry(ogr.wkbPoint);pt.AddPoint_2D(xx,yy)
        # Tiny source-metre filter; Contains is evaluated on original geometry.
        layer.SetSpatialFilterRect(xx-.0001,yy-.0001,xx+.0001,yy+.0001);layer.ResetReading()
        hit=[];edge=False
        for f in layer:
            g=f.GetGeometryRef()
            if g is None:continue
            if g.Contains(pt):hit.append(int(f.GetField(id_field)))
            elif g.Intersects(pt):edge=True
        if edge:boundary+=1;continue
        assert len(hit)==int(count[j,i]),("native polygon point count mismatch",j,i,len(hit),int(count[j,i]))
        if len(hit)==1:assert hit[0]==int(ids[j,i]),("native polygon ID mismatch",j,i)
        checked+=1
    layer.SetSpatialFilter(None);layer.ResetReading()
    assert checked>=min(100,len(picks))
    return dict(checked=checked,exact_boundary_cases=boundary,requested=len(picks))

def raster(shp,out,rec):
    from osgeo import gdal,ogr,osr
    gdal.UseExceptions();ogr.UseExceptions()
    # Update is ONLY to build the native spatial index in the temporary copy.
    ds=ogr.Open(str(shp),1);assert ds is not None and ds.GetLayerCount()==1
    layer=ds.GetLayer(0);srs=layer.GetSpatialRef();assert srs is not None
    target=osr.SpatialReference();target.ImportFromEPSG(4326)
    rec["crs_wkt"]=srs.ExportToWkt()
    x,y,dx,rec["projection_validation"]=native_centers(srs,target)
    definition=layer.GetLayerDefn();names=[definition.GetFieldDefn(i).GetName() for i in range(definition.GetFieldCount())]
    rec["source_fields"]=names;rec["feature_count"]=layer.GetFeatureCount();assert rec["feature_count"]>1000
    rec["source_extent"]=list(layer.GetExtent());assert ogr.GT_Flatten(layer.GetGeomType()) in (ogr.wkbPolygon,ogr.wkbMultiPolygon)
    fmap=field_map(names);rec["field_mapping"]=fmap
    id_names=[s for s in names if s.casefold()=="objectid_1"]
    assert len(id_names)==1,"documented polygon master ID absent or ambiguous"
    id_field=id_names[0];rec["master_id_field"]=id_field
    for name in [*fmap.values(),id_field]:
        d=definition.GetFieldDefn(definition.GetFieldIndex(name))
        assert d.GetType() in (ogr.OFTInteger,ogr.OFTInteger64,ogr.OFTReal),(name,d.GetTypeName())
    key,values=master_attributes(layer,names,id_field,fmap)
    assert len(key)==rec["feature_count"]
    # Shapefile driver creates a QIX sidecar without reprojecting source geometry.
    ds.ExecuteSQL("CREATE SPATIAL INDEX ON "+layer.GetName())
    assert shp.with_suffix(".qix").is_file(),"native spatial index not created"
    ds=None
    ds=ogr.Open(str(shp),0);assert ds is not None;layer=ds.GetLayer(0)
    assert layer.SetIgnoredFields([s for s in names if s!=id_field])==0
    count,ids=rasterize_rows(layer,srs,x,y,dx,id_field)
    rec["native_point_validation"]=check_point_samples(layer,x,y,count,ids,id_field)
    h,w=len(y),len(x);gt=(-180.,.1,0.,90.,0.,-.1)
    unique=count==1
    rec["center_census"]={"total":h*w,"unique_polygon":int(unique.sum()),"overlap":int((count>1).sum()),"uncovered":int((count==0).sum())}
    take=np.searchsorted(key,ids[unique])
    assert (take<len(key)).all() and np.array_equal(key[take],ids[unique])
    raw={}
    for j,k in enumerate(fmap):
        v=np.full((h,w),np.nan);v[unique]=values[take,j];raw[k]=v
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
    rec["grid"]={"shape":[h,w],"geotransform":list(gt),"crs":"EPSG:4326","method":"original CEA polygon at projected geographic cell center via native scanline, reject overlap and absent source flag; no interpolation; GDAL center boundary convention","nodata":"NaN","layers":{k:{"finite":int(np.isfinite(v).sum()),"min":float(np.nanmin(v)) if np.isfinite(v).any() else None,"max":float(np.nanmax(v)) if np.isfinite(v).any() else None} for k,v in arrs.items()}}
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
    # Native projected-coordinate synthetic geometry with an overlap.
    from osgeo import gdal,ogr,osr
    gdal.UseExceptions();ogr.UseExceptions()
    crs=osr.SpatialReference();crs.ImportFromProj4("+proj=cea +lat_ts=0 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")
    target=osr.SpatialReference();target.ImportFromEPSG(4326)
    native_centers(crs,target)
    mem=ogr.GetDriverByName("Memory").CreateDataSource("test")
    layer=mem.CreateLayer("test",crs,ogr.wkbPolygon);layer.CreateField(ogr.FieldDefn("master",ogr.OFTInteger))
    for v,wkt in [(1,"POLYGON ((-1 -1,2 -1,2 3,-1 3,-1 -1))"),(2,"POLYGON ((1.2 1.2,4 1.2,4 4,1.2 4,1.2 1.2))")]:
        f=ogr.Feature(layer.GetLayerDefn());f.SetField("master",v);f.SetGeometry(ogr.CreateGeometryFromWkt(wkt));assert layer.CreateFeature(f)==0
    x=np.array([.5,1.5,2.5,3.5,4.5]);y=np.array([3.5,2.5,.5])
    cnt,ids=rasterize_rows(layer,crs,x,y,1.,"master")
    np.testing.assert_array_equal(cnt,[[0,1,1,1,0],[1,2,1,1,0],[1,1,0,0,0]])
    np.testing.assert_array_equal(ids[cnt==1],[2,2,2,1,2,2,1,1])
    assert check_point_samples(layer,x,y,cnt,ids,"master")["checked"]==15
    print("PASS documented field resolution, native CEA transform, exact synthetic scanline and direct-point checks")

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
        assert rec["archive"]["sha256"]==ARCHIVE_SHA
        shp,inventory,crc=unpack_shapefile(work/"GLHYMPS.zip",work/"source")
        rec["archive_members"]=inventory;rec["extracted_crc_checked_extensions"]=crc
        (work/"GLHYMPS.zip").unlink()  # checksum-verified, CRC-checked source components retained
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
