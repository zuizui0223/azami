"""Independent public vegetation support audit, no focal photo data or secrets."""
import hashlib,json,sys,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

ROOT=Path("work/submission")
OUT=ROOT/"part2_splot_competition_support"
URL="https://storage.googleapis.com/teow2016/Ecoregions2017.zip"
UNKNOWN="UNKNOWN"
SPLOT_URL="https://idata.idiv.de/ddm/Data/DownloadZip/3474?version=5806"
FOCAL=("Cirsium arvense","Cirsium vulgare")
HEADER=("PlotObservationID","GIVD_ID","Latitude","Longitude","Plant_recorded","is_forest",
        "Grassland","Cover_herb_layer","Height_herbs_average","Cover_total","Releve_area",
        "Date_of_recording","Location_uncertainty")
DT=("PlotObservationID","Species","Original_species","Abundance_scale","Original_abundance","Relative_cover")
EPS=1e-8

def load_ecoregions():
    import requests,geopandas as gpd,shapely
    folder=ROOT/"temp"/"resolve2017"
    folder.mkdir(parents=True,exist_ok=True)
    archive=folder/"Ecoregions2017.zip"
    h=hashlib.sha256();n=0
    with requests.get(URL,stream=True,timeout=(25,150)) as response:
        response.raise_for_status()
        with archive.open("wb") as f:
            for chunk in response.iter_content(1024*1024):
                n+=len(chunk);assert n<700_000_000
                h.update(chunk);f.write(chunk)
    with ZipFile(archive) as z:
        assert z.testzip() is None
        files=[x for x in z.namelist() if Path(x).suffix.lower()==".shp"]
        assert len(files)==1
        stem=Path(files[0]).stem
        for p in z.namelist():
            path=Path(p)
            if path.stem==stem and path.suffix.lower() in (".shp",".shx",".dbf",".prj",".cpg"):
                with (folder/path.name).open("wb") as f:
                    import shutil
                    with z.open(p) as src:shutil.copyfileobj(src,f)
    g=gpd.read_file(folder/(stem+".shp"))
    fields=list(g.columns);print("RESOLVE source fields",fields,flush=True)
    assert g.crs is not None and {"ECO_ID","BIOME_NUM","ECO_NAME","REALM"}<=set(g.columns)
    source_crs=str(g.crs)
    g=g.to_crs(4326)
    bi=pd.to_numeric(g.BIOME_NUM,errors="coerce")
    eco=pd.to_numeric(g.ECO_ID,errors="coerce")
    use=bi.between(1,14)&eco.notna()&(eco>0)
    q=g.loc[use].copy().reset_index(drop=True)
    q["ecocode"]="E"+pd.to_numeric(q.ECO_ID).astype(int).astype(str)
    q["biocode"]="B"+pd.to_numeric(q.BIOME_NUM).astype(int).astype(str)
    assert q.ecocode.nunique()==846 and q.biocode.nunique()==14 and q.REALM.nunique()==8
    assert q.groupby("ecocode").biocode.nunique().max()==1
    bad=~q.geometry.is_valid
    invalid=int(bad.sum())
    q.loc[bad,"geometry"]=q.loc[bad,"geometry"].make_valid()
    assert q.geometry.notna().all() and (~q.geometry.is_empty).all() and q.geometry.is_valid.all()
    limits=q.total_bounds
    assert limits[0]<-170 and limits[2]>170 and limits[1]<-50 and limits[3]>65
    return q,dict(url=URL,bytes=n,sha256=h.hexdigest(),fields=fields,terrestrial_ids=846,
                  biomes=14,realms=8,features=len(q),all_features=len(g),repaired_geometries=invalid,
                  original_crs=source_crs,output_crs=str(g.crs),bounds=limits.tolist())

def assign(frame,q):
    import shapely
    xy=shapely.points(frame.longitude.to_numpy(float),frame.latitude.to_numpy(float))
    idx=shapely.STRtree(q.geometry.to_numpy()).query(xy,predicate="intersects")
    eco=np.full(len(frame),UNKNOWN,object);bi=eco.copy()
    status=np.full(len(frame),"unmatched",object)
    if idx.shape[1]:
        hits=pd.DataFrame(dict(row=idx[0],ecocode=q.ecocode.to_numpy()[idx[1]],
                               biocode=q.biocode.to_numpy()[idx[1]])).drop_duplicates()
        counts=hits.groupby("row").ecocode.transform("nunique")
        one=hits[counts==1].drop_duplicates("row")
        rows=one.row.to_numpy(int)
        eco[rows]=one.ecocode.to_numpy();bi[rows]=one.biocode.to_numpy();status[rows]="unique"
        status[hits.loc[counts>1,"row"].unique()]="ambiguous"
    return eco.astype(str),bi.astype(str),status

def zip_magic(path):
    with path.open("rb") as f:return f.read(2)

def download():
    import requests
    folder=ROOT/"temp"/"splot"
    folder.mkdir(parents=True,exist_ok=True)
    path=folder/"sPlotOpen.zip"
    h=hashlib.sha256();n=0;start=time.monotonic()
    with requests.get(SPLOT_URL,stream=True,timeout=(25,150)) as r:
        r.raise_for_status()
        with path.open("wb") as f:
            for v in r.iter_content(1024*1024):
                n+=len(v)
                if n>2_500_000_000 or time.monotonic()-start>1800:raise RuntimeError("PUBLIC_SOURCE_BUDGET")
                h.update(v);f.write(v)
    assert n>10000 and zip_magic(path)==b"PK","PUBLIC_SOURCE_NOT_ZIP"
    with ZipFile(path) as z:
        assert z.testzip() is None
        members=[dict(name=Path(x.filename).name,bytes=x.file_size,crc32=x.CRC) for x in z.infolist() if not x.is_dir()]
    initial_sha="c8713760ffa6e3aba30ef0496e81c77c1f9dc15a6d94513eaa216b57e18000a3"
    expected={
        "sPlotOpen_header(3).txt":(24975505,1075062949),
        "sPlotOpen_DT(2).txt":(149887161,3447447385),
        "sPlotOpen_CWM_CWV(2).txt":(67774017,4236291484),
        "sPlotOpen_metadata(2).txt":(14781614,3731926262),
        "sPlotOpen_Metadata_dataset_3474(5).txt":(11542,551451572),
        "sPlotOpen.RData":(266871768,2260413013),
        "Demo(2).pdf":(650463,1525562920),
        "sPlotOpen_references.bib":(1298281,1404841856),
        "iDiv Data Repository_3474_v76_metadata.xml":(7460,2515211227),
        "iDiv Data Repository_3474_v76_metadata.html":(111546,1362567861),
        "Schema\\iDiv-Metadata-Schema.xsd":(38583,425589999),
        "iDiv Data Repository_3474_v76_general_metadata.json":(2905,355337029)}
    got={v["name"]:(v["bytes"],v["crc32"]) for v in members}
    assert len(got)==len(members),"DUPLICATE_ARCHIVE_MEMBER_NAMES"
    required=("sPlotOpen_header(3).txt","sPlotOpen_DT(2).txt",
              "sPlotOpen_metadata(2).txt","sPlotOpen_Metadata_dataset_3474(5).txt")
    differences=[dict(name=k,expected=list(expected[k]),actual=list(got[k]) if k in got else None)
                 for k in expected if got.get(k)!=expected[k]]
    # The original receipt identifies uncompressed member size and CRC32, not member SHA256.
    # Archive packaging may be regenerated. Only accept matching analytical tables and
    # static dataset metadata, and preserve a diagnostic of every other member.
    receipt=dict(url=SPLOT_URL,download_version="5806",bytes=n,sha256=h.hexdigest(),members=members,
                 original_zip_sha256=initial_sha,zip_bytes_identical=h.hexdigest()==initial_sha,
                 all_member_crc_size_identical=got==expected,member_differences=differences,
                 extra_members=sorted(set(got)-set(expected)),
                 required_tables_crc_size_match=all(got.get(k)==expected[k] for k in required))
    print(json.dumps({"source_validation":receipt},ensure_ascii=False,allow_nan=False),flush=True)
    assert receipt["required_tables_crc_size_match"],"ANALYTICAL_SOURCE_TABLES_CHANGED"
    return path,receipt

def member(z,prefix):
    names=[n for n in z.namelist() if Path(n).name.lower().startswith(prefix.lower()) and n.lower().endswith(".txt")]
    assert len(names)==1,(prefix,len(names))
    return names[0]

def textnorm(a):
    return a.astype("string").str.strip().str.replace(r"\s+"," ",regex=True).str.casefold()

def num(d,k):
    return pd.to_numeric(d[k],errors="coerce").to_numpy(float)

def read_member(z,name):
    # Strict UTF-8 first; legacy Windows text with byte 0x80 is not UTF-8.
    # No replacement or ignored bytes. Record the successful decoder per member.
    for enc in ("utf-8-sig","cp1252"):
        try:
            with z.open(name) as f:
                d=pd.read_csv(f,sep="\t",dtype={"PlotObservationID":str},low_memory=False,encoding=enc)
            return d,enc
        except UnicodeDecodeError:
            if enc=="cp1252":raise
    raise AssertionError("unreachable")

def read_tables(path):
    with ZipFile(path) as z:
        hname=member(z,"sPlotOpen_header");dname=member(z,"sPlotOpen_DT")
        h,he=read_member(z,hname);d,de=read_member(z,dname)
    assert set(HEADER)<=set(h) and set(DT)<=set(d),(list(h.columns),list(d.columns))
    assert len(h)>10000 and h.PlotObservationID.notna().all() and h.PlotObservationID.is_unique
    assert d.PlotObservationID.notna().all() and d.PlotObservationID.isin(h.PlotObservationID).all()
    return h,d,dict(header_members=[Path(hname).name,Path(dname).name],header_fields=list(h.columns),dt_fields=list(d.columns),header_encoding=he,dt_encoding=de)

def focal_cover(h,d):
    name=textnorm(d.Species);orig=textnorm(d.Original_species)
    scale=textnorm(d.Abundance_scale);v=num(d,"Original_abundance")
    # Preserve overlapping layer/species entries. This is a sum of reported values, not a geometric union.
    valid=(scale.fillna("").to_numpy(str)=="coverperc")&np.isfinite(v)&(v>=0)&(v<=100)&name.notna().to_numpy()
    ix=pd.Index(h.PlotObservationID)
    g=ix.get_indexer(d.PlotObservationID);assert (g>=0).all()
    n=len(h);count=np.bincount(g,minlength=n);good=np.bincount(g,weights=valid.astype(float),minlength=n)
    complete=(count>0)&(count==good)
    v0=np.where(valid,v,0.)
    genus=name.fillna("").str.startswith("cirsium ").to_numpy(bool)
    total=np.bincount(g,weights=v0,minlength=n)
    genus_sum=np.bincount(g,weights=v0*genus,minlength=n)
    result=dict(dt_records=len(d),plots_with_dt=int((count>0).sum()),complete_percent_cover_plots=int(complete.sum()),
        duplicate_plot_species_entries=int(pd.DataFrame({"plot":d.PlotObservationID,"name":name}).duplicated().sum()),
        abundance_scales={str(k):int(v) for k,v in d.Abundance_scale.value_counts(dropna=False).items()})
    for sp in FOCAL:
        flag=name.fillna("").to_numpy(str)==sp.casefold()
        observed=np.bincount(g,weights=flag.astype(float),minlength=n)>0
        focal=np.bincount(g,weights=v0*flag,minlength=n)
        p="ca" if sp.endswith("arvense") else "cv"
        h[p+"_present"]=observed
        h[p+"_other_sum_cover"]=np.where(complete&observed,np.maximum(total-focal,0.),np.nan)
        h[p+"_other_cirsium_sum_cover"]=np.where(complete&observed,np.maximum(genus_sum-focal,0.),np.nan)
        h[p+"_noncirsium_sum_cover"]=np.where(complete&observed,np.maximum(total-genus_sum,0.),np.nan)
        result[p]=dict(standardized_exact_entries=int(flag.sum()),standardized_exact_plots=int(observed.sum()),
            original_exact_entries=int((orig.fillna("").to_numpy(str)==sp.casefold()).sum()),
            complete_cover_focal_plots=int((complete&observed).sum()))
    h["complete_species_cover"]=complete
    return result

def flags(h):
    lat,lon=num(h,"Latitude"),num(h,"Longitude")
    coord=np.isfinite(lat)&np.isfinite(lon)&(abs(lat)<=90)&(abs(lon)<=180)
    cover=num(h,"Cover_herb_layer");area=num(h,"Releve_area");unc=num(h,"Location_uncertainty")
    height=num(h,"Height_herbs_average");total=num(h,"Cover_total")
    year=pd.to_numeric(h.Date_of_recording.astype("string").str.extract(r"(?<!\d)(\d{4})(?!\d)",expand=False),errors="coerce").to_numpy(float)
    year=np.where((year>=1700)&(year<=2026),year,np.nan)
    allvascular=textnorm(h.Plant_recorded).fillna("").to_numpy(str)=="all vascular plants"
    nonforest=textnorm(h.is_forest).fillna("").to_numpy(str)=="false"
    grassland=textnorm(h.Grassland).fillna("").to_numpy(str)=="true"
    vcover=np.isfinite(cover)&(cover>=0)&(cover<=100)
    varea=np.isfinite(area)&(area>0)
    primary=coord&vcover&varea&allvascular&nonforest
    strict=primary&(area>=1)&(area<=100)&np.isfinite(unc)&(unc>=0)&(unc<=1000)&(year>=1990)
    h["cover"]=cover;h["area"]=area;h["height"]=height;h["year"]=year
    # Only cell counts are ever exported.
    h["cell"]=np.where(coord,np.floor(lat+90)*360+np.floor((lon+180)%360),np.nan)
    h["valid_coordinate"]=coord
    info=dict(total=len(h),valid_coordinate=int(coord.sum()),herb_cover_reported=int(np.isfinite(cover).sum()),
        herb_cover_valid_0_100=int(vcover.sum()),herb_cover_above100=int((cover>100).sum()),
        herb_cover_negative=int((cover<0).sum()),height_reported=int(np.isfinite(height).sum()),
        total_cover_reported=int(np.isfinite(total).sum()),area_positive=int(varea.sum()),
        all_vascular=int(allvascular.sum()),nonforest=int(nonforest.sum()),grassland=int(grassland.sum()),
        uncertainty_le1000=int((np.isfinite(unc)&(unc>=0)&(unc<=1000)).sum()),year_ge1990=int((year>=1990).sum()))
    panels={"all_coordinates":coord,"valid_herb_cover":coord&vcover,
            "primary_nonforest_allvascular":primary,"grassland_primary":primary&grassland,
            "strict_primary":strict}
    for p in ("ca","cv"):
        observed=h[p+"_present"].to_numpy(bool)
        panels[p+"_present"]=coord&observed
        panels[p+"_present_primary"]=primary&observed
        panels[p+"_present_complete_cover"]=coord&allvascular&observed&h.complete_species_cover.to_numpy(bool)
    return panels,info

def summary(h,panels):
    rows=[];coverage=[]
    for panel,mask in panels.items():
        d=h.loc[mask].copy()
        coverage.append(dict(panel=panel,plots=len(d),unique=int((d.eco_status=="unique").sum()),
            ambiguous=int((d.eco_status=="ambiguous").sum()),unmatched=int((d.eco_status=="unmatched").sum()),
            distinct_ecoregions=int(d.loc[d.eco_status=="unique","ecocode"].nunique()),
            datasets=int(d.GIVD_ID.nunique()),cells=int(d.cell.nunique())))
        for scale,col in (("ecoregion","ecocode"),("biome","biocode")):
            counts=d[col].value_counts()
            label=d[col].astype(str)
            if scale=="ecoregion":label=np.where(label.map(counts)<10,"SMALL:"+d.biocode.astype(str),label)
            d["group"]=label
            for group,g in d.groupby("group",sort=True):
                row=dict(panel=panel,scale=scale,group=group,plots=len(g),datasets=int(g.GIVD_ID.nunique()),
                    cells=int(g.cell.nunique()),max_source_share=float(g.GIVD_ID.value_counts().max()/len(g)) if g.GIVD_ID.notna().any() else np.nan)
                row["support_gate"]=bool(scale=="ecoregion" and group.startswith("E") and len(g)>=20 and row["datasets"]>=2 and row["cells"]>=3)
                for k in ("cover","height","area","year","ca_other_sum_cover","ca_other_cirsium_sum_cover","ca_noncirsium_sum_cover",
                          "cv_other_sum_cover","cv_other_cirsium_sum_cover","cv_noncirsium_sum_cover"):
                    v=pd.to_numeric(g[k],errors="coerce").dropna().to_numpy(float)
                    if k=="cover":v=v[(v>=0)&(v<=100)]
                    row[k+"_n"]=len(v)
                    row[k+"_median"]=float(np.median(v)) if len(v)>=10 else np.nan
                rows.append(row)
    return pd.DataFrame(rows),pd.DataFrame(coverage)

def self_test():
    from io import BytesIO
    buf=BytesIO()
    with ZipFile(buf,"w") as z:
        z.writestr("legacy.txt","PlotObservationID\tNote\n1\t€\n".encode("cp1252"))
        z.writestr("utf.txt","PlotObservationID\tNote\n2\té\n".encode("utf-8"))
    with ZipFile(buf) as z:
        d,enc=read_member(z,"legacy.txt");assert enc=="cp1252" and d.Note.iloc[0]=="€"
        d,enc=read_member(z,"utf.txt");assert enc=="utf-8-sig" and d.Note.iloc[0]=="é"
    h=pd.DataFrame({"PlotObservationID":["1","2"]})
    d=pd.DataFrame({"PlotObservationID":["1","1","1","2"],"Species":["Cirsium vulgare","Cirsium arvense","Grass a","Cirsium vulgare"],
        "Original_species":["Cirsium vulgare","Cirsium arvense","Grass a","Cirsium vulgare"],
        "Abundance_scale":["CoverPerc","CoverPerc","CoverPerc","pa"],"Original_abundance":[10,20,30,1],"Relative_cover":[1/6,1/3,.5,1]})
    a=focal_cover(h,d)
    assert a["cv"]["standardized_exact_plots"]==2 and a["cv"]["complete_cover_focal_plots"]==1
    np.testing.assert_allclose(h.cv_other_sum_cover.iloc[0],50)
    np.testing.assert_allclose(h.cv_other_cirsium_sum_cover.iloc[0],20)
    np.testing.assert_allclose(h.cv_noncirsium_sum_cover.iloc[0],30)
    assert pd.isna(h.cv_other_sum_cover.iloc[1])
    print("PASS exact focal exclusion and mixed-abundance guard",flush=True)

def main():
    self_test()
    OUT.mkdir(parents=True,exist_ok=False)
    receipt=dict(status="STARTED",aggregate_only=True,private_focal_data_used=False,competition_measured=False)
    try:
        path,sp=download();receipt["splot_source"]=sp
        h,d,fields=read_tables(path);receipt["fields"]=fields
        receipt["species_table"]=focal_cover(h,d)
        del d
        panels,info=flags(h);receipt["header_coverage"]=info
        q,eco=load_ecoregions();receipt["ecoregion_source"]=eco
        h["ecocode"]=UNKNOWN;h["biocode"]=UNKNOWN;h["eco_status"]="invalid_coordinate"
        use=h.valid_coordinate.to_numpy(bool)
        f=h.loc[use].rename(columns={"Latitude":"latitude","Longitude":"longitude"})
        e,b,s=assign(f,q)
        h.loc[use,["ecocode","biocode","eco_status"]]=np.column_stack((e,b,s))
        tab,cov=summary(h,panels)
        assert len(cov)==len(panels)
        assert all(tab.groupby(["panel","scale"]).plots.sum().loc[(r.panel,"biome")]==r.plots for r in cov.itertuples() if r.plots>0)
        for name,data in (("vegetation_support",tab),("panel_coverage",cov)):
            assert not set(data)&{"PlotObservationID","Latitude","Longitude","latitude","longitude","cell"}
            data.to_csv(OUT/(name+".csv"),index=False)
        receipt.update(status="COMPLETE_SUPPORT_AUDIT",rows={"vegetation_support":len(tab),"panel_coverage":len(cov)},
            support_counts={k:int(v) for k,v in tab[tab.support_gate].groupby("panel").size().items()})
    except Exception as e:
        receipt.update(status="BLOCKED_OR_FAILED",failure_type=type(e).__name__,failure=str(e)[:500])
        (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
        raise
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k not in ("splot_source","fields")},indent=2),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
