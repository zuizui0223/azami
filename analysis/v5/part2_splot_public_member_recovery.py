"""Recover public analytical members after official ZIP generator HTTP 500.
No access escalation, no private inputs, no scientific estimator change."""
import hashlib,json,sys,zlib
from pathlib import Path
from urllib.parse import quote
from zipfile import ZipFile,ZIP_DEFLATED
import requests
from analysis.v5 import part2_splot_competition_support as S

REF="1bfcad669ae1a7e6f0a419159dd3051e83bdd26b"
BASE="https://media.githubusercontent.com/media/ezequielscott/sPlotOpen/"+REF+"/3474_76_Dataset/"
EXPECTED={
 "sPlotOpen_header(3).txt":(24975505,1075062949,"b20e21c70bf1c7fc2d79db403797e018bacbc38f74bb851dcf28825bc131977a"),
 "sPlotOpen_DT(2).txt":(149887161,3447447385,"34769ec86f937dd80107efb00419b84b0184a4214dfebf168777e9c3b632f0de"),
 "sPlotOpen_metadata(2).txt":(14781614,3731926262,"19f57aee2be689f50120ec24f0e3d346673f9c1ea70a3c166e5f0abc6347dab5"),
 "sPlotOpen_Metadata_dataset_3474(5).txt":(11542,551451572,"2b7d1462bfc9af2958f1d4f81267bc406ea1d3d0f6ef696c51f76ae52af313f2")
}

def verify_file(path,expected):
    h=hashlib.sha256();crc=0;n=0
    with path.open("rb") as f:
        for v in iter(lambda:f.read(1024*1024),b""):
            n+=len(v);h.update(v);crc=zlib.crc32(v,crc)
    result=(n,crc,h.hexdigest())
    assert result==expected,("MEMBER_INTEGRITY_MISMATCH",path.name,result)
    return dict(name=path.name,bytes=n,crc32=crc,sha256=h.hexdigest())

def recover():
    folder=S.ROOT/"temp"/"splot_members";folder.mkdir(parents=True,exist_ok=True)
    receipts=[]
    for name,expected in EXPECTED.items():
        path=folder/name;url=BASE+quote(name,safe="")
        n=0
        with requests.get(url,stream=True,timeout=(25,120)) as r:
            r.raise_for_status()
            with path.open("wb") as f:
                for v in r.iter_content(1024*1024):
                    n+=len(v);assert n<=expected[0],"MEMBER_TOO_LARGE";f.write(v)
        row=verify_file(path,expected);row["url"]=url;receipts.append(row)
        print(json.dumps(row),flush=True)
    dest=folder/"repacked_analytic_members.zip"
    with ZipFile(dest,"w",compression=ZIP_DEFLATED,compresslevel=3) as z:
        for name in EXPECTED:z.write(folder/name,arcname=name)
    with ZipFile(dest) as z:
        assert z.testzip() is None
        assert {v.filename:(v.file_size,v.CRC) for v in z.infolist()}=={k:v[:2] for k,v in EXPECTED.items()}
    h=hashlib.sha256()
    with dest.open("rb") as f:
        for v in iter(lambda:f.read(1024*1024),b""):h.update(v)
    receipt=dict(url=BASE,source_type="public_static_copy",copy_ref=REF,download_version="3474_76_Dataset",
        original_official_route=S.SPLOT_URL,official_zip_sha256="c8713760ffa6e3aba30ef0496e81c77c1f9dc15a6d94513eaa216b57e18000a3",
        required_tables_crc_size_match=True,all_lfs_sha256_match=True,all_member_crc_size_identical=False,
        original_zip_bytes_identical=False,bytes=dest.stat().st_size,sha256=h.hexdigest(),members=receipts,
        note="Repacked four verified analytical and static metadata members; original official archive contained twelve.")
    return dest,receipt

def preserved_table(z,name):
    import pandas as pd
    # Latin-1 here is a one-to-one byte carrier, NOT a claimed text encoding.
    # Do not replace or discard invalid UTF8/CP1252 bytes, or guess taxonomic names.
    # The scientific keys, exact focal binomials, categorical codes and numerical
    # fields are ASCII. Non-ASCII free-text values are not used for interpretation.
    with z.open(name) as f:
        d=pd.read_csv(f,sep="\t",dtype={"PlotObservationID":str},low_memory=False,encoding="latin-1")
    # UTF8 BOM represented by 3 bytes, if present.
    if len(d.columns) and d.columns[0].startswith("\xef\xbb\xbf"):
        d=d.rename(columns={d.columns[0]:d.columns[0][3:]})
    assert all(str(k).isascii() for k in d.columns),"NON_ASCII_FIELD_NAME"
    return d

def read_checked(path):
    import pandas as pd
    with ZipFile(path) as z:
        hname=S.member(z,"sPlotOpen_header");dname=S.member(z,"sPlotOpen_DT")
        h=preserved_table(z,hname);d=preserved_table(z,dname)
    info=dict(header_member=hname,dt_member=dname,header_fields=list(h),dt_fields=list(d),
        header_rows=len(h),dt_rows=len(d),byte_carrier="latin-1 reversible bytes; not inferred human-language encoding")
    print(json.dumps(info,ensure_ascii=True),flush=True)
    assert set(S.HEADER)<=set(h) and set(S.DT)<=set(d),"MISSING_REQUIRED_FIELDS"
    assert len(h)>10000 and h.PlotObservationID.notna().all() and h.PlotObservationID.is_unique
    assert d.PlotObservationID.notna().all() and d.PlotObservationID.isin(h.PlotObservationID).all()
    nonascii={}
    for label,tab,keys in (("header",h,S.HEADER),("dt",d,S.DT)):
        for k in keys:
            count=int(sum(not str(v).isascii() for v in tab[k].dropna().unique()))
            nonascii[label+":"+k]=count
    info["distinct_nonascii_values"]=nonascii
    required_ascii_header=("PlotObservationID","GIVD_ID","Latitude","Longitude","Plant_recorded","is_forest","Grassland",
        "Cover_herb_layer","Height_herbs_average","Cover_total","Releve_area","Location_uncertainty")
    required_ascii_dt=("PlotObservationID","Abundance_scale","Original_abundance","Relative_cover")
    assert all(nonascii["header:"+k]==0 for k in required_ascii_header),"NON_ASCII_ANALYTICAL_HEADER_TOKEN"
    assert all(nonascii["dt:"+k]==0 for k in required_ascii_dt),"NON_ASCII_ANALYTICAL_DT_TOKEN"
    # Exact ASCII genus/species token counts on original byte carrier: no synonym expansion.
    # For Date_of_recording, only existing four-digit year extraction is used.
    for k in ("Plant_recorded","is_forest","Grassland"):
        info[k+"_categories"]={str(a):int(b) for a,b in h[k].value_counts(dropna=False).items()}
    info["Abundance_scale_categories"]={str(a):int(b) for a,b in d.Abundance_scale.value_counts(dropna=False).items()}
    print(json.dumps(info,ensure_ascii=True),flush=True)
    return h,d,info

def self_test():
    import tempfile
    S.self_test()
    from io import BytesIO
    payload=b"PlotObservationID\tSpecies\tNote\n1\tCirsium vulgare\t\x80\x81\xff\n"
    buf=BytesIO()
    with ZipFile(buf,"w") as z:z.writestr("mixed.txt",payload)
    with ZipFile(buf) as z:d=preserved_table(z,"mixed.txt")
    assert d.Species.iloc[0]=="Cirsium vulgare"
    assert d.Note.iloc[0].encode("latin-1")==b"\x80\x81\xff"
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/"test";v=b"verified fixture";p.write_bytes(v)
        r=verify_file(p,(len(v),zlib.crc32(v),hashlib.sha256(v).hexdigest()))
        assert r["bytes"]==len(v)
        try:verify_file(p,(len(v),0,r["sha256"]))
        except AssertionError:pass
        else:raise AssertionError("bad CRC not rejected")

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:
        S.download=recover;S.read_tables=read_checked
        S.main()
