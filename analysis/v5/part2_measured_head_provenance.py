"""Bounded private measured-head source schema inventory, aggregate only."""
import argparse,csv,gzip,hashlib,io,json,shutil,tempfile
from collections import Counter
from pathlib import Path
from zipfile import ZipFile,BadZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_archived_photo_eligibility as E

ROOT=Path("work/submission")
PRIVATE=ROOT/"private"
OUT=ROOT/"part2_measured_head_provenance"
ARCHIVE=PRIVATE/"historical-numerical-source.zip"
ARCHIVE_SHA="d2cfc1787796782ceb763a0bea7c0bfa19d385e246eb1270ae8c4c3122348fe5"
ARCHIVE_BYTES=705331143
RAW=("orientation_angle_degrees_median","corolla_lab_chroma_median","shape_aspect_ratio_median")
NHEAD=tuple(c.removesuffix("_median")+"_n_usable_heads" for c in RAW)
HEAD=tuple(c.removesuffix("_median") for c in RAW)
IDS=("obs_id","photo_id","annotation_unit_id","head_id")
HEADER_CAP=131072
TABLE_CAP=512
NESTED_CAP=16
NESTED_BYTES=1500000000

def hashfile(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()

def classify_header(columns):
    z=set(columns)
    result={"columns":len(columns),"duplicate_columns":len(z)!=len(columns)}
    for c in IDS+RAW+NHEAD+HEAD+F.COLS:
        result["has_"+c]=c in z
    result["has_observation_photo_head_keys"]=set(("obs_id","photo_id"))<=z and bool(z&{"annotation_unit_id","head_id"})
    result["has_all_raw_medians"]=set(RAW)<=z
    result["has_all_head_value_names"]=set(HEAD)<=z
    return result

def format_of(name):
    n=name.lower()
    for ext in (".csv.gz",".tsv.gz",".csv",".tsv",".parquet",".zip",".json",".jsonl",".feather",".npz",".npy",".rds",".pkl",".txt",".png",".jpg",".jpeg",".webp",".pdf"):
        if n.endswith(ext):return ext[1:]
    return "other"

def read_header(f,fmt):
    if fmt.endswith(".gz"):
        with gzip.GzipFile(fileobj=f) as g: b=g.readline(HEADER_CAP+1)
    else:b=f.readline(HEADER_CAP+1)
    if not b or len(b)>HEADER_CAP:raise ValueError("header_empty_or_above_cap")
    delim="\t" if fmt.startswith("tsv") else ","
    z=next(csv.reader([b.decode("utf-8-sig").rstrip("\r\n")],delimiter=delim,strict=True))
    if not z:raise ValueError("header_empty")
    return z

def inventory(path,temp):
    rows=[];formats=Counter();status=Counter()
    budget={"tables":0,"nested":0,"nested_bytes":0}
    def visit(z,depth,parent=""):
        for m in z.infolist():
            if m.is_dir():continue
            fmt=format_of(m.filename);formats[(depth,fmt)]+=1
            ident=hashlib.sha256((parent+"!"+m.filename).encode()).hexdigest()
            if fmt=="zip":
                if depth or budget["nested"]>=NESTED_CAP or budget["nested_bytes"]+m.file_size>NESTED_BYTES:
                    status["nested_not_inspected_budget_or_depth"]+=1;continue
                budget["nested"]+=1;budget["nested_bytes"]+=m.file_size
                try:
                    with tempfile.TemporaryDirectory(dir=temp) as d:
                        p=Path(d)/"nested.zip"
                        with z.open(m) as r,p.open("wb") as w:shutil.copyfileobj(r,w,length=1024*1024)
                        assert p.stat().st_size==m.file_size
                        with ZipFile(p) as zz:visit(zz,depth+1,ident)
                    status["nested_inspected"]+=1
                except (OSError,BadZipFile,RuntimeError,ValueError):
                    status["nested_failed"]+=1
                continue
            if fmt not in ("csv","tsv","csv.gz","tsv.gz"):
                status["not_text_table_or_unsupported_format"]+=1;continue
            row=dict(member_path_sha256=ident,depth=depth,format=fmt,uncompressed_bytes=m.file_size)
            if budget["tables"]>=TABLE_CAP:
                row["status"]="table_budget_exceeded";status[row["status"]]+=1;rows.append(row);continue
            budget["tables"]+=1
            try:
                with z.open(m) as f:cols=read_header(f,fmt)
                row.update(classify_header(cols));row["status"]="header_inspected"
            except (OSError,BadZipFile,RuntimeError,UnicodeError,csv.Error,ValueError,StopIteration,EOFError):
                row["status"]="header_unavailable"
            status[row["status"]]+=1;rows.append(row)
    with ZipFile(path) as z:visit(z,0)
    assert len({r["member_path_sha256"] for r in rows})==len(rows)
    return pd.DataFrame(rows),pd.DataFrame([dict(depth=k[0],format=k[1],members=n) for k,n in sorted(formats.items())]),dict(budget=budget,status_counts=dict(status))

def run():
    from analysis.v5 import part2_native_repertoire_breadth as B
    OUT.mkdir(parents=True,exist_ok=False)
    wild=pd.read_csv(PRIVATE/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique
    frames=[]
    for sp,counts in F.COUNTS.items():
        sn,si=B.load("Cirsium "+sp)
        assert (len(sn),len(si))==counts
        frames.append(pd.concat([sn,si],ignore_index=True))
    s=pd.concat(frames,ignore_index=True);assert len(s)==161089 and s.obs_id.is_unique and set(s.obs_id)<=set(wild.obs_id)
    p=E.recover_archive(wild)
    z=p.groupby("obs_id").eligible.agg(archived_photos="size",eligible_photos="sum")
    assert len(z)==len(wild)
    path=PRIVATE/"original-measured.csv.gz"
    cols=list(pd.read_csv(path,nrows=0).columns)
    assert set(("obs_id",)+RAW+NHEAD)<=set(cols)
    schema=classify_header(cols)
    raw=pd.read_csv(path,usecols=["obs_id",*RAW,*NHEAD],dtype={"obs_id":str},low_memory=False)
    assert raw.obs_id.notna().all() and raw.obs_id.is_unique
    r=raw.set_index("obs_id").loc[s.obs_id]
    np.testing.assert_allclose(r[list(RAW)].to_numpy(float),s[list(F.COLS)].to_numpy(float),rtol=0,atol=1e-10)
    n=r[list(NHEAD)].to_numpy(float)
    assert np.isfinite(n).all() and (n>=1).all() and (n==np.floor(n)).all()
    photos=z.loc[s.obs_id].archived_photos.to_numpy(int)
    eligible=z.loc[s.obs_id].eligible_photos.to_numpy(int)>0
    assert eligible.sum()==21434
    assert z.eligible_photos.sum()==66145 and z.archived_photos.sum()==466629
    rows=[]
    for sp in ("Cirsium arvense","Cirsium vulgare"):
        for ra in ("native","introduced"):
            use=(s.taxon_name.to_numpy()==sp)&(s.range_state.to_numpy()==ra)
            for scope,mask in (("full",use),("archive_eligible",use&eligible)):
                one=(n==1).all(1)
                row=dict(species=sp,range_state=ra,scope=scope,records=int(mask.sum()),
                         one_photo=int((mask&(photos==1)).sum()),
                         one_usable_head_all_traits=int((mask&one).sum()),
                         one_photo_one_usable_head_all_traits=int((mask&one&(photos==1)).sum()))
                for j,t in enumerate(("angle","chroma","outline")):
                    row["one_usable_head_"+t]=int((mask&(n[:,j]==1)).sum())
                rows.append(row)
    tab=pd.DataFrame(rows);assert tab.query('scope=="full"').records.sum()==161089
    assert tab.query('scope=="archive_eligible"').records.sum()==21434
    assert ARCHIVE.stat().st_size==ARCHIVE_BYTES and hashfile(ARCHIVE)==ARCHIVE_SHA
    tables,formats,detail=inventory(ARCHIVE,PRIVATE)
    # No source filenames, individual keys, coordinates, credits, or images exported.
    tab.to_csv(OUT/"head_count_summary.csv",index=False)
    if tables.empty:tables=pd.DataFrame(columns=["member_path_sha256","depth","format","status"])
    tables.to_csv(OUT/"table_inventory.csv",index=False)
    formats.to_csv(OUT/"member_formats.csv",index=False)
    rec=dict(status="COMPLETE_HEAD_PROVENANCE_INVENTORY",source_records=297622,S2=161089,
             archive_eligible_S2=21434,original_measurement_rows=len(raw),original_measurement_schema=schema,
             numerical_archive_bytes=ARCHIVE_BYTES,numerical_archive_sha256=ARCHIVE_SHA,
             archive_inventory=detail,rows={"head_count_summary":len(tab),"table_inventory":len(tables),"member_formats":len(formats)},
             actual_head_link_validated=False,stage_validated=False,sex_validated=False,current_permission_verified=False,
             observation_requests=0,image_requests=0,aggregate_only=True,
             limitation="header-only inspection of one pinned numerical archive, no inferred same-head identity or historical raw image reconstruction")
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(json.dumps(rec),flush=True)

def self_test():
    assert classify_header(["obs_id","photo_id","head_id",*HEAD])["has_observation_photo_head_keys"]
    assert not classify_header(["obs_id",*RAW])["has_observation_photo_head_keys"]
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/"test.zip"
        nest=io.BytesIO()
        with ZipFile(nest,"w") as z:z.writestr("test.tsv","obs_id\tphoto_id\tannotation_unit_id\n")
        with ZipFile(p,"w") as z:
            z.writestr("observation.csv",",".join(["obs_id",*RAW])+"\n")
            z.writestr("nested.zip",nest.getvalue());z.writestr("uninspected.parquet",b"test")
        a,b,r=inventory(p,Path(d));assert len(a)==2 and r["budget"]["nested"]==1
        assert a.status.eq("header_inspected").all() and a.has_observation_photo_head_keys.sum()==1
    print("PASS bounded header-only provenance schema and nested inventory",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");args=ap.parse_args()
    if args.self_test:self_test()
    else:run()
