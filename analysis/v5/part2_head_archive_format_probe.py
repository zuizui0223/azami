"""Diagnose opaque members of one authenticated numerical archive.

No private row data, member paths, credentials, decoded values, or arbitrary
archive extraction. Inspect only file signatures and bounded manifest structure.
"""
import argparse,collections,csv,hashlib,json,re
from pathlib import Path
from zipfile import ZipFile
from analysis.v5.part2_recover_exhaustive_head_archive import BASENAMES,KEYS,TRAITS,STATUS,self_test as reconstruction_test

SHA="d2cfc1787796782ceb763a0bea7c0bfa19d385e246eb1270ae8c4c3122348fe5"
SIZE=705331143
JSON_CAP=16*1024*1024
HEADER_CAP=131072
MANIFEST_FIELDS=("files","entries","members","parts","chunks","objects","sha256","path","filename","name","format","encoding","compression","encrypted","cipher","nonce","size","source","source_sha256","schema_version")

def signature(b):
    for key,p in (("ZIP",b"PK\x03\x04"),("GZIP",b"\x1f\x8b"),("ZSTD",b"\x28\xb5\x2f\xfd"),("BZIP2",b"BZh"),("XZ",b"\xfd7zXZ\0"),("PARQUET",b"PAR1"),("ARROW",b"ARROW1"),("NPY",b"\x93NUMPY"),("PNG",b"\x89PNG\r\n\x1a\n"),("JPEG",b"\xff\xd8\xff"),("SQLITE",b"SQLite format 3\x00")):
        if b.startswith(p):return key
    if b.lstrip().startswith((b"{",b"[")):return "JSON_LIKE"
    if not b:return "EMPTY"
    try:
        s=b.decode("utf-8")
        if all(x.isprintable() or x in "\r\n\t" for x in s):
            return "TEXT_LIKE"
    except UnicodeError:pass
    return "UNKNOWN_BINARY"

def manifest_summary(doc):
    counts=collections.Counter();matches=collections.Counter();nodes=0
    stack=[doc]
    while stack:
        x=stack.pop();nodes+=1
        assert nodes<=2000000,"manifest node cap exceeded"
        if isinstance(x,dict):
            for k,v in x.items():
                if k in MANIFEST_FIELDS:counts[k]+=1
                # File paths may occur as mapping keys or values.
                for n in BASENAMES:
                    if k==n or k.endswith("/"+n):matches[n]+=1
                stack.append(v)
        elif isinstance(x,list):stack.extend(x)
        elif isinstance(x,str):
            for n in BASENAMES:
                if x==n or x.endswith("/"+n):matches[n]+=1
    return dict(top_type=type(doc).__name__,top_items=len(doc) if isinstance(doc,(list,dict)) else None,
                nodes=nodes,recognized_fields=dict(counts),expected_basename_references=dict(matches))

def inspect(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for q in iter(lambda:f.read(1024*1024),b""):h.update(q)
    assert path.stat().st_size==SIZE and h.hexdigest()==SHA,"source identity mismatch"
    formats=collections.Counter();extensions=collections.Counter();manifests=[];headers=[]
    with ZipFile(path) as z:
        for m in z.infolist():
            if m.is_dir():continue
            ext=Path(m.filename).suffix.lower()
            # Limit emitted suffixes to safe generic syntax. No filenames.
            extensions[ext if re.fullmatch(r"\.[a-z0-9]{1,12}",ext) else "(none/other)"]+=1
            with z.open(m) as f:b=f.read(64)
            fmt=signature(b);formats[fmt]+=1
            if ext==".json" and m.file_size<=JSON_CAP:
                try:manifests.append(manifest_summary(json.loads(z.read(m))))
                except (ValueError,UnicodeError,AssertionError):manifests.append({"status":"manifest_unreadable_or_above_node_cap"})
            if fmt=="TEXT_LIKE":
                with z.open(m) as f:b=f.readline(HEADER_CAP+1)
                if not (0<len(b)<=HEADER_CAP):continue
                try:
                    for sep in (",","\t"):
                        cols=next(csv.reader([b.decode("utf-8-sig").rstrip("\r\n")],delimiter=sep,strict=True))
                        if set(KEYS)<=set(cols):
                            headers.append(dict(member_path_sha256=hashlib.sha256(m.filename.encode()).hexdigest(),
                                has_keys=True,has_traits=set(TRAITS)<=set(cols),has_usability=set(STATUS)<=set(cols)))
                            break
                except (UnicodeError,csv.Error,StopIteration):pass
    return dict(status="FORMAT_DIAGNOSTIC_ONLY",source_sha256=SHA,source_bytes=SIZE,
                member_signatures=dict(formats),member_extensions=dict(extensions),manifest_summaries=manifests,
                candidate_plaintext_head_headers=headers,actual_head_link_validated=False,aggregate_only=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--source",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:
        reconstruction_test()
        assert signature(b"PK\x03\x04")== "ZIP" and signature(b"\x1f\x8b")== "GZIP"
        assert signature(b"\x00\xff")== "UNKNOWN_BINARY"
        d=manifest_summary({"files":[{"path":"test/exhaustive_continuous_head_level.csv","chunks":["a","b"]}]})
        assert d["expected_basename_references"]["exhaustive_continuous_head_level.csv"]==1
        print("PASS bounded manifest and signature contracts")
    else:
        assert a.source and a.out
        r=inspect(a.source);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(r,indent=2))
