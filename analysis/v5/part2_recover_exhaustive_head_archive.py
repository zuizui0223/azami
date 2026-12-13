"""Reassemble the exact preserved exhaustive source; never upload source data.

Run within an authorized private processing environment that already has the
twenty original Drive ZIPs. Refuse changed chunks or aggregate source hash.
Header-only inventory of exact expected output filenames. No head rows exported.
"""
import argparse,csv,hashlib,json,os,tempfile
from pathlib import Path
from zipfile import ZipFile

EXPECTED_SHA="5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b"
EXPECTED_SIZE=923684917
MANIFEST=Path("legacy/v3/reproducibility/durable_archive_manifest.json")
BASENAMES={"exhaustive_continuous_head_level.csv","exhaustive_continuous_photo_level.csv",
           "exhaustive_continuous_observation_level.csv","exhaustive_yolo_crop_metadata.csv"}
TRAITS=("orientation_angle_degrees","corolla_lab_chroma","shape_aspect_ratio")
KEYS=("obs_id","photo_id","annotation_unit_id")
STATUS=("orientation_status","colour_status","shape_status")

def reconstruct(parts_dir,private_dir,parts,expected_sha,expected_size):
    private_dir.mkdir(mode=0o700,parents=True,exist_ok=True)
    fd,p=tempfile.mkstemp(prefix="exhaustive-restored-",suffix=".zip",dir=private_dir)
    p=Path(p)
    total=hashlib.sha256();n=0
    try:
        with os.fdopen(fd,"wb") as out:
            for item in sorted(parts,key=lambda x:int(x["part"])):
                f=parts_dir/f"exhaustive45-part-{int(item['part']):02d}.zip"
                h=hashlib.sha256()
                with ZipFile(f) as z:
                    members=[x for x in z.infolist() if not x.is_dir()]
                    assert len(members)==1,"expected a single raw member per wrapped ZIP"
                    with z.open(members[0]) as src:
                        for block in iter(lambda:src.read(1024*1024),b""):
                            n+=len(block)
                            assert n<=expected_size,"reconstructed source exceeds pinned size"
                            h.update(block);total.update(block);out.write(block)
                assert h.hexdigest()==item["raw_sha256"],"raw chunk hash mismatch"
        assert n==expected_size and total.hexdigest()==expected_sha,"full archive identity mismatch"
        return p
    except BaseException:
        p.unlink(missing_ok=True)
        raise

def schema(path):
    result=[]
    with ZipFile(path) as z:
        for m in z.infolist():
            name=Path(m.filename).name
            if name not in BASENAMES or m.is_dir():continue
            with z.open(m) as f:b=f.readline(131073)
            assert 0<len(b)<=131072
            c=next(csv.reader([b.decode("utf-8-sig").rstrip("\r\n")],strict=True))
            result.append(dict(expected_basename=name,path_sha256=hashlib.sha256(m.filename.encode()).hexdigest(),
                               columns=len(c),unique_columns=len(set(c))==len(c),
                               has_keys=set(KEYS)<=set(c),has_trait_values=set(TRAITS)<=set(c),
                               has_usability=set(STATUS)<=set(c)))
    return result

def main(parts_dir,private_dir,report):
    m=json.loads(MANIFEST.read_text())["chunked_files"]["8269246732"]
    assert m["original_sha256"]==EXPECTED_SHA
    parts=m["parts"];assert sorted(int(x["part"]) for x in parts)==list(range(20))
    p=reconstruct(parts_dir,private_dir,parts,EXPECTED_SHA,EXPECTED_SIZE)
    try:
        rows=schema(p)
        heads=[r for r in rows if r["expected_basename"]=="exhaustive_continuous_head_level.csv"]
        candidate=len(heads)==1 and all(heads[0][k] for k in ("unique_columns","has_keys","has_trait_values","has_usability"))
        rec=dict(status="VERIFIED_ARCHIVE_HEADER_ONLY",parts=20,bytes=EXPECTED_SIZE,sha256=EXPECTED_SHA,
                 expected_tables=rows,head_schema_candidate=bool(candidate),actual_head_link_validated=False,
                 stage_validated=False,sex_validated=False,current_permission_verified=False,
                 aggregate_only=True)
        report.parent.mkdir(parents=True,exist_ok=True)
        report.write_text(json.dumps(rec,indent=2)+"\n")
        print(json.dumps(rec,indent=2))
    finally:
        p.unlink(missing_ok=True)

def self_test():
    import io
    with tempfile.TemporaryDirectory() as d:
        r=Path(d);source=io.BytesIO()
        with ZipFile(source,"w") as z:
            z.writestr("private/exhaustive_continuous_head_level.csv",",".join(KEYS+TRAITS+STATUS)+"\n")
        raw=source.getvalue();parts=[]
        for i,b in enumerate((raw[:len(raw)//2],raw[len(raw)//2:])):
            with ZipFile(r/f"exhaustive45-part-{i:02d}.zip","w") as z:z.writestr("chunk",b)
            parts.append(dict(part=i,raw_sha256=hashlib.sha256(b).hexdigest()))
        sha=hashlib.sha256(raw).hexdigest()
        p=reconstruct(r,r/"private",parts,sha,len(raw))
        rows=schema(p)
        assert len(rows)==1 and rows[0]["has_keys"] and rows[0]["has_trait_values"] and rows[0]["has_usability"]
        p.unlink()
        bad=[dict(x) for x in parts];bad[0]["raw_sha256"]="0"*64
        try:reconstruct(r,r/"private",bad,sha,len(raw))
        except AssertionError:pass
        else:raise AssertionError("corrupt chunk accepted")
        assert not list((r/"private").iterdir())
    print("PASS exact chunk reconstruction, header-only inspection, corrupt-chunk rejection and cleanup")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--parts-dir",type=Path);p.add_argument("--private-dir",type=Path)
    p.add_argument("--report",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.parts_dir and a.private_dir and a.report:main(a.parts_dir,a.private_dir,a.report)
    else:p.error("--parts-dir, --private-dir, --report are required")
