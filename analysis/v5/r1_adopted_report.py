"""Read-only adopted R1 reporting and optional replay comparison."""
import argparse,csv,hashlib,io,json,math,tempfile
from pathlib import Path
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"analysis/v5"
RES=BASE/"results"
DOC=ROOT/"manuscripts/r1_adopted_20261209"
MANIFEST=BASE/"r1_adopted_manifest_20261209.json"
TOL=2e-6
def blob(path):
    b=path.read_bytes()
    return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def read(p):
    with p.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))
def one(rows,**kw):
    q=[r for r in rows if all(r.get(k)==v for k,v in kw.items())]
    assert len(q)==1,kw
    return q[0]
def close(x,y,atol=1e-10):
    assert math.isclose(float(x),float(y),rel_tol=0,abs_tol=atol),(x,y)
def variance():
    s=(RES/"part1_grid_free_all_eligible/RESULTS_JA.md").read_text(encoding="utf-8")
    part=s.split("### VARIANCE\n",1)[1]
    return list(csv.DictReader(io.StringIO(part.split(chr(96)*3+"csv\n",1)[1].split(chr(96)*3,1)[0])))
def check():
    manifest=json.loads(MANIFEST.read_text())
    for k in ("frozen_files","unchanged_reference_files"):
        for name,sha in manifest[k].items():
            assert blob(ROOT/name)==sha,("changed frozen blob",name)
    A=variance()
    B=read(RES/"r1_dyadic_spatial_phylogenetic/refit_intervals_log.csv")
    C=read(RES/"r1_within_dyadic_distributions/meta_models_log.csv")
    F=read(DOC/"figure2_data.csv")
    assert len(F)==7 and len(B)==6 and len(C)==6
    for trait,f in zip(("joint3","angle","chroma","outline","joint2_angle_chroma"),F[:5]):
        a=one(A,cohort="joint",mode="equal_taxon",level="within_taxon",trait=trait)
        z=one(A,cohort="joint",mode="equal_taxon",level="among_taxa",trait=trait)
        close(float(a["estimate"])+float(z["estimate"]),1,2e-9)
        close(float(a["estimate"])*100,f["estimate"])
        if f["lo"]:
            for k in ("lo","hi"):close(float(a[k])*100,f[k])
    b=one(B,panel="global_section_spatial",metric="trait_density_overlap")
    c=one(C,panel="global",metric="trait_density_overlap")
    for f,r,lo,hi in ((F[5],b,"refit_lo","refit_hi"),(F[6],c,"block_lo","block_hi")):
        for k,l in (("estimate","beta"),("lo",lo),("hi",hi)):close(f[k],r[l])
    assert b["valid_deletions"]==b["planned_deletions"]=="152"
    assert int(float(c["valid_deletions"]))==int(float(c["blocks"]))==25
    assert float(b["refit_lo"])>0 and float(c["block_lo"])<0<float(c["block_hi"])
    M=RES/"r1_measurement_support_validation"
    am=read(M/"among_models_log.csv");wi=read(M/"within_models_log.csv")
    assert len(am)==8 and len(wi)==4
    assert all(r["gate"]=="True" for r in am+wi)
    assert len({(r["panel"],r["traits"],r["metric"]) for r in am+wi})==12
    for r in am+wi:
        planned=int(float(r.get("planned_deletions") or r.get("blocks")))
        valid=int(float(r["valid_deletions"]))
        assert bool(r["block_lo"])==bool(r["block_hi"])==(valid==planned)
    for metric in ("trait_density_overlap","trait_hdr_jaccard"):
        x=one(am,panel="all242",traits="three",metric=metric)
        y=one(B,panel="global_section_spatial",metric=metric)
        for a,k in (("beta_reference","beta"),("block_lo","refit_lo"),("block_hi","refit_hi")):close(x[a],y[k])
        x=one(wi,panel="global",traits="three",metric=metric)
        y=one(C,panel="global",metric=metric)
        for k in ("beta","block_lo","block_hi"):
            if y[k]:close(x[k],y[k])
            else:assert x[k]==""
    assert one(am,panel="ge40_81",traits="angle_chroma",metric="trait_density_overlap")["valid_deletions"]=="26"
    geo=read(RES/"r1_dyadic_spatial_phylogenetic/geographic_comparison_log.csv")
    assert len(geo)==6 and all(r["both_gates"]==r["same_sign"]=="True" for r in geo)
    for f in ("0","1","2"):
        r=one(geo,fold=f,metric="trait_density_overlap")
        assert 0<float(r["fold_deleted_beta"])<float(r["matched_original_beta"])
        close(float(r["fold_deleted_beta"])-float(r["matched_original_beta"]),r["difference"])
    assert len(selected_rows(am,"focused"))==3 and len(selected_rows(wi,"focused"))==2
    ET.parse(DOC/"FIGURE_2_R1.svg")
    print(json.dumps(dict(status="R1_FROZEN_AGGREGATES_VERIFIED",frozen_files=len(manifest["frozen_files"]),
        protected_R2_PartII_files=len(manifest["unchanged_reference_files"]),figure_rows=7,archived_model_rows=12,focused_replay_rows=5,geographic_archive_rows=6,
        primary_coefficients=[float(b["beta"]),float(c["beta"])],no_refit=True),indent=2))
def selected_rows(rows,scope):
    if scope=="archive":return rows
    assert scope=="focused"
    return [r for r in rows if r["metric"]=="trait_density_overlap"
            and not (r["panel"]=="ge40_81" and r["traits"]=="angle_chroma")]
def compare_replay(path,scope="focused"):
    old=variance();new=read(path/"variance.csv")
    for r in [x for x in old if x["cohort"]=="joint"]:
        v=one(new,**{k:r[k] for k in ("cohort","mode","level","trait")})
        for k in ("estimate","lo","hi"):close(v[k],r[k],TOL)
        assert v["valid"]==r["valid"]
    m=RES/"r1_measurement_support_validation"
    for mode in ("among","within"):
        old=selected_rows(read(m/(mode+"_models_log.csv")),scope);new=read(path/mode/"models.csv")
        assert len(old)==len(new)==({"among":3,"within":2} if scope=="focused" else {"among":8,"within":4})[mode]
        for a in old:
            b=one(new,**{k:a[k] for k in ("panel","traits","metric")})
            for k in ("gate","status"):assert a[k]==b[k]
            for k in ("taxa","pairs","valid_deletions","beta_reference" if mode=="among" else "beta","block_lo","block_hi","raw_slope"):
                if not a[k]:assert not b[k],(mode,k)
                else:close(a[k],b[k],TOL)
    print("PASS original A variance and "+str(5 if scope=="focused" else 12)+" "+scope+" among/within rows; references unchanged")
def fixture_check():
    # Exercise both output inventories and the failure path without real-data
    # replay. Fixtures are frozen aggregate rows, not new estimates.
    def write(p,rows):
        p.parent.mkdir(parents=True,exist_ok=True)
        with p.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    m=RES/"r1_measurement_support_validation"
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)
        write(p/"variance.csv",[r for r in variance() if r["cohort"]=="joint"])
        for scope in ("focused","archive"):
            for mode in ("among","within"):
                write(p/mode/"models.csv",selected_rows(read(m/(mode+"_models_log.csv")),scope))
            compare_replay(p,scope)
        # A changed coefficient in an otherwise valid archive must fail.
        rows=read(p/"among/models.csv");rows[0]["beta_reference"]="999"
        write(p/"among/models.csv",rows)
        try:compare_replay(p,"archive")
        except AssertionError:pass
        else:raise AssertionError("changed coefficient accepted")
    print("PASS focused/archive verifier fixtures and changed-coefficient rejection (no refit)")
def main():
    p=argparse.ArgumentParser();p.add_argument("--check",action="store_true");p.add_argument("--verify-replay",type=Path);p.add_argument("--scope",choices=("focused","archive"),default="focused");p.add_argument("--self-test",action="store_true")
    a=p.parse_args();check()
    if a.self_test:fixture_check()
    if a.verify_replay:compare_replay(a.verify_replay,a.scope)
if __name__=="__main__":main()
