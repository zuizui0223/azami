"""One preservation gate for the frozen V14.3 statistical estimands.

The original kernels, source, grids, random seeds, nulls, and inference are
not modified. A fresh result must pass the old numerical comparisons. Never
treat this replay as validation of a different estimator or as new evidence.
Private numeric inputs remain in the runner; export only one gate receipt.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

FROZEN = "0e5b912234f793360d775d5afa96507b5fdb6543"
CONFIG = {
    "part1": (15580092824, "64764b9e0a490249a6277d46e6bcf06911150829f8f2db44d4885319aa7b03db",
              "b8f300bd5ca6a3290ea2d14079c86e848431d46595c1a1b68dca1577a0aaf4b2",
              "work/v143_part1_aggregate_receipt", "PROCESSED_INPUT_REPLAY_VERIFIED"),
    "marginal": (15580871890, "9b33c15e4a530590df14e2c1859420e085be8d8261a05cba05a49f0f62a5c052",
                 "8e4719aab550b572678529e591ffc2fa98971aff0179c82950290982afdeaf58",
                 "work/v143_part2_marginal_receipt", "PROCESSED_INPUT_DIRECT_MARGINAL_REPLAY_VERIFIED"),
    "hypervolume": (15580247850, "38b8d8c3f2807cf8528aab70fc0dfd05740701c0ee84627870a57e06fc5002c8",
                    "b16ca53322ea25d9ea1b9c7df71d05df9674ce3d93db267745994b24e2c2ee3d",
                    "work/v143_hv_replay_receipt", "PRIMARY_HYPERVOLUME_REPLAY_VERIFIED"),
    "curves": (15580117811, "c72599ca5eb4c8e77d0e7c3afb1014f3573a635a3077fb57fe8155a0b3bd8a6f",
               "62e2e639e9b3e06f38a8b3794cf9bc0953f9d24474acdd224ccc944f04a3c3ac",
               "work/v143_curve_receipt", "CONDITIONAL_CURVE_REPLAY_VERIFIED"),
}

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def run(cwd, *args):
    subprocess.run(list(map(str,args)), cwd=cwd, check=True)

def py(cwd, module, *args):
    run(cwd, sys.executable, "-m", "analysis.v5."+module, *args)

def download(cwd, ident, target, expected):
    with target.open("wb") as f:
        subprocess.run(["gh","api",f"repos/zuizui0223/azami/actions/artifacts/{ident}/zip"],
                       stdout=f,cwd=cwd,check=True)
    if sha(target)!=expected: raise ValueError("Artifact byte hash differs from verified archive")

def copy_new(src,dst):
    if not src.is_file() or src.is_symlink() or dst.exists():
        raise ValueError("Missing input or non-fresh replay path")
    dst.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(src,dst)

def replay(kind, frozen, out):
    if subprocess.check_output(["git","rev-parse","HEAD"],cwd=frozen,text=True).strip()!=FROZEN:
        raise ValueError("Frozen scientific checkout changed")
    if (frozen/"work").exists():
        raise ValueError("Use fresh checkout; old receipts cannot pass this gate")
    with tempfile.TemporaryDirectory(prefix="azami-v154-") as tmp:
        tmp=Path(tmp)
        if kind=="aggregate":
            # This checks original R3 interval summaries, Holm arithmetic, nulls,
            # and every archived result/curve; it does NOT refit R3 bootstrap draws.
            arc=tmp/"conditional.zip"
            download(frozen,15578811700,arc,"bfe2c0846eaab181a422be54f61e8cd269321ee58a520ae654d82abe911bd78a")
            run(frozen,sys.executable,"manuscripts/v5_two_part_20261126/v143_review_candidate/build_candidate.py",arc)
            d=json.loads((frozen/"work/v143_review_candidate/author_provenance.json").read_text())
            assert d["verification"]["status"]=="AGGREGATE_CONSISTENCY_VERIFIED"
            assert (d["verification"]["tables"],d["verification"]["rows"])==(19,1751)
            report=dict(kind=kind,status="PASS",reference=FROZEN,tables=19,rows=1751,
                        scope="Original aggregate consistency only; R3 bootstrap distributions not refit.")
        else:
            ident,digest,inner,receipt_dir,status=CONFIG[kind]
            arc=tmp/"artifact.zip";download(frozen,ident,arc,digest)
            sealed=tmp/(kind+".zip.aesgcm")
            with zipfile.ZipFile(arc) as z:
                assert z.testzip() is None and len(z.namelist())==len(set(z.namelist()))
                names=[x for x in z.namelist() if Path(x).name==sealed.name]
                assert len(names)==1
                sealed.write_bytes(z.read(names[0]))
            assert sha(sealed)==inner
            private=tmp/"opened"
            # Uses existing domain-separated secret, AES-GCM and manifest hashes.
            # No key, decrypted input or intermediate model points are exported.
            py(frozen,"v143_archive_inputs","open",kind,"--source",sealed,"--output",private)
            m=json.loads((private/"MANIFEST.json").read_text())
            assert m["replay_status"]==status
            def put(rel):
                copy_new(private/rel,frozen/rel)
            def npzs(rel,n):
                members=sorted((private/rel).glob("*.npz"))
                assert len(members)==n
                for p in members: put(p.relative_to(private))
            def check_reference(rel):
                assert sha(private/rel)==sha(frozen/rel)
            if kind=="part1":
                npzs("work/v143_part1_private_inputs",2)
                # Existing provenance only, not prior numerical result receipts.
                copy_new(private/"work/v143_part1_aggregate_receipt/source_recovery.json",
                         frozen/"work/v143_part1_source_receipt.json")
                for p in (private/"analysis/v5/results/native_seasonality").glob("*.csv"):
                    check_reference(p.relative_to(private))
                for args in ((),("--matched-three",)):
                    py(frozen,"v143_part1_replay_kernel","--input","work/v143_part1_private_inputs",
                       "--output","work/v143_part1_recomputed",*args)
                py(frozen,"v143_part1_replay_audit","--input","work/v143_part1_private_inputs",
                   "--replay","work/v143_part1_recomputed","--output",receipt_dir)
            elif kind=="marginal":
                npzs("work/v143_part2_marginal_private",4)
                check_reference("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
                py(frozen,"v143_part2_marginal_replay")
            elif kind=="hypervolume":
                put("work/submission/private/r_hypervolume_inputs.csv")
                put("work/v143_hv_reference.zip")
                run(frozen,"Rscript","analysis/v5/v143_hv_primary_replay.R","--self-test")
                run(frozen,"Rscript","analysis/v5/v143_hv_primary_replay.R")
                py(frozen,"v143_hv_replay_audit","compare")
            elif kind=="curves":
                npzs("work/v143_curve_private",6)
                put("work/v143_curve_reference.zip")
                for name in ("fig5a_jackknife_vs_original.csv","fig5a_chroma_jackknife_grid.csv","fig5a_chroma_jackknife_contrasts.csv"):
                    check_reference("manuscripts/v5_two_part_20261126/v10_validation/"+name)
                py(frozen,"v143_curve_replay")
            receipt=json.loads((frozen/receipt_dir/"receipt.json").read_text())
            assert receipt["status"]==status
            report=dict(kind=kind,status="PASS",reference=FROZEN,artifact=ident,
                        receipt_status=status,scope=receipt.get("scope","Exact frozen numerical replay"))
            if kind=="part1":
                assert receipt["total_rows"]==240 and len(receipt["tables"])==7
                assert all(x["status"]=="matched" for x in receipt["tables"])
                report.update(rows=240,tables=7,exact_p_holm=True)
            if kind=="marginal": report.update(rows=4,exact_p_holm=receipt["exact_p_and_holm"])
            if kind=="hypervolume": report.update(rows=4,bootstrap_refit=False)
            if kind=="curves": report.update(rows=sum(x["rows"] for x in receipt["tables"]),tables=len(receipt["tables"]))
    out.mkdir(parents=True,exist_ok=True)
    (out/(kind+".json")).write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2),flush=True)

def consolidate(path,out):
    reports=[json.loads(p.read_text()) for p in sorted(path.rglob("*.json"))]
    assert len(reports)==5 and {r["kind"] for r in reports}==set(CONFIG)|{"aggregate"}
    assert all(r["status"]=="PASS" and r["reference"]==FROZEN for r in reports)
    result=dict(status="FROZEN_V143_REPLAY_AND_AGGREGATE_GATE_PASS",reference=FROZEN,
                checks=reports,new_statistical_method_validated=False,
                scope="Same historical estimands, original significance and uncertainty only. Not independent evidence or full hypervolume bootstrap refit.")
    out.mkdir(parents=True,exist_ok=True)
    (out/"preservation_gate.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--kind",choices=(*CONFIG,"aggregate","consolidate"),required=True)
    p.add_argument("--frozen",type=Path)
    p.add_argument("--receipts",type=Path)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.kind=="consolidate":consolidate(a.receipts,a.out)
    else:replay(a.kind,a.frozen.resolve(),a.out)
