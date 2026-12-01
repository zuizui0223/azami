"""Package the exact repository-backed SI and its directly linked files.

This exporter is read-only with respect to research data. It selects tracked
public repository files, never work/submission/private or confidential inputs.
The original aggregate artifacts are handled separately. No analysis is run.
"""
import hashlib,json,os,re,subprocess
from pathlib import Path
import shutil
ROOT=Path.cwd().resolve()
P=ROOT/"manuscripts/v5_two_part_20261126"
OUT=ROOT/"work/si_export"
tracked=set(subprocess.check_output(["git","ls-files","-z"]).decode().split("\0"))
start=[P/"V13_1_SUPPORTING_INFORMATION.md",P/"V13_1_SUPPORTING_FIGURE_LEGENDS.md",P/"CURRENT_INTEGRATION_STATUS_20261201.md",
P/"Azami_V10_supporting_tables.xlsx",P/"V5_SUPPORTING_INFORMATION_MAP.md"]
files=set(start)
# Keep every direct link in current SI, legends and earlier evidence ledger.
for f in start:
    if f.suffix!=".md":continue
    for v in re.findall(r"\]\(([^)\s]+)\)",f.read_text(encoding="utf-8")):
        if v.startswith(("http://","https://","#","mailto:")):continue
        q=(f.parent/v.split("#")[0]).resolve()
        assert q.is_relative_to(ROOT),v
        assert q.is_file(),v
        files.add(q)
# The audited new result tables and figures are also explicitly retained.
for pat in ["part2_direct_*_20261201.csv","PART2_DIRECT_*20261201.md",
            "v10_validation/*.csv","v10_validation/*.json","v10_validation/*.md","v10_validation/*.svg"]:
    files.update(P.glob(pat))
# Only public tracked files; the exporter does not restore or access secrets.
manifest=[]
for f in sorted(files):
    rel=f.relative_to(ROOT)
    assert str(rel) in tracked and f.is_file()
    assert not any(s.lower() in {"private","secrets"} for s in rel.parts)
    assert f.suffix.lower() in {".md",".csv",".json",".xlsx",".svg",".pdf",".py",".txt"}
    dest=OUT/"repository_snapshot"/rel
    dest.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(f,dest)
    digest=hashlib.sha256(f.read_bytes()).hexdigest()
    manifest.append(dict(path=str(rel),bytes=f.stat().st_size,sha256=digest))
(OUT/"manifest.json").write_text(json.dumps(dict(source_commit=subprocess.check_output(["git","rev-parse","HEAD"]).decode().strip(),files=manifest),indent=2)+"\n")
print("Exported",len(manifest),"tracked files; no source data restoration.")
