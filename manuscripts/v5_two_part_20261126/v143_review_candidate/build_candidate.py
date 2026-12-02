"""Build the author-review aggregate candidate from exact allowlisted bytes."""
import csv
import hashlib
import io
import json
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT = ROOT / "work/v143_review_candidate"
PKG = OUT / "candidate"
TABLES = PKG / "tables"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def blob(raw):
    return hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()


def csv_rows(raw):
    return len(list(csv.DictReader(io.StringIO(raw.decode("utf-8")))))


def entry(path, raw):
    return {"path": path, "bytes": len(raw), "sha256": digest(raw)}


def write_zip(path):
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in sorted(p for p in PKG.rglob("*") if p.is_file()):
            i = zipfile.ZipInfo(f.relative_to(PKG).as_posix(), date_time=(1980, 1, 1, 0, 0, 0))
            i.compress_type = zipfile.ZIP_DEFLATED
            i.external_attr = 0o100644 << 16
            z.writestr(i, f.read_bytes())


def main():
    check(len(sys.argv) == 2, "Usage: build_candidate.py <conditional-replay-aggregate.zip>")
    config = json.loads((HERE / "source_allowlist.json").read_text(encoding="utf-8"))
    if OUT.exists():
        shutil.rmtree(OUT)
    TABLES.mkdir(parents=True)
    sources = []
    for item in config["repository_files"]:
        path = ROOT / item["path"]
        check(path.is_file() and not path.is_symlink() and path.resolve().is_relative_to(ROOT), "unexpected source path")
        raw = path.read_bytes()
        check(blob(raw) == item["git_blob"], "source blob mismatch: " + item["path"])
        check(csv_rows(raw) == item["rows"], "source row count: " + item["path"])
        check(Path(item["name"]).name == item["name"], "unsafe destination")
        (TABLES / item["name"]).write_bytes(raw)
        sources.append({**item, "sha256": digest(raw), "bytes": len(raw)})
    spec = config["conditional_artifact"]
    raw = Path(sys.argv[1]).read_bytes()
    check(digest(raw) == spec["sha256"], "conditional artifact SHA-256")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        check(z.testzip() is None and len(z.namelist()) == len(set(z.namelist())), "conditional ZIP integrity")
        receipt = json.loads(z.read("receipt.json"))
        check(receipt["status"] == "CONDITIONAL_CURVE_REPLAY_VERIFIED", "conditional status")
        counts = {r["file"]: r["rows"] for r in receipt["tables"]}
        check(counts == dict(spec["tables"]), "conditional receipt counts")
        for name, n in spec["tables"]:
            check(Path(name).name == name and name.endswith(".csv"), "unexpected artifact member")
            data = z.read(name)
            check(csv_rows(data) == n, "conditional CSV shape")
            check(not (TABLES / name).exists(), "duplicate destination")
            (TABLES / name).write_bytes(data)
            sources.append({"name": name, "rows": n, "artifact": spec["id"], "sha256": digest(data), "bytes": len(data)})
    shutil.copyfile(HERE / "verify.py", PKG / "verify.py")
    shutil.copyfile(HERE / "CANDIDATE_README.txt", PKG / "README.txt")
    manifest = {"status": "AUTHOR_REVIEW_CANDIDATE_NOT_RELEASED", "format_version": 1,
                "files": [entry(f.relative_to(PKG).as_posix(), f.read_bytes())
                          for f in sorted(p for p in PKG.rglob("*") if p.is_file())]}
    (PKG / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    result = json.loads(subprocess.check_output([sys.executable, str(PKG / "verify.py")], text=True))
    zip_path = OUT / "V14_3_aggregate_evidence_candidate.zip"
    write_zip(zip_path)
    with zipfile.ZipFile(zip_path) as z:
        check(z.testzip() is None, "candidate ZIP integrity")
    # Author provenance is intentionally outside the candidate ZIP.
    provenance = {
        "status": "AGGREGATE_CANDIDATE_VERIFIED_NOT_APPROVED_FOR_SUBMISSION",
        "source_commit": config["source_commit"],
        "builder_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "conditional_artifact": spec,
        "sources": sources,
        "verification": result,
        "candidate": entry(zip_path.name, zip_path.read_bytes()),
        "limitations": ["Aggregate verification, not independent model refitting.",
                        "No row-level or encrypted inputs, original photos, locations, manuscript or access keys.",
                        "No new data licence, public release or anonymous reviewer access authorized.",
                        "Neutral filenames and no direct author links do not guarantee anonymity."],
    }
    (OUT / "author_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    print("Candidate ZIP SHA-256:", provenance["candidate"]["sha256"])


if __name__ == "__main__":
    main()
