"""Author-only encrypted processed inputs. No plaintext is uploaded.

Envelope: magic | 32-byte random HKDF salt | 12-byte random AES-GCM nonce |
ciphertext (including 16-byte tag). The authenticated context includes the
bundle kind. The key is domain-separated from the existing measurement key.
The existing key must also be retained outside GitHub in the authors' own
secure backup. Never put the key in an argument, log, artifact or release.
"""
import argparse,hashlib,io,json,os,stat,subprocess,zipfile
from pathlib import Path
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.kdf.hkdf import HKDF
MAGIC=b"AZAMI-V143-INPUTS-v1\0"
KINDS=("part1","marginal","hypervolume","curves")
BASE="00f0c29b1d8496701ad6168cfa6e130fdaeb0efb"
REPLAY_COMMIT="bb55bad0750700b10a660c7bb09a9348f1578fb3"
REC={
"part1":("work/v143_part1_aggregate_receipt","PROCESSED_INPUT_REPLAY_VERIFIED"),
"marginal":("work/v143_part2_marginal_receipt","PROCESSED_INPUT_DIRECT_MARGINAL_REPLAY_VERIFIED"),
"hypervolume":("work/v143_hv_replay_receipt","PRIMARY_HYPERVOLUME_REPLAY_VERIFIED"),
"curves":("work/v143_curve_receipt","CONDITIONAL_CURVE_REPLAY_VERIFIED"),
}
def sha(b):return hashlib.sha256(b).hexdigest()
def file_sha(p):return sha(p.read_bytes())
def key(kind,salt):
    master=bytes.fromhex(os.environ["AZAMI_MEASUREMENTS_KEY"])
    if len(master)!=32:raise ValueError("Expected existing 256-bit measurement key")
    return HKDF(algorithm=hashes.SHA256(),length=32,salt=salt,
                info=b"azami/v14.3/author-only/processed-inputs/"+kind.encode()).derive(master)
def aad(kind):return MAGIC+kind.encode()
def encrypt(kind,clear):
    salt=os.urandom(32);nonce=os.urandom(12)
    return MAGIC+salt+nonce+AESGCM(key(kind,salt)).encrypt(nonce,clear,aad(kind))
def decrypt(kind,sealed):
    n=len(MAGIC)
    if sealed[:n]!=MAGIC or len(sealed)<n+32+12+16:raise ValueError("Bad envelope")
    salt=sealed[n:n+32];nonce=sealed[n+32:n+44]
    return AESGCM(key(kind,salt)).decrypt(nonce,sealed[n+44:],aad(kind))
def paths(kind):
    root,status=REC[kind];root=Path(root)
    receipt=json.loads((root/"receipt.json").read_text())
    assert receipt["status"]==status
    files={}
    def add(p,name=None):
        p=Path(p)
        assert p.is_file() and not p.is_symlink()
        name=str(p) if name is None else name
        assert name not in files and not Path(name).is_absolute() and ".." not in Path(name).parts
        files[name]=p
    def collect(folder,n):
        f=sorted(Path(folder).glob("*.npz"));assert len(f)==n
        for p in f:add(p)
    if kind=="part1":
        collect("work/v143_part1_private_inputs",2)
        for p in sorted(Path("analysis/v5/results/native_seasonality").glob("*.csv")):add(p)
    elif kind=="marginal":
        collect("work/v143_part2_marginal_private",4)
        add("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
    elif kind=="hypervolume":
        add("work/submission/private/r_hypervolume_inputs.csv")
        add("work/v143_hv_block_input/r_hypervolume_inputs.csv")
        add("work/v143_hv_block_input/block_alignment_receipt.json")
        add("work/v143_hv_reference.zip")
    elif kind=="curves":
        collect("work/v143_curve_private",6)
        add("work/v143_curve_reference.zip")
        for name in ("fig5a_jackknife_vs_original.csv","fig5a_chroma_jackknife_grid.csv","fig5a_chroma_jackknife_contrasts.csv"):
            add(Path("manuscripts/v5_two_part_20261126/v10_validation")/name)
    for p in sorted(root.iterdir()):
        if p.is_file() and p.suffix.lower() in {".csv",".json",".py",".r",".txt"}:add(p)
    # Store a self-contained source snapshot once, excluding raw inputs and
    # non-code assets. The other bundles share that code snapshot.
    if kind=="part1":
        tracked=subprocess.check_output(["git","ls-files","-z"]).decode().split("\0")
        for p in sorted(tracked):
            if p and ((p.startswith(("analysis/","legacy/","tests/","src/","scripts/","manuscripts/"))
                       and Path(p).suffix.lower() in {".py",".r"}) or p in {"LICENSE","pyproject.toml"}):
                add(p,"source_snapshot/"+p)
    return files,receipt
def check_zip(clear,kind):
    with zipfile.ZipFile(io.BytesIO(clear)) as z:
        names=z.namelist()
        assert len(names)==len(set(names)) and "MANIFEST.json" in names
        m=json.loads(z.read("MANIFEST.json"));assert m["kind"]==kind and m["base_commit"]==BASE
        assert set(names)==set(m["files"])|{"MANIFEST.json"}
        for name,rec in m["files"].items():
            assert not Path(name).is_absolute() and ".." not in Path(name).parts
            b=z.read(name);assert len(b)==rec["bytes"] and sha(b)==rec["sha256"]
    return m
def seal(kind,out):
    files,receipt=paths(kind)
    m={"kind":kind,"base_commit":BASE,"replay_commit":REPLAY_COMMIT,
       "archive_build_commit":subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
       "scope":"AUTHOR ONLY; encrypted; redistribution approval pending. Primary replay passed. HV block input saved for future full bootstrap; no new 796-draw refit claimed.",
       "replay_status":receipt["status"],"files":{}}
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,path in sorted(files.items()):
            b=path.read_bytes()
            m["files"][name]={"bytes":len(b),"sha256":sha(b)}
            z.writestr(name,b)
        z.writestr("MANIFEST.json",json.dumps(m,indent=2,sort_keys=True)+"\n")
    clear=buf.getvalue()
    sealed=encrypt(kind,clear)
    restored=decrypt(kind,sealed);assert restored==clear
    check_zip(restored,kind)
    out.mkdir(parents=True,exist_ok=True)
    target=out/(kind+".zip.aesgcm")
    target.write_bytes(sealed)
    report={"kind":kind,"status":"AUTHENTICATED_ROUNDTRIP_VERIFIED",
            "asset":target.name,"bytes":len(sealed),"sha256":file_sha(target),
            "files":len(files),"replay_status":receipt["status"],
            "archive_build_commit":m["archive_build_commit"],
            "encryption":"AES-256-GCM, HKDF-SHA256 domain-separated existing measurement key; random salt and nonce",
            "publication_approved":False}
    (out/(kind+".json")).write_text(json.dumps(report,indent=2)+"\n")
    print(kind,"encrypted and authenticated;",len(files),"files; no plaintext upload")
def open_archive(kind,source,out):
    clear=decrypt(kind,source.read_bytes());m=check_zip(clear,kind)
    if out.exists():raise ValueError("Refuse to overwrite extraction directory")
    out.mkdir(parents=True,mode=0o700)
    with zipfile.ZipFile(io.BytesIO(clear)) as z:
        for name in z.namelist():
            p=out/name;p.parent.mkdir(parents=True,exist_ok=True)
            fd=os.open(p,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600)
            with os.fdopen(fd,"wb") as f:f.write(z.read(name))
    print(kind,"authenticated and extracted locally;",len(m["files"]),"files")
def main():
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=("seal","open"))
    p.add_argument("kind",choices=KINDS)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--source",type=Path)
    a=p.parse_args()
    if a.mode=="seal":seal(a.kind,a.output)
    else:
        if a.source is None:p.error("--source required for open")
        open_archive(a.kind,a.source,a.output)
if __name__=="__main__":main()
