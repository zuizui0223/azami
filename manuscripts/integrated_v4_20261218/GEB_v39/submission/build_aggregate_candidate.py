"""Build a local, aggregate-only candidate from the pinned Git revision or staged files."""
import argparse, hashlib,json,subprocess,zipfile
from pathlib import Path
P=Path(__file__).resolve().parent
a=argparse.ArgumentParser()
a.add_argument('--repo',type=Path,default=Path('.'))
a.add_argument('--source-dir',type=Path,help='Directory already containing the verified data/ files')
a.add_argument('--output',type=Path,required=True)
args=a.parse_args()
m=json.loads((P/'source_manifest.json').read_text())
files={}
for f in m['files']:
    b=(args.source_dir/f['name']).read_bytes() if args.source_dir else subprocess.check_output(['git','-C',str(args.repo),'show',m['commit']+':'+f['source']])
    assert len(b)==f['bytes'] and hashlib.sha256(b).hexdigest()==f['sha256'],f['name']
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==f['git_blob']
    files[f['name']]=b
files['README.txt']=(P/'aggregate_README.txt').read_bytes()
files['validate_aggregates.py']=(P/'validate_aggregates.py').read_bytes()
with zipfile.ZipFile(args.output,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
    for name,b in sorted(files.items()):
        i=zipfile.ZipInfo(name,date_time=(2026,12,23,0,0,0)); i.compress_type=zipfile.ZIP_DEFLATED; i.external_attr=0o644<<16
        z.writestr(i,b,compresslevel=9)
print(len(files),'files;',args.output.stat().st_size,'bytes; sha256',hashlib.sha256(args.output.read_bytes()).hexdigest())
