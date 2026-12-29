"""Build a deterministic internal aggregate/source snapshot from exact Git objects."""
import argparse,hashlib,json,subprocess,zipfile
from pathlib import Path
P=Path(__file__).resolve().parent
a=argparse.ArgumentParser()
a.add_argument('--repo',type=Path,default=Path('.'))
a.add_argument('--source-dir',type=Path,help='Locally staged files matching manifest')
a.add_argument('--output',type=Path,required=True)
args=a.parse_args()
m=json.loads((P/'source_manifest.json').read_text());files={}
for f in m['files']:
 name=f['name'];assert not Path(name).is_absolute() and '..' not in Path(name).parts and name not in files
 b=(args.source_dir/name).read_bytes() if args.source_dir else subprocess.check_output(['git','-C',str(args.repo),'show',f['commit']+':'+f['source']])
 assert len(b)==f['bytes'] and hashlib.sha256(b).hexdigest()==f['sha256'],name
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==f['git_blob'],name
 files[name]=b
for name in ('README.md','DATA_DICTIONARY.md','source_manifest.json','validate_aggregates.py','requirements-validation.txt'):
 files[name]=(P/name).read_bytes()
with zipfile.ZipFile(args.output,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
 for name,b in sorted(files.items()):
  i=zipfile.ZipInfo(name,date_time=(2026,12,29,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;i.external_attr=0o644<<16
  z.writestr(i,b,compresslevel=9)
with zipfile.ZipFile(args.output) as z:assert z.testzip() is None
print(len(m['files']),'source objects;',len(files),'files;',args.output.stat().st_size,'bytes; sha256',hashlib.sha256(args.output.read_bytes()).hexdigest())
