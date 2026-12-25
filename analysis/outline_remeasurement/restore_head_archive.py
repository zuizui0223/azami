"""Recover the exact old head archive without exposing personal metadata."""
import hashlib, json, os, subprocess, sys, zipfile
from pathlib import Path
import requests
EXPECTED='5f18b42d18cfcb81691c38ce0f04bcef754e6a67382025ea90110dbc50ae194b'
def sha(p): 
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def download(url, dest, headers=None):
 # Do not emit URLs or error strings with credential material.
 try:
  with requests.get(url,headers=headers,stream=True,timeout=(30,180)) as r:
   if r.status_code!=200:raise RuntimeError(f'HTTP_{r.status_code}')
   with dest.open('wb') as f:
    for chunk in r.iter_content(2**20):f.write(chunk)
 except Exception as e:
  raise RuntimeError('PROTECTED_DOWNLOAD_FAILED_'+type(e).__name__) from None
def restore(dest, manifest):
 dest.parent.mkdir(parents=True,exist_ok=True)
 if dest.exists() and sha(dest)==EXPECTED:return
 url=os.environ.get('AZAMI_EXHAUSTIVE_ARCHIVE_URL')
 token=os.environ.get('AZAMI_DRIVE_ACCESS_TOKEN')
 if url:
  download(url,dest)
 elif token:
  spec=json.loads(manifest.read_text())['chunked_files']['8269246732']
  part=dest.with_suffix('.part.zip')
  with dest.open('wb') as out:
   for row in spec['parts']:
    download('https://www.googleapis.com/drive/v3/files/'+row['drive_file_id']+'?alt=media',part,{'Authorization':'Bearer '+token})
    with zipfile.ZipFile(part) as z:
     assert len(z.namelist())==1
     with z.open(z.namelist()[0]) as f:
      h=hashlib.sha256()
      while chunk:=f.read(2**20):out.write(chunk);h.update(chunk)
      assert h.hexdigest()==row['raw_sha256']
    part.unlink();print('Verified archive chunk',row['part'],flush=True)
 else:
  # First attempt the original historical artifact; expired artifacts fail closed.
  with dest.open('wb') as f:
   p=subprocess.run(['gh','api','repos/zuizui0223/azami/actions/artifacts/8269246732/zip'],stdout=f,stderr=subprocess.DEVNULL)
  if p.returncode:raise RuntimeError('HEAD_ARCHIVE_NOT_AVAILABLE_IN_ACTIONS; authorize read-only Drive access or provide a protected archive URL secret')
 if sha(dest)!=EXPECTED:raise RuntimeError('HEAD_ARCHIVE_SHA256_MISMATCH')
 print('Verified exact exhaustive source archive SHA256',EXPECTED,flush=True)
if __name__=='__main__':
 restore(Path(sys.argv[1]),Path(sys.argv[2]))
