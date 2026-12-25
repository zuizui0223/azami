"""Receive authorized temporary Drive transfer URLs without logging or publishing them."""
import argparse,hashlib,json,os,zipfile
from pathlib import Path
from cryptography.hazmat.primitives import hashes,serialization
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
import requests
def receive(ticket,keypath,out,probe=False):
    key=bytes.fromhex(os.environ['AZAMI_METADATA_KEY'])
    raw=keypath.read_bytes()
    private=serialization.load_der_private_key(AESGCM(key).decrypt(raw[:12],raw[12:],b'azami-outline-transfer-key-v1'),None)
    t=json.loads(ticket.read_text())
    clear=b''.join(private.decrypt(bytes.fromhex(x),padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=None)) for x in t['blocks'])
    d=json.loads(clear)
    assert d['key_run']==t['key_run']
    spec=json.loads(Path('legacy/v3/reproducibility/durable_archive_manifest.json').read_text())['chunked_files']['8269246732']
    expected={q['part']:q['raw_sha256'] for q in spec['parts']}
    parts=d['parts']
    assert [p['part'] for p in parts]==([0] if probe else list(range(20)))
    out.parent.mkdir(parents=True,exist_ok=True)
    temp=out.with_suffix('.part.zip')
    full=hashlib.sha256()
    with out.open('wb') as dst:
        for p in parts:
            try:
                with requests.get(p['url'],stream=True,timeout=(30,180)) as r:
                    if r.status_code!=200:raise ValueError('HTTP_'+str(r.status_code))
                    with temp.open('wb') as f:
                        for b in r.iter_content(2**20):f.write(b)
            except Exception as e:
                detail=str(e) if isinstance(e,ValueError) and str(e).startswith('HTTP_') else type(e).__name__
                raise RuntimeError('PROTECTED_URL_TRANSFER_FAILED_'+detail) from None
            with zipfile.ZipFile(temp) as z:
                assert len(z.namelist())==1
                with z.open(z.namelist()[0]) as f:
                    h=hashlib.sha256()
                    while b:=f.read(2**20):
                        h.update(b);full.update(b);dst.write(b)
                assert h.hexdigest()==expected[p['part']], 'SHA256_CHUNK_MISMATCH'
            temp.unlink()
            print('Verified private source chunk',p['part'],flush=True)
    if not probe:assert full.hexdigest()==spec['original_sha256'],'ARCHIVE_SHA256_MISMATCH'
    print('TRANSFER_VERIFIED',flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('ticket',type=Path);a.add_argument('key',type=Path);a.add_argument('out',type=Path);a.add_argument('--probe',action='store_true')
    p=a.parse_args();receive(p.ticket,p.key,p.out,p.probe)
