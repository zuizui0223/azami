"""Export only the adopted three traits from the authenticated full-run output.

Do not rerun image measurement. Other columns are internal QC/comparison only.
Input and output are encrypted; report only aggregate coverage.
"""
import argparse,gzip,io,json,os
from pathlib import Path
import pandas as pd
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

FIELDS=['obs_id','outline_final_median','orientation_final_median','chroma_final_median']
def select_three(d):
    result=d.loc[:,FIELDS].copy()
    assert result.obs_id.notna().all() and result.obs_id.is_unique
    return result

def main(src,out):
    b=src.read_bytes()
    aes=AESGCM(bytes.fromhex(os.environ['AZAMI_METADATA_KEY']))
    clear=aes.decrypt(b[:12],b[12:],b'azami-final-traits-observation-v1')
    d=select_three(pd.read_csv(io.BytesIO(gzip.decompress(clear)),dtype={'obs_id':str}))
    assert len(d)==406582
    out.mkdir(parents=True,exist_ok=True)
    nonce=os.urandom(12)
    sealed=nonce+aes.encrypt(nonce,gzip.compress(d.to_csv(index=False).encode(),mtime=0),
                            b'azami-three-traits-observation-v1')
    (out/'observations-three-traits.aesgcm').write_bytes(sealed)
    receipt=dict(observations=len(d),traits=FIELDS[1:],
                 available={k:int(d[k].notna().sum()) for k in FIELDS[1:]},
                 complete=int(d[FIELDS[1:]].notna().all(axis=1).sum()))
    (out/'three_traits_receipt.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(receipt))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('input',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();main(a.input,a.out)
