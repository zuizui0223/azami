"""One-time encrypted handoff of aligned S1 climate values to authorized local analysis.

Only encrypted arrays, public-key fingerprint, counts, and digests are uploaded.
No observation IDs, geographic coordinates, observer IDs, taxon names or phenotype
measurements are written to the transfer payload. Row order is bound by an
ordered observation-ID SHA-256 checked at the receiving end. No model refits.
"""
import argparse,hashlib,io,json,os,sys
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives import hashes,serialization
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from analysis.v4.s1_climate_trait_hypervolume import load_source,PHENOTYPE,CLIMATE
from analysis.v5.part1_section_workflow import EXTRA

PUB=b"""-----BEGIN PUBLIC KEY-----
MIIBojANBgkqhkiG9w0BAQEFAAOCAY8AMIIBigKCAYEAquGjMNKQr1zMVeR4rkwD
imKuCOrLDkReP6eLNPkaiIxfmewPvfyNGXgtUQEvUeEcBNxt77qQpRxCTfi1rTyZ
WdYIPw6YQujPPevJE3NRv31gf5zzmDg7oSRlLh8RMhjdOfRZEugEQvJbw7rEEFQ7
3iZQOXkwfv2TuEw6+dOSuNCFdv84l92yWVEBru199cvOl+juGuHWd+33sqreeQOm
+9HvDtCTs2SLt3pF7Wr3k3NIqz17GWWXbw/CL4AZnw5xgAXWONRn0GoPDf3rw7RO
lYr/6vr6UiPL5+OnJGSHcoxj4OnWsKn48tJHQgZHHybXbEUqTqBI5mSiZCc0fL2K
pi+NOvvK6iz4PUvT3InafgVL1kFljAih1S7wKP/BsAxwJxG4EC/yVtpAJwc8KvNV
mPbVM++4pkWic7t51VNRj0HwBXvuzNO4ysjcbempJVAbE1Xil+FlySRlXqjITk16
VnBK7kLFylJkGypxTcg8KWukW5C3dLT/TxzDneajVZXxAgMBAAE=
-----END PUBLIC KEY-----
"""
AXES=tuple(CLIMATE+EXTRA)
AAD=b"azami-s1-aligned-climate-20261208-v147"

def digest(b):return hashlib.sha256(b).hexdigest()

def pack(ids,x,out,source):
    assert len(ids)==len(x) and ids.is_unique and ids.notna().all()
    assert ids.is_monotonic_increasing and np.isfinite(x).all() and x.shape[1]==5
    order=digest(("\n".join(ids.astype(str))+"\n").encode())
    rec=dict(schema=AAD.decode(),records=len(x),axes=AXES,ordered_id_sha256=order,
        source=source,public_key_sha256=digest(PUB),no_source_ids=True,no_coordinates=True)
    buf=io.BytesIO()
    np.savez_compressed(buf,climate=x.astype("<f8"))
    clear=buf.getvalue()
    rec["array_sha256"]=digest(clear)
    manifest=(json.dumps(rec,sort_keys=True,indent=2)+"\n").encode()
    key=AESGCM.generate_key(bit_length=256);nonce=os.urandom(12)
    public=serialization.load_pem_public_key(PUB)
    wrapped=public.encrypt(key,padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=AAD))
    seal=nonce+AESGCM(key).encrypt(nonce,clear,manifest)
    out.mkdir(parents=True,exist_ok=True)
    (out/"manifest.json").write_bytes(manifest)
    (out/"wrapped_key.bin").write_bytes(wrapped)
    (out/"climate.aesgcm").write_bytes(seal)
    print("PASS authenticated source, exact joint cohort, encrypted climate only; records",len(x),flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d0,prov=load_source(a.source,a.receipt,EXTRA)
    assert (len(d0),d0.accepted_key.nunique())==(157822,242)
    d=pd.read_csv(a.source,dtype={"obs_id":str},usecols=["obs_id","accepted_key","latitude","longitude",*AXES,*PHENOTYPE,*(t+"__eligible" for t in PHENOTYPE)],low_memory=False)
    assert len(d)==313350 and d.obs_id.is_unique
    ok=np.isfinite(d[list(AXES+PHENOTYPE)+["latitude","longitude"]].to_numpy(float)).all(1)
    for t in PHENOTYPE:ok&=d[t+"__eligible"].eq(True).to_numpy()
    ok&=d[PHENOTYPE[0]].between(0,180).to_numpy()
    f=d.loc[ok].copy()
    assert len(f)==157822 and f.accepted_key.nunique()==242
    np.testing.assert_allclose(f[list(AXES+PHENOTYPE)].to_numpy(float),d0[list(AXES+PHENOTYPE)].to_numpy(float),rtol=0,atol=0)
    f=f.sort_values("obs_id",kind="stable")
    pack(f.obs_id,f[list(AXES)].to_numpy(float),a.out,prov)

if __name__=="__main__":main()
