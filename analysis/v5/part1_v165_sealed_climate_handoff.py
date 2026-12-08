"""One-time encrypted handoff of aligned S1 climate values to authorized local analysis.

Only encrypted arrays, public-key fingerprint, counts, and digests are uploaded. All original native rows with an archived measurement record are aligned, including incomplete climate values (NaN).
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
MIIBojANBgkqhkiG9w0BAQEFAAOCAY8AMIIBigKCAYEAw91j2jtlLTMAvrl72Em9
aSz0HBULO2g+yaVp0TKSFWeyZJUdQ0yJe2R+667UseX43qNlk9jjT2FjCraSQQeL
NI8FylPGw3WEo3DWdhhzGWnKWr4oL6Ejb16RCRKznvYQ3+Ruz4adM35q/0OCj5rJ
mdHaBjkDeTBFezfhGdTWIVjZRIepsG4EXNrDZk4HZnA2DnLyRv1OFKSwS46Wim/L
B1OxOfajjAqydw/MkW3FqWYT9YYbFVQi7muawgxuW+x38F6triIM6ko5eX/wlMm6
Rzhrc1GdDSbS/TO21/rDZgjl+HkBh0kCuaPGehFLJByULYpfDeX8UuwCSJQJaOeA
3b83133r4d8ZDePChj3dJxxjuGHOvO0Adp5Gcou+N+xWykPdJ7nlPV4YgE24uhtY
aXp773s/TRK9yuMBNcpO3g6Wtl4xNfzsTw/KrpUdZaZc6oJgxbw1zzg9aNTWEZjL
ffTDrqCUvv1Q0xZvr0o52upe883URzkD2fRNJnXz/KLvAgMBAAE=
-----END PUBLIC KEY-----
"""
AXES=tuple(CLIMATE+EXTRA)
AAD=b"azami-s1-endpoint-climate-20261209-v165"

def digest(b):return hashlib.sha256(b).hexdigest()

def pack(ids,x,out,source):
    assert len(ids)==len(x) and ids.is_unique and ids.notna().all()
    assert ids.is_monotonic_increasing and not np.isinf(x).any() and x.shape[1]==5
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
    d=pd.read_csv(a.source,dtype={"obs_id":str},usecols=["obs_id","archived_measurement_row",*AXES],low_memory=False)
    assert len(d)==313350 and d.obs_id.is_unique
    f=d.loc[d.archived_measurement_row.eq(True)].sort_values("obs_id",kind="stable")
    assert len(f)==217104
    x=f[list(AXES)].to_numpy(float)
    x[~np.isfinite(x)]=np.nan
    pack(f.obs_id,x,a.out,prov)
if __name__=="__main__":main()
