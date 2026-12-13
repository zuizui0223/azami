"""Sealed public-climate covariate bridge for the existing authorized local head workspace.
No plaintext IDs, coordinates, phenotype values, roster digests or keys in outputs.
"""
import argparse, hashlib, io, json, os, struct
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives import serialization, hashes
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

PUBLIC_KEY=b"""-----BEGIN PUBLIC KEY-----
MIIBojANBgkqhkiG9w0BAQEFAAOCAY8AMIIBigKCAYEAsZ9mJseQXDJYZkI809W0
5VmNwCvHoFbYWQopW0lWXKTTKqfuI/InP3GAQ1AbGJrz8TyPGsyUB4VumopMqX60
y2nGAHfXChkZBEO3b8eiSV4hUMWF+wIyKsBxRZPoqTogFdPIiiFlYRZpej+feQ30
vBzWEItYEs2MYn9cifLY8GSXnPEf4HUB8b+v0zd3eZGn/ZlVgBStV1/WMD3+xxef
7mDlNz9udUxtkNeGmfNgykK+cj0mCGFK0EarCFxSZm4RSDDL4Kf+E4d2SDEnrhXs
xt7rXv84UPMHHDAUw3xRsBmE1c5BHkI0uX6YNdZWmJKn1sUTQB7S8d8DcmJ3Kgqc
UVKN33OBRsq05//jGQZ5H3tvdqMlOSiFOJIvdoFq0qdkvSG4oOxCtREulbmiNr68
9kvsnF+ebtWOABdKDGk942mF4BZJCTpnh51EtHVH2stPXcvxSnpk0xQrgOiQZTkJ
eRWLaffhp06cyQgoebDI/WY6zvPr4y8IPwClpC0SKEmVAgMBAAE=
-----END PUBLIC KEY-----"""
MAGIC=b"AZAMI-HEAD-CLIMATE-1\0"

def digest(f):
    h=hashlib.sha256()
    for row in f[["obs_id","user_id","range_state"]].astype(str).itertuples(index=False,name=None):
        h.update(json.dumps(row,separators=(",",":"),ensure_ascii=True).encode()+b"\n")
    return h.hexdigest()

def seal(raw,species,pub):
    aad=MAGIC+species.encode()
    key=AESGCM.generate_key(bit_length=256);nonce=os.urandom(12)
    wrapped=pub.encrypt(key,padding.OAEP(mgf=padding.MGF1(algorithm=hashes.SHA256()),algorithm=hashes.SHA256(),label=aad))
    return MAGIC+struct.pack(">H",len(wrapped))+wrapped+nonce+AESGCM(key).encrypt(nonce,raw,aad)

def run(species):
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as C
    from analysis.v5 import part2_distribution_forest_transfer as F
    from analysis.v5 import part2_forest_tail_ablation as A
    sn,si=B.load("Cirsium "+species);assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    assert sn.obs_id.astype(str).is_monotonic_increasing and si.obs_id.astype(str).is_monotonic_increasing
    annual=f[B.CLIMATE].to_numpy(float)
    x,month,complete,_=C.build_climate(f);assert complete.all()
    phase=(month+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    panels=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),x[np.arange(len(x)),month])
    v=panels[A.FULL];assert v.shape==(len(f),10) and np.isfinite(v).all()
    core=f.core95.to_numpy(np.int16);assert set(core)<=set([-2,-1,0,1])
    # Row identity is authenticated inside ciphertext; no identifiers or traits transferred.
    bio=io.BytesIO();np.savez_compressed(bio,climate=v,core95=core,roster_digest=np.array(digest(f)))
    out=Path("work/submission/sealed_head_climate");out.mkdir(parents=True,exist_ok=True)
    pub=serialization.load_pem_public_key(PUBLIC_KEY)
    sealed=seal(bio.getvalue(),species,pub)
    (out/"climate.sealed").write_bytes(sealed)
    receipt=dict(species=species,records=len(f),native=len(sn),introduced=len(si),features=10,
      public_key_sha256=hashlib.sha256(pub.public_bytes(serialization.Encoding.DER,serialization.PublicFormat.SubjectPublicKeyInfo)).hexdigest(),
      ciphertext_sha256=hashlib.sha256(sealed).hexdigest(),ciphertext_bytes=len(sealed),algorithm="RSA-OAEP-SHA256+AES-256-GCM",plaintext_rows_exported=False,ids_exported=False)
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n");print(json.dumps(receipt),flush=True)

def self_test():
    from cryptography.hazmat.primitives.asymmetric import rsa
    k=rsa.generate_private_key(public_exponent=65537,key_size=2048)
    b=seal(b"fixture","test",k.public_key());assert b.startswith(MAGIC)
    j=len(MAGIC);n=struct.unpack(">H",b[j:j+2])[0];j+=2
    aad=MAGIC+b"test";key=k.decrypt(b[j:j+n],padding.OAEP(mgf=padding.MGF1(algorithm=hashes.SHA256()),algorithm=hashes.SHA256(),label=aad));j+=n
    assert AESGCM(key).decrypt(b[j:j+12],b[j+12:],aad)==b"fixture"
    from cryptography.exceptions import InvalidTag
    try:AESGCM(key).decrypt(b[j:j+12],b[j+12:-1]+bytes([b[-1]^1]),aad)
    except InvalidTag:pass
    else:raise AssertionError("tamper accepted")
    assert serialization.load_pem_public_key(PUBLIC_KEY).key_size==3072
    print("PASS recipient key, authenticated round trip and tamper rejection",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--species",choices=["arvense","vulgare"]);a=p.parse_args()
    if a.self_test:self_test()
    elif a.species:run(a.species)
    else:p.error("species required")
