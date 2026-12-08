"""Encrypted aligned climate/resource supplement from the immutable native source.

No new pixel acquisition, source identifiers, coordinates, or raw phenotype
exports. Preserve actual missing values. Reuse the authorized recipient key
from the previous successful S1 climate handoff; distinct authenticated
payload schema. This is a local analysis handoff, not a publication.
"""
import argparse,hashlib,io,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives import hashes,serialization
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from analysis.v4.s1_climate_trait_hypervolume import load_source,PHENOTYPE,CLIMATE
from analysis.v5.part1_section_workflow import EXTRA
from analysis.v5.part1_sealed_climate_handoff import PUB

AXES=tuple(CLIMATE+EXTRA)
SUPPLEMENT=("chelsa_vpd_mean","chelsa_sfcwind_mean","chelsa_gsp","chelsa_npp")
AAD=b"azami-s1-aligned-climate-resource-supplement-20261208-v1"
EXPECTED_ORDER="d624dd81e561d3eb34f95d70dfd7daeea0f3df4bd48f349f52d29a8afa66cb9c"
def digest(b):return hashlib.sha256(b).hexdigest()

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d0,prov=load_source(a.source,a.receipt,EXTRA)
    assert (len(d0),d0.accepted_key.nunique())==(157822,242)
    d=pd.read_csv(a.source,dtype={"obs_id":str},usecols=["obs_id","accepted_key","latitude","longitude",*AXES,*PHENOTYPE,*SUPPLEMENT,*(t+"__eligible" for t in PHENOTYPE)],low_memory=False)
    assert len(d)==313350 and d.obs_id.is_unique and d.obs_id.notna().all()
    ok=np.isfinite(d[list(AXES+PHENOTYPE)+["latitude","longitude"]].to_numpy(float)).all(1)
    for t in PHENOTYPE:ok&=d[t+"__eligible"].eq(True).to_numpy()
    ok&=d[PHENOTYPE[0]].between(0,180).to_numpy()
    f=d.loc[ok].copy()
    assert len(f)==157822 and f.accepted_key.nunique()==242
    np.testing.assert_allclose(f[list(AXES+PHENOTYPE)].to_numpy(float),d0[list(AXES+PHENOTYPE)].to_numpy(float),rtol=0,atol=0)
    f=f.sort_values("obs_id",kind="stable")
    order=digest(("\n".join(f.obs_id)+"\n").encode())
    assert order==EXPECTED_ORDER
    x=f[list(SUPPLEMENT)].to_numpy(float);assert not np.isinf(x).any()
    # The already authenticated decode_environment applies the GSP extra nodata rule.
    assert not np.any(x[:,2]>100000)
    coverage={nm:int(np.isfinite(x[:,j]).sum()) for j,nm in enumerate(SUPPLEMENT)}
    rec=dict(schema=AAD.decode(),records=len(x),axes=SUPPLEMENT,ordered_id_sha256=order,
        source=prov,public_key_sha256=digest(PUB),finite_counts=coverage,
        complete_records=int(np.isfinite(x).all(1).sum()),no_source_ids=True,no_coordinates=True,
        missing_values_preserved=True)
    b=io.BytesIO();np.savez_compressed(b,climate=x.astype("<f8"));clear=b.getvalue()
    rec["array_sha256"]=digest(clear)
    manifest=(json.dumps(rec,sort_keys=True,indent=2)+"\n").encode()
    key=AESGCM.generate_key(bit_length=256);nonce=os.urandom(12)
    wrapped=serialization.load_pem_public_key(PUB).encrypt(key,padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=AAD))
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"manifest.json").write_bytes(manifest);(a.out/"wrapped_key.bin").write_bytes(wrapped)
    (a.out/"climate.aesgcm").write_bytes(nonce+AESGCM(key).encrypt(nonce,clear,manifest))
    print("PASS immutable source, original ID order, four added physical-unit axes",coverage,"complete",rec["complete_records"],flush=True)
if __name__=="__main__":main()
