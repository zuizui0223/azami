"""Common authenticated climate inputs for unchanged V14.3 R3/R4 questions.

Private runner; encrypted climate arrays in source-ID sort order, no individual
identifiers, coordinates, photographers, taxon names or phenotype values.
A baseline phase preserves the five historical axes and their reference gates.
A separate supplement phase obtains the four already registered native axes;
a missing or changed source cannot be silently substituted. No ecological fits.
"""
import argparse,hashlib,io,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives import hashes,serialization
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from analysis.v4.native_introduced_opportunity import authority_source,angular_cells
from analysis.v5 import native_pca_env as npe
from analysis.v5 import native_pca_env_fullcoverage as climate
from analysis.v5 import part2_matched_continuous as r
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import v143_part2_raw_full_sequence as previous
from analysis.v5 import phenotype_continuous_enrichment as n

PUB=b"""-----BEGIN PUBLIC KEY-----
MIIBojANBgkqhkiG9w0BAQEFAAOCAY8AMIIBigKCAYEAsNtxQn1Gd4QcZSuz8y5K
k3A5UMykVZnPuSZYkctd5mHXc3aysQywxYFyzNpP5Rxap9YHaPMkyl2qSuOMGaNR
MPe/eHKPbhH9Zts301zlgP9dEQfutIPV9urHvvVaoR+U3e4qzY7/LybbEJlOn0Eh
MAir3lgqIC0xLJmyqa0iRqCoxDPtDDQwD7wmer2RcvbWG0f+E/9KQgsHuEt6aaFF
JaX4c/7hElpShnHm/c6cQQpwiu5d+3+c8cP07YhagX9zXXW68UvU5iA08iQUK8jj
RFrGsl1wNFQgNMrwwgtdj1J+2ex/KMi8RaUT/+6HVs2EBCzfE9ytWGHWhOdQS4Oo
2miZXDcJR4KC62gTXjmeBzbQdb/FLRjZVfREeoxEF8RhE/uvip2VS4A9yaCaheur
ns9LcGJVCvP46G8OZueBZoHiiWJpfxthQ+/gzl+hSuoQTAzq+p2+MwO4q6sculx9
k4XoY9jq+Jr87A5gO+EIEWVs+P2IIUnSl2Cy7ZqVc/rXAgMBAAE=
-----END PUBLIC KEY-----
"""

BASE=tuple(r.AXES)
EXTRA=("chelsa_vpd_mean","chelsa_sfcwind_mean","chelsa_gsp","chelsa_npp")
ROOT=Path("work/submission")
SPECIES=("Cirsium arvense","Cirsium vulgare")

def digest(b):return hashlib.sha256(b).hexdigest()

def seal(out,phase,arrays,receipt):
    aad=("azami-v143-r3-r4-aligned-"+phase+"-20261208-v1").encode()
    buf=io.BytesIO()
    np.savez_compressed(buf,**arrays)
    plain=buf.getvalue()
    manifest=dict(receipt,schema=aad.decode(),array_sha256=digest(plain),public_key_sha256=digest(PUB),
        no_observation_ids=True,no_individual_coordinates=True,no_phenotypes=True)
    m=(json.dumps(manifest,sort_keys=True,indent=2)+"\n").encode()
    key=AESGCM.generate_key(bit_length=256);nonce=os.urandom(12)
    wrapped=serialization.load_pem_public_key(PUB).encrypt(key,padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=aad))
    out.mkdir(parents=True,exist_ok=True)
    (out/"manifest.json").write_bytes(m)
    (out/"wrapped_key.bin").write_bytes(wrapped)
    (out/"climate.aesgcm").write_bytes(nonce+AESGCM(key).encrypt(nonce,plain,m))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--phase",choices=("baseline","supplement"),required=True)
    a=p.parse_args()
    authority=authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    wild=wild.sort_values("obs_id",kind="stable").reset_index(drop=True)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    assert set(wild.taxon_name)==set(SPECIES) and set(wild.range_state)=={"native","introduced"}
    order=digest(("\n".join(wild.obs_id)+"\n").encode())
    land=npe.background_mesh(authority).reset_index(drop=True)
    geo=land[["latitude","longitude"]].to_numpy(dtype="<f8")
    bgorder=digest(geo.tobytes())
    site=pd.concat([wild[["latitude","longitude"]],land[["latitude","longitude"]]],ignore_index=True)
    weights=land._area_weight.to_numpy(dtype="<f8")
    membership=np.column_stack([land.TDWG_code.map(npe._native_and_introduced_codes(authority,npe.SPECIES_KEYS[s])).eq(q).to_numpy(np.uint8)
        for s in SPECIES for q in ("native","introduced")])
    meta=Path("analysis/v4/environment_source_metadata.json")
    contracts=json.loads(meta.read_text())
    work=ROOT/"private/r3r4_rasters";work.mkdir(parents=True,exist_ok=True)
    axes=BASE if a.phase=="baseline" else EXTRA
    receipt=dict(phase=a.phase,axes=list(axes),wild_records=len(wild),background_points=len(land),
        ordered_id_sha256=order,background_order_sha256=bgorder,
        background_membership_order=["CA_native","CA_introduced","CV_native","CV_introduced"],
        verified_sources={},failed_sources={},no_imputation=True)
    # Reuse the existing checksum-verified TIFF acquisition. Extend its
    # allowlist only to the four explicitly registered source contracts.
    old=climate.VARIABLES
    try:
        climate.VARIABLES=tuple(dict.fromkeys((*BASE,*EXTRA)))
        for name in axes:
            try:
                path,pr=climate.acquire_verified_source(name,contracts[name],work)
                try:
                    z=climate.sample_original_pixels(path,site)
                    if name=="chelsa_gsp":z[z==4294967295]=np.nan
                    z=z*float(contracts[name]["scale"])+float(contracts[name]["offset"])
                    assert len(z)==len(site) and not np.isinf(z).any()
                    wild[name]=z[:len(wild)];land[name]=z[len(wild):]
                    pr.update(wild_finite=int(np.isfinite(wild[name]).sum()),background_finite=int(np.isfinite(land[name]).sum()))
                    receipt["verified_sources"][name]=pr
                    print("PASS original full raster and pixel extraction",name,pr["wild_finite"],pr["background_finite"],flush=True)
                finally:path.unlink(missing_ok=True)
            except (RuntimeError,ValueError,OSError) as exc:
                if a.phase=="baseline":raise
                # No proxy or replacement source. Keep a failed axis missing.
                receipt["failed_sources"][name]=type(exc).__name__
                wild[name]=np.nan;land[name]=np.nan
                print("UNAVAILABLE registered supplemental raster",name,type(exc).__name__,flush=True)
    finally:climate.VARIABLES=old
    if a.phase=="baseline":
        wild["_cell"]=angular_cells(wild.latitude,wild.longitude)
        ref_ids=wild.drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
        assert len(ref_ids)==144178
        measured=r.load_three_axis(ROOT/"private/original-measured.csv.gz")
        joined=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
        okbg=land.dropna(subset=list(BASE))
        receipt["historical_gates"]={}
        for sp,f in joined.groupby("taxon_name",sort=True):
            sn,si=[raw.eligible(f.loc[f.range_state==q]) for q in ("native","introduced")]
            assert (len(sn),len(si))==previous.COUNTS[sp]
            cf=f.dropna(subset=list(BASE))
            rn,ri=[cf.loc[(cf.range_state==q)&cf.obs_id.isin(ref_ids)] for q in ("native","introduced")]
            env,audit=npe._background_species_audit(authority,okbg,sp,land)
            tr,edges,na,iv=n._pca_env_2d(env.loc[env._range=="native"],env.loc[env._range=="introduced"],rn,ri,return_grid=True)
            D=float(1-np.abs(na-iv).sum()/2)
            np.testing.assert_allclose(D,previous.OLD_D[sp],atol=1e-5)
            receipt["historical_gates"][sp]=dict(joint_native=len(sn),joint_introduced=len(si),original_D=D,background=audit)
        print("PASS historical five-axis eligibility and PCA-env D for both species",flush=True)
    arrays={"wild_climate":wild[list(axes)].to_numpy(dtype="<f8"),"background_climate":land[list(axes)].to_numpy(dtype="<f8"),
            "background_area_weight":weights,"background_membership":membership,"background_continent":land.TDWG_level1.to_numpy(np.int8)}
    receipt["status"]="COMPLETE" if not receipt["failed_sources"] else "PARTIAL_SUPPLEMENT"
    seal(ROOT/"r3r4_sealed"/a.phase,a.phase,arrays,receipt)
    print("PASS encrypted aligned arrays; no source IDs, individual coordinates or phenotypes",a.phase,flush=True)
if __name__=="__main__":main()
