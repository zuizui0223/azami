"""Read existing sealed PR311 climate outputs in the original private recipient.
No key generation for empirical inputs; no decrypted rows written to disk.
"""
import argparse, hashlib, io, json, struct, tempfile
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives import hashes, serialization
from cryptography.hazmat.primitives.asymmetric import padding, rsa
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from cryptography.exceptions import InvalidTag

MAGIC = b"AZAMI-HEAD-CLIMATE-1\0"
RECIPIENT = "4791ec7fe1a40a4b034e643724a7168b75d7dbc880a5299f6172ceb06c4eac50"
SPECS = {
    "arvense": (16664251903, "c9114d09067d3502919fcc1fe2d70ffd160347159337faead9f4dfc54ae8b49c", 45875, 40577),
    "vulgare": (16663883822, "9efada6fbcc602e13eeebdb3669812e904ada7568701217a0dd37f80a0da0ee0", 30560, 44077),
}
ALGORITHM = "RSA-OAEP-SHA256+AES-256-GCM"
CAP = 64 * 1024**2


def sha(b):
    return hashlib.sha256(b).hexdigest()


def key_fingerprint(key):
    return sha(key.public_bytes(serialization.Encoding.DER, serialization.PublicFormat.SubjectPublicKeyInfo))


def roster_digest(f):
    k = ["obs_id", "user_id", "range_state"]
    assert f[k].notna().all().all() and f.obs_id.is_unique
    assert not f[k].astype(str).apply(lambda c: c.str.strip().eq("")).any().any()
    h = hashlib.sha256()
    for row in f[k].astype(str).itertuples(index=False, name=None):
        h.update(json.dumps(row, separators=(",", ":"), ensure_ascii=True).encode() + b"\n")
    return h.hexdigest()


def inspect(path, species, spec, recipient=RECIPIENT):
    aid, expected_sha, nn, ni = spec
    assert path.stat().st_size <= CAP
    raw = path.read_bytes()
    assert sha(raw) == expected_sha, "archive digest mismatch"
    with ZipFile(io.BytesIO(raw)) as z:
        assert len(z.infolist()) == 2 and set(z.namelist()) == {"climate.sealed", "receipt.json"}
        assert all(m.file_size <= CAP for m in z.infolist()) and z.getinfo("receipt.json").file_size < 16384
        assert z.testzip() is None
        r = json.loads(z.read("receipt.json")); b = z.read("climate.sealed")
    assert r["species"] == species and (r["native"], r["introduced"]) == (nn, ni)
    assert r["records"] == nn + ni and r["features"] == 10
    assert r["algorithm"] == ALGORITHM and r["public_key_sha256"] == recipient
    assert r["plaintext_rows_exported"] is False and r["ids_exported"] is False
    assert len(b) == r["ciphertext_bytes"] and sha(b) == r["ciphertext_sha256"]
    assert b.startswith(MAGIC) and len(b) > len(MAGIC) + 2
    j = len(MAGIC); n = struct.unpack(">H", b[j:j+2])[0]; j += 2
    assert n == 384 and len(b) > j + n + 12 + 16
    audit = dict(species=species, artifact_id=aid, archive_sha256=expected_sha,
                 records=nn+ni, native=nn, introduced=ni, features=10,
                 recipient_key_sha256=recipient, ciphertext_sha256=r["ciphertext_sha256"],
                 ciphertext_bytes=len(b), wrapped_key_bytes=n, envelope_verified=True,
                 decrypted=False, roster_verified=False)
    return audit, b[j:j+n], b[j+n:j+n+12], b[j+n+12:]


def open_verified(path, species, roster, private_key, spec=None, recipient=RECIPIENT):
    """Verify digest/provenance and exact ordered roster before returning arrays.

    Call with the existing recipient RSA private key in its authorized workspace.
    The caller must supply a locally authenticated original observation roster,
    never a roster built from ciphertext or from guessed membership.
    """
    spec = SPECS[species] if spec is None else spec
    _, _, nn, ni = spec
    audit, wrapped, nonce, cipher = inspect(path, species, spec, recipient)
    assert isinstance(private_key, rsa.RSAPrivateKey) and private_key.key_size == 3072
    assert key_fingerprint(private_key.public_key()) == recipient, "wrong recipient key"
    assert len(roster) == nn+ni
    labels = roster.range_state.astype(str).to_numpy()
    assert np.array_equal(labels, np.repeat(["native", "introduced"], [nn,ni]))
    assert all(q.obs_id.astype(str).is_monotonic_increasing for q in (roster.iloc[:nn], roster.iloc[nn:]))
    if "taxon_name" in roster:
        assert roster.taxon_name.eq("Cirsium " + species).all()
    expected_roster = roster_digest(roster)
    aad = MAGIC + species.encode()
    key = private_key.decrypt(wrapped, padding.OAEP(mgf=padding.MGF1(algorithm=hashes.SHA256()), algorithm=hashes.SHA256(), label=aad))
    raw = AESGCM(key).decrypt(nonce, cipher, aad)
    assert len(raw) <= CAP
    with ZipFile(io.BytesIO(raw)) as z:
        assert len(z.infolist()) == 3 and set(z.namelist()) == {"climate.npy", "core95.npy", "roster_digest.npy"}
        assert sum(m.file_size for m in z.infolist()) <= CAP and z.testzip() is None
    with np.load(io.BytesIO(raw), allow_pickle=False) as z:
        assert set(z.files) == {"climate", "core95", "roster_digest"}
        digest = z["roster_digest"]
        assert digest.shape == () and digest.dtype.kind == "U" and digest.item() == expected_roster, "ordered roster mismatch"
        x, core = z["climate"], z["core95"]
    assert x.shape == (nn+ni,10) and x.dtype.kind == "f" and np.isfinite(x).all()
    assert core.shape == (nn+ni,) and core.dtype.kind == "i"
    assert (core[:nn] == -2).all() and np.isin(core[nn:], [-1,0,1]).all()
    audit.update(decrypted=True, roster_verified=True, all_values_finite=True)
    return x, core, audit


def self_test():
    # Entirely synthetic recipient, source, IDs and climate values; not the real key.
    k = rsa.generate_private_key(public_exponent=65537, key_size=3072)
    fp = key_fingerprint(k.public_key())
    f = pd.DataFrame(dict(obs_id=["1","2","3","4"], user_id=["u","v","w","x"],range_state=["native"]*2+["introduced"]*2))
    x = np.arange(40,dtype=float).reshape(4,10); core = np.array([-2,-2,0,1],np.int16)
    def fixture(path, species="arvense", digest=None, values=x, cores=core, extra=False, tamper=False):
        a = io.BytesIO(); d = dict(climate=values,core95=cores,roster_digest=np.array(roster_digest(f) if digest is None else digest))
        if extra: d["unexpected"] = np.zeros(1)
        np.savez_compressed(a, **d)
        aad = MAGIC + species.encode(); key = AESGCM.generate_key(bit_length=256); nonce = b"\0"*12
        wrap = k.public_key().encrypt(key,padding.OAEP(mgf=padding.MGF1(algorithm=hashes.SHA256()),algorithm=hashes.SHA256(),label=aad))
        b = MAGIC + struct.pack(">H",len(wrap)) + wrap + nonce + AESGCM(key).encrypt(nonce,a.getvalue(),aad)
        if tamper:b=b[:-1]+bytes([b[-1]^1])
        receipt = dict(species=species,native=2,introduced=2,records=4,features=10,algorithm=ALGORITHM,
                       public_key_sha256=fp,ciphertext_bytes=len(b),ciphertext_sha256=sha(b),plaintext_rows_exported=False,ids_exported=False)
        with ZipFile(path,"w") as z:z.writestr("climate.sealed",b);z.writestr("receipt.json",json.dumps(receipt))
        return (0,sha(path.read_bytes()),2,2)
    with tempfile.TemporaryDirectory() as td:
        p = Path(td)/"test.zip"; spec = fixture(p)
        a,b,r=open_verified(p,"arvense",f,k,spec,fp)
        np.testing.assert_array_equal(a,x);np.testing.assert_array_equal(b,core);assert r["roster_verified"]
        rejected=[]
        def reject(label, fn):
            try:fn()
            except (AssertionError, ValueError, InvalidTag):rejected.append(label)
            else:raise AssertionError("invalid input accepted: "+label)
        reject("changed_user",lambda:open_verified(p,"arvense",f.assign(user_id=["q","v","w","x"]),k,spec,fp))
        reject("changed_order",lambda:open_verified(p,"arvense",f.iloc[[1,0,2,3]],k,spec,fp))
        reject("wrong_species",lambda:open_verified(p,"vulgare",f,k,spec,fp))
        reject("wrong_recipient",lambda:open_verified(p,"arvense",f,rsa.generate_private_key(public_exponent=65537,key_size=3072),spec,fp))
        reject("wrong_archive_digest",lambda:open_verified(p,"arvense",f,k,(0,"0"*64,2,2),fp))
        for label,kw in [("wrong_roster_digest",dict(digest="0"*64)),("nonfinite",dict(values=x*np.nan)),
                         ("wrong_core",dict(cores=np.array([0,-2,0,1],np.int16))),("extra_array",dict(extra=True)),("ciphertext_tamper",dict(tamper=True))]:
            spec=fixture(p,**kw);reject(label,lambda:open_verified(p,"arvense",f,k,spec,fp))
    return dict(status="PASS", synthetic_rows=4, invalid_cases_rejected=rejected, empirical_decryption=False)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--self-test",action="store_true")
    p.add_argument("--arvense",type=Path);p.add_argument("--vulgare",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test: print(json.dumps(self_test(),indent=2))
    else:
        assert a.arvense and a.vulgare and a.out
        rows=[inspect(getattr(a,s),s,SPECS[s])[0] for s in SPECS]
        result=dict(status="VERIFIED_ENVELOPES_ONLY",artifacts=rows,records=sum(r["records"] for r in rows),empirical_decryption=False)
        a.out.write_text(json.dumps(result,indent=2)+"\n");print(json.dumps(result,indent=2))
