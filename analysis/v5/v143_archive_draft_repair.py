"""Repair the existing empty author-only draft using authenticated ciphertext.
No new release or tag; no overwrite, no publication, no plaintext.
"""
import hashlib,io,json,os,subprocess,urllib.request,urllib.parse,zipfile
from pathlib import Path
REPO="zuizui0223/azami"
RELEASE_ID=465951046
TAG="private-v143-processed-20261202"
BUILD="b1cb742b2c38c9f357cdb26f851549fa115f5b6a"
SOURCE_RUN=46831457051
SPEC={
 "part1":(15580092824,"64764b9e0a490249a6277d46e6bcf06911150829f8f2db44d4885319aa7b03db"),
 "marginal":(15580871890,"9b33c15e4a530590df14e2c1859420e085be8d8261a05cba05a49f0f62a5c052"),
 "hypervolume":(15580247850,"38b8d8c3f2807cf8528aab70fc0dfd05740701c0ee84627870a57e06fc5002c8"),
 "curves":(15580117811,"c72599ca5eb4c8e77d0e7c3afb1014f3573a635a3077fb57fe8155a0b3bd8a6f")}
def sha(b):return hashlib.sha256(b).hexdigest()
def gh(*a):return subprocess.check_output(["gh","api",*a])
def draft():
    r=json.loads(gh(f"repos/{REPO}/releases/{RELEASE_ID}"))
    assert r["id"]==RELEASE_ID and r["tag_name"]==TAG and r["draft"] is True
    assert not r["published_at"] and r["target_commitish"]==BUILD
    assert r["upload_url"]==f"https://uploads.github.com/repos/{REPO}/releases/{RELEASE_ID}/assets{{?name,label}}"
    return r
def remote(a):
    return gh("-H","Accept: application/octet-stream",f"repos/{REPO}/releases/assets/{a['id']}")
assert os.environ["GITHUB_REPOSITORY"]==REPO
expected={};reports=[]
for k,(id,digest) in SPEC.items():
    raw=gh(f"repos/{REPO}/actions/artifacts/{id}/zip")
    assert sha(raw)==digest
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert set(z.namelist())=={k+".json",k+".zip.aesgcm"}
        x=json.loads(z.read(k+".json"));b=z.read(k+".zip.aesgcm")
    assert x["kind"]==k and x["status"]=="AUTHENTICATED_ROUNDTRIP_VERIFIED"
    assert x["publication_approved"] is False and x["archive_build_commit"]==BUILD
    assert x["asset"]==k+".zip.aesgcm" and x["bytes"]==len(b) and x["sha256"]==sha(b)
    assert b.startswith(b"AZAMI-V143-INPUTS-v1\0")
    expected[x["asset"]]=b;reports.append(x)
manifest={"status":"AUTHOR_ONLY_DRAFT_NOT_PUBLISHED","tag":TAG,"build_commit":BUILD,
    "source_run":SOURCE_RUN,"bundles":reports,"public_release_approved":False,
    "key_recovery":"Retain original measurement key independently. No key included."}
expected["ARCHIVE_RECEIPT.json"]=(json.dumps(manifest,indent=2)+"\n").encode()
r=draft()
assert len({a["name"] for a in r["assets"]})==len(r["assets"])
assert {a["name"] for a in r["assets"]}<=set(expected)
# Check existing remote bytes before any mutation. Never overwrite.
for a in r["assets"]:assert remote(a)==expected[a["name"]]
for name,b in expected.items():
    r=draft()
    existing={a["name"]:a for a in r["assets"]}
    if name in existing:
        assert remote(existing[name])==b
        continue
    url=r["upload_url"].split("{",1)[0]+"?"+urllib.parse.urlencode({"name":name})
    req=urllib.request.Request(url,data=b,method="POST",headers={
       "Authorization":"Bearer "+os.environ["GH_TOKEN"],
       "Content-Type":"application/octet-stream","Accept":"application/vnd.github+json",
       "X-GitHub-Api-Version":"2022-11-28"})
    with urllib.request.urlopen(req,timeout=120) as response:a=json.load(response)
    assert a["name"]==name and a["size"]==len(b)
    print("Stored",name,"asset",a["id"],flush=True)
r=draft()
assert {a["name"] for a in r["assets"]}==set(expected)
assets=[]
for a in r["assets"]:
    b=remote(a);assert b==expected[a["name"]]
    assets.append({"name":a["name"],"id":a["id"],"bytes":len(b),"sha256":sha(b)})
out=Path("work/v143_archive_final_receipt");out.mkdir(parents=True,exist_ok=True)
(out/"remote_receipt.json").write_text(json.dumps({
    "status":"PRIVATE_DRAFT_CIPHERTEXT_VERIFIED","release_id":RELEASE_ID,"tag":TAG,
    "draft":True,"release_url":r["html_url"],"source_run":SOURCE_RUN,
    "build_commit":BUILD,"repair_commit":os.environ["GITHUB_SHA"],"assets":assets,
    "bundles":reports,"public_release_approved":False},indent=2)+"\n")
print("All five remote assets matched. Draft status confirmed.",flush=True)
