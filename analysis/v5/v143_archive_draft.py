"""Store ciphertext only in a new draft release, then verify remote bytes.

Never publish a release. Never overwrite an existing tag or release.
"""
import hashlib,json,os,subprocess
from pathlib import Path
ROOT=Path("work/sealed")
TAG="private-v143-processed-20261202"
REPO=os.environ["GITHUB_REPOSITORY"]
KINDS=("part1","marginal","hypervolume","curves")
def gh(*args):return subprocess.check_output(["gh",*args])
files=[];reports=[]
for k in KINDS:
    p=ROOT/(k+".zip.aesgcm");r=ROOT/(k+".json")
    x=json.loads(r.read_text())
    assert x["status"]=="AUTHENTICATED_ROUNDTRIP_VERIFIED" and x["publication_approved"] is False
    assert x["asset"]==p.name and x["sha256"]==hashlib.sha256(p.read_bytes()).hexdigest() and x["bytes"]==p.stat().st_size
    assert x["archive_build_commit"]==os.environ["GITHUB_SHA"]
    files.append(p);reports.append(x)
assert set(p.name for p in ROOT.iterdir())=={p.name for p in files}|{k+".json" for k in KINDS}
releases=json.loads(gh("api",f"repos/{REPO}/releases?per_page=100"))
if any(r["tag_name"]==TAG for r in releases):raise ValueError("Existing release: refuse overwrite")
manifest={"status":"AUTHOR_ONLY_DRAFT_NOT_PUBLISHED","tag":TAG,"build_commit":os.environ["GITHUB_SHA"],
          "bundles":reports,"public_release_approved":False,
          "key_recovery":"Authors must retain original measurement key independently of GitHub. No key included."}
m=ROOT/"ARCHIVE_RECEIPT.json";m.write_text(json.dumps(manifest,indent=2)+"\n")
gh("release","create",TAG,"--draft","--target",os.environ["GITHUB_SHA"],"--title",
   "V14.3 processed inputs — author-only encrypted draft",
   "--notes","Encrypted verified processed analysis inputs. No public release approval. Do not publish.", "--repo",REPO)
drafts=json.loads(gh("api",f"repos/{REPO}/releases?per_page=100"))
r=next(r for r in drafts if r["tag_name"]==TAG)
assert r["draft"] is True and not r["published_at"] and not r["assets"]
gh("release","upload",TAG,*[str(p) for p in files],str(m),"--repo",REPO)
r=json.loads(gh("api",f"repos/{REPO}/releases/{r['id']}"))
assert r["draft"] is True and not r["published_at"]
expected={p.name:p for p in files+[m]}
assert {a["name"] for a in r["assets"]}==set(expected)
remote=[]
for a in r["assets"]:
    p=expected[a["name"]]
    b=gh("api","-H","Accept: application/octet-stream",f"repos/{REPO}/releases/assets/{a['id']}")
    h=hashlib.sha256(b).hexdigest()
    assert h==hashlib.sha256(p.read_bytes()).hexdigest() and len(b)==p.stat().st_size
    remote.append({"name":p.name,"id":a["id"],"bytes":len(b),"sha256":h})
out=Path("work/v143_archive_final_receipt");out.mkdir(parents=True,exist_ok=True)
(out/"remote_receipt.json").write_text(json.dumps({"status":"PRIVATE_DRAFT_CIPHERTEXT_VERIFIED",
    "release_id":r["id"],"tag":TAG,"draft":True,"release_url":r["html_url"],
    "assets":remote,"bundles":reports,"public_release_approved":False},indent=2)+"\n")
print("Verified encrypted draft release ID",r["id"],"; all remote byte hashes match.")
