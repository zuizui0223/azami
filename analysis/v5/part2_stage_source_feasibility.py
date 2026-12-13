"""Bounded read-only original-photo and phenology source feasibility.
No individual data or image content in outputs/logs.
"""
import hashlib,io,json,os,re,sys,time,zipfile
from pathlib import Path
from urllib.parse import urlsplit
from collections import Counter
import numpy as np
import pandas as pd
import requests
from PIL import Image
from analysis.v5 import part2_unconditioned_niche_phenotype as U
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD, source_photos
)

A,N,T,R,F=U.A,U.N,U.T,U.R,U.F
ROOT=A.ROOT
OUT=ROOT/"part2_stage_source_feasibility"
PRIVATE=ROOT/"private"
SEED=20261213
PER=100
IMAGE_PER=20
BATCH=40
MAX_IMAGE=4*1024*1024
MAX_JSON=32*1024*1024
LIC={"cc0","cc-by","cc-by-sa"}
HOSTS={"inaturalist-open-data.s3.amazonaws.com","inaturalist-open-data.s3.us-west-2.amazonaws.com",
       "inaturalist-open-data.s3-us-west-2.amazonaws.com","static.inaturalist.org",
       "s3.amazonaws.com"}
URLS=("medium_image_url","large_image_url","original_image_url","photo_url","image_url","small_image_url")
ANNOT=("open_only","bud_only","fruit_only","multiple_reproductive","no_evidence",
       "unannotated","conflict_or_unknown","schema_missing","not_eligible","not_available")
META=("available","not_returned","http_error","response_error","blocked","not_attempted")
IMAGES=("decoded","decoded_small","not_available","taxon_changed","photo_pair_missing",
        "license_not_eligible","no_verified_url","http_error","size_limit","decode_error","blocked","not_attempted")
TOL=1e-8

def nonblank(v):
    return str(v if v is not None else "").strip().lower() not in ("","nan","none","null","<na>")

def allowed(license,credit):
    code=str(license if license is not None else "").strip().lower()
    return code in LIC and (code=="cc0" or nonblank(credit))

def valid_url(url,pid):
    try:
        a=urlsplit(str(url))
        return (a.scheme=="https" and a.hostname in HOSTS and a.netloc==a.hostname
            and not a.query and not a.fragment and
            re.fullmatch(r"(?:/inaturalist-open-data)?/photos/"+re.escape(str(pid))+
                r"/(?:square|small|medium|large|original)\.(?:jpg|jpeg|png|webp|gif)",a.path,re.I) is not None)
    except (TypeError,ValueError):
        return False

def select(f,rng):
    q=f[["obs_id","user_id"]].astype(str).sort_values(["user_id","obs_id"],kind="stable")
    groups=list(q.groupby("user_id",sort=True).obs_id)
    assert len(groups)>=PER
    choose=rng.choice(len(groups),PER,replace=False)
    ids=[str(rng.choice(groups[j][1].to_numpy())) for j in choose]
    assert len(set(ids))==PER
    return ids

def annotation(o):
    if not isinstance(o.get("annotations"),list):return "schema_missing"
    vals=set()
    for a in o["annotations"]:
        if not isinstance(a,dict):return "schema_missing"
        attr=a.get("controlled_attribute_id");val=a.get("controlled_value_id")
        pair=str(a.get("concatenated_attr_val","")).split("|")
        if attr is None and len(pair)==2:attr=pair[0]
        if str(attr)!="12":continue
        if val is None and len(pair)==2 and pair[0]=="12":val=pair[1]
        v={"13":"open","14":"fruit","15":"bud","21":"none"}.get(str(val))
        if v is None:return "conflict_or_unknown"
        vals.add(v)
    if not vals:return "unannotated"
    if "none" in vals:return "no_evidence" if len(vals)==1 else "conflict_or_unknown"
    if len(vals)>1:return "multiple_reproductive"
    return next(iter(vals))+"_only"

class Client:
    def __init__(self):
        self.s=requests.Session()
        self.s.headers.update({"User-Agent":"Azami original-photo stage feasibility (small research audit)"})
        self.blocked=False
        self.requests=Counter()
        self.last=0.
    def get(self,url,limit,kind,params=None):
        if self.blocked:return "not_attempted",None
        delay=1.1-(time.monotonic()-self.last)
        if delay>0:time.sleep(delay)
        self.last=time.monotonic()
        self.requests[kind]+=1
        try:
            with self.s.get(url,params=params,timeout=(15,35),stream=True,allow_redirects=False) as r:
                if r.status_code in (403,429):
                    self.blocked=True
                    return "blocked",None
                if r.status_code!=200:return "http_error",None
                if int(r.headers.get("Content-Length","0") or 0)>limit:return "size_limit",None
                data=bytearray()
                for chunk in r.iter_content(65536):
                    data.extend(chunk)
                    if len(data)>limit:return "size_limit",None
                return "available",bytes(data)
        except (requests.RequestException,ValueError,TypeError):
            return "http_error",None

def fetch(client,ids):
    assert len(ids)<=BATCH and all(re.fullmatch(r"[0-9]+",i) for i in ids)
    status,data=client.get("https://api.inaturalist.org/v1/observations/"+",".join(ids),
                           MAX_JSON,"metadata",params={"per_page":len(ids)})
    if status!="available":
        return {i:(status if status in META else "response_error",None) for i in ids}
    try:
        data=json.loads(data);r=data["results"];assert isinstance(r,list)
        by={str(o["id"]):o for o in r}
        assert len(by)==len(r) and set(by)<=set(ids)
    except (ValueError,KeyError,AssertionError,TypeError):
        return {i:("response_error",None) for i in ids}
    return {i:("available",by[i]) if i in by else ("not_returned",None) for i in ids}

def current(o):
    if o is None:return None,{}
    taxon=o.get("taxon")
    name=taxon.get("name") if isinstance(taxon,dict) else None
    photos=o.get("photos")
    if not isinstance(photos,list):return name,{}
    try:
        by={str(p["id"]):p for p in photos}
        if len(by)!=len(photos):return name,{}
        return name,by
    except (KeyError,TypeError):
        return name,{}

def decode(data):
    try:
        with Image.open(io.BytesIO(data)) as im:
            w,h=im.size
            # Bound decoded pixel count in addition to network bytes.
            if min(w,h)<=0 or w*h>40_000_000:return "size_limit"
            im.verify()
        with Image.open(io.BytesIO(data)) as im:im.load()
        return "decoded" if min(w,h)>=256 else "decoded_small"
    except (OSError,ValueError,Image.DecompressionBombError):
        return "decode_error"

def image_status(client,meta_status,o,arch,species):
    if meta_status!="available":return "not_available" if meta_status!="not_attempted" else "not_attempted"
    name,by=current(o)
    if name!=species:return "taxon_changed"
    pid=str(arch.photo_id)
    if pid not in by:return "photo_pair_missing"
    p=by[pid]
    if not (allowed(getattr(arch,"photo_license_code",None),getattr(arch,"photo_attribution",None))
        and allowed(p.get("license_code"),p.get("attribution"))):return "license_not_eligible"
    urls=[getattr(arch,k,None) for k in URLS]+[p.get("url")]
    url=next((v for v in urls if valid_url(v,pid)),None)
    if url is None:return "no_verified_url"
    status,data=client.get(url,MAX_IMAGE,"image")
    return decode(data) if status=="available" else status

def metadata(blob,roster):
    # Use original authenticated loader to validate complete census keys.
    source=source_photos(blob)
    expected=source.loc[source.obs_id.isin(set(roster.obs_id)),["obs_id","photo_id","user_id"]].copy()
    del source
    assert set(expected.obs_id)==set(roster.obs_id)
    owners=expected[["obs_id","user_id"]].drop_duplicates().set_index("obs_id")
    assert owners.index.is_unique
    assert np.array_equal(owners.loc[roster.obs_id,"user_id"].astype(str),roster.user_id.astype(str))
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        header=pd.read_csv(z.open("photo_metadata_merged.csv"),nrows=0).columns.tolist()
        fields=["obs_id","photo_id"]+[k for k in ("photo_license_code","photo_attribution",*URLS) if k in header]
        out=[]
        with z.open("photo_metadata_merged.csv") as fh:
            for f in pd.read_csv(fh,usecols=fields,dtype=str,keep_default_na=False,chunksize=100000):
                sub=f.loc[f.obs_id.isin(set(roster.obs_id))]
                if len(sub):out.append(sub)
    p=pd.concat(out,ignore_index=True)
    assert p.photo_id.is_unique
    a=p[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True)
    b=expected[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True)
    assert a.equals(b)
    return p

def main():
    self_test()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    auth=A.authority_source((PRIVATE/"authority350.zip").read_bytes())
    wild=pd.read_csv(PRIVATE/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=PRIVATE/"rasters")
    measured=A.load_three_axis(PRIVATE/"original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    joint=set()
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        joint.update(sn.obs_id);joint.update(si.obs_id)
    assert len(joint)==161089
    wild["cohort"]=np.where(wild.obs_id.isin(joint),"S2","non_S2")
    panels=[]
    for idx,((sp,ra,cohort),g) in enumerate(wild.groupby(["taxon_name","range_state","cohort"],sort=True)):
        rng=np.random.default_rng(SEED+idx)
        ids=select(g,rng)
        images=list(rng.choice(ids,IMAGE_PER,replace=False))
        panels.append((dict(species=sp,range_state=ra,cohort=cohort,source_records=len(g),
                           source_observers=int(g.user_id.nunique())),ids,images))
    assert len(panels)==8
    selected=set(i for _,ids,_ in panels for i in ids)
    assert len(selected)==800
    roster=wild.loc[wild.obs_id.isin(selected),["obs_id","user_id"]].copy()
    del wild,land,measured,auth,joint
    blob=decrypt_checked((PRIVATE/"original-metadata.aesgcm").read_bytes(),
                         os.environ["AZAMI_METADATA_KEY"],ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    p=metadata(blob,roster);del blob
    photos={i:g.sort_values("photo_id",kind="stable") for i,g in p.groupby("obs_id")}
    chosen={}
    for idx,(_,ids,images) in enumerate(panels):
        rng=np.random.default_rng(SEED+1000+idx)
        for i in images:
            g=photos[i];chosen[i]=next(g.iloc[[int(rng.integers(len(g)))]].itertuples(index=False))
    client=Client();records={}
    for start in range(0,len(selected),BATCH):
        records.update(fetch(client,sorted(selected)[start:start+BATCH]))
    assert set(records)==selected
    out=[];annotations=[];image_rows=[];metadata_rows=[]
    for meta,ids,images in panels:
        ann=Counter();any_ann=Counter();mr=Counter();im=Counter()
        same_taxon=same_roster=both=0
        archived_eligible=current_eligible=0
        archived_photo_count=0
        for i in ids:
            status,o=records[i];mr[status]+=1
            old=photos[i];archived_photo_count+=len(old)
            name,by=current(o)
            taxon=name==meta["species"] and status=="available"
            roster_same=status=="available" and set(by)==set(old.photo_id)
            same_taxon+=int(taxon);same_roster+=int(roster_same);both+=int(taxon and roster_same)
            raw_ann=annotation(o) if status=="available" else "not_available"
            any_ann[raw_ann]+=1
            ann[raw_ann if taxon and roster_same else "not_eligible" if status=="available" else "not_available"]+=1
            if i in chosen:
                a=chosen[i];pid=str(a.photo_id);cur=by.get(pid)
                archived_eligible+=int(allowed(getattr(a,"photo_license_code",None),getattr(a,"photo_attribution",None)))
                current_eligible+=int(taxon and cur is not None and allowed(cur.get("license_code"),cur.get("attribution")))
                im[image_status(client,status,o,a,meta["species"])]+=1
        assert sum(mr.values())==sum(ann.values())==sum(any_ann.values())==PER
        assert sum(im.values())==IMAGE_PER
        assert set(mr)<=set(META) and set(ann)<=set(ANNOT) and set(any_ann)<=set(ANNOT) and set(im)<=set(IMAGES)
        known=("open_only","bud_only","fruit_only","multiple_reproductive","no_evidence")
        row=dict(**meta,sampled_observations=PER,sampled_observers=PER,
            metadata_available=mr["available"],same_current_taxon=same_taxon,
            same_original_photo_roster=same_roster,same_taxon_and_roster=both,
            archived_photo_count=archived_photo_count,any_current_annotation=sum(any_ann[k] for k in known),
            eligible_current_annotation=sum(ann[k] for k in known),
            image_sample=IMAGE_PER,archived_license_eligible=archived_eligible,current_license_eligible=current_eligible,
            decoded_images=im["decoded"]+im["decoded_small"],decoded_min_side_256=im["decoded"])
        out.append(row)
        annotations.extend(dict(**meta,scope=scope,annotation=k,records=c[k])
                           for scope,c in (("all_current",any_ann),("same_taxon_original_roster",ann)) for k in ANNOT)
        image_rows.extend(dict(**meta,status=k,records=im[k]) for k in IMAGES)
        metadata_rows.extend(dict(**meta,status=k,records=mr[k]) for k in META)
    tabs={"summary":pd.DataFrame(out),"annotations":pd.DataFrame(annotations),
          "image_status":pd.DataFrame(image_rows),"metadata_status":pd.DataFrame(metadata_rows)}
    assert sum(v["source_records"] for v in out)==297622
    assert sum(v["source_records"] for v in out if v["cohort"]=="S2")==161089
    for k,d in tabs.items():
        assert not set(d)&{"obs_id","photo_id","user_id","latitude","longitude","url","attribution"}
        d.to_csv(OUT/(k+".csv"),index=False)
    receipt=dict(status="COMPLETE_FEASIBILITY",source=297622,S2=161089,
        selected=800,image_selected=160,aggregate_only=True,stage_validated=False,
        image_identity_is_not_pixel_identity=True,external_requests=dict(client.requests),
        blocked=bool(client.blocked),rows={k:len(v) for k,v in tabs.items()})
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)

def self_test():
    rng=np.random.default_rng(SEED)
    f=pd.DataFrame(dict(obs_id=[str(i) for i in range(300)],user_id=[str(i//2) for i in range(300)]))
    a=select(f,rng);b=select(f.sample(frac=1,random_state=3),np.random.default_rng(SEED))
    assert a==b and f.loc[f.obs_id.isin(a)].user_id.nunique()==PER
    assert allowed("cc0",None) and allowed("cc-by","credit") and not allowed("cc-by","")
    assert not allowed("cc-by-nc","credit")
    assert valid_url("https://inaturalist-open-data.s3.amazonaws.com/photos/123/medium.jpg","123")
    assert not valid_url("https://inaturalist-open-data.s3.amazonaws.com.evil.org/photos/123/medium.jpg","123")
    assert not valid_url("https://inaturalist-open-data.s3.amazonaws.com/photos/124/medium.jpg","123")
    assert annotation({"annotations":[]})=="unannotated"
    assert annotation({})=="schema_missing"
    assert annotation({"annotations":[{"controlled_attribute_id":12,"controlled_value_id":13}]})=="open_only"
    assert annotation({"annotations":[{"controlled_attribute_id":12,"concatenated_attr_val":"12|15"}]})=="bud_only"
    assert annotation({"annotations":[{"controlled_attribute_id":12,"controlled_value_id":21}]})=="no_evidence"
    assert annotation({"annotations":[{"controlled_attribute_id":12,"controlled_value_id":13},{"controlled_attribute_id":12,"controlled_value_id":21}]})=="conflict_or_unknown"
    im=io.BytesIO();Image.new("RGB",(300,300)).save(im,"PNG")
    assert decode(im.getvalue())=="decoded" and decode(b"invalid")=="decode_error"
    class Mock:
        def get(self,*a,**kw):return "available",json.dumps({"results":[{"id":1}]}).encode()
    v=fetch(Mock(),["1","2"])
    assert v["1"][0]=="available" and v["2"][0]=="not_returned"
    print("PASS fixed observer sampling, source schema, license/URL gate, image decode and missing-record tests",flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
