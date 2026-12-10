"""Part II measurement audit: archived photo linkage and readiness only.
No source identifiers or photographs leave the controlled runner.
"""
import io
import json
import os
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD, source_photos,
)
from analysis.v5 import part2_unconditioned_niche_phenotype as U

A,N,T,R,F=U.A,U.N,U.T,U.R,U.F
ROOT=A.ROOT
PRIVATE=ROOT/"private"
OUT=ROOT/"part2_image_audit_readiness"
SEED=20261210
PER_STRATUM=100
LIC={"cc0","cc-by","cc-by-sa"}
URLS=("medium_image_url","original_image_url","large_image_url","photo_url","image_url","small_image_url")
TERMS=("photo","image","head","capitulum","crop","count","contribut","annotat","sex",
       "gender","stamin","pistill","phenolog","stage","anthesis","flowering","calibrat",
       "white_balance","gravity","tilt","chroma","orientation","outline",
       "aspect","floret","colour","color","licen","attribution")

def nonblank(s):
    return s.notna()&~s.astype(str).str.strip().str.lower().isin(("", "nan", "none","null","<na>"))

def available(d,c):
    return nonblank(d[c]) if c in d else pd.Series(False,index=d.index)

def archive_candidates(p):
    present=pd.Series(False,index=p.index)
    for c in URLS:
        if c in p: present|=p[c].fillna("").astype(str).str.strip().str.startswith(("https://","http://"))
    license=p["photo_license_code"].fillna("").astype(str).str.strip().str.lower() if "photo_license_code" in p else pd.Series("",index=p.index)
    credit=available(p,"photo_attribution")
    candidate=present&license.isin(LIC)&(credit|license.eq("cc0"))
    return pd.DataFrame(dict(url_present=present,archived_open_candidate=candidate,
             archived_license_recognized=license.isin(LIC),archived_attribution_present=credit),index=p.index)

def inventory_fields(d,source,rows,species,ra):
    for c in d.columns:
        if any(t in c.lower() for t in TERMS) or c in ("obs_id","user_id"):
            rows.append(dict(source=source,species=species,range_state=ra,
                 field=c,dtype=str(d[c].dtype),rows=len(d),
                 nonmissing=int(nonblank(d[c]).sum())))
def select(f,seed):
    rng=np.random.default_rng(seed)
    d=f[["obs_id","user_id"]].astype(str).sort_values(["user_id","obs_id"])
    ids=d.user_id.unique()
    if len(ids)<PER_STRATUM: raise ValueError("insufficient original observers")
    chosen=set(rng.choice(ids,PER_STRATUM,replace=False))
    picked=[]
    for u,g in d[d.user_id.isin(chosen)].groupby("user_id",sort=True):
        picked.append(str(rng.choice(g.obs_id.to_numpy())))
    assert len(picked)==PER_STRATUM and len(set(picked))==PER_STRATUM
    return set(picked)

def counts(f,p,flags,meta):
    assert f.obs_id.is_unique and p.photo_id.is_unique
    n=len(f)
    g=pd.concat([p[["obs_id"]],flags],axis=1).groupby("obs_id",sort=False)
    num=g.size().reindex(f.obs_id,fill_value=0)
    result=dict(**meta,observations=n,observers=int(f.user_id.nunique()),
                broad_TDWG1_regions=int(f.tdwg1.nunique()),
                broad_TDWG3_regions=int(f.tdwg_level3_code.nunique()),
                source_photo_links=len(p),no_photo_link_observations=int((num==0).sum()),
                one_source_photo_observations=int((num==1).sum()),
                multiple_source_photo_observations=int((num>1).sum()))
    for k in flags.columns:
        v=g[k].sum().reindex(f.obs_id,fill_value=0)
        result[k+"_photos"]=int(flags[k].sum())
        result[k+"_any_observations"]=int((v>0).sum())
        result[k+"_all_observations"]=int(((v==num)&(num>0)).sum())
    assert result["no_photo_link_observations"]+result["one_source_photo_observations"]+result["multiple_source_photo_observations"]==n
    assert result["archived_open_candidate_photos"]<=result["url_present_photos"]
    return result

def validate_source_linkage(cohort, expected, photos):
    """Check exact source photo/observation keys, not an omitted derived column.
    expected is a private subset from the original authenticated census loader.
    Return its per-observation photo counts, never raw keys in artifacts.
    """
    if not cohort.obs_id.is_unique or not expected.photo_id.is_unique or not photos.photo_id.is_unique:
        raise ValueError("AUDIT_LINKAGE_NONUNIQUE_KEYS")
    ids=set(cohort.obs_id)
    if set(expected.obs_id)!=ids or set(photos.obs_id)!=ids:
        raise ValueError("AUDIT_LINKAGE_OBSERVATION_COVERAGE")
    a=expected[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True)
    b=photos[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True)
    if not a.equals(b):
        raise ValueError("AUDIT_LINKAGE_PHOTO_PAIR_MISMATCH")
    owners=expected[["obs_id","user_id"]].drop_duplicates()
    actual=cohort[["obs_id","user_id"]].astype(str)
    if not owners.obs_id.is_unique:
        raise ValueError("AUDIT_LINKAGE_AMBIGUOUS_OBSERVER")
    check=actual.merge(owners.astype(str),on="obs_id",how="left",validate="one_to_one",suffixes=("_cohort","_archive"))
    if not check.user_id_cohort.eq(check.user_id_archive).all():
        raise ValueError("AUDIT_LINKAGE_OBSERVER_MISMATCH")
    n=expected.groupby("obs_id",sort=False).size()
    if int(n.sum())!=len(photos):
        raise ValueError("AUDIT_LINKAGE_COUNT_MISMATCH")
    return n

def self_test():
    f=pd.DataFrame(dict(obs_id=["1","2","3"],user_id=["a","b","c"],
         tdwg1=["1"]*3,tdwg_level3_code=["X"]*3))
    p=pd.DataFrame(dict(obs_id=["1","1","2"],photo_id=["11","12","21"],
        medium_image_url=["https://example.invalid/a","https://example.invalid/b","https://example.invalid/c"],
        photo_license_code=["cc-by","cc-by-nc-nd","cc0"],photo_attribution=["credit","",""]))
    v=archive_candidates(p)
    z=counts(f,p,v,{})
    assert z["no_photo_link_observations"]==1
    assert z["archived_open_candidate_photos"]==2 and z["archived_open_candidate_any_observations"]==2
    assert z["archived_open_candidate_all_observations"]==1
    base=f.iloc[:2].copy()
    expected=p[["obs_id","photo_id"]].copy()
    expected["user_id"]=expected.obs_id.map({"1":"a","2":"b"})
    assert validate_source_linkage(base,expected,p).to_dict()=={"1":2,"2":1}
    # Same total and observation coverage, but a photo is attached to the wrong observation.
    bad=p.copy();bad.loc[1,"obs_id"]="2"
    for test_base,test_p,error in ((base,bad,"AUDIT_LINKAGE_PHOTO_PAIR_MISMATCH"),
                                    (base.assign(user_id=["z","b"]),p,"AUDIT_LINKAGE_OBSERVER_MISMATCH")):
        try:
            validate_source_linkage(test_base,expected,test_p)
        except ValueError as exc:
            assert str(exc)==error
        else:
            raise AssertionError("source identity mismatch not rejected")
    f=pd.DataFrame({"obs_id":np.arange(500).astype(str),"user_id":np.repeat(np.arange(250),2).astype(str)})
    a=select(f,SEED);b=select(f.sample(frac=1,random_state=23),SEED)
    assert a==b and f[f.obs_id.isin(a)].user_id.nunique()==100
    print("PASS photo readiness gate, no replacement, deterministic observer sample",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    auth=A.authority_source((PRIVATE/"authority350.zip").read_bytes())
    wild=pd.read_csv(PRIVATE/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    raw=pd.read_csv(PRIVATE/"original-measured.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert raw.obs_id.is_unique and len(raw)==406582
    # Identical A/B source/annual-label replay for the exact final joint cohort.
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=PRIVATE/"rasters")
    measured=A.load_three_axis(PRIVATE/"original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    frames=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        frames.extend([sn,si])
    cohort=pd.concat(frames,ignore_index=True)
    assert len(cohort)==161089 and cohort.obs_id.is_unique
    ids=set(cohort.obs_id)
    del wild,frames,land,auth,measured
    blob=decrypt_checked((PRIVATE/"original-metadata.aesgcm").read_bytes(),
        os.environ["AZAMI_METADATA_KEY"],ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    # The original all-wild export deliberately omits source_photo_count.
    # Reconstruct the expected keys/counts from the authenticated ORIGINAL census
    # loader (its full-census and unique-photo gates remain intact).
    source=source_photos(blob)
    expected=source.loc[source.obs_id.isin(ids),["obs_id","photo_id","user_id"]].copy()
    del source
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        with z.open("photo_metadata_merged.csv") as f:
            header=pd.read_csv(f,nrows=0).columns.tolist()
        keep=[c for c in header if c=="obs_id" or c=="photo_id" or
              any(t in c.lower() for t in TERMS)]
        parts=[]
        with z.open("photo_metadata_merged.csv") as f:
            for chunk in pd.read_csv(f,usecols=keep,dtype=str,chunksize=100000,low_memory=False):
                sub=chunk[chunk.obs_id.isin(ids)]
                if len(sub):parts.append(sub.copy())
    del blob
    photos=pd.concat(parts,ignore_index=True);del parts
    source_counts=validate_source_linkage(cohort,expected,photos)
    del expected
    # Counts derived from the original loader, not from a projected analysis table.
    out=[];fields=[];private=[];sample_users=[]
    for index,((sp,ra),f) in enumerate(cohort.groupby(["taxon_name","range_state"],sort=True)):
        meta=dict(species=sp,range_state=ra)
        p=photos[photos.obs_id.isin(set(f.obs_id))].copy()
        if len(p)!=int(source_counts.reindex(f.obs_id).sum()):
            raise ValueError("AUDIT_LINKAGE_STRATUM_COUNT_MISMATCH")
        inventory_fields(p,"original_photo_metadata",fields,sp,ra)
        m=raw[raw.obs_id.isin(set(f.obs_id))]
        assert len(m)==len(f)
        inventory_fields(m,"original_observation_measurements",fields,sp,ra)
        pick=select(f,SEED+index)
        q=f[f.obs_id.isin(pick)]
        r=p[p.obs_id.isin(pick)].copy()
        out.append(counts(f,p,archive_candidates(p),dict(**meta,cohort="all_joint")))
        out.append(counts(q,r,archive_candidates(r),dict(**meta,cohort="observer_sample")))
        sample_users.extend(q.user_id.astype(str))
        # This file is PRIVATE, excluded by the explicit artifact upload path.
        private.append(q[["obs_id","user_id","taxon_name","range_state"]])
    d=pd.DataFrame(out);f=pd.DataFrame(fields)
    d.to_csv(OUT/"readiness_counts.csv",index=False)
    f.to_csv(OUT/"field_inventory.csv",index=False)
    pd.concat(private,ignore_index=True).to_csv(PRIVATE/"image_audit_selection_private.csv",index=False)
    T.receipt("receipt",dict(status="READINESS_ONLY",joint_records=len(cohort),source_photo_links=len(photos),
        sampled_observations=PER_STRATUM*4,sampled_distinct_observers=len(set(sample_users)),
        sample_rule="uniform observer then uniform eligible observation; fixed 100 per species/range; no replacement",
        seed=SEED,archived_candidate_licenses=sorted(LIC),source_photo_link_not_contributing_head=True,
        no_current_license_verification=True,no_image_download=True,no_independent_labels=True,
        exact_source_photo_pair_and_observer_replay=True,
        exact_head_contributor_archive_not_restored_by_this_run=True,aggregate_only=True))
    print(d.to_string(index=False),flush=True)
    print("READINESS ONLY: no image annotation, head linkage validation or measurement correction",flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
