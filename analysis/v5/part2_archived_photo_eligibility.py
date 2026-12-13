"""Archived-photo eligibility audit; no live photo fetch, labels or individual exports."""
import json,io,os,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked,ORIGINAL_SHA,ORIGINAL_SEALED_SHA,ORIGINAL_AAD,source_photos
)
from analysis.v5 import part2_unconditioned_niche_phenotype as U
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_forest_tail_ablation as Tail
A,N,T=U.A,U.N,U.T
ROOT=A.ROOT
PRIVATE=ROOT/"private"
OUT=ROOT/"part2_archived_photo_eligibility"
LIC=("cc0","cc-by","cc-by-sa")
COLS=("mean_angle","mean_chroma","mean_outline")+Tail.ENDPOINTS
KEYS=["taxon_name","range_state","cohort"]

def license_flags(p):
    code=p.photo_license_code.fillna("").astype(str).str.strip().str.lower()
    credit=~p.photo_attribution.fillna("").astype(str).str.strip().str.lower().isin(["","nan","none","null","<na>"])
    blank=code.isin(["","nan","none","null","<na>"])
    known=code.isin(LIC+("cc-by-nc","cc-by-nc-sa","cc-by-nc-nd","cc-by-nd","all-rights-reserved"))
    p=p[["obs_id","photo_id"]].copy()
    p["license_bin"]=np.where(blank,"missing",np.where(known,code,"other"))
    p["credit"]=credit
    p["eligible"]=code.isin(LIC)&((code=="cc0")|credit)
    return p

def recover_archive(wild):
    blob=decrypt_checked((PRIVATE/"original-metadata.aesgcm").read_bytes(),
                         os.environ["AZAMI_METADATA_KEY"],ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    ids=set(wild.obs_id)
    src=source_photos(blob)
    expected=src.loc[src.obs_id.isin(ids),["obs_id","photo_id","user_id"]].copy()
    del src
    owners=expected[["obs_id","user_id"]].drop_duplicates().set_index("obs_id")
    assert owners.index.is_unique and set(owners.index)==ids
    assert np.array_equal(owners.loc[wild.obs_id,"user_id"].to_numpy(str),wild.user_id.to_numpy(str))
    out=[];fields=["obs_id","photo_id","photo_license_code","photo_attribution"]
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        assert set(fields)<=set(pd.read_csv(z.open("photo_metadata_merged.csv"),nrows=0).columns),"required archival license schema absent"
        with z.open("photo_metadata_merged.csv") as fh:
            for q in pd.read_csv(fh,usecols=fields,dtype=str,keep_default_na=False,chunksize=100000):
                s=q.loc[q.obs_id.isin(ids)]
                if len(s):out.append(license_flags(s))
    del blob
    p=pd.concat(out,ignore_index=True)
    assert p.photo_id.is_unique
    assert p[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True).equals(
        expected[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True))
    assert set(p.obs_id)==ids
    return p

def summarize_roster(wild,p):
    z=p.groupby("obs_id").eligible.agg(["size","sum"]).rename(columns={"size":"photos","sum":"eligible_photos"})
    q=wild[["obs_id","user_id"]+KEYS].merge(z,on="obs_id",how="left",validate="one_to_one")
    assert q.photos.notna().all() and q.photos.sum()==len(p)
    assert (q.eligible_photos<=q.photos).all()
    rows=[]
    for k,g in q.groupby(KEYS,sort=True):
        h=g.eligible_photos>0
        rows.append(dict(zip(KEYS,k),records=len(g),observers=g.user_id.nunique(),photos=int(g.photos.sum()),
                         eligible_photos=int(g.eligible_photos.sum()),eligible_records=int(h.sum()),
                         eligible_observers=g.loc[h,"user_id"].nunique(),zero_eligible=int((~h).sum()),
                         one_eligible=int((g.eligible_photos==1).sum()),multiple_eligible=int((g.eligible_photos>=2).sum()),
                         all_photos_eligible=int((g.eligible_photos==g.photos).sum())))
    codes=p.merge(wild[["obs_id"]+KEYS],on="obs_id",validate="many_to_one")
    codes=codes.groupby(KEYS+["license_bin","credit","eligible"],sort=True).size().rename("photos").reset_index()
    return q,pd.DataFrame(rows),codes

def means(y,u,mask,mode):
    if not mask.any():return np.full(y.shape[1],np.nan)
    return F.weights(u[mask],mode)@y[mask]

def compare(f,sp,ra,y,elig):
    u=f.user_id.to_numpy(str)
    rows=[];ctx=[]
    for mode in F.WEIGHTS:
        all_=means(y,u,np.ones(len(y),bool),mode);a=means(y,u,elig,mode);b=means(y,u,~elig,mode)
        for j,e in enumerate(COLS):
            rows.append(dict(species=sp,range_state=ra,weight=mode,endpoint=e,records=len(f),
                             eligible_records=int(elig.sum()),full=all_[j],eligible=a[j],ineligible=b[j],
                             eligible_minus_ineligible=a[j]-b[j],eligible_minus_full=a[j]-all_[j]))
    month=pd.to_datetime(f.observed_on,format="mixed",errors="coerce",utc=True).dt.month.fillna(0).to_numpy(int)
    lat=f.latitude.to_numpy(float);lon=f.longitude.to_numpy(float)
    assert np.isfinite(lat).all() and np.isfinite(lon).all()
    for grain in (1,5):
        ncol=360//grain
        r=np.clip(np.floor((lat+90)/grain).astype(int),0,180//grain-1)
        c=np.floor(((lon+180)%360)/grain).astype(int)
        keys=(r*ncol+c)*12+month-1
        good=np.flatnonzero(month>0);groups={}
        for k,i in pd.Series(good,index=good).groupby(keys[good]):groups[int(k)]=i.to_numpy()
        selected=[]
        for ix in groups.values():
            a=ix[elig[ix]];b=ix[~elig[ix]]
            if min(len(a),len(b))>=10 and min(len(set(u[a])),len(set(u[b])))>=5:selected.append((a,b))
        n_a=sum(len(a) for a,b in selected);n_b=sum(len(b) for a,b in selected)
        for mode in F.WEIGHTS:
            if selected:
                a=np.stack([F.weights(u[i],mode)@y[i] for i,j in selected])
                b=np.stack([F.weights(u[j],mode)@y[j] for i,j in selected])
                ea,eb=a.mean(0),b.mean(0);positive=(a-b>0).sum(0)
            else:ea=eb=np.full(y.shape[1],np.nan);positive=np.zeros(y.shape[1],int)
            for j,e in enumerate(COLS):
                ctx.append(dict(species=sp,range_state=ra,weight=mode,grain=grain,endpoint=e,
                                eligible_total=int(elig.sum()),ineligible_total=int((~elig).sum()),
                                valid_month_records=len(good),common_contexts=len(selected),
                                eligible_context_records=n_a,ineligible_context_records=n_b,
                                eligible=ea[j],ineligible=eb[j],difference=ea[j]-eb[j],
                                positive_contexts=int(positive[j]),status="descriptive" if selected else "no_common_support"))
    return rows,ctx

def main():
    self_test()
    OUT.mkdir(parents=True,exist_ok=False)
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
    frames=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,_,_=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        frames.append(pd.concat([sn,si],ignore_index=True))
    s2=pd.concat(frames,ignore_index=True);assert len(s2)==161089 and s2.obs_id.is_unique
    wild["cohort"]=np.where(wild.obs_id.isin(s2.obs_id),"S2","non_S2")
    p=recover_archive(wild)
    q,roster,codes=summarize_roster(wild,p)
    assert roster.records.sum()==297622 and roster[roster.cohort=="S2"].records.sum()==161089
    elig=q.set_index("obs_id").eligible_photos.gt(0)
    del p,wild,land,auth,measured,frames,q
    rows=[];ctx=[]
    for sp,g in s2.groupby("taxon_name",sort=True):
        y=(g[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
        assert np.isfinite(y).all()
        cuts=np.quantile(y[g.range_state.to_numpy()=="native"],[.2,.8],axis=0)
        z=np.column_stack([y,Tail.tails(y,*cuts)])
        for ra in ("native","introduced"):
            mask=g.range_state.to_numpy()==ra
            f=g.loc[mask];e=elig.loc[f.obs_id].to_numpy(bool)
            a,b=compare(f,sp,ra,z[mask],e);rows.extend(a);ctx.extend(b)
    out={"roster":roster,"license_counts":codes,"phenotype":pd.DataFrame(rows),"context":pd.DataFrame(ctx)}
    assert len(roster)==8 and len(rows)==72 and len(ctx)==144
    for k,v in out.items():
        assert not set(v)&{"obs_id","photo_id","user_id","latitude","longitude","url","attribution"}
        v.to_csv(OUT/(k+".csv"),index=False)
    r=dict(status="COMPLETE_ARCHIVE_GATE",source=297622,S2=161089,rows={k:len(v) for k,v in out.items()},
           archive_photos=int(roster.photos.sum()),external_observation_requests=0,image_requests=0,
           aggregate_only=True,stage_validated=False,sex_validated=False,current_permission_verified=False)
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(r),flush=True)

def self_test():
    p=pd.DataFrame(dict(obs_id=["1"]*5,photo_id=list("abcde"),photo_license_code=["cc0"," CC-BY ","cc-by-sa","cc-by-nc",""],photo_attribution=["","credit","","credit",""]))
    f=license_flags(p);assert f.eligible.tolist()==[True,True,False,False,False]
    u=np.array([str(i) for i in range(20)])
    q=pd.DataFrame(dict(user_id=u,observed_on=["2020-06-01"]*20,latitude=np.ones(20),longitude=np.ones(20)))
    y=np.repeat(np.r_[np.ones(10),np.zeros(10)][:,None],9,axis=1)
    a,b=compare(q,"test","native",y,np.arange(20)<10)
    assert len(a)==18 and len(b)==36 and all(abs(v["difference"]-1)<1e-10 for v in b)
    print("PASS archive license gate and identical-context descriptive contrast",flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
