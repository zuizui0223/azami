"""Archived observation-level phenology labels; no head-stage inference."""
import io,json,os,re,sys,hashlib,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD, source_photos,
)
from analysis.v5 import part2_chroma_measurement_composition as B
M,Q,P,U,S,R,F,A,N,T=B.M,B.Q,B.P,B.U,B.S,B.R,B.F,B.A,B.N,B.T
check,archive,TOL,close=B.check,B.archive,B.TOL,B.close
CA,CV,NATIVE,INTRO=B.CA,B.CV,B.NATIVE,B.INTRO
READY,READY_SHA,H,D=B.READY,B.READY_SHA,B.H,B.D
OUT=A.ROOT/"part2_floral_annotation_composition"
COUNT_SHA="91e802a476d730504b8491cb79e53f9ed26910e7676f78995e7f6e15cf006577"
COUNT_ARCH=A.ROOT/"private/chroma_count_reference.zip"
CATS=("open_only","open_bud","open_fruit","open_bud_fruit","nonopen_recorded","no_recorded_phenology","conflict_or_unknown")
FIELDS=("inat_flowers_annotation","inat_annotation_summary")
ATTR={"plant phenology","flowers and fruits","12","reproductive structures"}
VAL={"flowering":"open","flowers":"open","flower":"open","13":"open",
     "flower budding":"bud","flower buds":"bud","flower bud":"bud","15":"bud",
     "fruiting":"fruit","fruits or seeds":"fruit","fruit":"fruit","14":"fruit",
     "no evidence of flowering":"none","no flowers or fruits":"none","no reproductive structures":"none","21":"none"}
PATTERN=re.compile(r"(size|stage|mass|weight|scale|height|area|diameter|bbox|bounding.box|width|length|phenolog|anthesis|annotat)",re.I)
def norm(x):
    return " ".join(str(x).strip().lower().split())
def nonblank(x):
    return norm(x) not in ("","nan","none","null","<na>")
def label(flag,summary):
    flag=norm(flag)
    if flag in ("true","1"):positive=True
    elif flag in ("false","0"):positive=False
    else:return "conflict_or_unknown"
    s=set()
    if nonblank(summary):
        for token in str(summary).split(";"):
            if not token.strip():continue
            if "=" not in token:return "conflict_or_unknown"
            a,v=map(norm,token.split("=",1))
            if a not in ATTR:continue
            if v not in VAL:return "conflict_or_unknown"
            s.add(VAL[v])
    # True is the original collector's explicit annotation flag. False does
    # not say that flowers are absent. Flag and summary should agree.
    if positive!=("open" in s):return "conflict_or_unknown"
    if "none" in s and len(s)>1:return "conflict_or_unknown"
    if positive:
        return "open_only" if s=={"open"} else (
            "open_bud_fruit" if {"bud","fruit"}<=s else "open_bud" if "bud" in s else "open_fruit")
    return "nonopen_recorded" if s else "no_recorded_phenology"
def read_annotations(private,raw_header):
    blob=decrypt_checked((private/"original-metadata.aesgcm").read_bytes(),
        os.environ["AZAMI_METADATA_KEY"],ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    source=source_photos(blob)
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        with z.open("photo_metadata_merged.csv") as f:
            head=pd.read_csv(f,nrows=0).columns.tolist()
        with z.open("photo_metadata_merged.csv") as f:
            a=pd.read_csv(f,usecols=["obs_id","photo_id",*FIELDS],dtype=str,keep_default_na=False,low_memory=False)
    del blob
    check(a.photo_id.is_unique,"annotation photo identity")
    # Exact pairs, not just matching counts.
    c=source[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True)
    b=a[["obs_id","photo_id"]].sort_values(["obs_id","photo_id"]).reset_index(drop=True)
    check(c.equals(b),"annotation source photo pairs")
    del b,c
    counts=source.groupby("obs_id").size();owners=source[["obs_id","user_id"]].drop_duplicates()
    check(owners.obs_id.is_unique,"source observer identity")
    owners=owners.set_index("obs_id").user_id
    del source
    a["summary_nonblank"]=a[FIELDS[1]].map(nonblank).astype(int)
    # Disagreement among photo rows for a single observation is not ignored.
    variants=a[["obs_id",*FIELDS]].drop_duplicates()
    unique=variants.drop_duplicates("obs_id").set_index("obs_id")
    pairs=unique[list(FIELDS)].drop_duplicates()
    mapping={(f,s):label(f,s) for f,s in pairs.itertuples(index=False,name=None)}
    unique["annotation"]=[mapping[(f,s)] for f,s in unique[list(FIELDS)].itertuples(index=False,name=None)]
    conflict=variants.obs_id.value_counts()
    unique.loc[conflict[conflict>1].index,"annotation"]="conflict_or_unknown"
    summary=a.groupby("obs_id").summary_nonblank.sum()
    check(unique.index.is_unique and len(unique)==len(counts),"annotation observation roster")
    schema=[dict(source=src,field=c) for src,headers in (("photo_metadata",head),("observation_measurements",raw_header)) for c in headers if PATTERN.search(c)]
    return counts,owners,unique.annotation,summary,schema
def adequate(f):
    return len(f)>=B.MIN_RECORDS and f.user.nunique()>=B.MIN_OBSERVERS
def measures(n,i,w,v,ext):
    out=B.pair_metrics(n,i,w,v,ext)
    for prefix,f,ww in (("native",n,w),("introduced",i,v)):
        for c in ("low","middle","high"):
            out[prefix+"_"+c]=float(np.asarray(ww)@f[c].to_numpy(float))
        close(sum(out[prefix+"_"+c] for c in ("low","middle","high")),1.)
    for c in ("low","middle","high"):
        out[c+"_delta"]=out["introduced_"+c]-out["native_"+c]
    return out
def matched(n,i,col,ext):
    j=B.strat(n,col).join(B.strat(i,col),how="outer",lsuffix="_N",rsuffix="_I").fillna(0)
    ok=(j.records_N>=B.MIN_RECORDS)&(j.records_I>=B.MIN_RECORDS)&(j.observers_N>=B.MIN_OBSERVERS)&(j.observers_I>=B.MIN_OBSERVERS)
    common=np.minimum(j.mass_N,j.mass_I)*ok
    m=float(common.sum())
    s=dict(common_mass=m,supported_strata=int(ok.sum()),all_strata=len(j),
       native_supported_mass=float(j.loc[ok,"mass_N"].sum()),introduced_supported_mass=float(j.loc[ok,"mass_I"].sum()))
    if m<=TOL:return s,None,None
    w=[];v=[]
    for f,a in ((n,"N"),(i,"I")):
        p=j["mass_"+a]
        ratio=np.divide(common,p,out=np.zeros(len(j)),where=p.to_numpy()>0)
        q=f.weight.to_numpy()*f[col].map(pd.Series(ratio,index=j.index)).to_numpy()
        r=f.weight.to_numpy()*f[col].map(ok).to_numpy()
        close(q.sum(),m);close(r.sum(),s["native_supported_mass" if a=="N" else "introduced_supported_mass"])
        w.append(q/m);v.append(r/r.sum())
        actual=pd.Series(w[-1]).groupby(f[col].reset_index(drop=True)).sum().reindex(j.index,fill_value=0)
        close(actual,common/m)
    return s,measures(n,i,*w,ext),measures(n,i,*v,ext)
def cover(meta,f):
    # No row containing raw labels or a small (<10 observer) category.
    g=f.groupby("annotation",sort=True).agg(records=("weight","size"),observers=("user","nunique"),mass=("weight","sum"))
    small=set(g.index[g.observers<B.MIN_OBSERVERS])
    f=f.assign(public_annotation=f.annotation.where(~f.annotation.isin(small),"sparse_remainder"))
    out=[]
    for a,q in f.groupby("public_annotation",sort=True):
        out.append(dict(**meta,annotation=a,records=len(q),observers=q.user.nunique(),mass=float(q.weight.sum())))
    close(sum(x["mass"] for x in out),1.)
    return out
def run_panel(meta,n,i,ext,rows,support,coverage,count_ref,replays):
    for arm,f in (("native",n),("introduced",i)):coverage.extend(cover(dict(**meta,arm=arm),f))
    for name,fn in (("all",lambda f:np.ones(len(f),bool)),
        ("one_photo_one_detected",lambda f:f.photo.eq(1)&f.detected.eq(1)),
        ("phenology_recorded",lambda f:~f.annotation.isin(("no_recorded_phenology","conflict_or_unknown"))),
        ("open_recorded",lambda f:f.annotation.str.startswith("open_"))):
        mask0,mask1=fn(n),fn(i)
        a,b=B.take(n,mask0),B.take(i,mask1)
        key=dict(**meta,subset=name,retained_native_mass=float(n.weight[mask0].sum()),retained_introduced_mass=float(i.weight[mask1].sum()))
        if not (adequate(a) and adequate(b)):
            support.append(dict(**key,scheme="none",status="INSUFFICIENT_SUBSET",common_mass=0.));continue
        r=measures(a,b,a.weight,b.weight,ext)
        rows.append(dict(**key,scheme="none",distribution="baseline",**r))
        verify=meta["weight"]=="record" and name in ("all","one_photo_one_detected")
        rk=(meta["species"],meta["panel"],name)
        if verify:
            old=count_ref.loc[rk+("none","baseline")]
            cols=("native_mean","introduced_mean","mean_delta","variance_delta","trait_TV")
            e=max(abs(r[c]-old[c]) for c in cols);check(e<TOL,"previous baseline replay");replays.append(e)
        for col in ("annotation","joint_counts","joint_annotation_counts"):
            s,v,u=matched(a,b,col,ext)
            support.append(dict(**key,scheme=col,status="COMPLETE" if v is not None else "NO_COMMON_SUPPORT",**s))
            if v is None:continue
            rows.extend([dict(**key,scheme=col,distribution="matched",**v),dict(**key,scheme=col,distribution="supported_only",**u)])
            if verify and col=="joint_counts":
                old=count_ref.loc[rk+(col,"matched")]
                e=max(abs(v[c]-old[c]) for c in cols);check(e<TOL,"previous count-only replay");replays.append(e)
def self_test():
    cases=[("True","Plant Phenology=Flowering","open_only"),("False","","no_recorded_phenology"),
        ("True","Plant Phenology=Flowering; Plant Phenology=Flower budding","open_bud"),
        ("True","Flowers and Fruits=Flowers; Flowers and Fruits=Fruits or Seeds","open_fruit"),
        ("True","12=13;12=15;12=14","open_bud_fruit"),
        ("False","Plant Phenology=Flower budding","nonopen_recorded"),
        ("False","Life Stage=Adult","no_recorded_phenology"),
        ("False","Plant Phenology=Flowering","conflict_or_unknown"),
        ("True","Flowers and Fruits=Flowers; Flowers and Fruits=No flowers or fruits","conflict_or_unknown"),
        ("False","Plant Phenology=Unknown","conflict_or_unknown")]
    for f,s,v in cases:assert label(f,s)==v,(f,s,label(f,s),v)
    n=pd.DataFrame(dict(chroma=np.repeat([0.,2.],[30,20]),region="A",user=[str(j) for j in range(50)],
        photo=1,usable=1,detected=1,annotation=np.repeat(["open_only","no_recorded_phenology"],[30,20]),weight=1/50))
    n["low"]=(n.chroma==0).astype(float);n["high"]=1-n.low;n["middle"]=0.
    i=pd.concat([n.iloc[:20],n.iloc[30:],n.iloc[30:40]],ignore_index=True).assign(weight=1/50,region="B")
    i["user"]=[str(j+100) for j in range(50)]
    ext=B.grid(np.r_[n.chroma,i.chroma]);s,r,u=matched(n,i,"annotation",ext)
    close([s["common_mass"],r["mean_delta"],r["high_delta"],u["high_delta"]],[.8,0.,0.,.2])
    print("PASS archived annotation parsing, explicit unknowns, common-weight moments and category balance",flush=True)
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    private=A.ROOT/"private"
    with archive(P.A_ARCH,P.A_SHA) as z:
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
    with archive(P.R_ARCH,P.R_SHA) as z:
        oldr=pd.read_csv(z.open("regional.csv"),dtype={"region":str,"continent":str})
    with archive(READY,READY_SHA) as z:
        ready=pd.read_csv(z.open("readiness_counts.csv"))
    ready=ready[ready.cohort=="all_joint"].set_index(["species","range_state"])
    old=old[(old.complete_weights==3)&(old.scale=="TDWG3")]
    check(len(old)==603,"A regional roster")
    r4=oldr[oldr.weight.isin(('record','observer'))].set_index(["species","comparison","region","weight","endpoint"]).target
    check(r4.index.is_unique,"PR234 unique endpoints")
    auth=A.authority_source((private/"authority350.zip").read_bytes())
    wild=pd.read_csv(private/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    check(len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all(),"source roster")
    raw_header=pd.read_csv(private/"original-measured.csv.gz",nrows=0).columns.tolist()
    raw=pd.read_csv(private/"original-measured.csv.gz",dtype={"obs_id":str},usecols=["obs_id",H,D])
    check(len(raw)==406582 and raw.obs_id.is_unique,"measurement source")
    raw=raw.set_index("obs_id")
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    check(len(ref_ids)==144178,"reference roster")
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=private/"rasters")
    measured=A.load_three_axis(private/"original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")

    counts,owners,annotation,summary,schema=read_annotations(private,raw_header)
    with archive(READY,READY_SHA) as z:
        inventory=pd.read_csv(z.open("field_inventory.csv"))
    inv=inventory[(inventory.source=="original_photo_metadata")&(inventory.field==FIELDS[1])].set_index(["species","range_state"])
    check(hashlib.sha256(COUNT_ARCH.read_bytes()).hexdigest()==COUNT_SHA,"previous count archive hash")
    with zipfile.ZipFile(COUNT_ARCH) as z:
        check(z.testzip() is None,"previous count archive CRC")
        count_ref=pd.read_csv(z.open("contrasts.csv")).set_index(["species","panel","subset","scheme","distribution"])
    rows=[];support=[];coverage=[];replays=[];regerr=[];tot=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);check((n,m)==P.COUNTS[sp],"species cohort");tot+=n+m
        frame=pd.concat([sn,si],ignore_index=True)
        check(frame.obs_id.is_unique,"unique original observations")
        check(np.array_equal(frame.user_id.astype(str),owners.reindex(frame.obs_id).astype(str)),"observer linkage")
        y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        check(P.TRAITS==("chroma","angle","outline"),"trait identity")
        chrom=np.r_[y[:,0],z[:,0]];cut=np.quantile(y[:,0],[.2,.8])
        d=pd.DataFrame(dict(chroma=chrom,region=frame.tdwg_level3_code.astype(str),user=frame.user_id.astype(str),
            photo=counts.reindex(frame.obs_id).to_numpy(),usable=raw[H].reindex(frame.obs_id).to_numpy(),detected=raw[D].reindex(frame.obs_id).to_numpy(),
            annotation=annotation.reindex(frame.obs_id).to_numpy()))
        check(d.annotation.isin(CATS).all(),"all archived labels accounted")
        for c in ("photo","usable","detected"):
            check(np.isfinite(d[c]).all() and (d[c]>=1).all() and (d[c]==np.floor(d[c])).all(),"positive integral counts");d[c]=d[c].astype(int)
        check((d.usable<=d.detected).all(),"usable exceeds detected")
        d["low"]=(chrom<cut[0]).astype(float);d["high"]=(chrom>cut[1]).astype(float);d["middle"]=1-d.low-d.high
        d["joint_counts"]=M.bin_count(d.photo)+"_"+M.bin_count(d.usable)+"_"+M.bin_count(d.detected)
        d["joint_annotation_counts"]=d.annotation+"|"+d.joint_counts
        for ra,sub,ids in (("native",d.iloc[:n],sn.obs_id),("introduced",d.iloc[n:],si.obs_id)):
            want=ready.loc[(sp,ra)]
            check(len(sub)==int(want.observations) and int(sub.photo.sum())==int(want.source_photo_links)
                and int((sub.photo==1).sum())==int(want.one_source_photo_observations),"readiness counts")
            check(int(summary.reindex(ids).sum())==int(inv.loc[(sp,ra),"nonmissing"]),"readiness summary photo count")
        names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
        fold=np.array([S.M.fold(v) for v in names])[user]
        a=old[old.species==sp]
        selected={comp:set(map(tuple,a[a.comparison==comp][["region","continent"]].drop_duplicates().to_numpy())) for comp in (NATIVE,INTRO)}
        native=Q.get_region_groups(sn,selected[NATIVE],0,user,fold)
        intro=Q.get_region_groups(si,selected[INTRO],n,user,fold)
        check((len(native),len(intro))==((40,50) if sp==CA else (37,74)),"regional roster")
        eu=tuple(k for k,c in selected[NATIVE] if c=="1");na=tuple(k for k,c in selected[INTRO] if c=="7")
        check((len(eu),len(na))==((29,46) if sp==CA else (30,57)),"Europe NA roster")
        ext=B.grid(chrom)
        for mode in ("record","observer"):
            for comp,groups in ((NATIVE,native),(INTRO,intro)):
                for code,g in groups.items():
                    w=g["weights"][mode];v=d.iloc[g["ix"]];x0=v.chroma.to_numpy();mu=float(w@x0)
                    expected=[r4.loc[(sp,comp,code,mode,e)] for e in ("mean_chroma","variance_chroma","low_chroma","high_chroma")]
                    e=float(np.max(abs(np.array([mu,float(w@((x0-mu)**2)),float(w@v.low),float(w@v.high)])-expected)))
                    check(e<TOL,"PR234 chroma region replay");regerr.append(e)
            def pooled(f):
                f=f.copy().reset_index(drop=True)
                w=np.ones(len(f)) if mode=="record" else 1./f.groupby("user").user.transform("size").to_numpy(float)
                f["weight"]=w/w.sum();return f
            panels=[("whole_pooled",pooled(d.iloc[:n]),pooled(d.iloc[n:])),
                ("global_equal_region",M.make_arm(d,native,tuple(native),mode),M.make_arm(d,intro,tuple(intro),mode)),
                ("europe_NA_equal_region",M.make_arm(d,native,eu,mode),M.make_arm(d,intro,na,mode))]
            for panel,a,b in panels:
                run_panel(dict(species=sp,panel=panel,weight=mode),a.reset_index(drop=True),b.reset_index(drop=True),ext,rows,support,coverage,count_ref,replays)
        print(sp,"annotation coverage and composition complete",flush=True)
    check(tot==161089 and len(regerr)==402 and len(replays)==24,"original cohort and replay rosters")
    tables={"contrasts":pd.DataFrame(rows),"support":pd.DataFrame(support),"coverage":pd.DataFrame(coverage),"schema":pd.DataFrame(schema)}
    for name,v in tables.items():
        check(not set(v)&{"obs_id","photo_id","user_id","user","latitude","longitude",*FIELDS},"private fields")
        v.to_csv(OUT/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE",source=tot,regions=201,rows={k:len(v) for k,v in tables.items()},
        prior_count_replay_max=max(replays),PR234_replay_max=max(regerr),readiness_replay=True,
        annotation_at_observation_level=True,stage_validated=False,size_validated=False,aggregate_only=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
