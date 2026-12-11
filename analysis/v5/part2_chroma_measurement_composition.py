"""Continuous chroma measurement-composition sensitivity on authenticated S2 records."""
import json,os,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD, source_photos,
)
from analysis.v5 import part2_angle_measurement_composition as M
Q,P,U,S,R,F,A,N,T=M.Q,M.P,M.U,M.S,M.R,M.F,M.A,M.N,M.T
check,archive,TOL=M.check,M.archive,M.TOL
READY,READY_SHA=M.READY,M.READY_SHA
OUT=A.ROOT/"part2_chroma_measurement_composition"
CA,CV,NATIVE,INTRO=M.CA,M.CV,M.NATIVE,M.INTRO
H="corolla_lab_chroma_n_usable_heads";D="n_heads_observation"
STEP=.25;BANDWIDTH=.5
SCHEMES=("photo_bin","head_bin","detected_bin","joint_counts")
SUBSETS=("all","one_photo_one_usable","one_photo_one_detected")
MIN_RECORDS,MIN_OBSERVERS=M.MIN_RECORDS,M.MIN_OBSERVERS

def close(a,b):np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def grid(y):
    b=np.floor(np.asarray(y)/STEP).astype(int)
    pad=int(np.ceil(4*BANDWIDTH/STEP))+1
    return int(b.min()-pad),int(b.max()+pad+2)

def density(y,w,ext):
    lo,hi=ext;b=np.asarray(y)/STEP-lo
    j=np.floor(b).astype(int);f=b-j
    assert j.min()>=0 and j.max()+1<hi-lo
    a=np.bincount(j,weights=w*(1-f),minlength=hi-lo)+np.bincount(j+1,weights=w*f,minlength=hi-lo)
    a=gaussian_filter1d(a,BANDWIDTH/STEP,mode="constant",truncate=4.)
    close(a.sum(),1.);close(a@(np.arange(lo,hi)*STEP),w@y)
    return a

def metric(f,w,ext):
    w=np.asarray(w,float);y=f.chroma.to_numpy(float)
    close(w.sum(),1.);assert (w>=0).all()
    mu=float(w@y);sec=float(w@(y*y));var=sec-mu*mu
    assert var>=-TOL
    reg=pd.Series(w).groupby(f.region.reset_index(drop=True)).sum()
    usr=pd.Series(w).groupby(f.user.reset_index(drop=True)).sum()
    return dict(mean=mu,second=sec,variance=max(0.,var),records=int((w>0).sum()),
        record_ESS=float(1/(w@w)),observer_ESS=float(1/(usr@usr)),region_ESS=float(1/(reg@reg)),
        mean_photo=float(w@f.photo),mean_usable=float(w@f.usable),mean_detected=float(w@f.detected)),density(y,w,ext)

def pair_metrics(n,i,w,v,ext):
    a,p=metric(n,w,ext);b,q=metric(i,v,ext)
    return {**{"native_"+k:x for k,x in a.items()},**{"introduced_"+k:x for k,x in b.items()},
        "mean_delta":b["mean"]-a["mean"],"variance_delta":b["variance"]-a["variance"],"trait_TV":float(.5*abs(p-q).sum())}

def take(f,mask):
    z=f.loc[mask].copy().reset_index(drop=True)
    if len(z):z["weight"]=z.weight/z.weight.sum()
    return z

def strat(f,col):
    z=f.assign(wy=f.weight*f.chroma)
    return z.groupby(col,sort=True).agg(mass=("weight","sum"),records=("weight","size"),
            observers=("user","nunique"),first=("wy","sum"))

def match(n,i,col,ext):
    a,b=strat(n,col),strat(i,col)
    j=a.join(b,how="outer",lsuffix="_N",rsuffix="_I").fillna(0)
    ok=(j.records_N>=MIN_RECORDS)&(j.records_I>=MIN_RECORDS)&(j.observers_N>=MIN_OBSERVERS)&(j.observers_I>=MIN_OBSERVERS)
    j["common"]=np.where(ok,np.minimum(j.mass_N,j.mass_I),0.)
    mass=float(j.common.sum());sn=float(j.loc[ok,"mass_N"].sum());si=float(j.loc[ok,"mass_I"].sum())
    support=dict(common_mass=mass,supported_strata=int(ok.sum()),all_strata=len(j),native_supported_mass=sn,introduced_supported_mass=si)
    if mass<=TOL:return support,None,None
    ws=[];wc=[]
    for f,label,ss in ((n,"N",sn),(i,"I",si)):
        p=j["mass_"+label]
        ratio=np.divide(j.common,p,out=np.zeros(len(j)),where=p.to_numpy()>0)
        w=f.weight.to_numpy()*f[col].map(pd.Series(ratio,index=j.index)).to_numpy()
        v=f.weight.to_numpy()*f[col].map(ok).to_numpy()
        close([w.sum(),v.sum()],[mass,ss])
        w=w/mass;v=v/ss
        actual=pd.Series(w).groupby(f[col].reset_index(drop=True)).sum().reindex(j.index,fill_value=0)
        close(actual,j.common/mass)
        wc.append(w);ws.append(v)
    m=pair_metrics(n,i,*wc,ext);s=pair_metrics(n,i,*ws,ext)
    # Symmetric identity restricted to mutually supported strata, never
    # silently extrapolate the unsupported part of either population.
    h=j.loc[ok];p=h.mass_N.to_numpy()/sn;q=h.mass_I.to_numpy()/si
    x=(h.first_N/h.mass_N).to_numpy();y=(h.first_I/h.mass_I).to_numpy()
    nn=float(p@x);ni=float(p@y);inn=float(q@x);ii=float(q@y)
    comp=.5*((inn-nn)+(ii-ni));conditional=.5*((ni-nn)+(ii-inn))
    close([nn,ii,comp+conditional],[s["native_mean"],s["introduced_mean"],s["mean_delta"]])
    close(m["mean_delta"],j.loc[ok,"common"].to_numpy()@(y-x)/mass)
    support.update(supported_mean_composition=comp,supported_mean_conditional=conditional,
        decomposition_scope="full" if min(sn,si)>=1-TOL else "mutual_supported_only")
    return support,m,s

def output_panel(meta,n,i,ext,rows,support,omissions):
    for sub in SUBSETS:
        if sub=="all":a,b=n,i
        elif sub=="one_photo_one_usable":
            a,b=take(n,(n.photo==1)&(n.usable==1)),take(i,(i.photo==1)&(i.usable==1))
        else:a,b=take(n,(n.photo==1)&(n.detected==1)),take(i,(i.photo==1)&(i.detected==1))
        k=dict(**meta,subset=sub)
        if a.empty or b.empty:
            support.append(dict(**k,scheme="none",status="empty_subset",common_mass=0.));continue
        rows.append(dict(**k,scheme="none",distribution="baseline",**pair_metrics(a,b,a.weight,b.weight,ext)))
        for col in SCHEMES if sub=="all" else ("joint_counts",):
            s,m,t=match(a,b,col,ext)
            support.append(dict(**k,scheme=col,status="COMPLETE" if m else "NO_COMMON_SUPPORT",**s))
            if m:
                rows.append(dict(**k,scheme=col,distribution="matched",**m))
                rows.append(dict(**k,scheme=col,distribution="supported_only",**t))
    if meta["panel"]=="europe_NA_equal_region":
        for label,f in (("native",n),("introduced",i)):
            for region in sorted(f.region.unique()):
                nn=take(n,n.region.ne(region)) if label=="native" else n
                ii=take(i,i.region.ne(region)) if label=="introduced" else i
                s,m,_=match(nn,ii,"joint_counts",ext)
                row=dict(**meta,omitted_arm=label,omitted_region=region,status="COMPLETE" if m else "NO_COMMON_SUPPORT",**s)
                if m:row.update({k:m[k] for k in ("mean_delta","variance_delta","trait_TV","native_record_ESS","introduced_record_ESS")})
                omissions.append(row)

def test():
    # Known mixture-composition difference and a genuine within-stratum shift.
    n=pd.DataFrame(dict(chroma=np.repeat([0.,2.],[30,20]),region="A",user=[str(i) for i in range(50)],
                        photo=np.repeat([1,2],[30,20]),usable=1,detected=1,weight=1/50))
    n["photo_bin"]=n.photo.astype(str)
    i=pd.concat([n.iloc[:20],n.iloc[30:],n.iloc[30:40]],ignore_index=True)
    i["user"]=[str(k+100) for k in range(50)];i["weight"]=1/50;i["region"]="B"
    ext=grid(np.r_[n.chroma,i.chroma+.4])
    s,m,t=match(n,i,"photo_bin",ext)
    close([s["common_mass"],m["mean_delta"],m["trait_TV"],s["supported_mean_composition"],s["supported_mean_conditional"]],[.8,0,0,.4,0])
    i.chroma+=.4
    s,m,t=match(n,i,"photo_bin",ext)
    close([m["mean_delta"],s["supported_mean_composition"],s["supported_mean_conditional"]],[.4,.4,.4])
    s,m,t=match(n,i.iloc[:10].assign(weight=.1),"photo_bin",ext)
    assert m is None
    print("PASS continuous composition balance, moment decomposition, fixed KDE and insufficient support",flush=True)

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
    r4=oldr[oldr.weight.eq('record')].set_index(["species","comparison","region","weight","endpoint"]).target
    check(r4.index.is_unique,"PR234 unique endpoints")
    auth=A.authority_source((private/"authority350.zip").read_bytes())
    wild=pd.read_csv(private/"focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    check(len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all(),"source roster")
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
    blob=decrypt_checked((private/"original-metadata.aesgcm").read_bytes(),
        os.environ["AZAMI_METADATA_KEY"],ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    source=source_photos(blob);del blob
    counts=source.groupby("obs_id").size(); owners=source[["obs_id","user_id"]].drop_duplicates()
    check(owners.obs_id.is_unique,"source observer identity")
    owners=owners.set_index("obs_id").user_id
    del source
    rows=[];supports=[];omits=[];replays=[];tot=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si);check((n,m)==P.COUNTS[sp],"species cohort");tot+=n+m
        frame=pd.concat([sn,si],ignore_index=True)
        check(frame.obs_id.is_unique,"unique original obs")
        check(np.array_equal(frame.user_id.astype(str),owners.reindex(frame.obs_id).astype(str)),"observer linkage")
        y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        check(P.TRAITS==("chroma","angle","outline"),"trait identity")
        chrom=np.r_[y[:,0],z[:,0]];close([y[:,0].mean(),y[:,0].var()],[0,1])
        d=pd.DataFrame(dict(chroma=chrom,region=frame.tdwg_level3_code.astype(str),user=frame.user_id.astype(str),
            photo=counts.reindex(frame.obs_id).to_numpy(),usable=raw[H].reindex(frame.obs_id).to_numpy(),detected=raw[D].reindex(frame.obs_id).to_numpy()))
        for c in ("photo","usable","detected"):
            check(np.isfinite(d[c]).all() and (d[c]>=1).all() and (d[c]==np.floor(d[c])).all(),"positive integral "+c)
            d[c]=d[c].astype(int)
        check((d.usable<=d.detected).all(),"usable exceeds detected")
        d["photo_bin"]=M.bin_count(d.photo);d["head_bin"]=M.bin_count(d.usable);d["detected_bin"]=M.bin_count(d.detected)
        d["joint_counts"]=d.photo_bin+"_"+d.head_bin+"_"+d.detected_bin
        for ra,sub in (("native",d.iloc[:n]),("introduced",d.iloc[n:])):
            want=ready.loc[(sp,ra)]
            check(len(sub)==int(want.observations) and int(sub.photo.sum())==int(want.source_photo_links)
                and int((sub.photo==1).sum())==int(want.one_source_photo_observations),"readiness count replay")
        names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
        fold=np.array([S.M.fold(v) for v in names])[user]
        a=old[old.species==sp]
        selected={comp:set(map(tuple,a[a.comparison==comp][["region","continent"]].drop_duplicates().to_numpy())) for comp in (NATIVE,INTRO)}
        native=Q.get_region_groups(sn,selected[NATIVE],0,user,fold)
        intro=Q.get_region_groups(si,selected[INTRO],n,user,fold)
        check((len(native),len(intro))==((40,50) if sp==CA else (37,74)),"regional roster")
        for comp,groups in ((NATIVE,native),(INTRO,intro)):
            for code,g in groups.items():
                w=g["weights"]["record"];v=d.iloc[g["ix"]].chroma.to_numpy();mu=float(w@v)
                want=[r4.loc[(sp,comp,code,"record",e)] for e in ("mean_chroma","variance_chroma")]
                err=float(np.max(abs(np.array([mu,float(w@((v-mu)**2))])-want)));check(err<TOL,"PR234 chroma replay");replays.append(err)
        eu=tuple(k for k,c in selected[NATIVE] if c=="1");na=tuple(k for k,c in selected[INTRO] if c=="7")
        check((len(eu),len(na))==((29,46) if sp==CA else (30,57)),"Europe NA roster")
        ext=grid(chrom)
        panels=[("whole_pooled",d.iloc[:n].copy().assign(weight=1/n),d.iloc[n:].copy().assign(weight=1/m)),
                ("global_equal_region",M.make_arm(d,native,tuple(native),"record"),M.make_arm(d,intro,tuple(intro),"record")),
                ("europe_NA_equal_region",M.make_arm(d,native,eu,"record"),M.make_arm(d,intro,na,"record"))]
        for panel,a,b in panels:
            output_panel(dict(species=sp,panel=panel,weight="record"),a.reset_index(drop=True),b.reset_index(drop=True),ext,rows,supports,omits)
            print(sp,panel,"complete",flush=True)
    check(tot==161089 and len(replays)==201,"original cohort and region replay")
    counts={}
    for name,tab in (("contrasts",pd.DataFrame(rows)),("support",pd.DataFrame(supports)),("omissions",pd.DataFrame(omits))):
        check(not set(tab)&{"obs_id","user_id","user","latitude","longitude"},"private fields")
        tab.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(tab)
    check(counts["omissions"]==162,"all region omissions")
    rec=dict(status="COMPLETE",source=tot,regions=201,rows=counts,PR234_replay_max=max(replays),
        readiness_replay=True,record_only=True,calendar_not_matched=True,continuous=True,
        chroma_specific_head_count=True,stage_validated=False,aggregate_only=True,no_pvalues=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print("CHROMA_COMPOSITION_RECEIPT",json.dumps(rec),flush=True)
    for r in rows:print("CHROMA_COMPOSITION",json.dumps(r,allow_nan=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:test()
    else:main()
