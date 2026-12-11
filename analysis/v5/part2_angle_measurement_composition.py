"""Fixed observation-composition diagnostic; no new image downloads or ecological fit."""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD, source_photos,
)
from analysis.v5 import part2_source_conditioned_climate as Q

P,U,S,R,F,A,N,T=Q.P,Q.U,Q.S,Q.R,Q.F,Q.A,Q.N,Q.T
check,archive,TOL=Q.check,Q.archive,Q.TOL
OUT=A.ROOT/"part2_angle_measurement_composition"
READY=A.ROOT/"private/part2_readiness_16379135871.zip"
READY_SHA="743ddf4d7280e1643efcae1dbc702a97c217b671a385b6f9555af959c4c8bb9d"
CA="Cirsium arvense"; CV="Cirsium vulgare"
NATIVE="native_leave_region_out"; INTRO="introduced_vs_native"
MODES=("observer","record")
H="orientation_angle_degrees_n_usable_heads"; D="n_heads_observation"
MIN_RECORDS=20;MIN_OBSERVERS=10

def bin_count(x):
    return np.minimum(x,3).astype(str)

def metrics(f,w,stratum=None):
    w=np.asarray(w,float)
    check(len(w)==len(f) and abs(w.sum()-1)<TOL and np.all(w>=0),"weights")
    y=f.angle.to_numpy();mu=float(w@y);sec=float(w@(y*y));var=sec-mu*mu
    z=pd.DataFrame(dict(region=f.region.to_numpy(),user=f.user.to_numpy(),w=w,wy=w*y,wy2=w*y*y))
    r=z.groupby("region").sum(numeric_only=True);r=r[r.w>0]
    between=float(np.sum(r.w*(r.wy/r.w-mu)**2))
    within=float(np.sum(r.wy2-r.wy*r.wy/r.w))
    check(abs(var-within-between)<TOL,"regional variance identity")
    uw=z.groupby("user").w.sum();rw=r.w.to_numpy()
    ret=dict(mean=mu,second=sec,variance=max(var,0.),within_region=within,between_region=between,
             low=float(w@f.low),middle=float(w@f.middle),high=float(w@f.high),
             records=int((w>0).sum()),observers=int((uw>0).sum()),regions=len(r),
             record_ESS=float(1/(w@w)),observer_ESS=float(1/(uw@uw)),
             region_ESS=float(1/(rw@rw)),max_region_mass=float(rw.max()),
             mean_photo=float(w@f.photo),mean_usable=float(w@f.usable),mean_detected=float(w@f.detected))
    check(abs(ret["low"]+ret["middle"]+ret["high"]-1)<TOL,"tail sum")
    if stratum is not None:
        z["stratum"]=f[stratum].to_numpy()
        g=z.groupby("stratum").sum(numeric_only=True);g=g[g.w>0]
        bw=float(np.sum(g.w*(g.wy/g.w-mu)**2))
        wn=float(np.sum(g.wy2-g.wy*g.wy/g.w))
        check(abs(var-bw-wn)<TOL,"stratum variance identity")
        ret.update(within_stratum=wn,between_stratum=bw)
    return ret

def strata(f,col):
    g=f.groupby(col,sort=True).agg(mass=("weight","sum"),records=("weight","size"),
                                  observers=("user","nunique"))
    return g

def normalized(w):
    x=np.asarray(w,float);return x/x.sum()

def match(n,i,col):
    a,b=strata(n,col),strata(i,col)
    j=a.join(b,how="outer",lsuffix="_N",rsuffix="_I").fillna(0)
    ok=(j.records_N>=MIN_RECORDS)&(j.records_I>=MIN_RECORDS)&(j.observers_N>=MIN_OBSERVERS)&(j.observers_I>=MIN_OBSERVERS)
    j["common"]=np.where(ok,np.minimum(j.mass_N,j.mass_I),0.)
    m=float(j.common.sum())
    support=dict(common_mass=m,supported_strata=int(ok.sum()),all_strata=len(j),
                 native_supported_mass=float(j.loc[ok,"mass_N"].sum()),
                 introduced_supported_mass=float(j.loc[ok,"mass_I"].sum()))
    if m<=TOL:return support,None
    arm=[]
    for f,side in [(n,"N"),(i,"I")]:
        p=j["mass_"+side]
        r=np.divide(j.common,p,out=np.zeros(len(j)),where=p.to_numpy()>0)
        w=f.weight.to_numpy()*f[col].map(pd.Series(r,index=j.index)).to_numpy()
        check(abs(w.sum()-m)<TOL,"common mass")
        w=normalized(w)
        ws=f.weight.to_numpy()*f[col].map(ok).to_numpy()
        ws=normalized(ws)
        res=metrics(f,w,col);res0=metrics(f,ws,col)
        actual=pd.Series(w).groupby(f[col].reset_index(drop=True)).sum().reindex(j.index,fill_value=0)
        np.testing.assert_allclose(actual,j.common/m,atol=TOL,rtol=0)
        arm.append((res,res0))
    return support,arm

def take(f,mask):
    g=f.loc[mask].copy()
    if g.empty:return g
    g["weight"]=normalized(g.weight)
    return g

def make_arm(frame,groups,codes,mode):
    ids,w=Q.source_weights(groups,codes,mode)
    f=frame.iloc[ids].copy().reset_index(drop=True)
    f["weight"]=w
    check(abs(f.weight.sum()-1)<TOL,"initial equal regional weight")
    return f

def output_pair(n,i,meta,rows,supports,schemes,omits):
    for lab,n0,i0 in [("all",n,i),
        ("one_usable",take(n,n.usable==1),take(i,i.usable==1)),
        ("one_photo_one_usable",take(n,(n.photo==1)&(n.usable==1)),take(i,(i.photo==1)&(i.usable==1))),
        ("one_photo_one_detected",take(n,(n.photo==1)&(n.detected==1)),take(i,(i.photo==1)&(i.detected==1)))]:
        keep=dict(**meta,subset=lab)
        if n0.empty or i0.empty:
            supports.append(dict(**keep,scheme="none",status="empty_subset",common_mass=0))
            continue
        for side,f in [("native",n0),("introduced",i0)]:
            rows.append(dict(**keep,scheme="none",arm=side,distribution="baseline",**metrics(f,f.weight)))
        for col in schemes if lab=="all" else ("month",):
            s,res=match(n0,i0,col)
            supports.append(dict(**keep,scheme=col,status="descriptive" if res is not None else "no_common_support",**s))
            if res is None:continue
            for side,(v,z) in zip(("native","introduced"),res):
                rows.append(dict(**keep,scheme=col,arm=side,distribution="matched",**v))
                rows.append(dict(**keep,scheme=col,arm=side,distribution="supported_only",**z))
    # Exact region omissions under the same gates; retain every failed support.
    for side,f in [("native",n),("introduced",i)]:
        for region in sorted(f.region.unique()):
            nn=take(n,n.region!=region) if side=="native" else n
            ii=take(i,i.region!=region) if side=="introduced" else i
            s,res=match(nn,ii,"joint")
            v=dict(**meta,omitted_arm=side,omitted_region=region,**s)
            if res is not None:
                u,t=res[0][0],res[1][0]
                v.update({k+"_delta":t[k]-u[k] for k in ("variance","within_region","between_region","low","middle","high","mean")})
            omits.append(v)

def test():
    # Explicit strata with differing mixture proportions but identical conditional values.
    n=pd.DataFrame(dict(angle=np.repeat([0.,2.],[30,20]),region="A",user=[str(i) for i in range(50)],
                        low=np.repeat([1.,0.],[30,20]),middle=0.,high=np.repeat([0.,1.],[30,20]),
                        photo=1,usable=1,detected=1,month=np.repeat(["1","2"],[30,20]),weight=1/50))
    i=pd.concat([n.iloc[:20],n.iloc[30:],n.iloc[30:40]],ignore_index=True)
    i["user"]=[str(k+100) for k in range(50)];i["weight"]=1/50;i["region"]="B"
    s,r=match(n,i,"month");check(abs(s["common_mass"]-.8)<TOL,"test common")
    np.testing.assert_allclose([r[0][0]["mean"],r[1][0]["mean"]],[1.,1.],atol=TOL)
    np.testing.assert_allclose([r[0][0]["variance"],r[1][0]["variance"]],[1.,1.],atol=TOL)
    s,r=match(n,i.iloc[:10].assign(weight=.1),"month")
    check(r is None,"insufficient support test")
    print("PASS exact common composition, variance partitions and support gates",flush=True)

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
    r4=oldr[oldr.weight.isin(MODES)].set_index(["species","comparison","region","weight","endpoint"]).target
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
        n,m=len(sn),len(si);check((n,m)==P.COUNTS[sp],"species cohort")
        tot+=n+m
        frame=pd.concat([sn,si],ignore_index=True)
        check(frame.obs_id.is_unique,"unique original obs")
        check(np.array_equal(frame.user_id.astype(str),owners.reindex(frame.obs_id).astype(str)),"observer linkage")
        y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        cut=np.quantile(y,[.2,.8],axis=0)
        check(P.TRAITS==("chroma","angle","outline"),"trait identity")
        ang=np.r_[y[:,1],z[:,1]]
        d=pd.DataFrame(dict(angle=ang,region=frame.tdwg_level3_code.astype(str),user=frame.user_id.astype(str),
                            photo=counts.reindex(frame.obs_id).to_numpy(),
                            usable=raw[H].reindex(frame.obs_id).to_numpy(),
                            detected=raw[D].reindex(frame.obs_id).to_numpy()))
        for c in ("photo","usable","detected"):
            check(np.isfinite(d[c]).all() and (d[c]>=1).all() and (d[c]==np.floor(d[c])).all(),"positive integral "+c)
            d[c]=d[c].astype(int)
        check((d.usable<=d.detected).all(),"usable exceeds detected")
        dt=pd.to_datetime(frame.observed_on,errors="coerce",format="mixed")
        check(dt.notna().all(),"date coverage")
        d["month"]=dt.dt.month.astype(str)
        phase=(dt.dt.month-1+np.where(frame.latitude.to_numpy()<0,6,0))%12+1
        d["phase"]=phase.astype(str)
        d["low"]=(ang<cut[0,1]).astype(float);d["high"]=(ang>cut[1,1]).astype(float)
        d["middle"]=1-d.low-d.high
        d["photo_bin"]=bin_count(d.photo);d["head_bin"]=bin_count(d.usable);d["detected_bin"]=bin_count(d.detected)
        d["joint"]=d.photo_bin+"_"+d.head_bin+"_"+d.month
        d["joint_detected"]=d.photo_bin+"_"+d.detected_bin+"_"+d.month
        d["joint_phase"]=d.photo_bin+"_"+d.head_bin+"_"+d.phase
        for ra,sub in [("native",d.iloc[:n]),("introduced",d.iloc[n:])]:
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
        err=0.
        for comp,groups in [(NATIVE,native),(INTRO,intro)]:
            for code,g in groups.items():
                for mode in MODES:
                    w=g["weights"][mode];v=d.iloc[g["ix"]]
                    mu=float(w@v.angle)
                    actual=[mu,float(w@((v.angle-mu)**2)),float(w@v.low),float(w@v.high)]
                    expected=[r4.loc[(sp,comp,code,mode,e)] for e in ("mean_angle","variance_angle","low_angle","high_angle")]
                    err=max(err,float(np.max(np.abs(np.array(actual)-expected))))
        check(err<TOL,"PR234 regional angle replay");replays.append(err)
        panels=[("global",tuple(native),tuple(intro))]
        if sp==CA:
            eu=tuple(k for k,c in selected[NATIVE] if c=="1");na=tuple(k for k,c in selected[INTRO] if c=="7")
            check((len(eu),len(na))==(29,46),"Europe NA roster");panels.append(("europe_NA",eu,na))
        for panel,ns,ins in panels:
            schemes=["photo_bin","head_bin","month","joint","joint_detected"]
            if panel=="global":schemes.append("joint_phase")
            for mode in MODES:
                nf=make_arm(d,native,ns,mode);inf=make_arm(d,intro,ins,mode)
                output_pair(nf,inf,dict(species=sp,panel=panel,weight=mode),rows,supports,schemes,omits)
                print(sp,panel,mode,"complete",flush=True)
    check(tot==161089,"original cohort")
    o=pd.DataFrame(rows);s=pd.DataFrame(supports);l=pd.DataFrame(omits)
    for label,table in [("moments",o),("support",s),("omissions",l)]:
        check(not set(table)&{"obs_id","user_id","user","latitude","longitude"},"private fields")
        table.to_csv(OUT/(label+".csv"),index=False)
    key=["species","panel","weight","subset","scheme","distribution"]
    a=o[o.arm=="native"].merge(o[o.arm=="introduced"],on=key,suffixes=("_N","_I"),validate="one_to_one")
    for c in ("mean","variance","within_region","between_region","low","middle","high"):
        a[c+"_delta"]=a[c+"_I"]-a[c+"_N"]
    a["variance_ratio"]=a.variance_I/a.variance_N
    a.to_csv(OUT/"contrasts.csv",index=False)
    receipt=dict(status="COMPLETE",cohort=tot,PR234_replay_max=max(replays),readiness_replay=True,
                 result_rows={k:len(v) for k,v in [("moments",o),("support",s),("omissions",l),("contrasts",a)]},
                 aggregate_only=True,stage_validated=False,actual_ancestry=False)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:test()
    else:main()
