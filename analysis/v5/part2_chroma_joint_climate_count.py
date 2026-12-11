"""Direct shared annual-PC3 and count-composition standardization of continuous chroma."""
import hashlib,json,os,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD, source_photos,
)
from analysis.v5 import part2_chroma_measurement_composition as B
M,Q,P,U,S,R,F,A,N,T=B.M,B.Q,B.P,B.U,B.S,B.R,B.F,B.A,B.N,B.T
check,archive,TOL=B.check,B.archive,B.TOL
CA,CV,NATIVE,INTRO=B.CA,B.CV,B.NATIVE,B.INTRO
READY,READY_SHA,H,D=B.READY,B.READY_SHA,B.H,B.D
grid=B.grid
Lattice,C=Q.Lattice,Q.C
OUT=A.ROOT/"part2_chroma_joint_climate_count"
COUNT_SHA="91e802a476d730504b8491cb79e53f9ed26910e7676f78995e7f6e15cf006577"
CLIMATE_SHA="ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488"
PC=["pc1","pc2","pc3"]
FLOORS=("all_common","both_represented")
def close(a,b):np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def load(name,sha,member):
    p=A.ROOT/"private"/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with ZipFile(p) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"));assert r["status"]=="COMPLETE" and r["source"]==161089 and r["aggregate_only"]
        return pd.read_csv(z.open(member+".csv"))

def strata_fields(n,i,col):
    a,b=B.strat(n,col),B.strat(i,col)
    j=a.join(b,how="outer",lsuffix="_N",rsuffix="_I").fillna(0)
    ok=(j.records_N>=B.MIN_RECORDS)&(j.records_I>=B.MIN_RECORDS)&(j.observers_N>=B.MIN_OBSERVERS)&(j.observers_I>=B.MIN_OBSERVERS)
    return j,ok

def climate_weights(n,i,col):
    # Same occupied climate KDE measure as the original annual-PC3 analysis,
    # but on a joint count-stratum x climate space when col=joint_counts.
    j,ok=strata_fields(n,i,col)
    w=n.weight.to_numpy();v=i.weight.to_numpy()
    wn={k:np.zeros(len(n)) for k in FLOORS};wi={k:np.zeros(len(i)) for k in FLOORS}
    mass={k:0. for k in FLOORS};gated=0;overlap_strata=0
    count_mass=float(np.minimum(j.mass_N,j.mass_I).sum())
    eligible_mass=float(np.minimum(j.loc[ok,"mass_N"],j.loc[ok,"mass_I"]).sum())
    for s in j.index[ok]:
        ni=np.flatnonzero(n[col].eq(s).to_numpy());ii=np.flatnonzero(i[col].eq(s).to_numpy())
        w0,w1=w[ni],v[ii];mn,mi=float(w0.sum()),float(w1.sum())
        try:
            a=Lattice(n.iloc[ni][PC].to_numpy(float),w0)
            b=Lattice(i.iloc[ii][PC].to_numpy(float),w1)
        except ValueError as exc:
            if str(exc)!="phenotype lattice memory gate":raise
            gated+=1;continue
        ix=C.slices(a,b)
        if ix is None:continue
        p,q=a.p[ix[0]],b.p[ix[1]]
        m=np.minimum(mn*p,mi*q)
        if m.sum()>0:overlap_strata+=1
        mask=(p>=1e-4*a.p.max())&(q>=1e-4*b.p.max())
        for k,z in (("all_common",m),("both_represented",m*mask)):
            zsum=float(z.sum())
            if zsum<=0:continue
            for arm,sl,pp,base,ids,dest in ((a,ix[0],mn*p,w0,ni,wn[k]),(b,ix[1],mi*q,w1,ii,wi[k])):
                f=np.zeros(arm.shape)
                f[sl]=np.divide(z,pp,out=np.zeros_like(z),where=pp>0)
                assert f.max()<=1+TOL
                got=base*C.adjoint(arm,f)
                close(got.sum(),zsum);dest[ids]=got
            mass[k]+=zsum
    for k in FLOORS:
        close([wn[k].sum(),wi[k].sum()],mass[k])
        assert mass[k]<=eligible_mass+TOL and mass[k]<=count_mass+TOL
    assert mass["both_represented"]<=mass["all_common"]+TOL
    # If a computational gate occurs, do not treat a partial grid as the
    # complete joint overlap. Preserve support diagnostics and gate status.
    return mass,wn,wi,dict(count_overlap=count_mass,eligible_count_overlap=eligible_mass,
        eligible_strata=int(ok.sum()),occupied_strata=len(j),overlap_strata=overlap_strata,memory_gate_strata=gated)

def output_panel(meta,n,i,ext,rows,count_ref,count_support,climate_ref):
    for sub in B.SUBSETS:
        if sub=="all":a,b=n.copy(),i.copy()
        elif sub=="one_photo_one_usable":
            a,b=B.take(n,(n.photo==1)&(n.usable==1)),B.take(i,(i.photo==1)&(i.usable==1))
        else:a,b=B.take(n,(n.photo==1)&(n.detected==1)),B.take(i,(i.photo==1)&(i.detected==1))
        assert len(a)>0 and len(b)>0
        a=a.reset_index(drop=True);b=b.reset_index(drop=True)
        a["all_counts"]="all";b["all_counts"]="all"
        key=(meta["species"],meta["panel"],sub);keep=dict(**meta,subset=sub)
        base=B.pair_metrics(a,b,a.weight,b.weight,ext)
        ref=count_ref.loc[key+("none","baseline")]
        for k in ("native_mean","introduced_mean","mean_delta","variance_delta","trait_TV"):close(base[k],ref[k])
        rows.append(dict(**keep,adjustment="raw",support="none",status="COMPLETE",common_mass=1.,**base))
        s,mc,_=B.match(a,b,"joint_counts",ext)
        assert mc is not None
        ref=count_ref.loc[key+("joint_counts","matched")]
        for k in ("native_mean","introduced_mean","mean_delta","variance_delta","trait_TV"):close(mc[k],ref[k])
        close(s["common_mass"],count_support.loc[key+("joint_counts",)].common_mass)
        rows.append(dict(**keep,adjustment="count_only",support="count_gate",status="COMPLETE",**s,**mc))
        vals={}
        for name,col in (("climate_only","all_counts"),("joint_climate_count","joint_counts")):
            mass,w,v,sup=climate_weights(a,b,col);vals[name]=mass
            for floor in FLOORS:
                m=mass[floor]
                status="MEMORY_GATE" if sup["memory_gate_strata"] else ("COMPLETE" if m>0 else "NO_COMMON_MASS")
                row=dict(**keep,adjustment=name,support=floor,status=status,common_mass=m,**sup)
                if status=="COMPLETE":
                    r=B.pair_metrics(a,b,w[floor]/m,v[floor]/m,ext)
                    row.update(r)
                    if name=="climate_only" and floor=="all_common" and sub=="all" and meta["panel"]=="whole_pooled":
                        old=climate_ref.loc[meta["species"]]
                        close([m,r["native_mean"],r["introduced_mean"],r["mean_delta"],r["trait_TV"]],
                              [old.climate_common_mass,old.common_climate_native_trait_mean,old.common_climate_intro_trait_mean,old.common_climate_trait_mean_shift,old.common_climate_trait_TV])
                rows.append(row)
        assert vals["joint_climate_count"]["all_common"]<=min(s["common_mass"],vals["climate_only"]["all_common"])+TOL
        if sub=="one_photo_one_detected":
            for k in FLOORS:close(vals["joint_climate_count"][k],vals["climate_only"][k])

def test():
    rng=np.random.default_rng(31);n=80
    a=pd.DataFrame(dict(chroma=rng.normal(size=n),region="A",user=[str(j) for j in range(n)],
       photo=np.repeat([1,2],40),usable=1,detected=1,weight=1/n))
    a[PC]=rng.normal(0,.5,(n,3));a["joint_counts"]=a.photo.astype(str);a["all_counts"]="all"
    b=a.copy();b.chroma+=.4;b["region"]="B";b["user"]=[str(j+100) for j in range(n)]
    ext=grid(np.r_[a.chroma,b.chroma])
    m,w,v,s=climate_weights(a,b,"joint_counts")
    for floor in FLOORS:
        close(B.pair_metrics(a,b,w[floor]/m[floor],v[floor]/m[floor],ext)["mean_delta"],.4)
    close(m["all_common"],1.)
    # Different count composition but identical within-stratum data.
    b.weight=np.repeat([.3,.7],40)/40
    m,w,v,s=climate_weights(a,b,"joint_counts")
    close(m["all_common"],.8)
    close(B.pair_metrics(a,b,w["all_common"]/.8,v["all_common"]/.8,ext)["mean_delta"],.4)
    print("PASS exact joint climate-count adjoint, overlap and signed mean identities",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    private=A.ROOT/"private"
    count_ref=load("chroma_count_reference.zip",COUNT_SHA,"contrasts")
    count_support=load("chroma_count_reference.zip",COUNT_SHA,"support")
    climate_ref=load("chroma_climate_reference.zip",CLIMATE_SHA,"summary")
    assert len(count_ref)==90 and len(count_support)==36 and len(climate_ref)==198
    count_ref=count_ref.set_index(["species","panel","subset","scheme","distribution"])
    count_support=count_support.set_index(["species","panel","subset","scheme"])
    climate_ref=climate_ref.query('background=="none" and projection=="chroma" and climate_domain=="annual_PC3"').set_index("species")
    assert len(climate_ref)==2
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
        e0,e1,_=U.pca3(x,t)
        d[PC]=np.vstack((e0,e1))
        assert np.isfinite(d[PC]).all().all()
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
            output_panel(dict(species=sp,panel=panel,weight="record"),a.reset_index(drop=True),b.reset_index(drop=True),ext,rows,count_ref,count_support,climate_ref)
            print(sp,panel,"complete",flush=True)
    check(tot==161089 and len(replays)==201,"original cohort and region replay")
    d=pd.DataFrame(rows)
    assert len(d)==108 and not d.duplicated(["species","panel","subset","adjustment","support"]).any()
    assert not set(d)&{"obs_id","user_id","user","latitude","longitude"}
    d.to_csv(OUT/"contrasts.csv",index=False)
    rec=dict(status="COMPLETE",source=tot,regions=201,rows=len(d),completed=int(d.status.eq("COMPLETE").sum()),
        PR234_replay_max=max(replays),prior_count_sha256=COUNT_SHA,prior_climate_sha256=CLIMATE_SHA,
        record_only=True,annual_only=True,continuous=True,aggregate_only=True,no_pvalues=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("JOINT_CHROMA_RECEIPT",json.dumps(rec),flush=True)
    for _,r in d.iterrows():print("JOINT_CHROMA",r.to_json(),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:test()
    else:main()
