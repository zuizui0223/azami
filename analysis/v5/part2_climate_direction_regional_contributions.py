"""Directional BIO15/RSDS distributions under the original D1 record masses."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_original_climate_geographic_attribution as J
H,A,C,G,D,S,T,R,F,N,U=J.H,J.A,J.C,J.G,J.D,J.S,J.T,J.R,J.F,J.N,J.U
V,Lattice,bounds=J.V,J.Lattice,J.bounds
BASE,SHA,KEY,REPLAY,TOL=J.BASE,J.SHA,J.KEY,J.REPLAY,J.TOL
STATES,COMP,ESTIMANDS=J.STATES,J.COMP,J.ESTIMANDS
OUT=A.ROOT/"part2_climate_direction_regional_contributions"
PREV=A.ROOT/"private/pr255_reference.zip"
PREV_SHA="4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c"
AXES=("chelsa_bio15","chelsa_rsds_mean")
COLS=[J.AXES.index(v) for v in AXES]
REGFIELDS=("mass","record_low_tail","record_high_tail","centroid_low_tail","centroid_high_tail",
           "record_anchor_low","record_anchor_high","centroid_anchor_low","centroid_anchor_high",
           "within_TDWG3_low","within_TDWG3_high","between_TDWG3_within_TDWG1_low",
           "between_TDWG3_within_TDWG1_high","between_TDWG1_low","between_TDWG1_high")
Q=(.05,.5,.95)

def quantile(x,w):
    idx=np.argsort(x,kind="stable");x=x[idx];w=w[idx]
    cum=np.cumsum(w);assert cum[-1]>0
    return x[np.minimum(np.searchsorted(cum,cum[-1]*np.asarray(Q),side="left"),len(x)-1)]

def negsq(x):return np.minimum(x,0.)**2
def possq(x):return np.maximum(x,0.)**2

def profile(x,m,lab,uid,r1,r3):
    p,g,parent,n1,n3=H.geocodes(r1,r3)
    levels1=np.unique(r1);levels3=np.unique(r3)
    # Suppress identifying region codes at <10 positive-mass observers.
    # This flag only changes export grouping, not any metric or weights.
    ok3=np.array([len(np.unique(uid[(g==k)&(m>0)]))>=10 for k in range(n3)])
    ok1=np.array([len(np.unique(uid[(p==k)&(m>0)]))>=10 for k in range(n1)])
    return dict(x=x,m=m,lab=lab,uid=uid,p=p,g=g,parent=parent,n1=n1,n3=n3,levels1=levels1,levels3=levels3,ok1=ok1,ok3=ok3)

def conditional(arm,state,var):
    use=(arm["lab"]==state-1) if state else np.ones(len(arm["m"]),bool)
    use&=arm["m"]>0
    mass=float(arm["m"][use].sum());assert mass>0
    x=arm["x"][use,var];w=arm["m"][use]/mass;g=arm["g"][use];p=arm["p"][use]
    m3=np.bincount(g,weights=w,minlength=arm["n3"]);m1=np.bincount(p,weights=w,minlength=arm["n1"])
    a3=np.bincount(g,weights=w*x,minlength=arm["n3"]);a1=np.bincount(p,weights=w*x,minlength=arm["n1"])
    u3=np.divide(a3,m3,out=np.zeros_like(a3),where=m3>0)
    u1=np.divide(a1,m1,out=np.zeros_like(a1),where=m1>0)
    center=float(w@x);np.testing.assert_allclose([m3.sum(),m1.sum(),m3@u3],[1,1,center],atol=TOL)
    return dict(mass=mass,x=x,w=w,g=g,p=p,m3=m3,m1=m1,u3=u3,u1=u1,center=center,
        record_q=quantile(x,w),centroid_q=quantile(u3[m3>0],m3[m3>0]))

def measures(a,ref,arm):
    x,w,g=a["x"],a["w"],a["g"];m3,u3,u1=a["m3"],a["u3"],a["u1"]
    center=ref["center"];d0=x-center;d1=u3-center
    near=x-u3[g];middle=u3-u1[arm["parent"]];broad=u1[arm["parent"]]-a["center"]
    q0=ref["record_q"];q1=ref["centroid_q"]
    n3=arm["n3"]
    def bin(v):return np.bincount(g,weights=w*v,minlength=n3)
    mat=np.column_stack((m3,bin(x<q0[0]),bin(x>q0[2]),m3*(u3<q1[0]),m3*(u3>q1[2]),
        bin(negsq(d0)),bin(possq(d0)),m3*negsq(d1),m3*possq(d1),
        bin(negsq(near)),bin(possq(near)),m3*negsq(middle),m3*possq(middle),m3*negsq(broad),m3*possq(broad)))
    s=dict(zip(REGFIELDS,mat.sum(0)))
    for k in COMP[:3]:s[k]=s[k+"_low"]+s[k+"_high"]
    s["total"]=sum(s[k] for k in COMP[:3])
    s["mean"]=a["center"];s["native_center"]=center
    s["record_centered_variance"]=float(w@((x-a["center"])**2))
    s["centroid_centered_variance"]=float(m3@((u3-a["center"])**2))
    for name in ("record","centroid"):
        for j,q in enumerate(("q05","q50","q95")):
            s[name+"_"+q]=float(a[name+"_q"][j])
            s[name+"_native_"+q]=float(ref[name+"_q"][j])
        s[name+"_span90"]=s[name+"_q95"]-s[name+"_q05"]
        expected=s[name+"_centered_variance"]+(a["center"]-center)**2
        np.testing.assert_allclose(s[name+"_anchor_low"]+s[name+"_anchor_high"],expected,atol=TOL,rtol=TOL)
    np.testing.assert_allclose(s["total"],s["record_centered_variance"],atol=TOL,rtol=TOL)
    np.testing.assert_allclose(s[COMP[1]]+s[COMP[2]],s["centroid_centered_variance"],atol=TOL,rtol=TOL)
    assert np.isfinite(mat).all() and np.min(mat)>=-TOL
    return s,mat

def emit_regions(meta,arm,values,out):
    # values already contains the full state-standardized additive mass.
    assert len(values)==arm["n3"]
    for level in ("TDWG3","TDWG1"):
        if level=="TDWG3":mat=values;ok=arm["ok3"];codes=arm["levels3"];parents=arm["levels1"][arm["parent"]]
        else:
            mat=np.column_stack([np.bincount(arm["parent"],weights=values[:,j],minlength=arm["n1"]) for j in range(values.shape[1])])
            ok=arm["ok1"];codes=parents=arm["levels1"]
        before=len(out)
        for k in np.flatnonzero(ok):
            out.append(dict(**meta,geography=level,region_code=str(codes[k]),parent_code=str(parents[k]),pooled_sparse=False,pooled_groups=1,**dict(zip(REGFIELDS,mat[k]))))
        if (~ok).any():
            out.append(dict(**meta,geography=level,region_code="sparse_remainder",parent_code="sparse_remainder",pooled_sparse=True,pooled_groups=int((~ok).sum()),**dict(zip(REGFIELDS,mat[~ok].sum(0)))))
        np.testing.assert_allclose(pd.DataFrame(out[before:])[list(REGFIELDS)].sum().to_numpy(),values.sum(0),atol=TOL)

def measure_arm(L,x,y,cut,f,uid,r1,r3):
    z=float(np.sum(L.p*f));assert z>0
    w=L.w*C.adjoint(L,f)/z
    np.testing.assert_allclose(w.sum(),1.,atol=TOL)
    lab=np.ravel_multi_index(H.H.categories(y,cut).T,(3,3,3))
    return profile(x[:,COLS],w,lab,uid,r1,r3)

def compute(L0,L1,x0,x1,e0,e1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,meta,out):
    _,_,f0,f1=D.analog(B0,B1)
    for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        arms=[measure_arm(L,x,y,cut,f,u,r1,r3) for L,x,y,f,u,r1,r3 in zip((L0,L1),(x0,x1),(y0,y1),fs,(u0,u1),(r10,r11),(r30,r31))]
        m=[np.r_[1.,np.bincount(a["lab"],weights=a["m"],minlength=27)] for a in arms]
        assert all((v>0).all() for v in m)
        common=np.minimum(m[0][1:],m[1][1:]);alpha=common.sum();assert alpha>0
        common/=alpha;sym=(m[0][1:]+m[1][1:])/2
        key=dict(**meta,adjustment=adjustment)
        for j,state in enumerate(STATES):
            out["masses"].append(dict(**key,kind="state",label=state,reference_mass=float(m[0][j]),target_mass=float(m[1][j]),trait_common_mass=float(alpha)))
        for est in ESTIMANDS:out["masses"].append(dict(**key,kind="summary",label=est,reference_mass=1.,target_mass=1.,trait_common_mass=float(alpha)))
        for v,variable in enumerate(AXES):
            vals=[[],[]];mats=[[],[]]
            for j,state in enumerate(STATES):
                a,b=[conditional(a,j,v) for a in arms]
                assert abs(a["mass"]-m[0][j])<TOL and abs(b["mass"]-m[1][j])<TOL
                for r,q in enumerate((a,b)):
                    s,mat=measures(q,a,arms[r]);vals[r].append(s);mats[r].append(mat)
            names=list(vals[0][0]);vv=[np.array([[s[k] for k in names] for s in v]) for v in vals]
            rows=[("state",state,vv[0][j],vv[1][j]) for j,state in enumerate(STATES)]
            for est,w in zip(ESTIMANDS,(None,common,sym)):
                a,b=[x[0] if w is None else w@x[1:] for x in vv]
                rows.append(("summary",est,a,b))
                if est!="symmetric_within_phenotype":
                    for r,arm in enumerate(arms):
                        mat=mats[r][0] if w is None else np.einsum("s,sij->ij",w,np.stack(mats[r][1:]))
                        emit_regions(dict(**key,label=est,variable=variable,arm=("reference" if r==0 else "target")),arm,mat,out["regional"])
            for kind,label,a,b in rows:
                row=dict(**key,kind=kind,label=label,variable=variable)
                for j,k in enumerate(names):row.update({"reference_"+k:float(a[j]),"target_"+k:float(b[j]),"delta_"+k:float(b[j]-a[j])})
                out["direction"].append(row)

def self_test():
    # Weighted quantile with ties, fixed native centre vs own variance.
    np.testing.assert_allclose(quantile(np.array([0,0,2,5]),np.array([.2,.3,.3,.2])),[0,0,5])
    x=np.array([[0.,0.],[2.,4.],[4.,8.],[6.,12.]])
    a=profile(x,np.ones(4)/4,np.zeros(4,int),np.arange(4),np.array([0,0,1,1]),np.arange(4))
    c=conditional(a,0,0);s,mat=measures(c,c,a)
    np.testing.assert_allclose([s["within_TDWG3"],s[COMP[1]],s[COMP[2]],s["total"]],[0,1,4,5])
    np.testing.assert_allclose([s["record_anchor_low"],s["record_anchor_high"]],[2.5,2.5])
    b=profile(x+3,np.ones(4)/4,np.zeros(4,int),np.arange(4),np.array([0,0,1,1]),np.arange(4))
    c1=conditional(b,0,0);s1,_=measures(c1,c,b)
    np.testing.assert_allclose([s1["record_anchor_low"]+s1["record_anchor_high"],s1["total"]],[14,5])
    rr=[];emit_regions({},a,mat,rr);assert len(rr)==2 and all(v["pooled_sparse"] for v in rr)
    rng=np.random.default_rng(44);x=rng.normal(size=(729,5));x=(x-x.mean(0))/x.std(0)
    _,_,_,_,b=J.pca(x);e=x@b[:3].T
    y=np.array(list(np.ndindex(3,3,3))*27,float)+rng.normal(0,.01,(729,3));cut=np.array([[.5]*3,[1.5]*3])
    L=Lattice(e,rng.uniform(.2,2,len(x)));u=np.arange(len(x));r1=u%3;r3=u%12
    out={k:[] for k in ("direction","regional","masses")}
    compute(L,L,x,x,e,e,y,y,u,u,r1,r1,r3,r3,L.p,L.p,cut,{},out)
    d=pd.DataFrame(out["direction"]);assert len(d)==124
    np.testing.assert_allclose(d.filter(regex="^delta_"),0,atol=TOL)
    print("PASS quantile ties, exact directional partitions, sparse export sums and identical arms",flush=True)

def compare(meta,n,i,e,x,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3):
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float)
        q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        extent=bounds(np.vstack((e[n],e[i],p,q)))
        B0=Lattice(p,nbg._area_weight.to_numpy(float),extent).p
        B1=Lattice(q,ibg._area_weight.to_numpy(float),extent).p
        for mode in U.MODES:
            row=dict(**meta,background=bg,weight=mode)
            old=reference.loc[tuple(row[k] for k in KEY)]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent)
            L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY);assert err<TOL
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            compute(L0,L1,x[n],x[i],e[n],e[i],y[n],y[i],user[n],user[i],r1[n],r1[i],r3[n],r3[i],B0,B1,cut,row,out)
            del L0,L1
        del B0,B1


def species(sp,sn,si,x,t,env,wild,reference,out,replays):
    n,m=len(sn),len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));cut=np.quantile(y[:n],[.2,.8],axis=0)
    e,env=D.scale_annual(sn,si,env,x,t)
    v,sd,eigen,frac,b=J.pca(x)
    xx=np.vstack((x,t))
    raw=sn[list(J.AXES)].to_numpy(float);mu=raw.mean(0);scale=raw.std(0)
    np.testing.assert_allclose(xx,(pd.concat((sn,si))[list(J.AXES)].to_numpy(float)-mu)/scale,atol=TOL,rtol=0)
    np.testing.assert_allclose(xx@b[:3].T,e,atol=TOL,rtol=0)
    for k,name in enumerate(J.AXES):
        out["native_scale"].append(dict(species=sp,variable=name,native_mean=float(mu[k]),native_sd=float(scale[k])))
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    assert frame[["tdwg1","tdwg_level3_code"]].notna().all().all()
    r1=frame.tdwg1.astype(int).astype(str).to_numpy();r3=frame.tdwg_level3_code.astype(str).to_numpy()
    H.geocodes(r1,r3)
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,xx,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,xx,y,user,bn,bn,wn,wn,reference,out,replays,cut,r1,r3)
    print(sp,"directional climate regional attribution complete",flush=True)


def verify(out):
    assert hashlib.sha256(PREV.read_bytes()).hexdigest()==PREV_SHA
    with ZipFile(PREV) as z:
        assert z.testzip() is None
        cov=pd.read_csv(z.open("covariance.csv"),dtype={"region":str,"continent":str})
        mass=pd.read_csv(z.open("masses.csv"),dtype={"region":str,"continent":str})
        load=pd.read_csv(z.open("loadings.csv"))
        d1=pd.read_csv(z.open("D1_replay.csv"),dtype={"region":str,"continent":str})
    k=KEY+["adjustment","kind","label"];d=out["direction"];c=cov[(cov.variable1==cov.variable2)&cov.variable1.isin(AXES)].rename(columns={"variable1":"variable"})
    err={}
    assert len(c)==7936 and not d.duplicated(k+["variable"]).any()
    for comp in COMP:
        t=c[c.component==comp].merge(d,on=k+["variable"],validate="one_to_one")
        assert len(t)==len(d)
        for a in ("reference","target","delta"):
            err[a+"_"+comp]=float(np.max(abs(t[a]-t[a+"_"+comp])))
    t=out["masses"].merge(mass,on=k,suffixes=("","_old"),validate="one_to_one");assert len(t)==992
    for a in ("reference_mass","target_mass","trait_common_mass"):err[a]=float(np.max(abs(t[a]-t[a+"_old"])))
    old=load[load.axis=="PC1"][["species","variable","native_mean","native_sd"]]
    t=out["native_scale"].merge(old,on=["species","variable"],suffixes=("","_old"),validate="one_to_one");assert len(t)==10
    for a in ("native_mean","native_sd"):
        np.testing.assert_allclose(t[a],t[a+"_old"],atol=TOL,rtol=1e-12)
    t=out["D1_replay"].merge(d1,on=KEY,suffixes=("","_old"),validate="one_to_one");assert len(t)==16
    for a in REPLAY:err["D1_"+a]=float(np.max(abs(t[a]-t[a+"_old"])))
    assert max(err.values())<TOL,err
    # Recheck region export sums against every summary arm.
    rk=KEY+["adjustment","label","variable","arm","geography"]
    r=out["regional"];assert not r.duplicated(rk+["region_code"]).any()
    rs=r.groupby(rk,sort=True)[list(REGFIELDS)].sum().reset_index()
    v=d[(d.kind=="summary")&d.label.isin(("unconditional","common_phenotype"))]
    for a in ("reference","target"):
        for g in ("TDWG1","TDWG3"):
            t=rs[(rs.arm==a)&(rs.geography==g)].merge(v,on=KEY+["adjustment","label","variable"],validate="one_to_one")
            assert len(t)==len(v)
            err["region_"+a+"_"+g]=max(float(np.max(abs(t[c]-t[a+"_"+c]))) for c in REGFIELDS)
    assert max(err.values())<TOL,err
    return err

def main():
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    assert hashlib.sha256(BASE.read_bytes()).hexdigest()==SHA
    with ZipFile(BASE) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"))
        old=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    assert r["cohort"]==161089 and len(old)==1188
    assert not old.duplicated(KEY).any()
    ref=old[old.scale.eq("all")].set_index(KEY)
    assert len(ref)==16 and ref.status.eq("descriptive").all()
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    total=0;out={k:[] for k in ('direction','regional','masses','native_scale')};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays)
    assert total==161089




    out={k:pd.DataFrame(v) for k,v in out.items()}
    out["D1_replay"]=pd.DataFrame(replays)
    assert len(out["direction"])==1984 and len(out["masses"])==992 and len(out["native_scale"])==10 and len(out["D1_replay"])==16
    errors=verify(out)
    for name,tab in out.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","region3_code","region1_code"}
        assert np.isfinite(tab.select_dtypes(include=np.number)).all().all()
        tab.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows={k:len(v) for k,v in out.items()},
        PR255_SHA256=PREV_SHA,PR255_replay_errors=errors,aggregate_only=True,no_causal_inference=True,
        quantiles="inverse empirical CDF; summaries average state-specific quantiles; native-reference strict tails",sparse_export_observer_min=10),indent=2,allow_nan=False)+"\n")
    d=out["direction"];cols=["species","background","weight","variable","delta_record_q05","delta_record_q50","delta_record_q95",
        "delta_centroid_q05","delta_centroid_q95","delta_between_TDWG3_within_TDWG1_low","delta_between_TDWG3_within_TDWG1_high"]
    print(d[(d.comparison=="introduced_vs_native")&(d.adjustment=="common_availability")&(d.kind=="summary")&(d.label=="common_phenotype")][cols].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
