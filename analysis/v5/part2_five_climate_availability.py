"""Finite five-axis climate representation and availability sensitivity.
Original all-record measures, no fit or record-level export."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from analysis.v5.jtnm_runner_integration import Session, folds_from_frames
import pandas as pd
from analysis.v5 import part2_bio15_conditional_floral_frequency as P
J,H,A,C,G,D,S,T,R,F,N,U=P.J,P.H,P.A,P.C,P.G,P.D,P.S,P.T,P.R,P.F,P.N,P.U
Lattice,bounds=P.Lattice,P.bounds
BASE,SHA,KEY,REPLAY,TOL=P.BASE,P.SHA,P.KEY,P.REPLAY,P.TOL
OUT=A.ROOT/"part2_five_climate_availability"
PREV=A.ROOT/"private/pr258_reference.zip"
PREV_SHA="4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9"
AXES=tuple(J.AXES)
BIO=AXES.index("chelsa_bio15")
RAD=AXES.index("chelsa_rsds_mean")
TRAITS=("chroma","angle","outline")
LEVELS=("low","middle","high")
JOINT=tuple(":".join(x) for x in __import__("itertools").product(LEVELS,repeat=3))
EVENTS=tuple("joint:"+v for v in JOINT)+tuple(t+":"+v for t in TRAITS for v in LEVELS)
SPECS=("BIO15","BIO15_RSDS","PC3","original5","PC5")
RES=("quintile","coarse")
MEASURES=("raw","D1_PC3","original5_bins")
FUN=("full","shared","excess","covariance")

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def bin_codes(x,cut):
    assert x.ndim==2 and cut.shape[1]==x.shape[1]
    k=cut.shape[0]+1
    labels=[np.searchsorted(cut[:,j],x[:,j],side="right") for j in range(x.shape[1])]
    return np.ravel_multi_index(tuple(labels),(k,)*x.shape[1]),k**x.shape[1]

def feature_set(x,e):
    return {"BIO15":x[:,[BIO]],"BIO15_RSDS":x[:,[BIO,RAD]],"PC3":e[:,:3],"original5":x,"PC5":e}

def partitions(x,e,cut):
    out={}
    for name,a in feature_set(x,e).items():
        for res in RES:
            c=cut[name] if res=="quintile" else cut[name][[0,3]]
            out[(name,res)]=bin_codes(a,c)
    return out

def hist(code,w,k):
    return np.bincount(code,weights=w,minlength=k)

def norm(w):
    z=float(w.sum())
    return (w/z if z>0 else None),z

def background_weights(codes,b0,b1,aw0,aw1,raw,k):
    p=hist(b0,aw0/aw0.sum(),k);q=hist(b1,aw1/aw1.sum(),k)
    m=np.minimum(p,q)
    f=[np.divide(m,b,out=np.zeros_like(b),where=b>0) for b in (p,q)]
    for b,v in zip((p,q),f):close(b*v,m)
    z=[norm(w*v[c]) for w,v,c in zip(raw,f,codes)]
    return z,float(m.sum())

def labels(y,cut):
    return np.where(y<cut[0],0,np.where(y>cut[1],2,1))

def events(j):
    # j has rows of climate bins and columns of joint floral states.
    n=len(j);a=j.reshape(n,3,3,3)
    return np.column_stack([j,a.sum((2,3)),a.sum((1,3)),a.sum((1,2))])

def profile(code,w,lab,u,k):
    p=hist(code,w,k)
    j=hist(code*27+lab,w,k*27).reshape(k,27)
    close(j.sum(1),p);close(p.sum(),1.)
    h=np.divide(j,p[:,None],out=np.zeros_like(j),where=p[:,None]>0)
    hit=w>0;cnt=np.bincount(code[hit],minlength=k)
    pairs=np.unique(np.column_stack((code[hit],u[hit])),axis=0)
    obs=np.bincount(pairs[:,0].astype(int),minlength=k) if len(pairs) else np.zeros(k,int)
    return p,events(h),cnt,obs

def joint_tv_bounds(actual,known,missing):
    close(actual.sum(),1.);close(known.sum()+missing,1.)
    low=float(np.maximum(known-actual,0).sum())
    high=max(float(.5*np.abs(actual-known-missing*np.eye(27)[j]).sum()) for j in range(27))
    assert -TOL<=low<=high+TOL and high<=1+TOL
    return low,high

def evaluate(meta,codes,weights,lab,uid,k,out):
    p,h,c,o=profile(codes[0],weights[0],lab[0],uid[0],k)
    q,j,_,_=profile(codes[1],weights[1],lab[1],uid[1],k)
    m=np.minimum(p,q);alpha=float(m.sum())
    fields=(q,m,q-m,alpha*q-m)
    actual=[v@j for v in fields];ref=p@h
    close(actual[0],actual[1]+actual[2]);close(actual[3],alpha*actual[0]-actual[1])
    re=C.ess(weights[0],uid[0]);te=C.ess(weights[1],uid[1])
    out["support"].append(dict(**meta,status="complete",climate_bins=k,
        native_occupied_bins=int((p>0).sum()),target_occupied_bins=int((q>0).sum()),
        represented_native_bins=int(((p>0)&(c>=20)&(o>=10)).sum()),
        reference_record_ESS=re[0],reference_observer_ESS=re[1],
        target_record_ESS=te[0],target_observer_ESS=te[1],alpha=alpha))
    for floor,ok in (("represented",(p>0)&(c>=20)&(o>=10)),("positive",p>0)):
        supported=float(q[ok].sum());missing=max(0.,1-supported)
        for fun,a,act in zip(FUN,fields,actual):
            known=a[ok]@h[ok]
            unknown=a[~ok]
            lo=known+np.minimum(unknown,0).sum()
            hi=known+np.maximum(unknown,0).sum()
            assert np.all(lo<=hi+TOL)
            for t,v,l,r,base in zip(EVENTS,act,lo,hi,ref):
                out["transport"].append(dict(**meta,floor=floor,functional=fun,endpoint=t,
                    reference_frequency=float(base),actual=float(v),predicted_lower=float(l),predicted_upper=float(r),
                    residual_lower=float(v-r),residual_upper=float(v-l),
                    supported_target_mass=supported,alpha=alpha))
        known=q[ok]@h[ok,:27]
        lo,hi=joint_tv_bounds(actual[0][:27],known,missing)
        out["joint_tv"].append(dict(**meta,floor=floor,supported_target_mass=supported,
            lower_TV=lo,upper_TV=hi,alpha=alpha))
        # Bounds must enclose all admissible native conditional map completions.
        close((q[ok]@h[ok,:27]).sum(),supported)

def compare(meta,n,i,e,x,y,user,bn,bi,wn,wi,reference,out,replays,cut,part,pcuts,mu,sd,fold):
    lab=np.ravel_multi_index(labels(y,cut).T,(3,3,3))
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float)
        q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        ext=bounds(np.vstack((e[n,:3],e[i,:3],p,q)))
        bw0=nbg._area_weight.to_numpy(float);bw1=ibg._area_weight.to_numpy(float)
        B0=Lattice(p,bw0,ext).p;B1=Lattice(q,bw1,ext).p
        _,_,f0,f1=D.analog(B0,B1)
        xx0=(nbg[list(AXES)].to_numpy(float)-mu)/sd
        xx1=(ibg[list(AXES)].to_numpy(float)-mu)/sd
        for mode in U.MODES:
            row=dict(**meta,background=bg,weight=mode)
            old=reference.loc[tuple(row[k] for k in KEY)];assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n,:3],G.weight(user[n],mode),ext)
            L1=Lattice(e[i,:3],G.weight(user[i],mode),ext)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY);assert err<TOL
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            raw=[L0.w,L1.w]
            adj=[norm(L.w*C.adjoint(L,f)) for L,f in zip((L0,L1),(f0,f1))]
            close([z[1] for z in adj],[old.reference_standardization_mass,old.target_standardization_mass])
            # Replay existing PR258 marginal frequency and absolute BIO15 threshold rows.
            for measure,ww in (("raw",raw),("common_availability",[z[0] for z in adj])):
                w,v=ww
                qq=P.P.quantile(x[n,BIO],w);rr=dict(**row,adjustment=measure)
                out["threshold_replay"].append(dict(**rr,q05=qq[0],q50=qq[1],q95=qq[2],
                    reference_low=float(w[x[n,BIO]<qq[0]].sum()),reference_high=float(w[x[n,BIO]>qq[2]].sum()),
                    target_low=float(v[x[i,BIO]<qq[0]].sum()),target_high=float(v[x[i,BIO]>qq[2]].sum())))
                for j,t in enumerate(TRAITS):
                    l0=labels(y[n],cut)[:,j];l1=labels(y[i],cut)[:,j]
                    for z,level in enumerate(LEVELS):
                        out["marginal_replay"].append(dict(**rr,trait=t,level=level,
                            reference_frequency=float(w[l0==z].sum()),target_frequency=float(v[l1==z].sum())))
            for res in RES:
                c,k=part[("original5",res)]
                bcut=pcuts["original5"] if res=="quintile" else pcuts["original5"][[0,3]]
                b0,k0=bin_codes(xx0,bcut);b1,k1=bin_codes(xx1,bcut);assert k==k0==k1
                binadj,common=background_weights([c[n],c[i]],b0,b1,bw0,bw1,raw,k)
                out["availability"].append(dict(**row,resolution=res,shared_background_mass=common,
                    reference_retained_mass=binadj[0][1],target_retained_mass=binadj[1][1]))
                for measure,ww,mass in (("raw",raw,[1.,1.]),("D1_PC3",[z[0] for z in adj],[z[1] for z in adj]),
                                        ("original5_bins",[z[0] for z in binadj],[z[1] for z in binadj])):
                    for spec in SPECS:
                        cc,kk=part[(spec,res)]
                        md=dict(**row,resolution=res,measure=measure,representation=spec,
                            reference_retained_mass=float(mass[0]),target_retained_mass=float(mass[1]))
                        if any(w is None for w in ww):
                            out["support"].append(dict(**md,status="zero_background_retained_mass",climate_bins=kk))
                        else:
                            evaluate(md,[cc[n],cc[i]],ww,[lab[n],lab[i]],[user[n],user[i]],kk,out)
                            if spec in ("PC3","original5"):
                                out["_jtnm_session"].add259(md,[cc[n],cc[i]],ww,[y[n],y[i]],[lab[n],lab[i]],[user[n],user[i]],[fold[n],fold[i]],kk,cut)
            del L0,L1
        del B0,B1

def species(sp,sn,si,x,t,env,wild,reference,out,replays):
    n,m=len(sn),len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));cut=np.quantile(y[:n],[.2,.8],axis=0)
    e3,env=D.scale_annual(sn,si,env,x,t)
    raw=sn[list(AXES)].to_numpy(float);mu=raw.mean(0);sd=raw.std(0)
    xx=np.vstack((x,t))
    close(xx,(pd.concat((sn,si))[list(AXES)].to_numpy(float)-mu)/sd)
    _,_,v=np.linalg.svd(x,full_matrices=False);ss=(x@v.T).std(0)
    assert (ss>0).all()
    e=(xx@v.T)/ss;close(e[:,:3],e3)
    pcuts={name:np.quantile(a,[.2,.4,.6,.8],axis=0) for name,a in feature_set(x,e[:n]).items()}
    close(pcuts["PC3"],pcuts["PC5"][:,:3])
    for name,c in pcuts.items():
        for j in range(c.shape[1]):
            for q,z in zip((.2,.4,.6,.8),c[:,j]):
                out["cutpoints"].append(dict(species=sp,representation=name,axis=j+1,quantile=q,cutpoint=float(z)))
    part=partitions(xx,e,pcuts)
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,xx,y,user,bn,bi,wn,wi,reference,out,replays,cut,part,pcuts,mu,sd,fold)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,xx,y,user,bn,bn,wn,wn,reference,out,replays,cut,part,pcuts,mu,sd,fold)
    print(sp,"five climate availability complete",flush=True)

def self_test():
    rng=np.random.default_rng(119)
    x=rng.normal(size=(600,5));y=rng.normal(size=(600,3));w=np.ones(len(x))/len(x)
    _,_,v=np.linalg.svd(x,full_matrices=False);e=x@v.T
    cuts={k:np.quantile(a,[.2,.4,.6,.8],axis=0) for k,a in feature_set(x,e).items()}
    part=partitions(x,e,cuts)
    lab=np.ravel_multi_index(labels(y,np.quantile(y,[.2,.8],axis=0)).T,(3,3,3))
    out={k:[] for k in ("transport","joint_tv","support")}
    c,k=part[("original5","quintile")]
    evaluate({},[c,c],[w,w],[lab,lab],[np.arange(len(w))]*2,k,out)
    t=pd.DataFrame(out["transport"]);t=t[t.floor=="positive"]
    close(t[["residual_lower","residual_upper"]],0)
    close(pd.DataFrame(out["joint_tv"]).query("floor=='positive'")[["lower_TV","upper_TV"]],0)
    z,common=background_weights([c,c],c,c,w,w,[w,w],k)
    close(common,1.);close(z[0][0],w)
    a=np.ones(27)/27;known=a*.8
    lo,hi=joint_tv_bounds(a,known,.2);close(lo,0.)
    for _ in range(50):
        b=known+.2*rng.dirichlet(np.ones(27));d=.5*np.abs(a-b).sum()
        assert lo-TOL<=d<=hi+TOL
    print("PASS all representations, exact categorical background balance, identical-arm and simplex bounds",flush=True)

def verify(out):
    assert hashlib.sha256(PREV.read_bytes()).hexdigest()==PREV_SHA
    with ZipFile(PREV) as z:
        assert z.testzip() is None
        s=pd.read_csv(z.open("strata.csv"),dtype={"region":str,"continent":str})
        t=pd.read_csv(z.open("thresholds.csv"),dtype={"region":str,"continent":str})
        d=pd.read_csv(z.open("D1_replay.csv"),dtype={"region":str,"continent":str})
    k=KEY+["adjustment"];s=s[s.scenario=="full"];t=t[t.scenario=="full"]
    s=s.groupby(k+["trait","level"],sort=True)[["reference_joint_mass","target_joint_mass"]].sum().reset_index()
    q=out["marginal_replay"].merge(s,on=k+["trait","level"],validate="one_to_one");assert len(q)==288
    errs={c:float(np.max(abs(q[c+"_frequency"]-q[c+"_joint_mass"]))) for c in ("reference","target")}
    q=out["threshold_replay"].merge(t,on=k,suffixes=("","_old"),validate="one_to_one");assert len(q)==32
    for c in ("q05","q50","q95","reference_low","reference_high","target_low","target_high"):
        errs[c]=float(np.max(abs(q[c]-q[c+"_old"])))
    q=out["D1_replay"].merge(d,on=KEY,suffixes=("","_old"),validate="one_to_one");assert len(q)==16
    for c in REPLAY:errs["D1_"+c]=float(np.max(abs(q[c]-q[c+"_old"])))
    assert max(errs.values())<TOL,errs
    return errs

def main():
    jtnm=Session.from_env("pr259")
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
    total=0;out={k:[] for k in ('transport','joint_tv','support','availability','marginal_replay','threshold_replay','cutpoints')};replays=[]
    out["_jtnm_session"]=jtnm
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays)
    assert total==161089






    del out["_jtnm_session"]
    out={k:pd.DataFrame(v) for k,v in out.items()}
    out["D1_replay"]=pd.DataFrame(replays)
    sizes={k:len(v) for k,v in out.items()}
    complete=int(out["support"].status.eq("complete").sum())
    assert sizes==dict(transport=complete*2*4*36,joint_tv=complete*2,support=480,
        availability=32,marginal_replay=288,threshold_replay=32,cutpoints=128,D1_replay=16),sizes
    errors=verify(out)
    for name,tab in out.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","region3_code","region1_code"}
        tab.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows=sizes,complete_conditions=complete,
        PR258_SHA256=PREV_SHA,PR258_replay_errors=errors,aggregate_only=True,not_exact_continuous_matching=True,
        no_causal_inference=True,represented_min_records=20,represented_min_observers=10),indent=2,allow_nan=False)+"\n")
    jtnm.finish(OUT)
    d=out["transport"]
    print(d[(d.endpoint=="chroma:high")&(d.functional=="full")&(d.floor=="represented")&
        (d.comparison=="introduced_vs_native")&(d.resolution=="quintile")&
        (d.representation=="original5")].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
