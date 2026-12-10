"""CV contemporary regional source-conditional outer envelope; no ancestry fit."""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from types import SimpleNamespace
from analysis.v5 import part2_source_conditioned_climate as D

Q,P,U,C,Lattice=D.Q,D.P,D.U,D.C,D.Lattice
S,R,F,A,N,T=D.S,D.R,D.F,D.A,D.N,D.T
KEY,DOMAINS,ENDPOINTS,FLOORS,FUN=D.KEY,D.DOMAINS,D.ENDPOINTS,D.FLOORS,D.FUN
check,archive,TOL=D.check,D.archive,D.TOL
SP="Cirsium vulgare"
OUT=A.ROOT/"part2_cv_source_conditional_envelope"
MODES=D.MODES
PANELS=("all_native_pooled","europe_equal_region","temperate_asia_equal_region",
        "arbitrary_regional_outer","positive_mixture_outer","represented_only_outer")

def support_envelope(p,h,floor):
    """p donor x cell, h donor x cell. Fixed empirical densities."""
    peak=p.max(axis=1,keepdims=True)
    pos=p>0
    ok=pos & (p>=floor*peak)
    lo=np.min(np.where(ok,h,1.),axis=0)
    hi=np.max(np.where(ok,h,0.),axis=0)
    anyok=ok.any(0)
    unknown=(pos&~ok).any(0)|~anyok
    return np.where(unknown,0.,lo),np.where(unknown,1.,hi),np.where(anyok,lo,0.),np.where(anyok,hi,1.),~unknown,anyok

def bound(a,lo,hi):
    assert a.shape==lo.shape==hi.shape
    ap=np.maximum(a,0.);an=np.minimum(a,0.)
    return float(np.sum(ap*lo+an*hi)),float(np.sum(ap*hi+an*lo))

def donor_fields(space,events,groups,mode):
    ans={}
    for label,g in groups.items():
        l=Lattice(space[g["ix"]],g["weights"][mode])
        ans[label]=(l,D.h_fields(l,events[g["ix"]]))
    return ans

def envelopes(target,donors,meta):
    """Only allocate target-shaped arrays; stream small source lattices."""
    q,m=target["q"],target["m"]
    b=SimpleNamespace(lo=target["lo"],hi=target["hi"],shape=q.shape)
    alpha=float(m.sum());coefs=D.coefficients(q,m)
    n=len(ENDPOINTS)
    rows=[]
    for name,floor in FLOORS.items():
        lo=np.ones((n,*q.shape));hi=np.zeros_like(lo)
        anyok=np.zeros(q.shape,bool);thin=np.zeros(q.shape,bool);n_ok=np.zeros(q.shape,np.int32)
        for source,hs in donors.values():
            sl=C.slices(source,b)
            if sl is None:continue
            si,ti=sl
            p=source.p[si];pos=p>0;ok=pos&(p>=floor*source.p.max())
            anyok[ti]|=ok;thin[ti]|=pos&~ok;n_ok[ti]+=ok
            for j,h in enumerate(hs):
                s=h[si]
                lo[(j,*ti)]=np.minimum(lo[(j,*ti)],np.where(ok,s,1.))
                hi[(j,*ti)]=np.maximum(hi[(j,*ti)],np.where(ok,s,0.))
        for scenario,support in (("arbitrary_regional_outer",n_ok==len(donors)),("positive_mixture_outer",anyok&~thin),("represented_only_outer",anyok)):
            covered=[float(c[support].sum()) for c in coefs[:3]]
            for j,e in enumerate(ENDPOINTS):
                l=np.where(support,lo[j],0.);h=np.where(support,hi[j],1.)
                check(l.min()>=-TOL and h.max()<=1+TOL and np.all(l<=h+TOL),"outer envelope")
                for k,(f,v) in enumerate(zip(FUN,coefs)):
                    lower,upper=bound(v,l,h)
                    actual=float(target["actual"][j,k])
                    rows.append(dict(**meta,scenario=scenario,endpoint=e,floor=name,functional=f,
                        alpha=alpha,actual=actual,predicted_lower=lower,predicted_upper=upper,
                        residual_lower=actual-upper,residual_upper=actual-lower,width=upper-lower,
                        supported_full_mass=covered[0],supported_shared_mass=covered[1],
                        supported_excess_mass=covered[2],donor_regions=len(donors)))
    return rows

def fixed(target,source,events,meta,label,number):
    h=D.h_fields(source,events);freq=source.w@events
    ans=D.predict_target(target,source,h,freq,meta)
    return [dict(r,scenario=label,donor_regions=number) for r in ans]

def test():
    Q.self_test()
    p=np.array([[.8,.2,0.,.000001,0.],[.1,.9,1e-8,.6,0.]])
    h=np.array([[.1,.9,.7,.2,.6],[.7,.1,.8,.9,.4]])
    l,u,lr,ur,ok,okr=support_envelope(p,h,1e-4)
    assert not ok[2] and not ok[3] and not ok[4] and ok[0] and ok[1]
    assert np.all(l<=lr) and np.all(u>=ur)
    c=np.array([.4,-.25,.1,-.2,.15]);a,b=bound(c,l,u)
    for f in np.linspace(0,1,41):
        for x in (0.,1.):
            for y in (0.,1.):
                hh=h.copy();hh[1,2]=x;hh[0,3]=y
                mass=(1-f)*p[0]+f*p[1]
                z=np.divide((1-f)*p[0]*hh[0]+f*p[1]*hh[1],mass,out=np.full(5,.5),where=mass>0)
                assert np.all(z>=l-1e-12) and np.all(z<=u+1e-12)
                assert a-1e-12<=c@z<=b+1e-12
    # Exercise streaming envelope and compare to explicitly aligned donor arrays.
    x=np.array([[0.,0.,0.],[1.,1.,1.],[2.,2.,2.],[3.,2.,1.]])
    ev=np.tile(np.array([0.,1.,0.,1.])[:,None],(1,6))
    a=Lattice(x[:2],np.ones(2));b=Lattice(x[2:],np.ones(2))
    base=Lattice(x,np.ones(4));obj=D.target_objects(x,np.ones(4),ev,base)
    ds={"a":(a,D.h_fields(a,ev[:2])),"b":(b,D.h_fields(b,ev[2:]))}
    rows=pd.DataFrame(envelopes(obj,ds,{}))
    p=[];h=[]
    for l,hs in ds.values():
        sl=C.slices(l,base);v=np.zeros(base.shape);w=np.zeros(base.shape)
        v[sl[1]]=l.p[sl[0]];w[sl[1]]=hs[0][sl[0]]
        # Use donor's own peak, unchanged by embedding in union.
        p.append(v.ravel());h.append(w.ravel())
    l,u,lr,ur,_,_=support_envelope(np.array(p),np.array(h),FLOORS["represented"])
    want=bound(obj["q"].ravel(),l,u)
    r=rows[(rows.scenario=="positive_mixture_outer")&(rows.floor=="represented")&(rows.functional=="full")&(rows.endpoint==ENDPOINTS[0])].iloc[0]
    np.testing.assert_allclose([r.predicted_lower,r.predicted_upper],want,atol=TOL)
    print("PASS fixed-density arbitrary mixture outer bounds and streaming alignment",flush=True)

def main():
    with archive(P.A_ARCH,P.A_SHA) as z:
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
    with archive(P.R_ARCH,P.R_SHA) as z:
        r4=pd.read_csv(z.open("regional.csv"),dtype={"region":str,"continent":str})
    with archive(D.TRANSPORT_ARCH,D.TRANSPORT_SHA) as z:
        prev=pd.read_csv(z.open("effects.csv"),dtype={"region":str,"continent":str})
    old=old[(old.complete_weights==3)&(old.species==SP)&(old.scale=="TDWG3")]
    selected_n=set(map(tuple,old[old.comparison=="native_leave_region_out"][["region","continent"]].drop_duplicates().to_numpy()))
    selected_i=set(map(tuple,old[old.comparison=="introduced_vs_native"][["region","continent"]].drop_duplicates().to_numpy()))
    check(len(selected_n)==37 and len(selected_i)==74,"fixed regional roster")
    cont=dict(selected_n)
    eu=tuple(sorted(k for k,p in selected_n if p=="1"));asia=tuple(sorted(k for k,p in selected_n if p=="3"))
    check(len(eu)==30 and len(asia)==7,"fixed geographic panel")
    r4=r4[(r4.species==SP)&(r4.scale=="TDWG3")&r4.weight.isin(MODES)]
    r4=r4.set_index(["comparison","region","weight","endpoint"]).target
    check(r4.index.is_unique,"PR234 unique frequencies")
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    check(len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all(),"source roster")
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    check(len(ref_ids)==144178,"reference roster")
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    g=wild[wild.taxon_name==SP]
    env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),SP,land)
    sn,si,lab,x,t=T.cohort(SP,g.sort_values("obs_id",kind="stable"),env,ref_ids)
    n,m=len(sn),len(si)
    check((n,m)==(30560,44077),"exact cohort")
    frame=pd.concat([sn,si],ignore_index=True)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0)
    a,b,_=U.pca3(x,t)
    exp,_=S.B.exposure(frame);check(np.isfinite(exp).all(),"monthly source")
    s,u=F.zscale(exp[:n],exp[n:])
    spaces=dict(annual3=np.vstack((a,b)),flowering3=np.vstack((s,u)))
    ev=Q.events(np.vstack((y,z)),cut)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ng=U.group(np.arange(n),user,fold)
    native=D.get_region_groups(sn,selected_n,0,user,fold)
    intro=D.get_region_groups(si,selected_i,n,user,fold)
    ci=dict(selected_i);rows=[];replay=0.
    for comp,groups in (("native_leave_region_out",native),("introduced_vs_native",intro)):
        for code,g in groups.items():
            for mode in MODES:
                val=g["weights"][mode]@ev[g["ix"]]
                want=np.array([r4.loc[(comp,code,mode,e)] for e in ENDPOINTS])
                replay=max(replay,float(np.max(np.abs(val-want))))
    check(replay<TOL,"PR234 frequency replay")
    for mode in MODES:
        for domain in DOMAINS:
            space=spaces[domain];donors=donor_fields(space,ev,native,mode)
            global_base=Lattice(space[ng["ix"]],ng["weights"][mode])
            # fixed prior fields reused for introduced regions
            priors={}
            for label,codes in (("europe_equal_region",eu),("temperate_asia_equal_region",asia)):
                ix,w=D.source_weights(native,codes,mode);l=Lattice(space[ix],w)
                priors[label]=(l,D.h_fields(l,ev[ix]),l.w@ev[ix],len(codes))
            gh=D.h_fields(global_base,ev[ng["ix"]]);gf=global_base.w@ev[ng["ix"]]
            for comp,groups in (("introduced_vs_native",intro),("native_leave_region_out",native)):
                for code,g in sorted(groups.items()):
                    is_native=comp=="native_leave_region_out"
                    if is_native:
                        # Original reference excludes all observations of the target TDWG3 region.
                        rr=U.group(np.setdiff1d(ng["ix"],g["ix"]),user,fold)
                        base=Lattice(space[rr["ix"]],rr["weights"][mode])
                        h=D.h_fields(base,ev[rr["ix"]]);freq=base.w@ev[rr["ix"]]
                        src={k:v for k,v in donors.items() if k!=code}
                    else:
                        base,h,freq=global_base,gh,gf;src=donors
                    meta=dict(species=SP,comparison=comp,scale="TDWG3",region=code,continent=(cont if is_native else ci)[code],weight=mode,domain=domain)
                    target=D.target_objects(space[g["ix"]],g["weights"][mode],ev[g["ix"]],base)
                    rows.extend(dict(r,scenario="all_native_pooled",donor_regions=len(src)) for r in D.predict_target(target,base,h,freq,meta))
                    for label,codes in (("europe_equal_region",eu),("temperate_asia_equal_region",asia)):
                        if is_native and code in codes:
                            use=tuple(k for k in codes if k!=code)
                            ix,w=D.source_weights(native,use,mode);l=Lattice(space[ix],w);hs=D.h_fields(l,ev[ix]);fr=l.w@ev[ix];count=len(use)
                        else:l,hs,fr,count=priors[label]
                        rows.extend(dict(r,scenario=label,donor_regions=count) for r in D.predict_target(target,l,hs,fr,meta))
                    rows.extend(envelopes(target,src,meta))
                    if is_native:del rr,base,h
                    del target
                print(mode,domain,comp,"complete",flush=True)
            del donors,global_base,priors,gh
    d=pd.DataFrame(rows)
    k=KEY+["weight","domain","endpoint","floor","functional"]
    check(len(d)==111*2*2*6*2*4*6 and not d.duplicated(k+["scenario"]).any(),"output roster")
    # Original pooled reference comparison is exact on both native and introduced arms.
    cols=["alpha","actual","predicted_lower","predicted_upper","residual_lower","residual_upper","width",
          "supported_full_mass","supported_shared_mass","supported_excess_mass"]
    pooled=d[d.scenario=="all_native_pooled"]
    r=pooled.merge(prev[k+cols],on=k,suffixes=("","_old"),how="left",validate="one_to_one",indicator=True)
    check(r._merge.eq("both").all(),"PR243 exact keys")
    errors={c:float(np.max(np.abs(r[c]-r[c+"_old"]))) for c in cols}
    check(max(errors.values())<TOL,"PR243 replay")
    # Every model shares the target partition, including arbitrary mixture envelope.
    for v in ("alpha","actual"):
        check(d.groupby(k)[v].agg(lambda x:x.max()-x.min()).max()<TOL,"fixed partition")
    outer=d[d.scenario=="arbitrary_regional_outer"].set_index(k)
    strict=d[d.scenario=="represented_only_outer"].set_index(k).reindex(outer.index)
    mid=d[d.scenario=="positive_mixture_outer"].set_index(k).reindex(outer.index)
    for wide,narrow in ((outer,mid),(mid,strict)):
        check((wide.predicted_lower<=narrow.predicted_lower+TOL).all() and (wide.predicted_upper>=narrow.predicted_upper-TOL).all(),"nested envelope")
    sk=["scenario","comparison","weight","domain","endpoint","floor","functional"]
    summ=d.groupby(sk,sort=True)[cols].mean().reset_index()
    counts=d.groupby(sk,sort=True).agg(groups=("region","size"),
        negative=("residual_upper",lambda x:int((x<-TOL).sum())),
        positive=("residual_lower",lambda x:int((x>TOL).sum()))).reset_index()
    summ=summ.merge(counts,on=sk,validate="one_to_one")
    j=[c for c in sk if c!="comparison"]
    cal=summ[summ.comparison=="introduced_vs_native"].merge(summ[summ.comparison=="native_leave_region_out"],on=j,suffixes=("_introduced","_native"),validate="one_to_one")
    cal["calibrated_residual_lower"]=cal.residual_lower_introduced-cal.residual_upper_native
    cal["calibrated_residual_upper"]=cal.residual_upper_introduced-cal.residual_lower_native
    OUT.mkdir(parents=True,exist_ok=False)
    # Export only common fields (not optional pooled-reference diagnostics).
    d=d[k+["scenario","donor_regions"]+cols]
    for name,table in (("regional",d),("summary",summ),("native_calibration",cal)):
        check(np.isfinite(table.select_dtypes(include=np.number)).all().all(),"finite results")
        check(not set(table)&{"obs_id","user_id","latitude","longitude"},"private field")
        table.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",species=SP,counts=[n,m],native_regions=37,introduced_regions=74,
        scenarios=PANELS,rows=len(d),summary_rows=len(summ),calibration_rows=len(cal),
        PR234_replay_error=replay,PR243_replay_errors=errors,aggregate_only=True,ancestry_estimated=False,
        outer_envelope="unrestricted mixture: unknown unless all candidate donors represented; positive-denominator relaxation and represented-only separately; not confidence interval")
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(cal[(cal.domain=="flowering3")&(cal.endpoint=="low_chroma")&(cal.floor=="represented")&(cal.functional=="covariance")].to_string(index=False),flush=True)
    print(json.dumps(rec),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:test()
    else:main()
