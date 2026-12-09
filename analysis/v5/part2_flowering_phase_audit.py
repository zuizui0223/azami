"""Relative photo-season timing sensitivity: no global calendar-month matching.
Separate local photo-season position from reproductive-period climate normals.
No phenotype values in phase-reference fitting. Conditional descriptive audit.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from analysis.v5 import part2_redistribution_mechanism_audit as B
C,E,F,R,D,A,N,P,V=B.C,B.E,B.F,B.R,B.D,B.A,B.N,B.P,B.V
OUT=A.ROOT/"part2_flowering_phase_audit"
SEED=B.SEED
EXPOSURES=B.EXPOSURES
ENDS=B.ENDS
MODELS=B.MODELS+("seasonal_phase_known","seasonal_phase_matched")
exposure=B.exposure
scale_exposure=B.scale_exposure
local_support=B.local_support
support_row=B.support_row
replay=B.replay
MIN_USERS=10
MIN_DATES=20
MIN_RESULTANT=.5
PHASE_CALIPER=1. # monthly resolution, circular; not a fitted threshold

def circular_difference(a,b):
    return (np.asarray(a)-np.asarray(b)+6.)%12.-6.

def fractional_month(date):
    # Leap years and unequal month lengths do not change cycle boundaries.
    return ((date.dt.month-1)+(date.dt.day-.5)/date.dt.days_in_month).to_numpy(float)

def strata(f):
    return np.char.add(np.char.add(f.range_state.to_numpy(dtype=str),np.char.add("|",R.region(f).astype(str))),np.char.add("|",R.block(f).astype(str)))

def relative_phase(raw,targets):
    # Reference is all dated orientation-eligible head photographs,
    # independent of whether color/outline measurement succeeded. It is
    # NOT independently measured flowering, anthesis or flower age.
    date=pd.to_datetime(raw.observed_on,format="mixed",errors="coerce",utc=True)
    eligible=raw.orientation_eligible.astype(str).str.lower().isin(("true","1","1.0")).to_numpy()
    ok=eligible&date.notna().to_numpy()&np.isfinite(raw[["latitude","longitude"]].to_numpy(float)).all(1)
    ref=raw.loc[ok]
    m=fractional_month(date.loc[ok]);theta=m*2*np.pi/12
    d=pd.DataFrame(dict(group=strata(ref),user=ref.user_id.astype(str).to_numpy(),
                        co=np.cos(theta),si=np.sin(theta),n=1))
    by=d.groupby(["group","user"],sort=False).agg(co=("co","mean"),si=("si","mean"),n=("n","sum")).reset_index()
    total=by.groupby("group",sort=False).agg(total_co=("co","sum"),total_si=("si","sum"),total_n=("n","sum"),users=("user","size")).reset_index()
    g=strata(targets);u=targets.user_id.astype(str).to_numpy()
    t=pd.DataFrame(dict(group=g,user=u)).merge(total,on="group",how="left",validate="many_to_one",sort=False)
    t=t.merge(by,on=["group","user"],how="left",validate="many_to_one",sort=False)
    assert len(t)==len(targets) and np.array_equal(t.group,g) and np.array_equal(t.user,u)
    # Leave the target observer out of the seasonal reference; one
    # prolific observer cannot define their own reference timing.
    found=t.n.notna().to_numpy()
    n=t.total_n.fillna(0).to_numpy()-t.n.fillna(0).to_numpy()
    users=t.users.fillna(0).to_numpy()-found.astype(int)
    co=t.total_co.fillna(0).to_numpy()-t.co.fillna(0).to_numpy()
    si=t.total_si.fillna(0).to_numpy()-t.si.fillna(0).to_numpy()
    concentration=np.hypot(co,si)/np.maximum(users,1)
    center=(np.arctan2(si,co)%(2*np.pi))*12/(2*np.pi)
    td=pd.to_datetime(targets.observed_on,format="mixed",errors="coerce",utc=True)
    m=fractional_month(td)
    valid=(users>=MIN_USERS)&(n>=MIN_DATES)&(concentration>=MIN_RESULTANT)&np.isfinite(m)
    phase=np.where(valid,circular_difference(m,center),np.nan)
    return phase,dict(users=users,records=n,concentration=concentration,center=np.where(valid,center,np.nan),valid=valid)

def timing_profiles(sp,f,phase,info,date,out):
    # Calendar distribution kept separate from relative timing. Month bins
    # are display summaries only, not categorical response variables.
    month=date.dt.month.to_numpy(float)
    r=f.range_state.astype(str).to_numpy()
    hem=np.where(f.latitude.to_numpy()>=0,"north","south")
    reg=R.region(f)
    groups={"hemisphere":hem,"destination":reg}
    for scope,z in groups.items():
        for rg in np.unique(r):
            for dest in np.unique(z[r==rg]):
                ix=(r==rg)&(z==dest)
                valid=ix&info["valid"]
                out["phase_coverage"].append(dict(species=sp,range=rg,scope=scope,region=dest,
                    records=int(ix.sum()),dated=int((ix&np.isfinite(month)).sum()),phase_known=int(valid.sum()),
                    observers=f.loc[ix,"user_id"].nunique(),
                    median_reference_observers=float(np.median(info["users"][ix])),
                    median_reference_resultant=float(np.median(info["concentration"][ix]))))
                jj=np.flatnonzero(ix&np.isfinite(month))
                if not len(jj):continue
                _,iv,n=np.unique(f.user_id.to_numpy()[jj],return_inverse=True,return_counts=True)
                w=1/n[iv];w=w/w.sum()
                for k in range(1,13):
                    a=month[jj]==k
                    out["timing_profiles"].append(dict(species=sp,range=rg,scope=scope,region=dest,
                        clock="calendar_month",bin=k,records=int(a.sum()),observer_balanced_mass=float(w[a].sum())))
                jj=np.flatnonzero(valid)
                if not len(jj):continue
                _,iv,n=np.unique(f.user_id.to_numpy()[jj],return_inverse=True,return_counts=True)
                w=1/n[iv];w=w/w.sum()
                bins=np.floor(phase[jj]+6.).astype(int)
                for k in range(12):
                    a=bins==k
                    out["timing_profiles"].append(dict(species=sp,range=rg,scope=scope,region=dest,
                         clock="relative_photo_season_month",bin=k-6,records=int(a.sum()),observer_balanced_mass=float(w[a].sum())))

def donor_models(src,x,t,y,cut,sa,sb,w,pa,pb):
    """Use the identical annual caliper and full native cell weighting.
    Extra seasonal filter uses the historical three-axis RMS/max rule
    separately (not eight-axis RMS, which could relax annual support).
    Never use introduced trait values to determine donor membership."""
    n=len(t);p=len(ENDS);cells=C.cellids(src);native_profiles=C.profiles(y,cut)
    known=np.isfinite(sa).all(1);valid_target=np.isfinite(sb).all(1)
    models={}
    for name in MODELS:
        models[name]=dict(ok=np.zeros(n,bool),pred=np.full((n,p),np.nan),
             expected_annual=np.full((n,5),np.nan),expected_seasonal=np.full((n,3),np.nan),
             donor_records=np.zeros(n,int),donor_cells=np.zeros(n,int),donor_ess=np.full(n,np.nan),phase_abs_difference=np.full(n,np.nan))
    def put(name,jj,ix,ww):
        if len(ix)<C.MIN_DONORS or len(np.unique(cells[ix]))<C.MIN_CELLS or not len(jj):return
        q=ww/ww.sum();m=models[name]
        m["ok"][jj]=True;m["pred"][jj]=q@native_profiles[ix]
        m["expected_annual"][jj]=q@x[ix]
        m["donor_records"][jj]=len(ix);m["donor_cells"][jj]=len(np.unique(cells[ix]));m["donor_ess"][jj]=1/(q@q)
        keep=known[ix]
        if keep.any():m["expected_seasonal"][jj]=(q[keep]/q[keep].sum())@sa[ix[keep]]
    _,iv=np.unique(t,axis=0,return_inverse=True);order,by=C.grouped_target_indices(iv)
    for k,_,ix,ww in C.neighbours(x,t,w,cells):
        start,count=by[k];jj=order[start:start+count]
        put("annual_original",jj,ix,ww)
        q=known[ix];ii=ix[q];wt=ww[q]
        if len(ii)<C.MIN_DONORS or len(np.unique(cells[ii]))<C.MIN_CELLS:continue
        jj=jj[valid_target[jj]]
        put("annual_dated",jj,ii,wt)
        # Many photos share the same seasonal climatology. Group exactly,
        # not by phenotype or a new geographic aggregation.
        unique,grp=np.unique(sb[jj],axis=0,return_inverse=True)
        for h,b in enumerate(unique):
            delta=abs(sa[ii]-b)
            use=(np.sqrt(np.mean(delta**2,axis=1))<=A.CALIPER+1e-10)&(delta.max(1)<=A.MAX_AXIS+1e-10)
            tgt=jj[grp==h];di=ii[use];dw=wt[use]
            put("annual_and_seasonal",tgt,di,dw)
            # Both phase models use only known reference phases, so the
            # contrast does not confound phase alignment with missingness.
            q=np.isfinite(pa[di]);di=di[q];dw=dw[q]
            tgt=tgt[np.isfinite(pb[tgt])]
            if len(di)<C.MIN_DONORS or len(np.unique(cells[di]))<C.MIN_CELLS:continue
            put("seasonal_phase_known",tgt,di,dw)
            for j in tgt:
                distance=abs(circular_difference(pa[di],pb[j]))
                models["seasonal_phase_known"]["phase_abs_difference"][j]=(dw/dw.sum())@distance
                eligible=distance<=PHASE_CALIPER+1e-10
                put("seasonal_phase_matched",np.array([j]),di[eligible],dw[eligible])
                if models["seasonal_phase_matched"]["ok"][j]:
                    v=dw[eligible];v=v/v.sum()
                    models["seasonal_phase_matched"]["phase_abs_difference"][j]=v@distance[eligible]
    assert np.all(~models["seasonal_phase_matched"]["ok"]|models["seasonal_phase_known"]["ok"])
    assert np.all(~models["seasonal_phase_known"]["ok"]|models["annual_and_seasonal"]["ok"])
    assert np.all(~models["annual_and_seasonal"]["ok"]|models["annual_dated"]["ok"])
    assert np.all(~models["annual_dated"]["ok"]|models["annual_original"]["ok"])
    for m in models.values():
        if m["ok"].any():
            np.testing.assert_allclose(m["pred"][m["ok"],3:12].reshape(-1,3,3).sum(2),1,atol=1e-10)
    return models

def summarize(sp,scope,f,lab,g,keep,obs,models,x,s,out,seed):
    status=support_row(sp,scope,f,lab,keep,out)
    if min(int((keep&(lab==k)).sum()) for k in (0,1))==0:return
    ss=np.unique(g[keep]);blocks=R.block(f)
    for mode in ("equal_stratum","equal_stratum_observer"):
        w=C.weight_targets(f,lab,g,keep,mode)
        bb=[];values={}
        def add(name,v):values.setdefault(name,[]).append(v)
        for a in ss:
            a0=keep&(g==a)&(lab==0);a1=keep&(g==a)&(lab==1)
            va,vb=w[a0]@obs[a0],w[a1]@obs[a1]
            diff=vb-va
            add("observed_analogous",va);add("observed_novel",vb);add("observed_delta",diff)
            for name,m in models.items():
                assert m["ok"][a0|a1].all()
                ea,eb=w[a0]@m["pred"][a0],w[a1]@m["pred"][a1]
                d=eb-ea
                add(name+"_expected_analogous",ea);add(name+"_expected_novel",eb)
                add(name+"_expected_delta",d);add(name+"_residual_delta",diff-d)
            if "annual_and_seasonal" in models:
                # Exact paired change attributable to conditioning the
                # reference on exposure, not causal mediation or explained %
                aexp=values["annual_dated_expected_delta"][-1]
                sexp=values["annual_and_seasonal_expected_delta"][-1]
                add("seasonal_minus_annual_dated_expectation",sexp-aexp)
            if "seasonal_phase_matched" in models:
                add("phase_minus_known_expectation",values["seasonal_phase_matched_expected_delta"][-1]-values["seasonal_phase_known_expected_delta"][-1])
            bb.append(int(blocks[a0][0]))
        for metric,vs in values.items():
            v=np.stack(vs)
            for j,e in enumerate(ENDS):
                q=E.estimate(v[:,j],np.array(bb),np.ones(len(bb)),seed)
                if status!="estimated":q.update(lo=np.nan,hi=np.nan)
                out["contrasts"].append(dict(species=sp,scope=scope,weight=mode,endpoint=e,
                    metric=metric,status=status,strata=len(ss),**q))
        for k in (0,1):
            ix=keep&(lab==k);ww=w[ix]/w[ix].sum()
            for name,m in models.items():
                for ax,a,b in ((list(A.AXES),x,m["expected_annual"]),(EXPOSURES,s,m["expected_seasonal"])):
                    for j,axis in enumerate(ax):
                        d=a[ix,j]-b[ix,j];ok=np.isfinite(d)
                        if not ok.any():continue
                        q=ww[ok]/ww[ok].sum()
                        out["balance"].append(dict(species=sp,scope=scope,weight=mode,model=name,
                            climate_class=k,axis=axis,known_records=int(ok.sum()),
                            signed_mean=float(q@d[ok]),mean_abs=float(q@abs(d[ok])),max_abs=float(abs(d[ok]).max())))
                for k0 in ("donor_records","donor_cells","donor_ess","phase_abs_difference"):
                    out["donor_profile"].append(dict(species=sp,scope=scope,weight=mode,model=name,
                         climate_class=k,metric=k0,**C.ranges(m[k0][ix],ww)))

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(A.AXES))
    sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    a,b=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0);obs=C.profiles(z,cut);w=C.cellweights(sn)
    g,base=C.original_local(si,lab)
    assert tuple(int((base&(lab==k)).sum()) for k in (0,1))=={"Cirsium arvense":(6689,6547),"Cirsium vulgare":(9705,7184)}[sp]
    # Exact original dates, all eligible records retained before selection.
    frame=pd.concat([sn,si],ignore_index=True);sa,dates=exposure(frame);n=len(sn)
    known=np.isfinite(sa).all(1);mu,sd=scale_exposure(sa[:n],w);s=(sa-mu)/sd
    for k,ax in enumerate(EXPOSURES):
        out["exposure_scales"].append(dict(species=sp,axis=ax,mean=mu[k],sd=sd[k],
             native_complete=int(known[:n].sum()),introduced_complete=int(known[n:].sum())))
    phase,phase_info=relative_phase(f,frame)
    timing_profiles(sp,frame,phase,phase_info,dates,out)
    models=donor_models(sn,a,b,y,cut,s[:n],s[n:],w,phase[:n],phase[n:])
    assert int(((lab==1)&models["annual_original"]["ok"]).sum())=={"Cirsium arvense":2746,"Cirsium vulgare":631}[sp]
    final={}
    for m in MODELS:
        final[m]=local_support(si,lab,g,base,models[m]["ok"])
    expected={"Cirsium arvense":(610,1537),"Cirsium vulgare":(795,278)}
    assert tuple(int((final["annual_original"]&(lab==k)).sum()) for k in (0,1))==expected[sp]
    # Evaluate original annual replay, dated selection, and seasonal common
    # support; each stage reports original annual model on identical targets.
    summarize(sp,"annual_original_support",si,lab,g,final["annual_original"],obs,
              {"annual_original":models["annual_original"]},b,s[n:],out,SEED+1000*index)
    summarize(sp,"annual_dated_support",si,lab,g,final["annual_dated"],obs,
              {k:models[k] for k in MODELS[:2]},b,s[n:],out,SEED+1000*index)
    summarize(sp,"seasonal_common_support",si,lab,g,final["annual_and_seasonal"],obs,
              {k:models[k] for k in MODELS[:3]},b,s[n:],out,SEED+1000*index)
    summarize(sp,"phase_known_support",si,lab,g,final["seasonal_phase_known"],obs,
              {k:models[k] for k in MODELS[:4]},b,s[n:],out,SEED+1000*index)
    summarize(sp,"phase_matched_common_support",si,lab,g,final["seasonal_phase_matched"],obs,
              models,b,s[n:],out,SEED+1000*index)
    print(sp,"mechanism support",[(k,int((v&(lab==0)).sum()),int((v&(lab==1)).sum())) for k,v in final.items()],flush=True)

def self_test():
    B.self_test()
    np.testing.assert_allclose(circular_difference([11.5,.5,6.5],[.5,11.5,6.5]),[-1.,1.,0.])
    # Identical local photo-season distributions six calendar months apart.
    north=pd.DataFrame(dict(range_state="native",latitude=45.,longitude=12.,
        user_id=np.repeat([str(i) for i in range(12)],2),orientation_eligible=True,
        observed_on=np.tile(["2020-06-15","2020-07-15"],12)))
    south=north.copy();south["range_state"]="introduced";south["latitude"]=-40.
    south["observed_on"]=np.tile(["2020-12-15","2021-01-15"],12)
    ref=pd.concat([north,south],ignore_index=True)
    phase,info=relative_phase(ref,ref)
    assert info["valid"].all() and np.all(info["users"]==11)
    np.testing.assert_allclose(phase[:24],phase[24:],atol=.04)
    # Matching season support requires independent donors in three cells.
    rng=np.random.default_rng(4)
    n=36;src=pd.DataFrame(dict(latitude=np.repeat([0.,1.,2.,3.],9),
         longitude=np.repeat([0.,1.,2.,3.],9),user_id=[str(i) for i in range(n)]))
    x=rng.normal(scale=.01,size=(n,5));y=rng.normal(size=(n,3))
    cut=np.quantile(y,[.2,.8],axis=0);a=np.zeros((n,3));t=np.zeros((2,5));b=np.zeros((2,3))
    w=C.cellweights(src);q=donor_models(src,x,t,y,cut,a,b,w,np.zeros(n),np.array([.5,4.]))
    assert q["seasonal_phase_known"]["ok"].all()
    np.testing.assert_array_equal(q["seasonal_phase_matched"]["ok"],[True,False])
    np.testing.assert_allclose(q["seasonal_phase_matched"]["pred"][0],q["seasonal_phase_known"]["pred"][0])
    print("PASS hemisphere circular phase, leave-observer-out and nested phase support",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("coverage","exposure_scales","contrasts","balance","donor_profile","timing_profiles","phase_coverage")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    rr=replay(out);rr.to_csv(OUT/"annual_replay.csv",index=False)
    for name,rows in out.items():
        d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        d.to_csv(OUT/(name+".csv"),index=False)
        if name=="coverage":print(d.to_string(index=False),flush=True)
        if name=="phase_coverage":print(d.to_string(index=False),flush=True)
        if name=="contrasts" and len(d):
            print(d[d.endpoint=="chroma_low"].to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",baseline_run=48284862655,annual_replay=len(rr),
         worldclim="v2.1 1970–2000 10arcmin; existing SHA verified normals",exposures=EXPOSURES,
         donor_rule="annual original caliper and separate seasonal joint caliper, min20 records min3 cells",
         local_rule="same destination within100km, both classes same block, min20 per class 8 blocks",
         comparisons="annual, seasonal and local photo-season phase on identical target support; compare phase-known to phase-matched donors",
         phase_reference="date-only orientation-eligible photos, range/destination/20deg block, equal observer, leave target observer out",
         phase_guard=dict(min_other_observers=MIN_USERS,min_other_records=MIN_DATES,min_resultant=MIN_RESULTANT,caliper_months=PHASE_CALIPER),
         uncertainty="conditional target block intervals fixed native donors, not refit",
         known_limits="dates/exposures proxy, no actual flower age, weather, pigment, pollination, genotype, fitness or ancestry",
         no_new_p_values=True,no_causal_claim=True,aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
