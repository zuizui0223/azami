"""Mechanism contrast audit on fixed raw R4 support.
Reuse the archived annual donor rule and three flowering-period normals.
Compare expectations with and without seasonal donor restrictions on the
same retained targets. Observation-process controls are separate. No new
threshold/model search or attribution of residuals to evolutionary selection.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_natural_control_audit as C
from analysis.v5 import seasonal_exposure as WC
E,F,R,D,A,N,P,V=C.E,C.F,C.R,C.D,C.A,C.N,C.P,C.V
OUT=A.ROOT/"part2_redistribution_mechanism_audit"
BASE=A.ROOT/"baseline_natural_control"
SEED=20261209
EXPOSURES=("observation_month_prec","observation_month_srad","previous_month_tmax")
MODELS=("annual_original","annual_dated","annual_and_seasonal")
ENDS=C.ENDPOINTS

def exposure(frame):
    # Exact previously verified WorldClim 2.1, 1970–2000, 10 arcmin.
    # A date/month is a proxy for reproductive exposure, not measured anthesis.
    date=pd.to_datetime(frame.observed_on,format="mixed",errors="coerce",utc=True)
    m=date.dt.month
    good=m.notna().to_numpy()
    out=np.full((len(frame),3),np.nan)
    folder=A.ROOT/"temp";folder.mkdir(parents=True,exist_ok=True)
    if good.any():
        monthly=WC.normals(frame.loc[good],folder)
        ix=np.arange(good.sum());j=m.loc[good].astype(int).to_numpy()-1
        out[good]=np.column_stack((monthly["prec"][ix,j],monthly["srad"][ix,j],monthly["tmax"][ix,(j-1)%12]))
    return out,date

def scale_exposure(a,w):
    ok=np.isfinite(a).all(1)
    if ok.sum()<C.MIN_DONORS:raise ValueError("insufficient complete native exposures")
    q=w[ok];q=q/q.sum()
    mu=q@a[ok];sd=np.sqrt(q@((a[ok]-mu)**2))
    assert np.isfinite(sd).all() and (sd>0).all()
    return mu,sd

def donor_models(src,x,t,y,cut,sa,sb,w):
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
             donor_records=np.zeros(n,int),donor_cells=np.zeros(n,int),donor_ess=np.full(n,np.nan))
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
            put("annual_and_seasonal",jj[grp==h],ii[use],wt[use])
    assert np.all(~models["annual_and_seasonal"]["ok"]|models["annual_dated"]["ok"])
    assert np.all(~models["annual_dated"]["ok"]|models["annual_original"]["ok"])
    for m in models.values():
        if m["ok"].any():
            np.testing.assert_allclose(m["pred"][m["ok"],3:12].reshape(-1,3,3).sum(2),1,atol=1e-10)
    return models

def local_support(f,lab,g,base,eligible):
    pre=D.both_classes(g,lab,base&eligible)
    jj=np.flatnonzero(pre);out=np.zeros(len(f),bool)
    if len(jj):
        _,keep=C.original_local(f.iloc[jj],lab[jj])
        out[jj[keep]]=True
    return D.both_classes(g,lab,out)

def support_row(sp,scope,f,lab,keep,out):
    b=R.block(f);g,_=C.original_local(f,lab)
    n=[int((keep&(lab==k)).sum()) for k in (0,1)]
    nb=len(np.unique(b[keep]));ns=len(np.unique(g[keep]))
    status="estimated" if min(n)>=C.MIN_TARGET and nb>=C.MIN_BLOCKS else "insufficient_support"
    out["coverage"].append(dict(species=sp,scope=scope,analogous=n[0],novel=n[1],blocks=nb,strata=ns,
        observers=int(f.loc[keep,"user_id"].nunique()),status=status))
    return status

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
                for k0 in ("donor_records","donor_cells","donor_ess"):
                    out["donor_profile"].append(dict(species=sp,scope=scope,weight=mode,model=name,
                         climate_class=k,metric=k0,**C.ranges(m[k0][ix],ww)))

def observer_audit(sp,f,lab,g,base,obs,date,out,seed):
    """Use common observers within the original local strata.
    Exact same observer and same calendar month/year is an additional
    stricter control. No fitted observer coefficient or new threshold."""
    user=f.user_id.astype(str).to_numpy()
    ym=date.dt.strftime("%Y-%m").fillna("missing").to_numpy()
    geo=R.unit(f.latitude,f.longitude);blocks=R.block(f)
    for scheme in ("same_observer","same_observer_year_month"):
        groups=np.array([a+"|"+b+("|"+str(c) if scheme.endswith("year_month") else "")
                         for a,b,c in zip(g,user,ym)])
        cand=base.copy()
        if scheme.endswith("year_month"):cand &= ym!="missing"
        keep=D.both_classes(groups,lab,cand)
        final=np.zeros(len(f),bool)
        for s in np.unique(groups[keep]):
            a=np.flatnonzero(keep&(groups==s)&(lab==0))
            b=np.flatnonzero(keep&(groups==s)&(lab==1))
            if len(a) and len(b):
                final[a]=cKDTree(geo[b]).query(geo[a],k=1)[0]<=R.chord(R.LOCAL)+1e-12
                final[b]=cKDTree(geo[a]).query(geo[b],k=1)[0]<=R.chord(R.LOCAL)+1e-12
        final=D.both_classes(groups,lab,final)
        status=support_row(sp,scheme,f,lab,final,out)
        if not final.any():continue
        # Equal subgroups within each original stratum, then equal strata.
        rows=[];bb=[];ns=0
        for s in np.unique(g[final]):
            ix=final&(g==s);v=[]
            for u in np.unique(groups[ix]):
                a=ix&(groups==u)&(lab==0);b=ix&(groups==u)&(lab==1)
                v.append(obs[b].mean(0)-obs[a].mean(0));ns+=1
            rows.append(np.mean(v,axis=0));bb.append(int(blocks[ix][0]))
        v=np.stack(rows)
        for j,e in enumerate(ENDS):
            q=E.estimate(v[:,j],np.array(bb),np.ones(len(bb)),seed)
            if status!="estimated":q.update(lo=np.nan,hi=np.nan)
            out["observer_contrasts"].append(dict(species=sp,scope=scheme,endpoint=e,subgroups=ns,status=status,**q))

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
    models=donor_models(sn,a,b,y,cut,s[:n],s[n:],w)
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
              models,b,s[n:],out,SEED+1000*index)
    observer_audit(sp,si,lab,g,base,obs,dates.iloc[n:].reset_index(drop=True),out,SEED+1000*index)
    print(sp,"mechanism support",[(k,int((v&(lab==0)).sum()),int((v&(lab==1)).sum())) for k,v in final.items()],flush=True)

def replay(out):
    old=pd.read_csv(BASE/"local_contrast.csv")
    old=old[(old.comparison=="actual_introduced")&(old.source=="native_all")&(old.scope=="all")]
    old=old[["species","weight","endpoint","metric","estimate","lo","hi"]]
    new=pd.DataFrame(out["contrasts"])
    new=new[new.scope=="annual_original_support"].copy()
    new["metric"]=new.metric.str.replace("annual_original_","",regex=False)
    old=old[old.metric!="analogous_range_gap"]
    c=new.merge(old,on=["species","weight","endpoint","metric"],suffixes=("_new","_old"),validate="one_to_one")
    assert len(c)==len(old)==len(new)
    for k in ("estimate","lo","hi"):
        np.testing.assert_allclose(c[k+"_new"],c[k+"_old"],atol=1e-10,rtol=1e-10,equal_nan=True)
    print("PASS archived annual contrasts",len(c),flush=True)
    return c

def self_test():
    rng=np.random.default_rng(24)
    n=36
    src=pd.DataFrame(dict(latitude=np.repeat([0.,1.,2.,3.],9),longitude=np.repeat([0.,1.,2.,3.],9),user_id=[str(i) for i in range(n)]))
    x=rng.normal(scale=.01,size=(n,5));t=np.zeros((3,5))
    y=rng.normal(size=(n,3));cut=np.quantile(y,[.2,.8],axis=0)
    sa=np.zeros((n,3));sa[:4]=np.nan
    sb=np.array([[0.,0.,0.],[4.,4.,4.],[np.nan,0.,0.]])
    w=C.cellweights(src);q=donor_models(src,x,t,y,cut,sa,sb,w)
    assert q["annual_original"]["ok"].all()
    assert np.array_equal(q["annual_dated"]["ok"],[True,True,False])
    assert np.array_equal(q["annual_and_seasonal"]["ok"],[True,False,False])
    ix=np.isfinite(sa).all(1);v=(w[ix]/w[ix].sum())@C.profiles(y[ix],cut)
    np.testing.assert_allclose(q["annual_and_seasonal"]["pred"][0],v)
    np.testing.assert_allclose(q["annual_original"]["pred"],np.broadcast_to(w@C.profiles(y,cut),q["annual_original"]["pred"].shape))
    print("PASS nested support, seasonal calipers, exact donor weights and probability conservation",flush=True)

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
    out={k:[] for k in ("coverage","exposure_scales","contrasts","balance","donor_profile","observer_contrasts")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    rr=replay(out);rr.to_csv(OUT/"annual_replay.csv",index=False)
    for name,rows in out.items():
        d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        d.to_csv(OUT/(name+".csv"),index=False)
        if name=="coverage":print(d.to_string(index=False),flush=True)
        if name in ("contrasts","observer_contrasts") and len(d):
            print(d[d.endpoint=="chroma_low"].to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",baseline_run=48284862655,annual_replay=len(rr),
         worldclim="v2.1 1970–2000 10arcmin; existing SHA verified normals",exposures=EXPOSURES,
         donor_rule="annual original caliper and separate seasonal joint caliper, min20 records min3 cells",
         local_rule="same destination within100km, both classes same block, min20 per class 8 blocks",
         comparisons="annual original and dated-only and seasonal joint on identical final support; same observer and observer-year-month direct comparisons",
         uncertainty="conditional target block intervals fixed native donors, not refit",
         known_limits="dates/exposures proxy, no actual flower age, weather, pigment, pollination, genotype, fitness or ancestry",
         no_new_p_values=True,no_causal_claim=True,aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
