"""Native climate-conditional transport of binary floral marks.
Identical PR241 comparison roster; bounded unrepresented target mass.
No recipient-mark fitting, private exports or new SDM.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_climate_mass_redistribution as P

U,C,Lattice=P.U,P.C,P.Lattice
S,R,F,A,N,T=P.S,P.R,P.F,P.A,P.N,P.T
KEY,DOMAINS,MODES,TRAITS,COUNTS=P.KEY,P.DOMAINS,P.MODES,P.TRAITS,P.COUNTS
TOL=P.TOL
check,archive,group_support=P.check,P.archive,P.group_support
OUT=A.ROOT/"part2_native_conditional_transport"
MASS_ARCH=A.ROOT/"private/part2_mass_16381680855.zip"
MASS_SHA="1781289d828125eaccadc39f1478e2d4ba94c74d3e07e659eb34f855fe3a0681"
ENDPOINTS=tuple(f"{side}_{t}" for side in ("low","high") for t in TRAITS)
FLOORS={"represented":1e-4,"positive":0.}
FUNCTIONALS=("full","shared_mass","excess_mass","covariance")

def bounded(a,h,ok):
    a=np.asarray(a);h=np.asarray(h);ok=np.asarray(ok,bool)
    check(a.shape==h.shape==ok.shape,"bound shape")
    v=float(np.sum(a[ok]*h[ok]))
    x=a[~ok]
    return v+float(np.minimum(x,0.).sum()),v+float(np.maximum(x,0.).sum())

def events(y,cut):
    return np.column_stack((y<cut[0],y>cut[1])).astype(float)

def ref_objects(spaces,n,mode,cut,cache=None):
    key=("transport",mode)
    if cache is not None and key in cache:return cache[key]
    z={}
    ev=events(spaces["trait3"][n["ix"]],cut)
    for domain in DOMAINS:
        a=Lattice(spaces[domain][n["ix"]],n["weights"][mode])
        h=[]
        for j in range(len(ENDPOINTS)):
            numerator=a.smooth(ev[:,j])
            check(numerator.min()>=-TOL and np.max(numerator-a.p)<TOL,"reference numerator")
            v=np.divide(numerator,a.p,out=np.zeros_like(a.p),where=a.p>0)
            check(v.min()>=-TOL and v.max()<=1+TOL,"reference frequency")
            h.append(np.clip(v,0.,1.))
        z[domain]=(a,h)
    if cache is not None:cache[key]=z
    return z

def fit_pair(meta,spaces,n,i,mode,rep,cut,out,cache=None):
    ref=ref_objects(spaces,n,mode,cut,cache)
    en=events(spaces["trait3"][n["ix"]],cut)
    ei=events(spaces["trait3"][i["ix"]],cut)
    for domain in DOMAINS:
        a,hn=ref[domain];b=Lattice(spaces[domain][i["ix"]],i["weights"][mode])
        ix=C.slices(a,b)
        p=np.zeros(b.shape)
        if ix is not None:p[ix[1]]=a.p[ix[0]]
        q=b.p;m=np.minimum(p,q);x=q-m
        alpha=float(m.sum())
        check(-TOL<=alpha<=1+TOL and x.min()>=-TOL,"mass partition")
        check(abs(q.sum()-1)<TOL and abs(x.sum()-(1-alpha))<TOL,"target mass identity")
        # Coefficients for the same unknown conditional mark on each cell.
        coefs={"full":q,"shared_mass":m,"excess_mass":x,"covariance":alpha*x-(1-alpha)*m}
        key=dict(**meta,weight=mode if rep==-1 else "depth16",replicate=rep,domain=domain)
        r_freq=a.w@en;t_freq=b.w@ei
        for j,endpoint in enumerate(ENDPOINTS):
            h=np.zeros(b.shape)
            if ix is not None:h[ix[1]]=hn[j][ix[0]]
            num=b.smooth(ei[:,j])
            check(num.min()>=-TOL and np.max(num-q)<TOL,"target numerator")
            actual=np.clip(np.divide(num,q,out=np.zeros_like(q),where=q>0),0.,1.)
            act={k:float(np.sum(v*actual)) for k,v in coefs.items()}
            # Exact reference common mass, independent of target phenotype.
            ref_shared=float(np.sum(m*h))
            check(abs(act["full"]-t_freq[j])<TOL,"target full replay")
            check(abs(act["full"]-act["shared_mass"]-act["excess_mass"])<TOL,"frequency mixture")
            check(abs(act["covariance"]-(alpha*act["full"]-act["shared_mass"]))<TOL,"target covariance identity")
            for name,floor in FLOORS.items():
                ok=(p>0)&(p>=floor*a.p.max())
                covered={k:float(v[ok].sum()) for k,v in coefs.items() if k!="covariance"}
                for k,v in coefs.items():
                    lo,hi=bounded(v,h,ok)
                    check(lo<=hi+TOL,"transport bounds reversed")
                    if name=="positive" and k=="shared_mass":
                        check(max(abs(lo-ref_shared),abs(hi-ref_shared))<TOL,"shared reference identity")
                    out["draws"].append(dict(**key,endpoint=endpoint,floor=name,functional=k,
                        alpha=alpha,reference_full=float(r_freq[j]),reference_shared_mass=ref_shared,
                        target_full=act["full"],target_shared_mass=act["shared_mass"],
                        target_excess_mass=act["excess_mass"],actual=act[k],
                        supported_full_mass=covered["full"],supported_shared_mass=covered["shared_mass"],
                        supported_excess_mass=covered["excess_mass"],predicted_lower=lo,predicted_upper=hi,
                        residual_lower=act[k]-hi,residual_upper=act[k]-lo,width=hi-lo))
def compare(meta,n,i,spaces,user,fold,cut,selected,out,cache=None):
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=U.HALF
    draws=U.depth_draws(meta["species"],meta,n,i) if split else None
    out["support"].append(group_support(meta,n,i,draws))
    if tuple(meta[k] for k in KEY) not in selected:return
    check(draws is not None and len(draws)==U.REPS,"selected A depth roster failed")
    for mode in U.MODES:fit_pair(meta,spaces,n,i,mode,-1,cut,out,cache)
    for j,(a,b) in enumerate(draws):
        fit_pair(meta,spaces,U.group(a,user,fold),U.group(b,user,fold),"record",j,cut,out)

def species(sp,sn,si,x,t,selected,out):
    n,m=len(sn),len(si)
    check((n,m)==COUNTS[sp] and TRAITS==("chroma","angle","outline"),"species/trait source contract")
    frame=pd.concat([sn,si],ignore_index=True)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0)
    a,b,expl=U.pca3(x,t)
    exp,_=S.B.exposure(frame);check(np.isfinite(exp).all(),"monthly source incomplete")
    s,u=F.zscale(exp[:n],exp[n:])
    spaces=dict(annual3=np.vstack((a,b)),flowering3=np.vstack((s,u)),trait3=np.vstack((y,z)))
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    native=np.arange(n);intro=np.arange(n,n+m)
    ng=U.group(native,user,fold);cache={}
    for scale,region,continent,mask in S.groups(si):
        meta=dict(species=sp,comparison="introduced_vs_native",scale=scale,region=region,continent=continent)
        compare(meta,ng,U.group(intro[mask],user,fold),spaces,user,fold,cut,selected,out,cache)
    del cache
    for scale,region,continent,mask in S.groups(sn):
        if scale!="TDWG3":continue
        meta=dict(species=sp,comparison="native_leave_region_out",scale=scale,region=region,continent=continent)
        compare(meta,U.group(native[~mask],user,fold),U.group(native[mask],user,fold),spaces,user,fold,cut,selected,out)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,U.group(native[fold[:n]==0],user,fold),U.group(native[fold[:n]==1],user,fold),spaces,user,fold,cut,selected,out)
    print(sp,"climate mass redistribution complete",flush=True)


def consolidate(d):
    keys=KEY+["weight","domain","endpoint","floor","functional"]
    nums=[c for c in d.select_dtypes(include=np.number) if c!="replicate"]
    check(not d.duplicated(keys+["replicate"]).any(),"duplicate keys")
    sz=d.groupby(keys,sort=True).size()
    check(np.all(sz.to_numpy()==np.where(sz.index.get_level_values("weight")=="depth16",4,1)),"draw support")
    e=d.groupby(keys,sort=True)[nums].mean().reset_index()
    check(len(e)==215*3*2*6*2*4,"consolidated size")
    return e

def summarize(e):
    keys=["species","comparison","scale","weight","domain","endpoint","floor","functional"]
    cols=["alpha","actual","predicted_lower","predicted_upper","residual_lower","residual_upper","width",
          "supported_full_mass","supported_shared_mass","supported_excess_mass"]
    rows=[]
    for k,g in e.groupby(keys,sort=True):
        row=dict(zip(keys,k),groups=len(g),
            residual_positive=int((g.residual_lower>TOL).sum()),
            residual_negative=int((g.residual_upper<-TOL).sum()),
            residual_contains_zero=int(((g.residual_lower<=TOL)&(g.residual_upper>=-TOL)).sum()))
        row.update({c:float(g[c].mean()) for c in cols})
        rows.append(row)
    s=pd.DataFrame(rows)
    n=s[(s.scale=="TDWG3")&(s.comparison=="native_leave_region_out")]
    i=s[(s.scale=="TDWG3")&(s.comparison=="introduced_vs_native")]
    j=i.merge(n,on=["species","weight","domain","endpoint","floor","functional"],suffixes=("_introduced","_native"),validate="one_to_one")
    j["calibrated_residual_lower"]=j.residual_lower_introduced-j.residual_upper_native
    j["calibrated_residual_upper"]=j.residual_upper_introduced-j.residual_lower_native
    return s,j

def self_test():
    # One unsupported cell with signed coefficient; bounds attained by binary choices.
    a=np.array([.2,-.3,.1]);h=np.array([.5,.7,.2]);ok=np.array([True,False,False])
    lo,hi=bounded(a,h,ok);np.testing.assert_allclose([lo,hi],[-.2,.2],atol=1e-12)
    for v in (0.,1.):
        for w in (0.,1.):
            f=float(a@np.array([.5,v,w]));check(lo-1e-12<=f<=hi+1e-12,"synthetic bound")
    y=np.array([[0.,1.,2.],[2.,3.,4.],[4.,5.,6.]])
    w=np.array([.2,.3,.5]);L=Lattice(y,w);ev=np.array([1.,0.,1.])
    h=np.divide(L.smooth(ev),L.p,out=np.zeros_like(L.p),where=L.p>0)
    np.testing.assert_allclose(bounded(L.p,h,L.p>0),[w@ev,w@ev],atol=TOL)
    # Same conditional relation across distributions gives exactly zero shared difference.
    m=np.minimum(L.p,L.p);alpha=m.sum()
    np.testing.assert_allclose(bounded(m,h,L.p>0),[w@ev,w@ev],atol=TOL)
    np.testing.assert_allclose(bounded(alpha*(L.p-m)-(1-alpha)*m,h,L.p>0),[0.,0.],atol=TOL)
    print("PASS bounded missing mass, signed covariance and identical empirical conditional transport",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with archive(P.A_ARCH,P.A_SHA) as z:
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
        old_s=pd.read_csv(z.open("support.csv"),dtype={"region":str,"continent":str})
    with archive(MASS_ARCH,MASS_SHA) as z:
        prev=pd.read_csv(z.open("effect_draws.csv"),dtype={"region":str,"continent":str})
    old=old[old.complete_weights==3].copy()
    selected=set(map(tuple,old[KEY].drop_duplicates().to_numpy()))
    check(len(selected)==215 and len(old)==645,"A roster")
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
    out={"support":[],"draws":[]};total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si);species(sp,sn,si,x,t,selected,out)
    check(total==161089,"joint cohort")
    support=pd.DataFrame(out["support"])[old_s.columns]
    pd.testing.assert_frame_equal(support.sort_values(KEY).reset_index(drop=True),old_s.sort_values(KEY).reset_index(drop=True),check_dtype=False)
    d=pd.DataFrame(out["draws"])
    check(len(d)==215*6*2*6*2*4,"full draw roster")
    check(np.isfinite(d.select_dtypes(include=np.number)).all().all(),"nonfinite numeric output")
    # Recompute observed mass functionals against the original fixed PR241 draws.
    k=KEY+["weight","replicate","domain","endpoint"]
    t=d[(d.floor=="positive")&(d.functional=="full")]
    check(len(t)==2580*6,"original draw support")
    q=t.merge(prev,on=k,suffixes=("","_old"),how="left",validate="one_to_one",indicator=True)
    check(q._merge.eq("both").all(),"PR241 keys")
    # Reconstruct actual common and excess target contributions even when normalized
    # component values were unavailable. At tiny mass, absolute error is bounded by mass.
    errors={}
    for col in ("alpha","reference_full","target_full"):
        errors[col]=float(np.max(np.abs(q[col]-q[col+"_old"])))
    for arm,col in (("reference","reference_shared_mass"),("target","target_shared_mass"),("target","target_excess_mass")):
        component="excess" if col.endswith("excess_mass") else "shared"
        mass=1-q.alpha_old if component=="excess" else q.alpha_old
        expect=q[arm+"_"+component]*mass
        diff=np.abs(q[col]-expect)
        missing=expect.isna()
        check((mass[missing]<=TOL+1e-12).all(),"unexpected missing normalized PR241 component")
        errors[col]=max(float(diff[~missing].max()),float(np.max(np.abs(q.loc[missing,col]))) if missing.any() else 0.)
    check(max(errors.values())<TOL,"PR241 observed mass replay")
    e=consolidate(d);s,j=summarize(e)
    for name,v in (("support",support),("draws",d),("effects",e),("summary",s),("native_calibration",j)):
        check(not set(v)&{"obs_id","user_id","latitude","longitude","siteid"},"private field")
        v.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source=total,groups=len(selected),draw_rows=len(d),effect_rows=len(e),
        summary_rows=len(s),calibration_rows=len(j),PR241_replay_max_errors=errors,
        A_SHA256=P.A_SHA,PR241_SHA256=MASS_SHA,floors=FLOORS,aggregate_only=True,no_pvalues=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(s[(s.scale=="all")&(s.endpoint=="low_chroma")&(s.functional=="covariance")].to_string(index=False),flush=True)
    print(json.dumps(rec),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
