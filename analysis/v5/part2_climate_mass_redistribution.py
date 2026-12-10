"""R4: phenotype composition in common and excess observed climate mass.
Inverse of C, using the identical A support, kernels and depth draws.
All exported rows are region/replicate aggregates, not private observations.
"""
import hashlib
import json
import sys
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_unconditioned_niche_phenotype as U
from analysis.v5 import part2_common_phenotype_niche as C
from analysis.v5.part2_phenotype_conditioned_climate import Lattice

S,R,F,A,N,T=U.S,U.R,U.F,U.A,U.N,U.T
KEY=U.KEY
DOMAINS=("annual3","flowering3")
MODES=("record","observer","depth16")
TRAITS=S.TRAITS
ENDS=tuple(f"{k}_{t}" for k in ("mean","variance","low","high") for t in TRAITS)+("trace",)
OUT=A.ROOT/"part2_climate_mass_redistribution"
A_ARCH=A.ROOT/"private/part2_A_16363638749.zip"
R_ARCH=A.ROOT/"private/part2_R4_16377071557.zip"
A_SHA="ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f"
R_SHA="02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2"
TOL=1e-8
VAR=np.array([3,4,5,12])
LINEAR=np.array([0,1,2,6,7,8,9,10,11])
COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}

def check(b,msg):
    if not bool(b): raise ValueError(msg)

def archive(path,sha):
    check(hashlib.sha256(path.read_bytes()).hexdigest()==sha,"archive SHA mismatch")
    z=zipfile.ZipFile(path)
    check(z.testzip() is None,"archive CRC failure")
    return z

def common_membership(a,b):
    ix=C.slices(a,b)
    ra=np.zeros(a.shape);rb=np.zeros(b.shape)
    alpha=0.;err=0.;disjoint=0.
    if ix is not None:
        p,q=a.p[ix[0]],b.p[ix[1]]
        m=np.minimum(p,q);alpha=float(m.sum())
        ra[ix[0]]=np.divide(m,p,out=np.zeros_like(m),where=p>0)
        rb[ix[1]]=np.divide(m,q,out=np.zeros_like(m),where=q>0)
        err=float(max(np.abs(ra[ix[0]]*p-m).sum(),np.abs(rb[ix[1]]*q-m).sum()))
        disjoint=float(np.minimum(p*(1-ra[ix[0]]),q*(1-rb[ix[1]])).sum())
    check(-TOL<=alpha<=1+TOL and err<TOL and disjoint<TOL,"climate marginal partition")
    u=C.adjoint(a,ra);v=C.adjoint(b,rb)
    np.testing.assert_allclose([a.w@u,b.w@v],alpha,atol=TOL,rtol=0)
    return float(np.clip(alpha,0,1)),u,v,err,disjoint

def stats(y,w,cut):
    mu=w@y;v=w@((y-mu)**2)
    return np.r_[mu,v,w@(y<cut[0]),w@(y>cut[1]),v.sum()]

def arm(y,w,u,cut,alpha):
    a=w*u;b=w*(1-u)
    ma,mb=float(a.sum()),float(b.sum())
    np.testing.assert_allclose([ma,mb],[alpha,1-alpha],atol=TOL,rtol=0)
    f=stats(y,w,cut)
    # Internal conditional moments are only needed for positive mass; exported
    # normalized values are suppressed at negligible mass, not selected by outcome.
    c=stats(y,a/ma,cut) if ma>0 else np.zeros(13)
    x=stats(y,b/mb,cut) if mb>0 else np.zeros(13)
    cross=ma*mb*(c[:3]-x[:3])**2
    between=np.zeros(13);between[3:6]=cross;between[12]=cross.sum()
    ac=ma*c;bx=mb*x
    err=float(np.max(np.abs(f-ac-bx-between)))
    check(err<TOL,"trait mixture moment identity")
    # Linear quantities still have their exact contributions at negligible mass.
    return dict(full=f,shared=c if ma>TOL else np.full(13,np.nan),
        excess=x if mb>TOL else np.full(13,np.nan),shared_mass=ma,excess_mass=mb,
        shared_contribution=ac,excess_contribution=bx,between_contribution=between,
        error=err)

def conditional_ess(w,u,uid):
    v=w*u
    return C.ess(v,uid) if v.sum()>TOL else (np.nan,np.nan)

def partition_trait(L,u,alpha):
    c=L.smooth(u);x=L.p-c
    check(x.min()>=-TOL,"negative phenotype excess cell")
    err=float(np.abs(L.p-c-x).sum())
    check(err<TOL,"phenotype mixture")
    x=np.maximum(x,0.)
    np.testing.assert_allclose([c.sum(),x.sum()],[alpha,1-alpha],atol=TOL,rtol=0)
    return c,x

def joint_tv(a,b,u,v,alpha):
    pc,px=partition_trait(a,u,alpha);qc,qx=partition_trait(b,v,alpha)
    full=1-C.overlap(a,b,a.p,b.p)
    # The equal component masses make these unnormalized TV distances.
    sc=max(0.,alpha-C.overlap(a,b,pc,qc))
    sx=max(0.,1-alpha-C.overlap(a,b,px,qx))
    gap=sc+sx-full
    check(gap>=-TOL,"trait TV triangle identity")
    return dict(trait_TV=full,shared_trait_TV=sc/alpha if alpha>TOL else np.nan,
        excess_trait_TV=sx/(1-alpha) if 1-alpha>TOL else np.nan,
        shared_trait_TV_mass=sc,excess_trait_TV_mass=sx,triangle_gap=gap)

def group_support(meta,n,i,draws):
    ok=min(len(n["ix"]),len(i["ix"]))>=20 and min(len(n["users"]),len(i["users"]))>=10
    split=ok and min(len(v) for g in (n,i) for v in g["uf"])>=U.HALF
    return dict(**meta,reference_records=len(n["ix"]),target_records=len(i["ix"]),
        reference_observers=len(n["users"]),target_observers=len(i["users"]),
        shared_observers=len(np.intersect1d(n["users"],i["users"])),
        reference_half0=len(n["uf"][0]),reference_half1=len(n["uf"][1]),
        target_half0=len(i["uf"][0]),target_half1=len(i["uf"][1]),
        eligible=ok,split_eligible=split,depth16_eligible=draws is not None,
        status="descriptive" if ok else "insufficient_records_or_observers")

def fit_pair(meta,spaces,n,i,mode,rep,cut,out,cache=None):
    a=C.reference_lattices(spaces,n,mode,cache)
    b=C.reference_lattices(spaces,i,mode)
    wa,wb=a["trait3"].w,b["trait3"].w
    ya,yb=spaces["trait3"][n["ix"]],spaces["trait3"][i["ix"]]
    for domain in DOMAINS:
        alpha,u,v,e1,e2=common_membership(a[domain],b[domain])
        ra,rb=arm(ya,wa,u,cut,alpha),arm(yb,wb,v,cut,alpha)
        ess={}
        for label,w,p,g in (("reference",wa,u,n),("target",wb,v,i)):
            for component,q in (("shared",p),("excess",1-p)):
                nr,no=conditional_ess(w,q,g["uid"])
                ess[label+"_"+component+"_record_ESS"]=nr
                ess[label+"_"+component+"_observer_ESS"]=no
        low=any(not np.isfinite(x) or x<8 for x in ess.values())
        key=dict(**meta,weight=mode if rep==-1 else "depth16",replicate=rep,domain=domain)
        tv=joint_tv(a["trait3"],b["trait3"],u,v,alpha)
        out["geometry_draws"].append(dict(**key,alpha=alpha,excess_mass=1-alpha,
            common_environment_L1_error=e1,excess_environment_overlap=e2,
            max_moment_error=max(ra["error"],rb["error"]),low_ESS=low,**ess,**tv))
        for j,endpoint in enumerate(ENDS):
            d=rb["full"][j]-ra["full"][j]
            c=rb["shared"][j]-ra["shared"][j]
            x=rb["excess"][j]-ra["excess"][j]
            sc=rb["shared_contribution"][j]-ra["shared_contribution"][j]
            sx=rb["excess_contribution"][j]-ra["excess_contribution"][j]
            bn=rb["between_contribution"][j]-ra["between_contribution"][j]
            check(abs(d-sc-sx-bn)<TOL,"signed difference identity")
            out["effect_draws"].append(dict(**key,endpoint=endpoint,alpha=alpha,
                reference_full=ra["full"][j],target_full=rb["full"][j],
                reference_shared=ra["shared"][j],target_shared=rb["shared"][j],
                reference_excess=ra["excess"][j],target_excess=rb["excess"][j],
                delta_full=d,delta_shared=c,delta_excess=x,localization=x-c,
                reference_excess_minus_shared=ra["excess"][j]-ra["shared"][j],
                target_excess_minus_shared=rb["excess"][j]-rb["shared"][j],
                shared_contribution=sc,excess_contribution=sx,between_contribution=bn,
                low_ESS=low))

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

def consolidate(d,keys):
    # Explicit np.mean: any missing draw yields a missing consolidated estimate.
    nums=[k for k in d.select_dtypes(include=np.number).columns if k!="replicate"]
    out=[]
    check(not d.duplicated(keys+["replicate"]).any(),"duplicate draw key")
    for key,g in d.groupby(keys,sort=True,dropna=False):
        check(len(g)==(U.REPS if g.weight.iloc[0]=="depth16" else 1),"incomplete replicate group")
        row=dict(zip(keys,key),draws=len(g),low_ESS=bool(g.low_ESS.any()))
        for k in nums:row[k]=float(np.mean(g[k].to_numpy(float)))
        if "localization" in nums:
            v=g.localization.to_numpy(float)
            row["localization_draw_min"]=float(np.min(v))
            row["localization_draw_max"]=float(np.max(v))
        out.append(row)
    return pd.DataFrame(out)

def summarize(e):
    fields=["alpha","delta_full","delta_shared","delta_excess","localization",
        "reference_excess_minus_shared","target_excess_minus_shared","shared_contribution",
        "excess_contribution","between_contribution"]
    rows=[]
    for k,g in e.groupby(["species","comparison","scale","weight","domain","endpoint"],sort=True):
        row=dict(zip(["species","comparison","scale","weight","domain","endpoint"],k),groups=len(g),
            finite_localization=int(g.localization.notna().sum()),low_ESS_groups=int(g.low_ESS.sum()))
        for c in fields:
            row["mean_"+c]=float(g[c].mean()) if g[c].notna().all() else np.nan
        good=g.localization.notna()
        row["localization_negative"]=int((g.localization<0).sum())
        row["localization_positive"]=int((g.localization>0).sum())
        # This is a disclosed descriptive sensitivity, not a primary support gate.
        z=g[good&~g.low_ESS]
        row["ESS8_groups"]=len(z)
        row["ESS8_mean_localization"]=float(z.localization.mean()) if len(z) else np.nan
        rows.append(row)
    s=pd.DataFrame(rows)
    cols=["species","weight","domain","endpoint"]
    n=s[(s.scale=="TDWG3")&(s.comparison=="native_leave_region_out")]
    i=s[(s.scale=="TDWG3")&(s.comparison=="introduced_vs_native")]
    z=i.merge(n,on=cols,suffixes=("_introduced","_native"),validate="one_to_one")
    for c in fields:z["native_calibrated_"+c]=z["mean_"+c+"_introduced"]-z["mean_"+c+"_native"]
    return s,z

def self_test():
    y=np.array([[0.,1.,2.],[2.,3.,4.],[4.,5.,6.]])
    w=np.array([.2,.3,.5]);u=np.array([1.,.5,0.]);cut=np.quantile(y,[.2,.8],axis=0)
    z=arm(y,w,u,cut,.35)
    np.testing.assert_allclose(z["full"],z["shared_contribution"]+z["excess_contribution"]+z["between_contribution"],atol=1e-12)
    L=Lattice(y,w);M=Lattice(y+np.array([2.,0.,0.]),w)
    alpha,u,v,e1,e2=common_membership(L,M)
    check(0<alpha<1 and max(e1,e2)<TOL,"synthetic split")
    j=joint_tv(L,M,u,v,alpha)
    check(j["triangle_gap"]>=-TOL,"synthetic triangle")
    alpha,u,v,e1,e2=common_membership(L,L)
    np.testing.assert_allclose([alpha,*u,*v],1.,atol=TOL)
    z=arm(y,w,np.ones(len(y)),cut,1.)
    check(np.isnan(z["excess"]).all() and np.allclose(z["excess_contribution"],0),"zero component")
    print("PASS climate common mass, exact trait moments, zero component and TV triangle",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with archive(A_ARCH,A_SHA) as z:
        old=pd.read_csv(z.open("paired_space_contrasts.csv"),dtype={"region":str,"continent":str})
        old_s=pd.read_csv(z.open("support.csv"),dtype={"region":str,"continent":str})
    with archive(R_ARCH,R_SHA) as z:
        old_r=pd.read_csv(z.open("regional.csv"),dtype={"region":str,"continent":str})
    old=old[old.complete_weights==3].copy()
    selected=set(map(tuple,old[KEY].drop_duplicates().to_numpy()))
    check(len(selected)==215 and len(old)==645,"A selected roster size")
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    check(len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all(),"source roster")
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    check(len(ref_ids)==144178,"original reference")
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("support","geometry_draws","effect_draws")};total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si);species(sp,sn,si,x,t,selected,out)
    check(total==161089,"joint cohort")
    support=pd.DataFrame(out["support"])[old_s.columns]
    pd.testing.assert_frame_equal(support.sort_values(KEY).reset_index(drop=True),
        old_s.sort_values(KEY).reset_index(drop=True),check_dtype=False)
    gd=pd.DataFrame(out["geometry_draws"]);ed=pd.DataFrame(out["effect_draws"])
    check(len(gd)==2580 and len(ed)==2580*13,"draw roster")
    k=KEY+["weight","domain"];g=consolidate(gd,k);e=consolidate(ed,k+["endpoint"])
    check(len(g)==1290 and len(e)==1290*13,"consolidated roster")
    q=g.merge(old,on=KEY+["weight"],how="left",validate="many_to_one",indicator=True)
    check(q._merge.eq("both").all(),"A key replay")
    env=np.where(q.domain.eq("annual3"),q.annual3,q.flowering3)
    err_e=float(np.max(np.abs(q.alpha-env)))
    err_t=float(np.max(np.abs(q.trait_TV-(1-q.trait3))))
    check(max(err_e,err_t)<TOL,"A overlap replay")
    r=e[e.scale=="TDWG3"].merge(old_r[KEY+["weight","endpoint","delta"]],
        on=KEY+["weight","endpoint"],how="left",validate="many_to_one",indicator=True)
    check(len(r)==2*7839 and r._merge.eq("both").all(),"R4 key replay")
    err_r=float(np.max(np.abs(r.delta_full-r.delta)))
    check(err_r<TOL,"R4 raw signed contrast replay")
    np.testing.assert_allclose(e.delta_full,e.shared_contribution+e.excess_contribution+e.between_contribution,atol=TOL,rtol=0)
    summ,cal=summarize(e)
    for name,d in (("support",support),("geometry_draws",gd),("effect_draws",ed),
                   ("geometry",g),("effects",e),("summary",summ),("native_calibration",cal)):
        check(not set(d)&{"obs_id","user_id","latitude","longitude","siteid"},"private field")
        d.to_csv(OUT/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE",cohort=total,groups=len(selected),geometry_draws=len(gd),
        effect_draws=len(ed),geometry_rows=len(g),effect_rows=len(e),summary_rows=len(summ),
        native_calibration_rows=len(cal),A_SHA256=A_SHA,R4_SHA256=R_SHA,
        A_environment_replay_max_error=err_e,A_trait_replay_max_error=err_t,R4_signed_replay_max_error=err_r,
        max_moment_error=float(gd.max_moment_error.max()),max_common_environment_error=float(gd.common_environment_L1_error.max()),
        max_excess_environment_overlap=float(gd.excess_environment_overlap.max()),
        min_triangle_gap=float(gd.triangle_gap.min()),aggregate_only=True,
        no_geographic_selection=True,no_pvalues=True,not_causal=True)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(summ[(summ.scale=="all")&(summ.endpoint=="low_chroma")].to_string(index=False),flush=True)
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
