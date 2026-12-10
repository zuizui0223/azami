"""D1: common environmental availability and shared smoothed phenotype.
Annual climate only. No outcome fitting, geographical SDM, or causal claims.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_common_phenotype_niche as C
from analysis.v5.part2_phenotype_conditioned_climate import Lattice,bounds
U,G,S,T,R,F,A,N=C.U,C.G,C.S,C.T,C.R,C.F,C.A,C.N
OUT=A.ROOT/"part2_availability_standardized_niche"
KEY=U.KEY
FLOOR=1e-4
TOL=1e-8
MIN_BG=200
MIN_ESS=20
MIN_OBS_ESS=10
BACKGROUNDS=("buffer200km","full_WCVP")

def normalize(p):
    s=float(p.sum())
    assert np.isfinite(s) and s>0
    return p/s

def tv(p,q):
    assert p.shape==q.shape
    np.testing.assert_allclose([p.sum(),q.sum()],1.,atol=TOL)
    return float(np.abs(p-q).sum()/2)

def analog(b,c):
    mask=(b>=b.max()*FLOOR)&(c>=c.max()*FLOOR)
    shared=np.minimum(b,c)*mask
    a=np.divide(shared,b,out=np.zeros_like(b),where=b>0)
    d=np.divide(shared,c,out=np.zeros_like(c),where=c>0)
    assert (a>=0).all() and (d>=0).all() and (a<=1).all() and (d<=1).all()
    np.testing.assert_allclose(a*b,shared,atol=TOL)
    np.testing.assert_allclose(d*c,shared,atol=TOL)
    return mask,shared,a,d

def transfer(p,b0,b1,mask):
    ratio=np.divide(b1,b0,out=np.zeros_like(b0),where=mask)
    return normalize(p*ratio)

def effective(w,uid):
    return C.ess(w,uid)

def adequate(e):
    return e[0]>=MIN_ESS-TOL and e[1]>=MIN_OBS_ESS-TOL

def core(e0,e1,y0,y1,uid0,uid1,b0,b1,meta):
    row=dict(**meta,raw_TV=tv(e0.p,e1.p),background_TV=tv(b0,b1),
             status="insufficient_analogue_mass")
    mask,shared,a,b=analog(b0,b1)
    alpha_b=float(shared.sum())
    p0=e0.p*mask;p1=e1.p*mask
    q0=float(p0.sum());q1=float(p1.sum())
    z0=float((a*e0.p).sum());z1=float((b*e1.p).sum())
    row.update(shared_background_mass=alpha_b,analogue_cells=int(mask.sum()),
         reference_analogue_occurrence_mass=q0,target_analogue_occurrence_mass=q1,
         reference_standardization_mass=z0,target_standardization_mass=z1,
         limited_coverage=bool(alpha_b<.10 or min(q0,q1)<.50))
    if min(alpha_b,q0,q1,z0,z1)<=TOL:return row
    row["analogue_raw_TV"]=tv(p0/q0,p1/q1)
    row["native_to_target_availability_TV"]=tv(transfer(e0.p,b0,b1,mask),p1/q1)
    row["target_to_native_availability_TV"]=tv(transfer(e1.p,b1,b0,mask),p0/q0)
    # Joint availability standardization via environmental-kernel adjoint.
    v0=C.adjoint(e0,a);v1=C.adjoint(e1,b)
    np.testing.assert_allclose([e0.w@v0,e1.w@v1],[z0,z1],atol=TOL,rtol=0)
    w0=e0.w*v0/z0;w1=e1.w*v1/z1
    E0=effective(w0,uid0);E1=effective(w1,uid1)
    row.update(reference_background_record_ESS=E0[0],reference_background_observer_ESS=E0[1],
               target_background_record_ESS=E1[0],target_background_observer_ESS=E1[1])
    if not (adequate(E0) and adequate(E1)):
        row["status"]="insufficient_standardized_ESS";return row
    cb0=a*e0.p/z0;cb1=b*e1.p/z1
    o=1-tv(cb0,cb1)
    row["background_standardized_TV"]=1-o
    # Trait marginals after background adjustment, not C's preadjustment marginals.
    L0=Lattice(y0,w0);L1=Lattice(y1,w1)
    row["background_standardized_trait_overlap"]=C.overlap(L0,L1,L0.p,L1.p)
    try:
        alpha,u0,u1,err=C.common(L0,L1)
    except ValueError as e:
        if "no_common_trait_mass" not in str(e):raise
        row["status"]="no_common_adjusted_trait_mass";return row
    row.update(common_adjusted_trait_mass=alpha,matched_trait_marginal_max_error=err)
    np.testing.assert_allclose(alpha,row["background_standardized_trait_overlap"],atol=TOL)
    M0=effective(w0*u0,uid0);M1=effective(w1*u1,uid1)
    row.update(reference_matched_record_ESS=M0[0],reference_matched_observer_ESS=M0[1],
               target_matched_record_ESS=M1[0],target_matched_observer_ESS=M1[1])
    if not (adequate(M0) and adequate(M1)):
        row["status"]="insufficient_matched_ESS";return row
    # Integrate exactly over the joint using both domain-specific multipliers.
    m0=a*e0.smooth(u0);m1=b*e1.smooth(u1)
    r0=a*e0.smooth(1-u0);r1=b*e1.smooth(1-u1)
    np.testing.assert_allclose([m0.sum(),m1.sum(),r0.sum(),r1.sum()],
        [z0*alpha,z1*alpha,z0*(1-alpha),z1*(1-alpha)],atol=TOL,rtol=0)
    err=max(float(np.abs((m0+r0)/z0-cb0).sum()),float(np.abs((m1+r1)/z1-cb1).sum()))
    assert err<TOL
    t0=m0/(z0*alpha);t1=m1/(z1*alpha)
    matched=tv(t0,t1);lo=max(0.,1-o/alpha);hi=min(1.,(1-o+1-alpha)/alpha)
    assert lo-TOL<=matched<=hi+TOL
    # Full geometry is computed only for the final standardized densities.
    geom=U.geometry(C.pack(e0,t0),C.pack(e1,t1))
    np.testing.assert_allclose(geom["TV"],matched,atol=TOL)
    row.update(status="descriptive",background_and_trait_standardized_TV=matched,
        lower_bound=lo,upper_bound=hi,matched_mixture_L1_error=err,
        reference_joint_retained_mass=z0*alpha,target_joint_retained_mass=z1*alpha,
        **{"matched_"+k:v for k,v in geom.items()})
    return row

def subset(f,scale,region,bg=False):
    if scale=="all":return np.ones(len(f),bool)
    if scale=="hemisphere":
        north=f.latitude.to_numpy()>=0
        return north if region=="north" else ~north
    if scale=="TDWG1":
        return f["TDWG_level1" if bg else "tdwg1"].astype(int).astype(str).to_numpy()==region
    if scale=="TDWG3":
        return f["TDWG_code" if bg else "tdwg_level3_code"].astype(str).to_numpy()==region
    raise ValueError(scale)

def buffer(b,wild):
    if len(b)==0 or len(wild)==0:return b.iloc[:0]
    a=G.unit(G.coords(wild));q=G.unit(G.coords(b))
    d,_=cKDTree(a).query(q,k=1)
    return b.iloc[np.flatnonzero(d<=G.chord(200.)+1e-12)]

def scale_annual(sn,si,env,x,t):
    aa=sn[list(A.AXES)].to_numpy(float);mu=aa.mean(0);sd=aa.std(0)
    np.testing.assert_allclose((aa-mu)/sd,x,atol=TOL,rtol=0)
    _,_,V=np.linalg.svd(x,full_matrices=False)
    scale=(x@V[:3].T).std(0);assert (scale>0).all()
    def tr(a):return a@V[:3].T/scale
    p,q,_=U.pca3(x,t)
    np.testing.assert_allclose(tr(x),p,atol=TOL);np.testing.assert_allclose(tr(t),q,atol=TOL)
    z=env.copy()
    z[["pc0","pc1","pc2"]]=tr((z[list(A.AXES)].to_numpy(float)-mu)/sd)
    assert np.isfinite(z[["pc0","pc1","pc2"]]).all().all()
    return np.vstack((p,q)),z

def compare(meta,n,i,e,y,user,bn,bi,wn,wi,out):
    # n/i indices refer only to original joint eligible records.
    for background in BACKGROUNDS:
        nbg=buffer(bn,wn) if background=="buffer200km" else bn
        ibg=buffer(bi,wi) if background=="buffer200km" else bi
        base=dict(**meta,background=background,reference_records=len(n),target_records=len(i),
             reference_observers=len(np.unique(user[n])),target_observers=len(np.unique(user[i])),
             reference_background_points=len(nbg),target_background_points=len(ibg),
             reference_background_area_weight=float(nbg._area_weight.sum()),
             target_background_area_weight=float(ibg._area_weight.sum()))
        for mode in U.MODES:
            row=dict(**base,weight=mode)
            if min(len(n),len(i))<20 or min(base["reference_observers"],base["target_observers"])<10:
                out.append(dict(**row,status="insufficient_observations"));continue
            if min(len(nbg),len(ibg))<MIN_BG:
                out.append(dict(**row,status="insufficient_background_points"));continue
            try:
                x=nbg[["pc0","pc1","pc2"]].to_numpy(float);z=ibg[["pc0","pc1","pc2"]].to_numpy(float)
                extent=bounds(np.vstack((e[n],e[i],x,z)))
                L0=Lattice(e[n],G.weight(user[n],mode),extent)
                L1=Lattice(e[i],G.weight(user[i],mode),extent)
                B0=Lattice(x,nbg._area_weight.to_numpy(float),extent).p
                B1=Lattice(z,ibg._area_weight.to_numpy(float),extent).p
                result=core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
                out.append(result)
                del L0,L1,B0,B1
            except ValueError as exc:
                if "lattice memory gate" not in str(exc):raise
                out.append(dict(**row,status="lattice_memory_gate"))

def species(sp,sn,si,x,t,env,wild,out):
    n=len(sn);m=len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));e,env=scale_annual(sn,si,env,x,t)
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    for scale,region,continent,mask in S.groups(si):
        meta=dict(species=sp,comparison="introduced_vs_native",scale=scale,region=region,continent=continent)
        compare(meta,ni,ii[mask],e,y,user,bn,bi[subset(bi,scale,region,True)],
                wn,wi[subset(wi,scale,region)],out)
    for scale,region,continent,mask in S.groups(sn):
        if scale!="TDWG3":continue
        bm=subset(bn,scale,region,True);wm=subset(wn,scale,region)
        meta=dict(species=sp,comparison="native_leave_region_out",scale=scale,region=region,continent=continent)
        compare(meta,ni[~mask],ni[mask],e,y,user,bn[~bm],bn[bm],wn[~wm],wn[wm],out)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,y,user,bn,bn,wn,wn,out)
    print(sp,"availability standardization complete",flush=True)

def summarize(d):
    keys=KEY+["background","weight"]
    assert not d.duplicated(keys).any()
    ok=d[d.status.eq("descriptive")].copy()
    complete=ok.groupby(KEY).size().rename("supported_specifications").reset_index()
    ok=ok.merge(complete,on=KEY,validate="many_to_one")
    fields=["raw_TV","analogue_raw_TV","background_TV","shared_background_mass",
            "reference_analogue_occurrence_mass","target_analogue_occurrence_mass",
            "background_standardized_TV","common_adjusted_trait_mass",
            "background_and_trait_standardized_TV","lower_bound",
            "native_to_target_availability_TV","target_to_native_availability_TV",
            "reference_joint_retained_mass","target_joint_retained_mass"]
    rows=[]
    for roster,f in (("all_supported",ok),("both_backgrounds_both_weights",ok[ok.supported_specifications==4])):
        for k,g in f.groupby(["species","comparison","scale","background","weight"],sort=True):
            r=dict(zip(["species","comparison","scale","background","weight"],k),roster=roster,groups=len(g),
                limited_coverage_groups=int(g.limited_coverage.sum()))
            for name in fields:
                r["mean_"+name]=float(g[name].mean());r["min_"+name]=float(g[name].min());r["max_"+name]=float(g[name].max())
            rows.append(r)
    return pd.DataFrame(rows)

def self_test():
    # Discrete equal relative response, unequal availability.
    b0=np.array([.7,.2,.1]);b1=np.array([.1,.4,.5]);g=np.array([2.,1.,3.])
    p=normalize(b0*g);q=normalize(b1*g)
    mask,m,a,b=analog(b0,b1)
    np.testing.assert_allclose(normalize(p*a),normalize(q*b),atol=TOL)
    np.testing.assert_allclose(transfer(p,b0,b1,mask),q,atol=TOL)
    # Actual three-dimensional kernel calculation, identical endpoints.
    rng=np.random.default_rng(6);x=rng.normal(size=(60,3));y=rng.normal(size=(60,3))
    w=np.ones(60)/60;L=Lattice(x,w);u=np.arange(60)
    r=core(L,L,y,y,u,u,L.p,L.p,{})
    assert r["status"]=="descriptive"
    assert r["background_and_trait_standardized_TV"]<TOL
    # Explicit two-stage product-kernel identity on a small synthetic joint.
    mask,m,a,b=analog(L.p,L.p)
    aa=a.copy();aa[::2]*=.5
    v=C.adjoint(L,aa)
    TL=Lattice(y,w)
    # Compare the environmental-lattice mask integral for every original record
    # with the adjoint, then recover the trait marginal via exact individual kernels.
    manual=np.zeros(TL.shape)
    for j in range(len(x)):
        k=Lattice(x[j:j+1],np.ones(1),(L.lo,L.hi))
        value=float((k.p*aa).sum())
        np.testing.assert_allclose(value,v[j],atol=TOL)
        s=Lattice(y[j:j+1],np.ones(1),(TL.lo,TL.hi))
        manual+=w[j]*value*s.p
    np.testing.assert_allclose(manual,TL.smooth(v),atol=TOL)
    print("PASS common-background relative-response identity and exact joint marginal standardization",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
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
    out=[];total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,out)
        d=pd.DataFrame(out)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
        d.to_csv(OUT/"comparisons.csv",index=False)
    assert total==161089
    d=pd.DataFrame(out);summary=summarize(d)
    summary.to_csv(OUT/"summary.csv",index=False)
    T.receipt("receipt",dict(status="COMPLETE",cohort=total,comparison_rows=len(d),
        statuses=d.status.value_counts().to_dict(),bandwidth=G.H,feature_quadrature=G.STEP,
        background_floor=FLOOR,backgrounds=BACKGROUNDS,minimum_background_points=MIN_BG,
        minimum_effective_records=MIN_ESS,minimum_effective_observers=MIN_OBS_ESS,
        native_annual_PCA3=True,background_joint_then_trait_standardization=True,
        descriptive_transfer_not_spatial_SDM=True,not_heldout=True,aggregate_only=True,no_pvalues=True))
    print(d[(d.scale=="all")][KEY+["background","weight","status","raw_TV","analogue_raw_TV",
        "shared_background_mass","background_standardized_TV","background_and_trait_standardized_TV",
        "native_to_target_availability_TV"]].to_string(index=False),flush=True)
    print(d.groupby(["species","comparison","scale","background","weight","status"]).size().to_string(),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
