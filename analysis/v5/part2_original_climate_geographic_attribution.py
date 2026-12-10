"""Original climate-variable covariance across phenotype/geography; exact PC projection."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
from itertools import combinations_with_replacement
import numpy as np
import pandas as pd
from analysis.v5 import part2_geographic_conditional_breadth as H
A,C,G,D,S,T,R,F,N,U=H.A,H.C,H.G,H.D,H.S,H.T,H.R,H.F,H.N,H.U
V,Lattice,bounds=H.V,H.Lattice,H.bounds
BASE,SHA,KEY,REPLAY,TOL=H.BASE,H.SHA,H.KEY,H.REPLAY,H.TOL
OUT=A.ROOT/"part2_original_climate_geographic_attribution"
PR253=A.ROOT/"private/pr253_reference.zip"
PR253_SHA="ee63265deb1fde4f6800965f58bc6884eb9d4532de7b1097a197b6ecca567423"
AXES=tuple(A.AXES)
COMP=H.COMP
STATES=H.STATES
ESTIMANDS=("unconditional","common_phenotype","symmetric_within_phenotype")
PCS=("PC1","PC2","PC3")
assert AXES==("chelsa_bio12","chelsa_bio01","chelsa_bio04","chelsa_bio15","chelsa_rsds_mean")

def group_mean(x,w,code,k):
    m=np.bincount(code,weights=w,minlength=k)
    a=np.column_stack([np.bincount(code,weights=w*x[:,j],minlength=k) for j in range(x.shape[1])])
    return m,np.divide(a,m[:,None],out=np.zeros_like(a),where=m[:,None]>0)

def sum_outer(x,w,lab,k):
    p=x.shape[1];r=np.empty((k,p,p))
    for i,j in combinations_with_replacement(range(p),2):
        v=np.bincount(lab,weights=w*x[:,i]*x[:,j],minlength=k)
        r[:,i,j]=v;r[:,j,i]=v
    return r

def cov_partition(x,w,lab,r1,r3,k):
    p,g,parent,n1,n3=H.geocodes(r1,r3)
    m,u=group_mean(x,w,lab,k)
    m3,u3=group_mean(x,w,lab*n3+g,k*n3)
    m1,u1=group_mean(x,w,lab*n1+p,k*n1)
    np.testing.assert_allclose(m3.reshape(k,n3).sum(1),m,atol=TOL)
    np.testing.assert_allclose(m1.reshape(k,n1).sum(1),m,atol=TOL)
    v3=u3[lab*n3+g];v1=u1[lab*n1+p];v0=u[lab]
    cov=np.stack([sum_outer(v,w,lab,k) for v in (x-v3,v3-v1,v1-v0,x-v0)],axis=1)
    np.testing.assert_allclose(cov[:,:3].sum(1),cov[:,3],atol=TOL,rtol=TOL)
    assert np.min(np.linalg.eigvalsh(cov))>=-TOL
    return m,np.divide(cov,m[:,None,None,None],out=np.full_like(cov,np.nan),where=m[:,None,None,None]>0)

def all_cov(x,w,lab,r1,r3):
    m,c=cov_partition(x,w,lab,r1,r3,27)
    n,o=cov_partition(x,w,np.zeros(len(x),int),r1,r3,1)
    np.testing.assert_allclose([n.sum(),m.sum()],[1,1],atol=TOL)
    return np.r_[n,m],np.concatenate((o,c))

def pca(x):
    _,s,v=np.linalg.svd(x,full_matrices=False)
    score=x@v.T
    sd=score.std(0);assert (sd>0).all()
    eigen=sd**2;frac=eigen/eigen.sum();b=v/sd[:,None]
    np.testing.assert_allclose(v@v.T,np.eye(5),atol=TOL)
    np.testing.assert_allclose(s*s/len(x),eigen,atol=TOL,rtol=TOL)
    np.testing.assert_allclose((x@b.T).var(0),np.ones(5),atol=TOL)
    return v,sd,eigen,frac,b

def arm(L,x,e,y,cut,f,coords,uid,r1,r3,b):
    lab=np.ravel_multi_index(H.H.categories(y,cut).T,(3,3,3))
    # The same adjoint mass as PR253, but recorded original X, not latent Z.
    m,a,s=H.record_moments(L,f,coords)
    mass,cov=all_cov(x,m,lab,r1,r3)
    mp,pc=all_cov(e,m,lab,r1,r3)
    np.testing.assert_allclose(mp,mass,atol=TOL)
    direct=np.einsum("ai,scij,bj->scab",b,cov,b)
    np.testing.assert_allclose(direct,pc,atol=TOL,rtol=TOL)
    # Independently replay the previous latent PC1–3 moments and mass.
    ml,v,_=H.split(m,a,s,lab,uid,r1,r3,27)
    mo,vo,_=H.split(m,a,s,np.zeros(len(m),int),uid,r1,r3,1)
    np.testing.assert_allclose(np.r_[mo,ml],mass,atol=TOL)
    latent=np.concatenate((vo,v))[...,:3]
    assert np.isfinite(cov).all() and np.isfinite(latent).all()
    return mass,cov,latent

def emit(meta,ar0,ar1,b,out):
    m0,c0,l0=ar0;m1,c1,l1=ar1
    cm=np.minimum(m0[1:],m1[1:]);alpha=cm.sum();assert alpha>0
    common=cm/alpha;sym=(m0[1:]+m1[1:])/2
    assert (m0[1:]>0).all() and (m1[1:]>0).all()
    units=[("state",state,c0[j],c1[j],l0[j],l1[j],m0[j],m1[j]) for j,state in enumerate(STATES)]
    for label,w in zip(ESTIMANDS,(None,common,sym)):
        if w is None:x,z,u,v=c0[0],c1[0],l0[0],l1[0]
        else:
            x,z=np.einsum("i,ijkl->jkl",w,c0[1:]),np.einsum("i,ijkl->jkl",w,c1[1:])
            u,v=np.einsum("i,ijk->jk",w,l0[1:]),np.einsum("i,ijk->jk",w,l1[1:])
        units.append(("summary",label,x,z,u,v,1.,1.))
    for kind,label,x,z,u,v,mn,mi in units:
        key=dict(**meta,kind=kind,label=label)
        out["masses"].append(dict(**key,reference_mass=float(mn),target_mass=float(mi),trait_common_mass=float(alpha)))
        for k,component in enumerate(COMP):
            a,d=x[k],z[k];k0=dict(**key,component=component)
            for i,j in combinations_with_replacement(range(5),2):
                out["covariance"].append(dict(**k0,variable1=AXES[i],variable2=AXES[j],
                    reference=float(a[i,j]),target=float(d[i,j]),delta=float(d[i,j]-a[i,j])))
            for j,axis in enumerate(PCS):
                beta=b[j]
                diag0=beta**2*np.diag(a);diag1=beta**2*np.diag(d)
                var0=float(beta@a@beta);var1=float(beta@d@beta)
                term0=beta*(a@beta);term1=beta*(d@beta)
                np.testing.assert_allclose([term0.sum(),term1.sum()],[var0,var1],atol=TOL)
                diagdiff=float((diag1-diag0).sum());crossdiff=float(((term1-diag1)-(term0-diag0)).sum())
                np.testing.assert_allclose(diagdiff+crossdiff,var1-var0,atol=TOL)
                out["pc_comparison"].append(dict(**k0,axis=axis,reference_recorded=var0,target_recorded=var1,
                    delta_recorded=var1-var0,reference_latent=float(u[k,j]),target_latent=float(v[k,j]),
                    delta_latent=float(v[k,j]-u[k,j]),delta_recorded_minus_latent=float(var1-var0-v[k,j]+u[k,j]),
                    delta_diagonal=diagdiff,delta_cross_covariance=crossdiff))
                for i,climate in enumerate(AXES):
                    out["pc_attribution"].append(dict(**k0,axis=axis,variable=climate,
                        reference_contribution=float(term0[i]),target_contribution=float(term1[i]),
                        delta_contribution=float(term1[i]-term0[i]),reference_diagonal=float(diag0[i]),target_diagonal=float(diag1[i]),
                        delta_diagonal=float(diag1[i]-diag0[i]),delta_half_cross=float((term1[i]-diag1[i])-(term0[i]-diag0[i]))))

def compute(L0,L1,x0,x1,e0,e1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut,b,meta,out):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    _,_,f0,f1=D.analog(B0,B1)
    for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        a=arm(L0,x0,e0,y0,cut,fs[0],coords,u0,r10,r30,b)
        d=arm(L1,x1,e1,y1,cut,fs[1],coords,u1,r11,r31,b)
        emit(dict(**meta,adjustment=adjustment),a,d,b,out)

def self_test():
    # Exact synthetic geography-only variance, including off-diagonal covariance.
    x=np.column_stack([np.arange(4.)*2,np.arange(4.)*(-4),np.zeros((4,3))])
    w=np.ones(4)/4;lab=np.zeros(4,int);r1=np.array([0,0,1,1]);r3=np.arange(4)
    m,c=cov_partition(x,w,lab,r1,r3,1)
    np.testing.assert_allclose(c[0,:,0,0],[0,1,4,5],atol=TOL)
    np.testing.assert_allclose(c[0,:,0,1],[0,-2,-8,-10],atol=TOL)
    np.testing.assert_allclose(np.einsum("i,cij,j->c",np.array([2.,1.,0,0,0]),c[0],np.array([2.,1.,0,0,0])),0,atol=TOL)
    rng=np.random.default_rng(14);x=rng.normal(size=(729,5));x=(x-x.mean(0))/x.std(0)
    y=np.array(list(np.ndindex(3,3,3))*27,float)+rng.normal(0,.01,(729,3))
    cut=np.array([[.5]*3,[1.5]*3])
    _,_,_,_,b=pca(x);b=b[:3];e=x@b.T
    L=Lattice(e,rng.uniform(.1,2,len(e)));uid=np.arange(len(e));r1=uid%3;r3=uid%12
    out={k:[] for k in ("covariance","pc_comparison","pc_attribution","masses")}
    compute(L,L,x,x,e,e,y,y,uid,uid,r1,r1,r3,r3,L.p,L.p,cut,b,{},out)
    assert len(out["masses"])==62 and len(out["covariance"])==3720 and len(out["pc_comparison"])==744
    for name,column in (("covariance","delta"),("pc_comparison","delta_recorded"),("pc_attribution","delta_contribution")):
        np.testing.assert_allclose(pd.DataFrame(out[name])[column],0,atol=TOL)
    print("PASS exact original covariance, PC projection, signed attribution and identical-arm tests",flush=True)

def compare(meta,n,i,e,x,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3,b):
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
            compute(L0,L1,x[n],x[i],e[n],e[i],y[n],y[i],user[n],user[i],r1[n],r1[i],r3[n],r3[i],B0,B1,cut,b,row,out)
            del L0,L1
        del B0,B1

def species(sp,sn,si,x,t,env,wild,reference,out,replays):
    n,m=len(sn),len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));cut=np.quantile(y[:n],[.2,.8],axis=0)
    e,env=D.scale_annual(sn,si,env,x,t)
    v,sd,eigen,frac,b=pca(x)
    xx=np.vstack((x,t))
    raw=sn[list(AXES)].to_numpy(float);mu=raw.mean(0);scale=raw.std(0)
    np.testing.assert_allclose(xx,(pd.concat((sn,si))[list(AXES)].to_numpy(float)-mu)/scale,atol=TOL,rtol=0)
    np.testing.assert_allclose(xx@b[:3].T,e,atol=TOL,rtol=0)
    for j in range(5):
        for k,name in enumerate(AXES):
            out["loadings"].append(dict(species=sp,axis="PC"+str(j+1),variable=name,native_mean=float(mu[k]),native_sd=float(scale[k]),
                eigenvector=float(v[j,k]),correlation=float(v[j,k]*sd[j]),eigenvalue=float(eigen[j]),variance_fraction=float(frac[j]),
                standardized_score_coefficient=float(b[j,k]),physical_score_coefficient=float(b[j,k]/scale[k])))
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
    compare(meta,ni,ii,e,xx,y,user,bn,bi,wn,wi,reference,out,replays,cut,r1,r3,b[:3])
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,xx,y,user,bn,bn,wn,wn,reference,out,replays,cut,r1,r3,b[:3])
    print(sp,"original climate covariance attribution complete",flush=True)

def verify(out):
    assert hashlib.sha256(PR253.read_bytes()).hexdigest()==PR253_SHA
    with ZipFile(PR253) as z:
        assert z.testzip() is None
        st=pd.read_csv(z.open("states.csv"),dtype={"region":str,"continent":str})
        met=pd.read_csv(z.open("metrics.csv"),dtype={"region":str,"continent":str})
    assert len(st)==3584 and len(met)==384
    key=KEY+["adjustment","kind","label"];p=out["pc_comparison"];m=out["masses"]
    old=[]
    for kind,q,col in (("state",st,"state"),("summary",met,"estimand")):
        q=q[q.axis.isin(PCS)].copy();q["kind"]=kind;q["label"]=q[col]
        for component in COMP:
            z=q[key+["axis","reference_"+component,"target_"+component]].copy()
            z=z.rename(columns={"reference_"+component:"reference_old","target_"+component:"target_old"})
            z["component"]=component;old.append(z)
    old=pd.concat(old,ignore_index=True);pk=key+["component","axis"]
    assert len(old)==len(p)==11904 and not p.duplicated(pk).any()
    j=p.merge(old,on=pk,validate="one_to_one");assert len(j)==len(p)
    err={a+"_latent":float(np.max(abs(j[a+"_latent"]-j[a+"_old"]))) for a in ("reference","target")}
    old=st[st.axis=="trace"].rename(columns={"state":"label"});old["kind"]="state"
    q=m[m.kind=="state"].merge(old[key+["reference_mass","target_mass"]],on=key,suffixes=("","_old"),validate="one_to_one")
    assert len(q)==896
    for a in ("reference","target"):err[a+"_mass"]=float(np.max(abs(q[a+"_mass"]-q[a+"_mass_old"])))
    old=met[met.axis=="trace"].rename(columns={"estimand":"label"});old["kind"]="summary"
    q=m[m.kind=="summary"].merge(old[key+["trait_common_mass"]],on=key,suffixes=("","_old"),validate="one_to_one")
    assert len(q)==96
    err["common_mass"]=float(np.max(abs(q.trait_common_mass-q.trait_common_mass_old)))
    assert max(err.values())<TOL,err
    # Independently sum variable contributions from serialized tabular representation.
    z=out["pc_attribution"].groupby(pk,sort=True).delta_contribution.sum()
    w=p.set_index(pk).delta_recorded.reindex(z.index)
    err["attribution_sum"]=float(np.max(abs(z-w)));assert err["attribution_sum"]<TOL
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
    total=0;out={k:[] for k in ('covariance','pc_comparison','pc_attribution','masses','loadings')};replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays)
    assert total==161089



    out={k:pd.DataFrame(v) for k,v in out.items()}
    out["D1_replay"]=pd.DataFrame(replays)
    expected={"covariance":59520,"pc_comparison":11904,"pc_attribution":59520,"masses":992,"loadings":50,"D1_replay":16}
    assert {k:len(v) for k,v in out.items()}==expected
    errors=verify(out)
    for name,tab in out.items():
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","region3_code","region1_code"}
        assert np.isfinite(tab.select_dtypes(include=np.number)).all().all()
        tab.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows=expected,PR253_SHA256=PR253_SHA,
        PR253_replay_errors=errors,aggregate_only=True,original_climate="recorded standardized five-variable coordinates; PC3 availability-derived masses",
        no_causal_inference=True),indent=2,allow_nan=False)+"\n")
    print(out["loadings"][out["loadings"].axis=="PC2"].to_string(index=False),flush=True)
    p=out["covariance"];print(p[(p.comparison=="introduced_vs_native")&(p.adjustment=="common_availability")&(p.kind=="summary")&(p.label=="common_phenotype")&(p.variable1==p.variable2)&(p.component=="between_TDWG3_within_TDWG1")].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
