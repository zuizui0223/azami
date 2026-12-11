"""JTNM v0.2: availability-referenced conditional phenotype niche structure.
Exact D1 climate lattice, fixed JTNM soft trait states. Aggregate output only.
"""
import sys
import json
import hashlib
from zipfile import ZipFile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part2_availability_standardized_niche as D
from analysis.v5.jtnm_joint_coupling import soft

A,C,G,S,T,R,F,N,U=D.A,D.C,D.G,D.S,D.T,D.R,D.F,D.N,D.U
Lattice,bounds=D.Lattice,D.bounds
OUT=A.ROOT/"jtnm_availability_niche"
BASE=A.ROOT/"private/jtnm_d1_reference.zip"
SHA="babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143"
H=(.6,1.2)
TOL=1e-8
KEY=D.KEY+["background","weight"]
REPLAY=("raw_TV","background_TV","shared_background_mass",
    "reference_analogue_occurrence_mass","target_analogue_occurrence_mass",
    "reference_standardization_mass","target_standardization_mass",
    "background_standardized_TV","common_adjusted_trait_mass",
    "background_and_trait_standardized_TV",
    "reference_joint_retained_mass","target_joint_retained_mass")

def tv(a,b):
    return .5*float(np.abs(a-b).sum())

def moments(p,coords):
    mu=[];v=[]
    for k,x in enumerate(coords):
        other=tuple(i for i in range(p.ndim) if i!=k)
        m=p.sum(axis=other) if other else p
        a=float(m@x)
        mu.append(a);v.append(float(m@((x-a)**2)))
    return np.asarray(mu),sum(v)

def trait_trace(y,w):
    return float(w@np.sum((y-w@y)**2,axis=1))

def profile(L,phi,y,f):
    z=float(np.sum(L.p*f))
    assert z>0
    w=L.w*C.adjoint(L,f)/z
    np.testing.assert_allclose(w.sum(),1.,atol=TOL,rtol=0)
    p=L.p*f/z
    t=w@phi
    assert (t>0).all()
    np.testing.assert_allclose([p.sum(),t.sum()],1.,atol=TOL,rtol=0)
    return dict(p=p,t=t,w=w,z=z,f=f,ITV_trace=trait_trace(y,w))

def context(L0,L1,phi0,phi1,y0,y1,f0,f1,coords,name):
    a=profile(L0,phi0,y0,f0);b=profile(L1,phi1,y1,f1)
    m=np.minimum(a["t"],b["t"]);alpha=float(m.sum());m/=alpha
    am=L0.smooth(phi0@(m/a["t"]))*f0/a["z"]
    bm=L1.smooth(phi1@(m/b["t"]))*f1/b["z"]
    return init_context(a,b,m,alpha,am,bm,coords,name)

def init_context(a,b,m,alpha,am,bm,coords,name):
    np.testing.assert_allclose([am.sum(),bm.sum(),m.sum()],1.,atol=TOL,rtol=0)
    assert 0<alpha<=1+TOL
    c=dict(name=name,arms=(a,b),m=m,alpha=alpha,coords=coords,am=am,bm=bm,delta=bm-am,
        mean_shift=moments(bm,coords)[0]-moments(am,coords)[0],
        climate_TV=tv(a["p"],b["p"]),trait_TV=1-alpha,
        matched_TV=tv(am,bm),conditional_TV=0.,heterogeneity=0.,centroid_heterogeneity2=0.,
        state_sum=[np.zeros_like(a["p"]),np.zeros_like(b["p"])],
        match_sum=[np.zeros_like(am),np.zeros_like(bm)],)
    for arm in (a,b):
        arm["mu"],arm["breadth"]=moments(arm["p"],coords)
        arm.update(within=0.,between=0.,dependence=0.,MI=0.)
    return c

def consume(c,i,j0,j1):
    ks=[];mus=[]
    for k,(a,j) in enumerate(zip(c["arms"],(j0,j1))):
        # j is the raw joint row, not a row normalized within a phenotype.
        z=j*a["f"]/a["z"]
        t=a["t"][i]
        np.testing.assert_allclose(z.sum(),t,atol=TOL*max(t,1e-12),rtol=TOL)
        K=z/t
        np.testing.assert_allclose(K.sum(),1.,atol=TOL,rtol=0)
        c["state_sum"][k]+=z
        c["match_sum"][k]+=c["m"][i]*K
        mu,v=moments(K,c["coords"])
        a["within"]+=t*v
        a["between"]+=t*float(np.sum((mu-a["mu"])**2))
        a["dependence"]+=t*tv(K,a["p"])
        keep=K>0
        assert (a["p"][keep]>0).all()
        a["MI"]+=t*float(np.sum(K[keep]*np.log2(K[keep]/a["p"][keep])))
        ks.append(K);mus.append(mu)
    m=c["m"][i]
    c["conditional_TV"]+=m*tv(ks[0],ks[1])
    c["heterogeneity"]+=m*tv(ks[1]-ks[0],c["delta"])
    c["centroid_heterogeneity2"]+=m*float(np.sum((mus[1]-mus[0]-c["mean_shift"])**2))

def finish(c):
    a,b=c["arms"];alpha=c["alpha"];M=c["conditional_TV"];D0=c["matched_TV"]
    assert D0<=M+TOL and c["climate_TV"]<=1-alpha+alpha*M+TOL
    err=max(float(np.abs(c["state_sum"][0]-a["p"]).sum()),
            float(np.abs(c["state_sum"][1]-b["p"]).sum()),
            float(np.abs(c["match_sum"][0]-c["am"]).sum()),
            float(np.abs(c["match_sum"][1]-c["bm"]).sum()))
    assert err<TOL
    out=dict(adjustment=c["name"],trait_common_mass=alpha,trait_TV=c["trait_TV"],
        climate_TV=c["climate_TV"],matched_climate_TV=D0,mean_conditional_climate_TV=M,
        conditional_shift_lower_bound=max(0.,(c["climate_TV"]-1+alpha)/alpha),
        cancellation_TV=M-D0,mean_signed_shift_heterogeneity_TV=c["heterogeneity"],
        matched_centroid_shift=float(np.linalg.norm(c["mean_shift"])),
        centroid_shift_heterogeneity=float(np.sqrt(c["centroid_heterogeneity2"])),
        joint_marginal_max_L1_error=err)
    for prefix,arm in zip(("reference","target"),(a,b)):
        breadth=arm["breadth"];W=arm["within"];B=arm["between"];dep=arm["dependence"];mi=arm["MI"]
        np.testing.assert_allclose(breadth,W+B,atol=TOL,rtol=TOL)
        assert mi>=-TOL and dep<=np.sqrt(max(mi,0.)*np.log(2)/2)+TOL
        out.update({prefix+"_"+k:v for k,v in dict(
            retained_mass=arm["z"],ITV_trace=arm["ITV_trace"],climate_breadth=breadth,
            within_phenotype_breadth=W,between_phenotype_breadth=B,
            within_phenotype_breadth_fraction=W/breadth if breadth>0 else None,
            between_phenotype_breadth_fraction=B/breadth if breadth>0 else None,
            mean_phenotype_niche_TV=dep,pairwise_niche_TV_lower=dep,
            pairwise_niche_TV_upper=min(1.,2*dep),MI_bits=mi).items()})
    return out

def compute(L0,L1,y0,y1,B0,B1,h):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    p0,p1=soft(y0,h),soft(y1,h)
    mask,shared,f0,f1=D.analog(B0,B1)
    raw=context(L0,L1,p0,p1,y0,y1,np.ones(L0.shape),np.ones(L1.shape),coords,"raw")
    adj=context(L0,L1,p0,p1,y0,y1,f0,f1,coords,"common_availability")
    for i in range(p0.shape[1]):
        j0,j1=L0.smooth(p0[:,i]),L1.smooth(p1[:,i])
        for c in (raw,adj):
            consume(c,i,j0,j1)
    out=[finish(c) for c in (raw,adj)]
    np.testing.assert_allclose(out[0]["climate_TV"],D.tv(L0.p,L1.p),atol=TOL,rtol=0)
    return out

def discrete(j,k,availability=None):
    # Same metric engine, exact finite probability arrays for testing.
    j=np.asarray(j,float);k=np.asarray(k,float)
    f,g=(np.ones(j.shape[1:]),np.ones(k.shape[1:])) if availability is None else availability
    def arm(a,f):
        z=float((a*f).sum());s=a*f/z
        return dict(p=s.sum(0),t=s.reshape(len(a),-1).sum(1),z=z,f=f,ITV_trace=0.)
    a,b=arm(j,f),arm(k,g)
    m=np.minimum(a["t"],b["t"]);alpha=m.sum();m/=alpha
    am=(j*f/a["z"]*(m/a["t"])[:,None]).sum(0)
    bm=(k*g/b["z"]*(m/b["t"])[:,None]).sum(0)
    c=init_context(a,b,m,alpha,am,bm,[np.arange(j.shape[1],dtype=float)],"synthetic")
    for i in range(len(j)):consume(c,i,j[i],k[i])
    return finish(c)

def self_test():
    # Same occupied breadth, very different internal organization.
    shared=np.ones((2,2))/4;split=np.eye(2)/2
    r=discrete(shared,shared);s=discrete(split,split)
    np.testing.assert_allclose([r["reference_mean_phenotype_niche_TV"],r["reference_within_phenotype_breadth_fraction"],s["reference_mean_phenotype_niche_TV"],s["reference_between_phenotype_breadth_fraction"]],[0.,1.,.5,1.],atol=TOL)
    rev=np.fliplr(split);v=discrete(split,rev)
    np.testing.assert_allclose([v["climate_TV"],v["mean_conditional_climate_TV"],v["mean_signed_shift_heterogeneity_TV"]],[0.,1.,1.],atol=TOL)
    j=np.outer([.5,.5],[.8,.2]);k=np.outer([.5,.5],[.2,.8])
    raw=discrete(j,k);adj=discrete(j,k,(np.array([.25,1.]),np.array([1.,.25])))
    np.testing.assert_allclose([raw["climate_TV"],raw["mean_signed_shift_heterogeneity_TV"],adj["climate_TV"],adj["mean_conditional_climate_TV"]],[.6,0.,0.,0.],atol=TOL)
    # Real D1 lattice/multiplier/soft-mark marginal replay.
    rng=np.random.default_rng(41)
    e=rng.normal(size=(160,3));y=rng.normal(size=(160,3))
    w=np.ones(len(y))/len(y);L=Lattice(e,w);o=compute(L,L,y,y,L.p,L.p,.6)
    for a in o:
        np.testing.assert_allclose([a["climate_TV"],a["mean_conditional_climate_TV"],a["mean_signed_shift_heterogeneity_TV"]],0.,atol=TOL)
    print("PASS exact sharing/partition/opposite shifts/availability and D1 lattice joint conservation",flush=True)

def compare(meta,n,i,e,y,user,bn,bi,wn,wi,reference,out,replays):
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        x=nbg[["pc0","pc1","pc2"]].to_numpy(float)
        z=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        extent=bounds(np.vstack((e[n],e[i],x,z)))
        B0=Lattice(x,nbg._area_weight.to_numpy(float),extent).p
        B1=Lattice(z,ibg._area_weight.to_numpy(float),extent).p
        for mode in U.MODES:
            row=dict(**meta,background=bg,weight=mode)
            key=tuple(row[k] for k in KEY)
            old=reference.loc[key]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent)
            L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY)
            assert err<TOL,"D1_REPLAY_MISMATCH"
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            for h in H:
                rows=compute(L0,L1,y[n],y[i],B0,B1,h)
                np.testing.assert_allclose(rows[1]["climate_TV"],r["background_standardized_TV"],atol=TOL,rtol=0)
                out.extend(dict(**row,bandwidth=h,**a) for a in rows)
            del L0,L1
        del B0,B1

def species(sp,sn,si,x,t,env,wild,reference,out,replays):
    n=len(sn);m=len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));e,env=D.scale_annual(sn,si,env,x,t)
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,y,user,bn,bi,wn,wi,reference,out,replays)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,y,user,bn,bn,wn,wn,reference,out,replays)
    print(sp,"availability-referenced conditional niches complete",flush=True)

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
    total=0;out=[];replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays)
    assert total==161089
    d=pd.DataFrame(out);q=pd.DataFrame(replays)
    assert len(d)==64 and len(q)==16 and not d.duplicated(KEY+["bandwidth","adjustment"]).any()
    assert not q.duplicated(KEY).any()
    for v in (d,q):
        assert not set(v)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
        assert np.isfinite(v.select_dtypes(include=np.number)).all().all()
    d.to_csv(OUT/"metrics.csv",index=False);q.to_csv(OUT/"D1_replay.csv",index=False)
    rec=dict(status="COMPLETE",cohort=total,metrics_rows=len(d),replay_rows=len(q),
        max_D1_replay_error=float(q.max_abs_D1_replay_error.max()),
        max_joint_L1_error=float(d.joint_marginal_max_L1_error.max()),
        D1_SHA256=SHA,trait_bandwidths=list(H),climate_bandwidth=G.H,feature_quadrature=G.STEP,
        aggregate_only=True,no_pvalues=True,no_causal_inference=True,whole_range_stage=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    keep=(d.bandwidth==.6)&d.weight.eq("record")&d.background.eq("buffer200km")
    print(d.loc[keep,["species","comparison","adjustment","reference_mean_phenotype_niche_TV",
        "target_mean_phenotype_niche_TV","reference_within_phenotype_breadth_fraction",
        "target_within_phenotype_breadth_fraction","climate_TV","trait_TV",
        "mean_conditional_climate_TV","mean_signed_shift_heterogeneity_TV"]].to_string(index=False),flush=True)
    print(json.dumps(rec),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
