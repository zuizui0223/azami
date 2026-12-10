"""Fixed original tail categories: direct state-wise conditional climate breadth.
Trait smoothing sensitivity of existing D1/PR250, aggregate output only.
"""
import hashlib
import json
import sys
from itertools import combinations,product
from zipfile import ZipFile
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import jtnm_availability_niche as V
from analysis.v5 import part2_niche_composition_kernel as P

A,C,G,D,S,T,R,F,N,U=V.A,V.C,V.G,V.D,V.S,V.T,V.R,V.F,V.N,V.U
Lattice,bounds=V.Lattice,V.bounds
BASE,SHA,KEY,REPLAY,TOL=V.BASE,V.SHA,V.KEY,V.REPLAY,V.TOL
PR250=A.ROOT/"private/pr250_reference.zip"
PR250_SHA="664f286bacb9539ef5a93a6551b278fb39da1ba2a343f056ddc7ed8cbabeac56"
OUT=A.ROOT/"part2_fixed_phenotype_state_niches"
TRAITS=("chroma","angle","outline")
SUBS=tuple(combinations(range(3),1))+tuple(combinations(range(3),2))+((0,1,2),)
LEVEL=("low","middle","high")

def categories(y,cut):
    return np.where(y<cut[0],0,np.where(y>cut[1],2,1))

def build_arm(L,y,f):
    z=float(np.sum(L.p*f))
    assert z>0
    w=L.w*C.adjoint(L,f)/z
    np.testing.assert_allclose(w.sum(),1.,atol=TOL,rtol=0)
    p=L.p*f/z
    np.testing.assert_allclose(p.sum(),1.,atol=TOL,rtol=0)
    return dict(z=z,w=w,p=p,f=f,ITV=V.trait_trace(y,w))

def ess(v,ids):
    if v.sum()<=TOL:return np.nan,np.nan
    return C.ess(v,ids)

def make_context(arms,labels,k,coords,name):
    t=[np.bincount(l,weights=a["w"],minlength=k) for a,l in zip(arms,labels)]
    for p in t:np.testing.assert_allclose(p.sum(),1.,atol=TOL)
    m=np.minimum(t[0],t[1]);alpha=float(m.sum())
    # Preserve all common mass, including small positive mass. Only full swapped
    # mixtures require adequately positive conditionals for every needed state.
    m=m/alpha if alpha>0 else np.zeros(k)
    return dict(arms=arms,labels=labels,t=t,m=m,alpha=alpha,coords=coords,name=name,
        actual_sum=[np.zeros_like(a["p"]) for a in arms],
        within=np.zeros(2),between=np.zeros(2),dependence=np.zeros(2),
        matched=[None,None],swapped=[np.zeros_like(a["p"]) for a in arms],
        swapped_within=np.zeros(2),joint_TV=0.,heterogeneity=0.,
        breadth_delta=0.,positive_breadth_delta=0.,negative_breadth_delta=0.,
        common_positive=0.,common_negative=0.,common_tiny=0.,
        common_supported=0.,supported_positive=0.,supported_delta=0.,
        state_rows=[])

def prepare(c,Ls):
    t=c["t"]
    c["four_available"]=bool(np.all((t[1]<=0)|(t[0]>TOL)) and np.all((t[0]<=0)|(t[1]>TOL)))
    for j,(a,L,lab) in enumerate(zip(c["arms"],Ls,c["labels"])):
        r=np.divide(c["m"],t[j],out=np.zeros_like(t[j]),where=t[j]>0)
        c["matched"][j]=L.smooth(r[lab])*a["f"]/a["z"]
        np.testing.assert_allclose(c["matched"][j].sum(),float(c["alpha"]>0),atol=TOL)
    c["delta"]=c["matched"][1]-c["matched"][0]

def consume(c,idx,rows,ids):
    kernels=[];breadths=[];means=[];supports=[];state={}
    for j,(a,J,lab,uid) in enumerate(zip(c["arms"],rows,c["labels"],ids)):
        p=c["t"][j][idx];q=J*a["f"]/a["z"]
        np.testing.assert_allclose(q.sum(),p,atol=TOL,rtol=TOL)
        c["actual_sum"][j]+=q
        er,eo=ess(a["w"]*(lab==idx),uid)
        supported=bool(np.isfinite(er) and np.isfinite(eo) and min(er,eo)>=8)
        supports.append(supported)
        if p>0:
            # Actual population moments use every nonzero state; tiny masses are
            # flagged, not silently discarded.
            K=q/p
            np.testing.assert_allclose(K.sum(),1.,atol=TOL,rtol=TOL)
            mu,v=V.moments(K,c["coords"])
            c["within"][j]+=p*v
            c["dependence"][j]+=p*V.tv(K,a["p"])
            if c["four_available"]:
                c["swapped"][j]+=c["t"][1-j][idx]*K
                c["swapped_within"][j]+=c["t"][1-j][idx]*v
        else:
            K=None;v=np.nan;mu=None
        kernels.append(K);breadths.append(v);means.append(mu)
        prefix="reference" if j==0 else "target"
        state.update({prefix+"_mass":float(p),prefix+"_record_ESS":er,prefix+"_observer_ESS":eo,
            prefix+"_climate_breadth":float(v) if p>TOL else np.nan,
            prefix+"_tiny_or_absent":bool(p<=TOL),prefix+"_ESS8":supported})
    m=c["m"][idx]
    state.update(common_weight=float(m),conditional_TV=np.nan,conditional_breadth_delta=np.nan,
                 centroid_shift=np.nan,both_ESS8=bool(all(supports)))
    if m>0:
        k0,k1=kernels;delta=float(breadths[1]-breadths[0]);tv=V.tv(k0,k1)
        c["joint_TV"]+=m*tv
        c["heterogeneity"]+=m*V.tv(k1-k0,c["delta"])
        c["breadth_delta"]+=m*delta
        c["positive_breadth_delta"]+=m*max(0.,delta)
        c["negative_breadth_delta"]+=m*min(0.,delta)
        c["common_positive"]+=m*float(delta>0)
        c["common_negative"]+=m*float(delta<0)
        if min(c["t"][0][idx],c["t"][1][idx])<=TOL:c["common_tiny"]+=m
        if all(supports):
            c["common_supported"]+=m
            c["supported_positive"]+=m*float(delta>0)
            c["supported_delta"]+=m*delta
        if min(c["t"][0][idx],c["t"][1][idx])>TOL:
            state.update(conditional_TV=tv,conditional_breadth_delta=delta,centroid_shift=float(np.linalg.norm(means[1]-means[0])))
    c["state_rows"].append(state)

def finish(c):
    a,b=c["arms"];alpha=c["alpha"]
    error=max(float(np.abs(q-r["p"]).sum()) for q,r in zip(c["actual_sum"],c["arms"]))
    assert error<TOL
    B=[V.moments(q["p"],c["coords"])[1] for q in c["arms"]]
    W=c["within"];between=np.asarray(B)-W
    assert min(between)>=-TOL
    dc=V.tv(a["p"],b["p"])
    match=V.tv(*c["matched"]) if alpha>0 else np.nan
    if alpha>0:
        assert match<=c["joint_TV"]+TOL
        assert dc<=1-alpha+alpha*c["joint_TV"]+TOL
        np.testing.assert_allclose(c["breadth_delta"],c["positive_breadth_delta"]+c["negative_breadth_delta"],atol=TOL)
    r=dict(adjustment=c["name"],trait_common_mass=alpha,trait_TV=1-alpha,climate_TV=dc,
        reference_retained_mass=a["z"],target_retained_mass=b["z"],
        reference_ITV_trace=a["ITV"],target_ITV_trace=b["ITV"],
        reference_climate_breadth=B[0],target_climate_breadth=B[1],
        reference_within_phenotype_breadth=W[0],target_within_phenotype_breadth=W[1],
        reference_between_phenotype_breadth=between[0],target_between_phenotype_breadth=between[1],
        reference_mean_phenotype_niche_TV=c["dependence"][0],target_mean_phenotype_niche_TV=c["dependence"][1],
        matched_climate_TV=match,mean_conditional_climate_TV=c["joint_TV"] if alpha>0 else np.nan,
        mean_signed_shift_heterogeneity_TV=c["heterogeneity"] if alpha>0 else np.nan,
        common_mean_conditional_breadth_delta=c["breadth_delta"] if alpha>0 else np.nan,
        common_positive_breadth_contribution=c["positive_breadth_delta"],
        common_negative_breadth_contribution=c["negative_breadth_delta"],
        common_weight_positive=c["common_positive"],common_weight_negative=c["common_negative"],
        common_tiny_weight=c["common_tiny"],common_ESS8_weight=c["common_supported"],
        common_ESS8_positive_fraction=c["supported_positive"]/c["common_supported"] if c["common_supported"]>0 else np.nan,
        common_ESS8_mean_delta=c["supported_delta"]/c["common_supported"] if c["common_supported"]>0 else np.nan,
        joint_reconstruction_L1_error=error,four_mixture_available=c["four_available"])
    if c["four_available"]:
        # A state absent in BOTH arms has zero mixture weight; do not pass 0/0
        # to the original soft-state weight-ratio diagnostics.
        occupied=(c["t"][0]>0)|(c["t"][1]>0)
        t0,t1=(t[occupied] for t in c["t"])
        r.update(P.decomposition((a["p"],c["swapped"][0],c["swapped"][1],b["p"]),
            (W[0],c["swapped_within"][0],c["swapped_within"][1],W[1]),c["coords"],t0,t1))
    return r

def compute(L0,L1,y0,y1,u0,u1,B0,B1,cut):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    Ls=(L0,L1);ids=(u0,u1)
    lab0,lab1=categories(y0,cut),categories(y1,cut)
    _,_,f0,f1=D.analog(B0,B1)
    arms=[(build_arm(L0,y0,np.ones(L0.shape)),build_arm(L1,y1,np.ones(L1.shape))),
          (build_arm(L0,y0,f0),build_arm(L1,y1,f1))]
    out=[];details=[]
    for sub in SUBS:
        name="+".join(TRAITS[j] for j in sub);k=3**len(sub)
        codes=[np.ravel_multi_index(v[:,list(sub)].T,(3,)*len(sub)) for v in (lab0,lab1)]
        contexts=[make_context(a,codes,k,coords,n) for a,n in zip(arms,("raw","common_availability"))]
        for c in contexts:prepare(c,Ls)
        for idx,state in enumerate(product(range(3),repeat=len(sub))):
            rows=[L.smooth(lab==idx) for L,lab in zip(Ls,codes)]
            for c in contexts:
                consume(c,idx,rows,ids)
                c["state_rows"][-1].update(state=":".join(LEVEL[j] for j in state))
        for c in contexts:
            out.append(dict(subset=name,states=k,**finish(c)))
            details.extend(dict(subset=name,adjustment=c["name"],**r) for r in c["state_rows"])
    return out,details

def self_test():
    V.self_test()
    # Full and absent hard states, exact covariance and state reconstruction.
    rng=np.random.default_rng(187)
    y=rng.normal(size=(300,3));e=rng.normal(size=(300,3));w=np.ones(len(y))/len(y)
    cut=np.quantile(y,[.2,.8],axis=0);L=Lattice(e,w)
    o,s=compute(L,L,y,y,np.arange(len(y)),np.arange(len(y)),L.p,L.p,cut)
    assert len(o)==14 and len(s)==126
    for r in o:
        np.testing.assert_allclose([r["trait_TV"],r["climate_TV"],r["common_mean_conditional_breadth_delta"]],0.,atol=TOL)
    z=np.full_like(y,0.);z[:]=cut.mean(0)
    o,s=compute(L,L,y,z,np.arange(len(y)),np.arange(len(y)),L.p,L.p,cut)
    assert all(not r["four_mixture_available"] for r in o)
    print("PASS fixed hard-state identities, identical and absent-state comparison, original JTNM contracts",flush=True)

def compare(meta,n,i,e,y,user,bn,bi,wn,wi,reference,out,replays,states,cut):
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
            result,details=compute(L0,L1,y[n],y[i],user[n],user[i],B0,B1,cut)
            out.extend(dict(**row,**a) for a in result)
            states.extend(dict(**row,**a) for a in details)
            del L0,L1
        del B0,B1

def species(sp,sn,si,x,t,env,wild,reference,out,replays,states):
    n=len(sn);m=len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    y=np.vstack((a,b));e,env=D.scale_annual(sn,si,env,x,t)
    cut=np.quantile(y[:n],[.2,.8],axis=0)
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,y,user,bn,bi,wn,wi,reference,out,replays,states,cut)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,y,user,bn,bn,wn,wn,reference,out,replays,states,cut)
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
    total=0;out=[];replays=[];states=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays,states)
    assert total==161089

    d=pd.DataFrame(out);q=pd.DataFrame(replays);st=pd.DataFrame(states)
    assert len(d)==224 and len(st)==2016 and len(q)==16
    assert not d.duplicated(KEY+["subset","adjustment"]).any()
    assert not st.duplicated(KEY+["subset","adjustment","state"]).any()
    assert hashlib.sha256(PR250.read_bytes()).hexdigest()==PR250_SHA
    with ZipFile(PR250) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("metrics.csv"),dtype={"region":str,"continent":str})
    old=old[old.bandwidth==.6]
    k=KEY+["adjustment"]
    j=d.merge(old,on=k,how="left",validate="many_to_one",suffixes=("","_old"),indicator=True)
    assert j._merge.eq("both").all()
    cols=("climate_TV","reference_retained_mass","target_retained_mass","reference_ITV_trace",
          "target_ITV_trace","reference_climate_breadth","target_climate_breadth")
    err=max(float(np.max(np.abs(j[c]-j[c+"_old"]))) for c in cols)
    assert err<TOL,"PR250 marginal replay failure"
    for name,v in (("metrics",d),("states",st),("D1_replay",q)):
        assert not set(v)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
        v.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source=total,metric_rows=len(d),state_rows=len(st),D1_replay_rows=len(q),
        max_D1_replay_error=float(q.max_abs_D1_replay_error.max()),PR250_SHA256=PR250_SHA,
        PR250_marginal_replay_error=err,four_mixture_unavailable=int((~d.four_mixture_available).sum()),
        max_joint_reconstruction_error=float(d.joint_reconstruction_L1_error.max()),
        no_trait_smoothing=True,no_pvalues=True,aggregate_only=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print(d[(d.comparison=="introduced_vs_native")&(d.adjustment=="common_availability")&(d.background=="buffer200km")&
        (d.weight=="record")][["species","subset","common_weight_positive","common_mean_conditional_breadth_delta",
        "common_ESS8_weight","four_mixture_available","breadth_composition","breadth_conditional"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
