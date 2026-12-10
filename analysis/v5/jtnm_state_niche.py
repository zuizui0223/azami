"""Part II JTNM v0.3: native-tail conditional climate niches, D1 reference.
Aggregate only. No new source permissions, predictor fits or recipient cutpoints.
"""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile
from itertools import product
import numpy as np
import pandas as pd
from analysis.v5 import jtnm_availability_niche as V

A,C,G,S,T,R,F,N,U,D=V.A,V.C,V.G,V.S,V.T,V.R,V.F,V.N,V.U,V.D
Lattice,bounds=V.Lattice,V.bounds
KEY=V.KEY
TOL=V.TOL
OUT=A.ROOT/"jtnm_state_niche"
TRAITS=("chroma","angle","outline")
LABELS=("low","middle","high")
MIN_STATE=20

def states(y,cut):
    return np.where(y<cut[0],0,np.where(y>cut[1],2,1)).astype(int)

def partitions(y0,y1,cut):
    a,b=states(y0,cut),states(y1,cut)
    for i,name in enumerate(TRAITS):
        yield name,a[:,i],b[:,i],list(LABELS)
    weights=np.array([9,3,1])
    yield "joint3",a@weights,b@weights,["|".join(x) for x in product(LABELS,repeat=3)]

def hdr(p):
    x=np.sort(p.ravel())[::-1]
    i=min(int(np.searchsorted(np.cumsum(x),.95)),len(x)-1)
    cut=x[i];assert cut>0
    return p>=cut

def tv(a,b):
    return V.tv(a,b)

def calc_profile(L,ids,k,f,coords):
    z=float((L.p*f).sum());assert z>0
    p=L.p*f/z
    w=L.w*C.adjoint(L,f)/z
    np.testing.assert_allclose([w.sum(),p.sum()],1.,atol=TOL,rtol=0)
    mass=np.bincount(ids,weights=w,minlength=k)
    mu,B=V.moments(p,coords)
    return dict(p=p,w=w,mass=mass,mu=mu,B=B,z=z,f=f,
        W=0.,P=0.,D=0.,Wm=0.,Pm=0.,sum=np.zeros_like(p),summ=np.zeros_like(p))

def assemble(a,b,m,am,bm,coords):
    for r,p in ((a,am),(b,bm)):
        r["pm"]=p;r["mum"],r["Bm"]=V.moments(p,coords)
        np.testing.assert_allclose([p.sum(),r["mass"].sum()],1.,atol=TOL,rtol=0)
    return dict(arms=(a,b),m=m,coords=coords,condTV=0.,heterogeneity=0.,
        species_delta=b["p"]-a["p"],match_delta=bm-am,
        positive_mass=0.,negative_mass=0.,supported_mass=0.,
        supported_union=[np.zeros_like(a["p"]),np.zeros_like(b["p"])],
        delta_B=[],support_states=0,common_states=0)

def consume(c,i,j0,j1,supported,label):
    K=[];B=[];means=[]
    for r,j in zip(c["arms"],(j0,j1)):
        q=j*r["f"]/r["z"]
        p=float(q.sum());t=r["mass"][i]
        np.testing.assert_allclose(p,t,rtol=TOL,atol=1e-12)
        r["sum"]+=q
        if p<=0:
            assert t<=1e-12
            K.append(None);B.append(None);means.append(None)
            continue
        k=q/p
        mu,v=V.moments(k,c["coords"])
        r["W"]+=t*v
        r["P"]+=t*float(np.sum((mu-r["mu"])**2))
        r["D"]+=t*tv(k,r["p"])
        m=c["m"][i]
        r["summ"]+=m*k
        r["Wm"]+=m*v
        r["Pm"]+=m*float(np.sum((mu-r["mum"])**2))
        K.append(k);B.append(v);means.append(mu)
    m=float(c["m"][i])
    both=all(k is not None for k in K)
    if m>0:
        assert both
        c["common_states"]+=1
        d=B[1]-B[0]
        c["condTV"]+=m*tv(K[0],K[1])
        c["heterogeneity"]+=m*tv(K[1]-K[0],c["match_delta"])
        c["positive_mass"]+=m*int(d>0.)
        c["negative_mass"]+=m*int(d<0.)
        c["delta_B"].append(d)
    ok=supported and both
    row=dict(state=label,status="descriptive" if ok else "insufficient_state_support")
    if not ok:return row
    c["supported_mass"]+=m;c["support_states"]+=1
    for r,q,v,mu,prefix,idx in zip(c["arms"],K,B,means,("reference","target"),(0,1)):
        c["supported_union"][idx]+=r["mass"][i]*q
        row.update({prefix+"_state_mass":float(r["mass"][i]),prefix+"_conditional_breadth":v,
            prefix+"_relative_breadth":v/r["B"] if r["B"]>0 else None,
            prefix+"_conditional_to_species_TV":tv(q,r["p"])})
    h0,h1=hdr(K[0]),hdr(K[1])
    row.update(matched_state_mass=m,conditional_climate_TV=tv(K[0],K[1]),
        conditional_breadth_delta=B[1]-B[0],conditional_breadth_ratio=B[1]/B[0] if B[0]>0 else None,
        signed_shift_heterogeneity_TV=tv(K[1]-K[0],c["species_delta"]),
        conditional_centroid_shift=float(np.linalg.norm(means[1]-means[0])),
        target_mass_outside_reference_HDR=float(K[1][~h0].sum()),
        reference_mass_outside_target_HDR=float(K[0][~h1].sum()),
        conditional_HDR_cell_ratio=float(h1.sum()/h0.sum()))
    return row

def finish(c):
    a,b=c["arms"]
    for r in (a,b):
        np.testing.assert_allclose([r["W"]+r["P"],r["Wm"]+r["Pm"]],[r["B"],r["Bm"]],atol=TOL,rtol=TOL)
        assert max(float(np.abs(r["sum"]-r["p"]).sum()),float(np.abs(r["summ"]-r["pm"]).sum()))<TOL
    delta=b["B"]-a["B"];dw=b["Wm"]-a["Wm"];dp=b["Pm"]-a["Pm"]
    composition=(b["B"]-b["Bm"])-(a["B"]-a["Bm"])
    np.testing.assert_allclose(delta,dw+dp+composition,atol=TOL,rtol=0)
    marginal=tv(a["p"],b["p"]);matched=tv(a["pm"],b["pm"])
    alpha=float(np.minimum(a["mass"],b["mass"]).sum())
    assert matched<=c["condTV"]+TOL and marginal<=1-alpha+alpha*c["condTV"]+TOL
    row=dict(common_state_mass=alpha,climate_TV=marginal,matched_climate_TV=matched,
        mean_conditional_climate_TV=c["condTV"],mean_signed_shift_heterogeneity_TV=c["heterogeneity"],
        breadth_delta=delta,matched_within_breadth_delta=dw,matched_between_breadth_delta=dp,
        common_composition_contrast=composition,matched_breadth_delta=dw+dp,
        matched_mass_breadth_increased=c["positive_mass"],matched_mass_breadth_decreased=c["negative_mass"],
        common_states=c["common_states"],supported_states=c["support_states"],
        matched_mass_supported=c["supported_mass"],
        min_conditional_breadth_delta=min(c["delta_B"]),max_conditional_breadth_delta=max(c["delta_B"]))
    masses=[float(q.sum()) for q in c["supported_union"]]
    row["supported_union_TV"]=tv(c["supported_union"][0]/masses[0],c["supported_union"][1]/masses[1]) if min(masses)>0 else None
    for r,prefix,q,mass in zip((a,b),("reference","target"),c["supported_union"],masses):
        row.update({prefix+"_"+k:v for k,v in dict(climate_breadth=r["B"],within_state_breadth=r["W"],
            between_state_breadth=r["P"],between_state_fraction=r["P"]/r["B"] if r["B"]>0 else None,
            mean_state_niche_TV=r["D"],matched_breadth=r["Bm"],matched_within_breadth=r["Wm"],
            matched_between_breadth=r["Pm"],retained_mass=r["z"],
            supported_union_mass=mass,supported_union_breadth=V.moments(q/mass,c["coords"])[1] if mass>0 else None).items()})
    return row

def fit(L0,L1,y0,y1,B0,B1,cut):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    _,_,f0,f1=D.analog(B0,B1)
    sums=[];details=[]
    for name,id0,id1,labels in partitions(y0,y1,cut):
        k=len(labels);n0=np.bincount(id0,minlength=k);n1=np.bincount(id1,minlength=k)
        contexts=[]
        for adj,g0,g1 in (("raw",np.ones(L0.shape),np.ones(L1.shape)),("common_availability",f0,f1)):
            a=calc_profile(L0,id0,k,g0,coords);b=calc_profile(L1,id1,k,g1,coords)
            m=np.minimum(a["mass"],b["mass"]);alpha=m.sum();assert alpha>0
            m/=alpha
            wa=np.divide(m,a["mass"],out=np.zeros(k),where=a["mass"]>0)
            wb=np.divide(m,b["mass"],out=np.zeros(k),where=b["mass"]>0)
            am=L0.smooth(wa[id0])*g0/a["z"];bm=L1.smooth(wb[id1])*g1/b["z"]
            contexts.append((adj,assemble(a,b,m,am,bm,coords)))
        for i,label in enumerate(labels):
            j0=L0.smooth(id0==i);j1=L1.smooth(id1==i)
            for adj,c in contexts:
                details.append(dict(partition=name,adjustment=adj,**consume(c,i,j0,j1,min(n0[i],n1[i])>=MIN_STATE,label)))
        for adj,c in contexts:
            sums.append(dict(partition=name,adjustment=adj,**finish(c)))
    return sums,details

def discrete(j,k):
    j=np.asarray(j,float);k=np.asarray(k,float);coords=[np.arange(j.shape[1],dtype=float)]
    def arm(x):
        p=x.sum(0);mu,B=V.moments(p,coords)
        return dict(p=p,mass=x.sum(1),mu=mu,B=B,z=1.,f=np.ones_like(p),
            W=0.,P=0.,D=0.,Wm=0.,Pm=0.,sum=np.zeros_like(p),summ=np.zeros_like(p))
    a,b=arm(j),arm(k);m=np.minimum(a["mass"],b["mass"]);m/=m.sum()
    am=(j*np.divide(m,a["mass"],out=np.zeros_like(m),where=a["mass"]>0)[:,None]).sum(0)
    bm=(k*np.divide(m,b["mass"],out=np.zeros_like(m),where=b["mass"]>0)[:,None]).sum(0)
    c=assemble(a,b,m,am,bm,coords)
    for i in range(len(m)):consume(c,i,j[i],k[i],True,str(i))
    return finish(c)

def self_test():
    # Same conditional climate for every phenotype; parallel expansion.
    j=np.outer([.2,.6,.2],[.0,.5,.5,.0]);k=np.outer([.2,.6,.2],[.4,.1,.1,.4])
    q=discrete(j,k)
    np.testing.assert_allclose([q["reference_between_state_fraction"],q["target_between_state_fraction"],
        q["mean_signed_shift_heterogeneity_TV"],q["common_composition_contrast"],q["matched_mass_breadth_increased"]],
        [0.,0.,0.,0.,1.],atol=TOL)
    # Pure frequency change (one state absent in target).
    j=np.array([[.4,0.,0.],[0.,.2,.2],[0.,0.,.2]])
    k=np.array([[.5,0.,0.],[0.,.25,.25],[0.,0.,0.]])
    r=discrete(j,k)
    np.testing.assert_allclose([r["matched_breadth_delta"],r["mean_conditional_climate_TV"],
        r["common_composition_contrast"]],[0.,0.,r["breadth_delta"]],atol=TOL)
    # Identical marginal, entirely opposite conditional shifts.
    p=np.eye(2)/2;q=discrete(p,np.fliplr(p))
    np.testing.assert_allclose([q["climate_TV"],q["mean_conditional_climate_TV"],
        q["mean_signed_shift_heterogeneity_TV"]],[0.,1.,1.],atol=TOL)
    # Original lattice with identical distributions and deliberately absent states.
    rng=np.random.default_rng(73);e=rng.normal(size=(80,3));y=rng.normal(size=(80,3));y[:,2]=1.
    cut=np.quantile(y,[.2,.8],axis=0);L=Lattice(e,np.ones(len(e))/len(e))
    a,b=fit(L,L,y,y,L.p,L.p,cut)
    assert len(a)==8 and len(b)==72
    for r in a:np.testing.assert_allclose([r["climate_TV"],r["matched_breadth_delta"],r["mean_conditional_climate_TV"]],0.,atol=TOL)
    assert any(r["status"]!="descriptive" for r in b)
    print("PASS native-tail conditional mixture, breadth decomposition, absent state, opposite displacement and D1 lattice tests",flush=True)

def compare(meta,n,i,e,y,user,bn,bi,wn,wi,reference,cut,out,states_out,replays):
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        x=nbg[["pc0","pc1","pc2"]].to_numpy(float);z=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        extent=bounds(np.vstack((e[n],e[i],x,z)))
        B0=Lattice(x,nbg._area_weight.to_numpy(float),extent).p
        B1=Lattice(z,ibg._area_weight.to_numpy(float),extent).p
        for mode in U.MODES:
            row=dict(**meta,background=bg,weight=mode);old=reference.loc[tuple(row[k] for k in KEY)]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent);L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in V.REPLAY);assert err<TOL,"D1_REPLAY_MISMATCH"
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in V.REPLAY}))
            a,b=fit(L0,L1,y[n],y[i],B0,B1,cut)
            for q in a:np.testing.assert_allclose(q["climate_TV"],r["raw_TV"] if q["adjustment"]=="raw" else r["background_standardized_TV"],atol=TOL,rtol=0)
            out.extend(dict(**row,**q) for q in a);states_out.extend(dict(**row,**q) for q in b)
            del L0,L1
        del B0,B1

def species(sp,sn,si,x,t,env,wild,reference,out,states_out,replays):
    n=len(sn);m=len(si)
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    assert tuple(S.TRAITS)==TRAITS
    y=np.vstack((a,b));cut=np.quantile(a,[.2,.8],axis=0)
    e,env=D.scale_annual(sn,si,env,x,t)
    frame=pd.concat((sn,si),ignore_index=True)
    names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    fold=np.array([S.M.fold(v) for v in names])[user]
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,y,user,bn,bi,wn,wi,reference,cut,out,states_out,replays)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,y,user,bn,bn,wn,wn,reference,cut,out,states_out,replays)
    print(sp,"native-tail conditional niches complete",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    assert hashlib.sha256(V.BASE.read_bytes()).hexdigest()==V.SHA
    with ZipFile(V.BASE) as z:
        assert z.testzip() is None
        r=json.load(z.open("receipt.json"))
        old=pd.read_csv(z.open("comparisons.csv"),dtype={"region":str,"continent":str})
    assert r["cohort"]==161089 and len(old)==1188 and not old.duplicated(KEY).any()
    ref=old[old.scale.eq("all")].set_index(KEY);assert len(ref)==16 and ref.status.eq("descriptive").all()
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id;assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    total=0;out=[];states_out=[];replays=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,states_out,replays)
    assert total==161089
    d=pd.DataFrame(out);s=pd.DataFrame(states_out);q=pd.DataFrame(replays)
    assert (len(d),len(s),len(q))==(128,1152,16)
    assert not d.duplicated(KEY+["partition","adjustment"]).any()
    assert not s.duplicated(KEY+["partition","adjustment","state"]).any() and not q.duplicated(KEY).any()
    for name,v in (("partitions",d),("states",s),("D1_replay",q)):
        assert not set(v)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
        v.to_csv(OUT/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",cohort=total,partition_rows=len(d),state_rows=len(s),replay_rows=len(q),
        unsupported_state_rows=int(s.status.ne("descriptive").sum()),min_state_records=MIN_STATE,
        max_D1_replay_error=float(q.max_abs_D1_replay_error.max()),D1_SHA256=V.SHA,
        aggregate_only=True,no_pvalues=True,no_causal_inference=True,whole_range_stage=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    keep=d.comparison.eq("introduced_vs_native")&d.weight.eq("record")&d.background.eq("buffer200km")&d.adjustment.eq("common_availability")
    print(d.loc[keep,["species","partition","reference_between_state_fraction","target_between_state_fraction",
        "reference_mean_state_niche_TV","target_mean_state_niche_TV","breadth_delta","matched_within_breadth_delta",
        "matched_between_breadth_delta","common_composition_contrast","matched_mass_breadth_increased","matched_mass_supported"]].to_string(index=False),flush=True)
    print(json.dumps(rec),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
