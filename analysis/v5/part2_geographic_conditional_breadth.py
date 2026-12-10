"""Exact geographic decomposition of original fixed hard-phenotype niches."""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
from itertools import product
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from analysis.v5 import part2_fixed_phenotype_state_niches as H
A,C,G,D,S,T,R,F,N,U=H.A,H.C,H.G,H.D,H.S,H.T,H.R,H.F,H.N,H.U
V,Lattice,bounds=H.V,H.Lattice,H.bounds
BASE,SHA,KEY,REPLAY,TOL=H.BASE,H.SHA,H.KEY,H.REPLAY,H.TOL
OUT=A.ROOT/"part2_geographic_conditional_breadth"
PR251=A.ROOT/"private/pr251_reference.zip"
PR251_SHA="678661afa97d0eae362dcc216ca4bb5e3afe7644c999cf33e0eb31c79cf42e94"
STATES=["all"]+[":".join(t) for t in product(H.LEVEL,repeat=3)]
AXES=("PC1","PC2","PC3","trace")
COMP=("within_TDWG3","between_TDWG3_within_TDWG1","between_TDWG1","total")

def transpose_field(L,field):
    z=gaussian_filter(field,sigma=G.H/G.STEP,mode="constant",truncate=4.).ravel()
    v=np.zeros(len(L.w))
    for k,fac in L.parts:v+=z[k]*fac
    return v

def record_moments(L,f,coords):
    z=float(np.sum(L.p*f));assert z>0
    p=L.p*f/z
    mu,b=V.moments(p,coords)
    w=L.w/z
    mass=w*transpose_field(L,f)
    np.testing.assert_allclose(mass,H.build_arm(L,np.zeros((len(w),3)),f)["w"],atol=TOL,rtol=0)
    first=[];second=[]
    for j,x in enumerate(coords):
        shape=[1,1,1];shape[j]=len(x)
        x=(x-mu[j]).reshape(shape)
        first.append(w*transpose_field(L,f*x))
        second.append(w*transpose_field(L,f*x*x))
    first=np.column_stack(first);second=np.column_stack(second)
    assert (mass>=0).all() and (second>=-TOL).all()
    np.testing.assert_allclose(mass.sum(),1.,atol=TOL,rtol=0)
    np.testing.assert_allclose(first.sum(0),0.,atol=TOL,rtol=0)
    np.testing.assert_allclose(second.sum(),b,atol=TOL,rtol=0)
    return mass,first,second

def groupmom(code,k,m,a,b):
    return (np.bincount(code,weights=m,minlength=k),
        np.column_stack([np.bincount(code,weights=a[:,i],minlength=k) for i in range(3)]),
        np.column_stack([np.bincount(code,weights=b[:,i],minlength=k) for i in range(3)]))

def mean(m,a):
    return np.divide(a,m[...,None],out=np.zeros_like(a),where=m[...,None]>0)

def geocodes(region1,region3):
    p,p1=np.unique(region1,return_inverse=True)
    g,g3=np.unique(region3,return_inverse=True)
    parent=np.full(len(g),-1,int)
    for j in range(len(g)):
        v=np.unique(p1[g3==j]);assert len(v)==1
        parent[j]=v[0]
    assert np.all(parent[g3]==p1)
    return p1,g3,parent,len(p),len(g)

def low_support(m,key,uid,k):
    # Observer ESS in each fixed state x geographic region.
    gmass=np.bincount(key,weights=m,minlength=k)
    _,inv=np.unique(np.column_stack([key,uid]),axis=0,return_inverse=True)
    s=np.bincount(inv,weights=m)
    # np.unique sorted order, recover group index by first record.
    first=np.full(len(s),len(key),int);np.minimum.at(first,inv,np.arange(len(key)))
    sq=np.bincount(key[first],weights=s*s,minlength=k)
    ess=np.divide(gmass*gmass,sq,out=np.zeros_like(gmass),where=sq>0)
    return gmass,ess

def split(m,a,b,lab,uid,r1,r3,nstate):
    p,g,parent,np1,ng=geocodes(r1,r3)
    mm,aa,bb=groupmom(lab,nstate,m,a,b)
    p3,a3,b3=groupmom(lab*ng+g,nstate*ng,m,a,b)
    p1,a1,b1=groupmom(lab*np1+p,nstate*np1,m,a,b)
    m3=p3.reshape(nstate,ng);a3=a3.reshape(nstate,ng,3);b3=b3.reshape(nstate,ng,3)
    m1=p1.reshape(nstate,np1);a1=a1.reshape(nstate,np1,3)
    u3=mean(m3,a3);u1=mean(m1,a1);u=mean(mm,aa)
    np.testing.assert_allclose(m3.sum(1),mm,atol=TOL)
    np.testing.assert_allclose(m1.sum(1),mm,atol=TOL)
    v3=np.sum(b3-m3[...,None]*u3*u3,axis=1)
    v31=np.sum(m3[...,None]*(u3-u1[:,parent,:])**2,axis=1)
    v1=np.sum(m1[...,None]*(u1-u[:,None,:])**2,axis=1)
    total=bb-mm[:,None]*u*u
    np.testing.assert_allclose(v3+v31+v1,total,atol=TOL,rtol=TOL)
    raw=np.stack([v3,v31,v1,total],axis=1)
    assert raw.min()>=-TOL
    vals=np.divide(raw,mm[:,None,None],out=np.full_like(raw,np.nan),where=mm[:,None,None]>0)
    vals=np.concatenate([vals,vals.sum(-1,keepdims=True)],axis=-1)
    r=[]
    for gcode,ngroup in ((p,np1),(g,ng)):
        mass,ess=low_support(m,lab*ngroup+gcode,uid,nstate*ngroup)
        mass=mass.reshape(nstate,ngroup);ess=ess.reshape(nstate,ngroup)
        tiny=np.sum(np.where(ess<8,mass,0.),axis=1)
        tiny=np.divide(tiny,mm,out=np.full_like(mm,np.nan),where=mm>0)
        r.extend([(mass>0).sum(1),tiny])
    return mm,vals,r

def arm(L,y,cut,f,coords,uid,r1,r3):
    m,a,b=record_moments(L,f,coords)
    lab=np.ravel_multi_index(H.categories(y,cut).T,(3,3,3))
    mass,values,support=split(m,a,b,lab,uid,r1,r3,27)
    overall,v,sp=split(m,a,b,np.zeros(len(m),int),uid,r1,r3,1)
    # Every hard state retained, with its exact zero-mass status.
    mass=np.r_[overall,mass];values=np.concatenate([v,values])
    support=[np.r_[a,b] for a,b in zip(sp,support)]
    np.testing.assert_allclose(mass[1:].sum(),1.,atol=TOL)
    return mass,values,support

def compute(L0,L1,y0,y1,u0,u1,r10,r11,r30,r31,B0,B1,cut):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    _,_,f0,f1=D.analog(B0,B1)
    rows=[];summary=[]
    for adjustment,fs in (("raw",(np.ones(L0.shape),np.ones(L1.shape))),("common_availability",(f0,f1))):
        a=arm(L0,y0,cut,fs[0],coords,u0,r10,r30)
        b=arm(L1,y1,cut,fs[1],coords,u1,r11,r31)
        m0,v0,sp0=a;m1,v1,sp1=b
        for j,state in enumerate(STATES):
            for k,axis in enumerate(AXES):
                row=dict(adjustment=adjustment,state=state,axis=axis,reference_mass=m0[j],target_mass=m1[j])
                for label,v,sp in (("reference",v0,sp0),("target",v1,sp1)):
                    row.update({label+"_"+c:float(v[j,l,k]) for l,c in enumerate(COMP)})
                    for name,arr in zip(("TDWG1_groups","TDWG1_low_ESS_mass","TDWG3_groups","TDWG3_low_ESS_mass"),sp):
                        row[label+"_"+name]=float(arr[j])
                rows.append(row)
        m=np.minimum(m0[1:],m1[1:]);alpha=m.sum()
        assert alpha>0
        common=m/alpha;symmetric=(m0[1:]+m1[1:])/2
        for name,w in (("unconditional",None),("common_phenotype",common),("symmetric_within_phenotype",symmetric)):
            if w is None:x,z=v0[0],v1[0];available=True
            else:
                available=bool(np.all((w==0)|((m0[1:]>0)&(m1[1:]>0))))
                x=np.einsum("i,ijk->jk",w,np.nan_to_num(v0[1:])) if available else np.full((4,4),np.nan)
                z=np.einsum("i,ijk->jk",w,np.nan_to_num(v1[1:])) if available else np.full((4,4),np.nan)
            for k,axis in enumerate(AXES):
                row=dict(adjustment=adjustment,estimand=name,axis=axis,available=available,trait_common_mass=float(alpha))
                for l,c in enumerate(COMP):
                    row.update({"reference_"+c:float(x[l,k]),"target_"+c:float(z[l,k]),"delta_"+c:float(z[l,k]-x[l,k])})
                summary.append(row)
    return summary,rows

def self_test():
    # Known geography-only between-region variance: equal weights, climate
    # centroids 0,2,4,6, with two TDWG3 regions in each of two TDWG1 groups.
    z=np.arange(4.)*2;m=np.ones(4)/4;a=np.column_stack([m*z,np.zeros(4),np.zeros(4)])
    b=np.column_stack([m*z*z,np.zeros(4),np.zeros(4)])
    p,v,_=split(m,a,b,np.zeros(4,int),np.arange(4),np.array([0,0,1,1]),np.arange(4),1)
    np.testing.assert_allclose(v[0,:,0],[0,1,4,5],atol=TOL)
    # Exact weighted adjoint of the original smoothed lattice on signed fields.
    rng=np.random.default_rng(111)
    e=rng.normal(size=(270,3));y=rng.normal(size=(270,3));w=rng.uniform(.1,2,270)
    L=Lattice(e,w);coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L.lo,L.hi)]
    f=rng.uniform(0,1,L.shape)
    m,a,b=record_moments(L,f,coords)
    c=H.categories(y,np.quantile(y,[.2,.8],axis=0));lab=np.ravel_multi_index(c.T,(3,3,3))
    z=float(np.sum(L.p*f))
    for j in range(27):
        mask=lab==j;q=L.smooth(mask)*f/z
        np.testing.assert_allclose(m[mask].sum(),q.sum(),atol=TOL)
        if q.sum()>0:
            direct=V.moments(q/q.sum(),coords)[1]
            got=b[mask].sum()/m[mask].sum()-np.sum((a[mask].sum(0)/m[mask].sum())**2)
            np.testing.assert_allclose(got,direct,atol=TOL)
    r1=np.arange(270)%3;r3=np.arange(270)%12
    s,d=compute(L,L,y,y,np.arange(270),np.arange(270),r1,r1,r3,r3,L.p,L.p,np.quantile(y,[.2,.8],axis=0))
    assert len(s)==24 and len(d)==224
    for r in s:
        if r["available"]:np.testing.assert_allclose([r["delta_"+c] for c in COMP],0.,atol=TOL)
    print("PASS exact geographic nesting, signed adjoint and identical-arm checks",flush=True)

def compare(meta,n,i,e,y,user,bn,bi,wn,wi,reference,out,replays,states,cut,r1,r3):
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
            key=tuple(row[k] for k in KEY);old=reference.loc[key]
            assert old.status=="descriptive"
            assert (len(n),len(i),len(nbg),len(ibg))==tuple(int(old[k]) for k in ("reference_records","target_records","reference_background_points","target_background_points"))
            L0=Lattice(e[n],G.weight(user[n],mode),extent)
            L1=Lattice(e[i],G.weight(user[i],mode),extent)
            r=D.core(L0,L1,y[n],y[i],user[n],user[i],B0,B1,row)
            assert r["status"]=="descriptive"
            err=max(abs(float(r[k])-float(old[k])) for k in REPLAY)
            assert err<TOL
            replays.append(dict(**row,max_abs_D1_replay_error=err,**{k:r[k] for k in REPLAY}))
            result,details=compute(L0,L1,y[n],y[i],user[n],user[i],r1[n],r1[i],r3[n],r3[i],B0,B1,cut)
            out.extend(dict(**row,**a) for a in result);states.extend(dict(**row,**a) for a in details)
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
    assert frame[["tdwg1","tdwg_level3_code"]].notna().all().all()
    r1=frame.tdwg1.astype(int).astype(str).to_numpy()
    r3=frame.tdwg_level3_code.astype(str).to_numpy()
    geocodes(r1,r3)
    ni=np.arange(n);ii=np.arange(n,n+m)
    bn=env[env._range.eq("native")];bi=env[env._range.eq("introduced")]
    wn=wild[wild.range_state.eq("native")];wi=wild[wild.range_state.eq("introduced")]
    meta=dict(species=sp,comparison="introduced_vs_native",scale="all",region="all",continent="all")
    compare(meta,ni,ii,e,y,user,bn,bi,wn,wi,reference,out,replays,states,cut,r1,r3)
    meta=dict(species=sp,comparison="native_split_observer",scale="all",region="all",continent="all")
    compare(meta,ni[fold[:n]==0],ni[fold[:n]==1],e,y,user,bn,bn,wn,wn,reference,out,replays,states,cut,r1,r3)
    print(sp,"geographic conditional breadth complete",flush=True)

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
    assert len(d)==384 and len(st)==3584 and len(q)==16
    assert not d.duplicated(KEY+["adjustment","estimand","axis"]).any()
    assert not st.duplicated(KEY+["adjustment","state","axis"]).any()
    assert hashlib.sha256(PR251.read_bytes()).hexdigest()==PR251_SHA
    with ZipFile(PR251) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("metrics.csv"),dtype={"region":str,"continent":str})
        prev=pd.read_csv(z.open("states.csv"),dtype={"region":str,"continent":str})
    old=old[old.subset=="chroma+angle+outline"]
    prev=prev[prev.subset=="chroma+angle+outline"]
    k=KEY+["adjustment"]
    t=st[(st.axis=="trace")&(st.state!="all")].merge(prev,on=k+["state"],how="left",validate="one_to_one",suffixes=("","_old"),indicator=True)
    assert len(t)==864 and t._merge.eq("both").all()
    errors={}
    for arm in ("reference","target"):
        errors[arm+"_state_mass"]=float(np.max(abs(t[arm+"_mass"]-t[arm+"_mass_old"])))
        errors[arm+"_state_trace"]=float(np.max(abs(t[arm+"_total"]-t[arm+"_climate_breadth"])))
    v=d[d.axis=="trace"].merge(old,on=k,how="left",validate="many_to_one",indicator=True)
    assert len(v)==96 and v._merge.eq("both").all()
    for est,armcol in (("common_phenotype","common_mean_conditional_breadth_delta"),("symmetric_within_phenotype","within_conditional")):
        g=v[v.estimand==est];assert g.available.all()
        errors[est]=float(np.max(abs(g.delta_total-g[armcol])))
    g=v[v.estimand=="unconditional"]
    for arm in ("reference","target"):
        errors[arm+"_overall"]=float(np.max(abs(g[arm+"_total"]-g[arm+"_climate_breadth"])))
    assert max(errors.values())<TOL,errors
    for a in ("reference","target","delta"):
        np.testing.assert_allclose(d[a+"_total"],d[[a+"_"+c for c in COMP[:3]]].sum(axis=1),atol=TOL)
    for name,tab in (("metrics",d),("states",st),("D1_replay",q)):
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","region3_code","region1_code"}
        tab.to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,metric_rows=len(d),state_rows=len(st),D1_replay_rows=len(q),
        PR251_SHA256=PR251_SHA,PR251_replay_errors=errors,aggregate_only=True,no_causal_inference=True),indent=2,allow_nan=False)+"\n")
    print(d[(d.axis=="trace")&(d.adjustment=="common_availability")&(d.estimand=="common_phenotype")].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
