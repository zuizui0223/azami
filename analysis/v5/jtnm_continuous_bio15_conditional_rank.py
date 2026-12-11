"""Fixed conditional checkerboard rank comparison, no new ecological fit."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import jtnm_continuous_bio15_conditional_product as B
J,M,Q,P=B.J,B.M,B.Q,B.P
A,D,N,T,F,R=B.A,B.D,B.N,B.T,B.F,B.R
KEY,TRAITS,PAIRS=B.KEY,B.TRAITS,B.PAIRS
close,tv,marg,prod=B.close,B.tv,B.marg,B.prod
OUT=A.ROOT/"continuous_bio15_conditional_rank"
SHA="fbfd35a06bba138675c395ede6b1fd2fc8f09598e7dc2e94d6cb40c9e380d19d"
GATE=24_000_000
ERR=1e-10

def axis_partition(p,q):
    """Common uniform-rank partition via positive-mass sweep, not rounded CDF.
    Indices and splitting weights are specific to each original axis.
    """
    p=np.asarray(p,dtype=np.longdouble);q=np.asarray(q,dtype=np.longdouble)
    assert np.all(p>=0) and np.all(q>=0)
    assert abs(p.sum()-1)<ERR and abs(q.sum()-1)<ERR
    p=p/p.sum();q=q/q.sum()
    a=np.flatnonzero(p>0);b=np.flatnonzero(q>0)
    i=j=0;u=p[a[0]];v=q[b[0]]
    ia=[];ib=[];m=[]
    while i<len(a) and j<len(b):
        s=min(u,v)
        assert s>0
        ia.append(a[i]);ib.append(b[j]);m.append(s)
        u-=s;v-=s
        if u==0:
            i+=1
            if i<len(a):u=p[a[i]]
        if v==0:
            j+=1
            if j<len(b):v=q[b[j]]
    ia=np.asarray(ia);ib=np.asarray(ib);m=np.asarray(m,dtype=np.longdouble)
    # Any unmatched remainder arises only from finite arithmetic; fail rather
    # than renormalize a deficient partition.
    err=max(float(abs(m.sum()-1)),float(abs(np.bincount(ia,weights=m.astype(float),minlength=len(p))-p).sum()),
            float(abs(np.bincount(ib,weights=m.astype(float),minlength=len(q))-q).sum()))
    assert err<ERR,(err,"rank axis mass")
    return ia,ib,(m/p[ia]).astype(float),(m/q[ib]).astype(float),m.astype(float),err

def expand(h,parts,arm):
    ix=[p[arm] for p in parts]
    s=[p[2+arm] for p in parts]
    x=h[np.ix_(*ix)]
    x*=s[0][:,None,None];x*=s[1][None,:,None];x*=s[2][None,None,:]
    return x

def rank_compare(h,k):
    hn,hi=marg(h),marg(k)
    parts=[axis_partition(p,q) for p,q in zip(hn,hi)]
    cells=int(np.prod([len(p[0]) for p in parts],dtype=np.int64))
    if cells>GATE:raise ValueError("rank_lattice_memory_gate")
    a=expand(h,parts,0);b=expand(k,parts,1)
    mass_error=max(abs(a.sum()-1),abs(b.sum()-1))
    for j in range(3):
        axes=tuple(i for i in range(3) if i!=j)
        mass_error=max(mass_error,float(abs(a.sum(axis=axes)-parts[j][4]).sum()),
                        float(abs(b.sum(axis=axes)-parts[j][4]).sum()))
    assert mass_error<ERR,(mass_error,"rank mass")
    joint=tv(a,b)
    pair=np.array([tv(a.sum(axis=3-i-j),b.sum(axis=3-i-j)) for i,j in PAIRS])
    uniform=prod([p[4] for p in parts])
    dn,di=tv(a,uniform),tv(b,uniform)
    # Coordinate-invariant distance to independence within each arm.
    err=max(abs(dn-tv(h,prod(hn))),abs(di-tv(k,prod(hi))))
    assert err<ERR and pair.max()<=joint+ERR
    assert abs(di-dn)<=joint+ERR and joint<=dn+di+ERR
    return np.r_[joint,pair,dn,di],cells,max(p[5] for p in parts),float(mass_error),float(err)

def integrate(p,q,shape,slices):
    alpha=float(np.minimum(p,q).sum());assert alpha>0
    vals=np.zeros(6);cells=0;errs=np.zeros(3);rank_mass=0.
    gated=0;checked=0
    # B.integrate consumes the original slices and replays every original
    # coordinate reference. The rank comparison is computed simultaneously.
    def stream():
        nonlocal cells,errs,rank_mass,gated,checked
        for j,a,b in slices:
            m=min(p[j],q[j])
            if m>0:
                try:r,n,e1,e2,e3=rank_compare(a.reshape(shape)/p[j],b.reshape(shape)/q[j])
                except ValueError as exc:
                    if str(exc)!="rank_lattice_memory_gate":raise
                    gated+=1
                else:
                    vals[:]+=m*r
                    rank_mass+=m;checked+=1;cells=max(cells,n)
                    errs=np.maximum(errs,[e1,e2,e3])
            yield j,a,b
    old=B.integrate(p,q,shape,stream())
    result=dict(old)
    result.update(rank_common_mass=rank_mass,rank_checked_slices=checked,rank_gated_slices=gated,
                  rank_max_grid_cells=cells,rank_axis_error_max=float(errs[0]),rank_mass_error_max=float(errs[1]),
                  rank_independence_error_max=float(errs[2]))
    if gated:
        # No partial-support rank estimate reported as a full comparison.
        result["status"]="MEMORY_GATE"
        return result
    assert abs(rank_mass-alpha)<ERR
    r=vals/alpha
    close(r[-2:],[old["native_departure_TV"],old["introduced_departure_TV"]])
    result.update(status="COMPLETE",conditional_rank_TV=float(r[0]),
        conditional_rank_minus_max_pair=float(r[0]-r[1:4].max()),
        rank_native_independence_TV=float(r[4]),rank_introduced_independence_TV=float(r[5]),
        **{f"rank_{TRAITS[i]}_{TRAITS[j]}_TV":float(r[k+1]) for k,(i,j) in enumerate(PAIRS)})
    return result

def run(x,y,t,z,w,v):
    eg,tg=J.grids(x,y),J.grids(t,z)
    a,b=M.ClimateGrid(t,tg),M.ClimateGrid(z,tg)
    k=Q.kernel(x[:,0],eg[0])*w[:,None];l=Q.kernel(y[:,0],eg[0])*v[:,None]
    p,q=k.sum(0),l.sum(0)
    return integrate(p,q,a.shape,((j,a.smooth(k[:,j]),b.smooth(l[:,j])) for j in range(len(p))))

def evaluate(meta,x,z,y,t,w,v,e0,e1,old,out):
    key=tuple(meta[k] for k in KEY);b=M.AXES.index("chelsa_bio15")
    row=run(x[:,[b]],z[:,[b]],y,t,w,v)
    ref=old.loc[key]
    compare=[c for c in ref.index if c not in ("climate_domain","status")]
    assert all(c in row for c in compare)
    error=max(abs(float(row[c])-float(ref[c])) for c in compare)
    assert error<ERR
    out.append(dict(**meta,climate_domain="chelsa_bio15",product_replay_max=error,**row))
    print("BIO15_RANK",json.dumps(out[-1],allow_nan=False),flush=True)

def selftest():
    rng=np.random.default_rng(621)
    # Independence: arbitrary unequal scalar marginal distributions.
    a=prod([np.array([.7,.3]),np.array([.1,.2,.7]),np.array([.5,.5])])
    b=prod([np.array([.2,.3,.5]),np.array([.9,.1]),np.array([.2,.8])])
    r,*_=rank_compare(a,b);close(r,0.)
    # Same joint rank dependence, changed discretization of each marginal.
    a=rng.random((2,3,2));a/=a.sum()
    b=np.repeat(a,2,axis=0)
    b[::2]*=.3;b[1::2]*=.7
    b=np.repeat(b,2,axis=1);b[:,::2]*=.2;b[:,1::2]*=.8
    r,*_=rank_compare(a,b);close(r[:4],0.);close(r[4],r[5])
    # Opposite parity, identical one- and two-dimensional ranks.
    a=np.zeros((2,2,2));b=a.copy()
    for i,j,k in np.ndindex(a.shape):
        (a if (i+j+k)%2==0 else b)[i,j,k]=.25
    r,*_=rank_compare(a,b);close(r,[1,0,0,0,.5,.5])
    # Independent dense arbitrary masses, zero cells, extreme tails,
    # axis permutations and arm-swap invariance.
    for _ in range(100):
        a=rng.gamma(.3,1,(4,3,5));b=rng.gamma(.3,1,(3,5,2))
        a[rng.random(a.shape)<.3]=0;b[rng.random(b.shape)<.3]=0
        a/=a.sum();b/=b.sum()
        r,*_=rank_compare(a,b);s,*_=rank_compare(b,a);close(r[:4],s[:4]);close(r[4:],s[4:][::-1])
        r,*_=rank_compare(a,a);close(r[:4],0.)
    p=np.array([1e-200,.4,.6,1e-160]);q=np.array([.3,1e-190,.7])
    r,*_=rank_compare(prod([p,p,p]),prod([q,q,q]));close(r,0.)
    print("PASS conditional rank partition, independent margins, identical dependence, parity, sparse and extreme-tail fixtures",flush=True)

def main():
    old=J.loadzip("continuous_bio15_product_reference.zip",SHA,"summary",6).set_index(KEY)
    assert old.index.is_unique and old.status.eq("COMPLETE").all()
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    total=0;out=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,old,out)
    assert total==161089 and len(out)==6
    d=pd.DataFrame(out);assert not d.duplicated(KEY).any()
    assert not set(d)&{"obs_id","user_id","latitude","longitude","tdwg_level3_code"}
    OUT.mkdir(parents=True,exist_ok=False);d.to_csv(OUT/"summary.csv",index=False)
    rec=dict(status="COMPLETE",source=total,rows=6,completed=int(d.status.eq("COMPLETE").sum()),
             memory_gates=int(d.status.eq("MEMORY_GATE").sum()),prior_product_sha256=SHA,
             record_only=True,annual_only=True,continuous_lattice=True,aggregate_only=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("BIO15_RANK_RECEIPT",json.dumps(rec),flush=True)

def species(sp,sn,si,x,t,env,wild,old,out):
    n,m=len(sn),len(si)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    e,env=D.scale_annual(sn,si,env,x,t)
    def run(bg,adj,w,v):
        evaluate(dict(species=sp,background=bg,adjustment=adj,weight="record"),x,t,y,z,w,v,e[:n],e[n:],old,out)
    run("none","raw_coordinates",np.ones(n)/n,np.ones(m)/m)
    bn=env.loc[env._range.eq("native")];bi=env.loc[env._range.eq("introduced")]
    wn=wild.loc[wild.range_state.eq("native")];wi=wild.loc[wild.range_state.eq("introduced")]
    for bg in D.BACKGROUNDS:
        nbg=D.buffer(bn,wn) if bg=="buffer200km" else bn
        ibg=D.buffer(bi,wi) if bg=="buffer200km" else bi
        p=nbg[["pc0","pc1","pc2"]].to_numpy(float);q=ibg[["pc0","pc1","pc2"]].to_numpy(float)
        ext=P.bounds(np.vstack((e,p,q)))
        L0=P.Lattice(e[:n],np.ones(n)/n,ext);L1=P.Lattice(e[n:],np.ones(m)/m,ext)
        B0=P.Lattice(p,nbg._area_weight.to_numpy(float),ext).p
        B1=P.Lattice(q,ibg._area_weight.to_numpy(float),ext).p
        _,_,f0,f1=D.analog(B0,B1)
        coords=[np.arange(lo,hi)*P.G.STEP for lo,hi in zip(L0.lo,L0.hi)]
        w=P.H.record_moments(L0,f0,coords)[0];v=P.H.record_moments(L1,f1,coords)[0]
        run(bg,"common_availability",w,v)

if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
