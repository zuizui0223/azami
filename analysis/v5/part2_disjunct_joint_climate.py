"""Joint climate support in the original fixed disjunct components. Aggregate only."""
import hashlib,json,sys
from pathlib import Path
from itertools import combinations,product
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from analysis.v5.part2_disjunct_components import (
    AXES,TRAITS,LEVELS,TOL,ROOT,DISTANCES,PR273,SHA273,PR218,SHA218,
    endpoints,coefficients,wgt,summarize_partition
)
OUT=ROOT/"part2_disjunct_joint_climate"
PR275=ROOT/"private/pr275_reference.zip"
SHA275="3171e4ab5f477b0c6c309202c0da1122873432323dfb9950a15acd45b75534d3"
KEY=["species","distance_km","comparison","reference_component","target_component"]
JKEY=KEY+["weight"]
METHODS=("joint_bio4_bio15_kde","five_axes_bin_1","five_axes_bin_0.5","five_axes_bin_2")

def load_benchmark():
    assert hashlib.sha256(PR275.read_bytes()).hexdigest()==SHA275
    with ZipFile(PR275) as z:
        assert z.testzip() is None
        assert json.load(z.open("receipt.json"))["source"]==161089
        t={k:pd.read_csv(z.open(k+".csv")) for k in ("coverage","components","pair_support","conditional")}
    t["pair_support"]=t["pair_support"].set_index(KEY)
    assert t["pair_support"].index.is_unique and len(t["pair_support"])==74
    t["conditional"]=t["conditional"].query('floor=="represented"').set_index(JKEY+["axis","trait","level"])
    assert t["conditional"].index.is_unique
    return t

def interpolation(x,lo,n,step):
    z=x/step-lo
    i=np.floor(z).astype(np.int64);f=z-i
    assert np.min(i)>=0 and np.all(i.max(axis=0)+1<n)
    return i,f

def deposit2(i,f,w,n):
    out=np.zeros(int(n[0]*n[1]))
    for a,b in product((0,1),repeat=2):
        ix=(i[:,0]+a)*n[1]+i[:,1]+b
        p=(f[:,0] if a else 1-f[:,0])*(f[:,1] if b else 1-f[:,1])
        out+=np.bincount(ix,weights=w*p,minlength=len(out))
    return out.reshape(tuple(n))

def evaluate2(i,f,field):
    v=np.zeros(len(i))
    for a,b in product((0,1),repeat=2):
        p=(f[:,0] if a else 1-f[:,0])*(f[:,1] if b else 1-f[:,1])
        v+=p*field[i[:,0]+a,i[:,1]+b]
    return v

def joint(x0,x1,w0,w1,step,h):
    pad=int(np.ceil(4*h/step))
    lo=np.floor(np.minimum(x0.min(0),x1.min(0))/step).astype(int)-pad-2
    hi=np.floor(np.maximum(x0.max(0),x1.max(0))/step).astype(int)+pad+3
    n=hi-lo
    if np.prod(n)>2_000_000: raise ValueError("joint_lattice_memory_gate")
    i0,f0=interpolation(x0,lo,n,step);i1,f1=interpolation(x1,lo,n,step)
    def smooth(v): return gaussian_filter(v,h/step,mode="constant",truncate=4.)
    p=smooth(deposit2(i0,f0,w0,n));q=smooth(deposit2(i1,f1,w1,n))
    np.testing.assert_allclose([p.sum(),q.sum()],[1.,1.],atol=TOL)
    m=np.minimum(p,q);alpha=float(m.sum())
    mar=np.array([np.minimum(p.sum(1),q.sum(1)).sum(),np.minimum(p.sum(0),q.sum(0)).sum()])
    assert alpha<=min(mar)+TOL
    def adj(p,i,f,w):
        return w*evaluate2(i,f,smooth(np.divide(m,p,out=np.zeros_like(p),where=p>0)))
    aw,bw=adj(p,i0,f0,w0),adj(q,i1,f1,w1)
    np.testing.assert_allclose([aw.sum(),bw.sum()],[alpha,alpha],atol=TOL,rtol=TOL)
    assert np.min(aw)>=-TOL and np.min(bw)>=-TOL
    return aw,bw,alpha,mar

def group_counts(k,u,n):
    return np.bincount(np.unique(np.column_stack((k,u)),axis=0)[:,0],minlength=n)

def coarse(x0,x1,u0,u1,w0,w1,width):
    cells=np.floor(np.vstack((x0,x1))/width+.5).astype(np.int64)
    _,iv=np.unique(cells,axis=0,return_inverse=True)
    a,b=iv[:len(x0)],iv[len(x0):];n=int(iv.max()+1)
    n0,n1=np.bincount(a,minlength=n),np.bincount(b,minlength=n)
    u0n,u1n=group_counts(a,u0,n),group_counts(b,u1,n)
    eligible=(n0>=10)&(n1>=10)&(u0n>=5)&(u1n>=5)
    p=np.bincount(a,weights=w0,minlength=n);q=np.bincount(b,weights=w1,minlength=n)
    m=np.minimum(p,q)*eligible
    alpha=float(m.sum())
    aw=w0*np.divide(m,p,out=np.zeros(n),where=p>0)[a]
    bw=w1*np.divide(m,q,out=np.zeros(n),where=q>0)[b]
    np.testing.assert_allclose([aw.sum(),bw.sum()],[alpha,alpha],atol=TOL,rtol=TOL)
    return aw,bw,alpha,int(eligible.sum()),float(np.minimum(p,q).sum())

def ess(w,g=None):
    if g is not None:
        _,iv=np.unique(g,return_inverse=True);w=np.bincount(iv,weights=w)
    s=w.sum()
    return float(s*s/(w@w)) if s>0 and w@w>0 else 0.

def emit(meta,aw,bw,alpha,Y0,Y1,w0,w1,u0,u1,b0,b1,extras,out):
    e0,e1=ess(aw),ess(bw)
    o0,o1=ess(aw,u0),ess(bw,u1)
    g0,g1=ess(aw,b0),ess(bw,b1)
    ok=alpha>=.10 and min(e0,e1)>=50 and min(o0,o1)>=20 and min(g0,g1)>=3
    out["joint_support"].append(dict(**meta,common_mass=alpha,reference_record_ess=e0,target_record_ess=e1,
        reference_observer_ess=o0,target_observer_ess=o1,reference_block_ess=g0,target_block_ess=g1,
        status="descriptive_supported" if ok else "insufficient_joint_support",**extras))
    if ok:
        raw0,raw1=w0@Y0,w1@Y1
        a,b=(aw@Y0)/alpha,(bw@Y1)/alpha
        for j in range(3):np.testing.assert_allclose([a[4*j+1:4*j+4].sum(),b[4*j+1:4*j+4].sum()],[1,1],atol=TOL)
        for k,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
            out["effects"].append(dict(**meta,trait=tr,level=lev,raw_reference=float(raw0[k]),raw_target=float(raw1[k]),
                raw_delta=float(raw1[k]-raw0[k]),matched_reference=float(a[k]),matched_target=float(b[k]),matched_delta=float(b[k]-a[k])))

def joint_pair(sp,dist,typ,aid,bid,a,b,x,Y,u,block,G,bench,out):
    base=dict(species=sp,distance_km=dist,comparison=typ,reference_component=aid,target_component=bid)
    key=tuple(base[k] for k in KEY);old=bench["pair_support"].loc[key]
    na,nb=len(a),len(b);ua,ub=len(np.unique(u[a])),len(np.unique(u[b]))
    assert len(np.intersect1d(a,b))==0
    assert (na,nb,ua,ub)==tuple(int(old[k]) for k in ("reference_records","target_records","reference_observers","target_observers"))
    ok=min(na,nb)>=100 and min(ua,ub)>=20
    assert ok==(old.status=="descriptive")
    out["pair_support"].append(dict(**base,reference_records=na,target_records=nb,reference_observers=ua,target_observers=ub,
        status=old.status))
    if not ok:return
    for mode in ("record","observer"):
        w0,w1=wgt(u[a],mode),wgt(u[b],mode)
        meta=dict(**base,weight=mode);k=key+(mode,)
        prev=bench["conditional"]
        raw0,raw1=w0@Y[a],w1@Y[b]
        err=0.
        for j,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
            for axis in (AXES[2],AXES[3]):
                oldr=prev.loc[k+(axis,tr,lev)]
                err=max(err,abs(raw0[j]-oldr.reference),abs(raw1[j]-oldr.target))
        assert err<TOL
        oldmar=np.array([prev.loc[k+(axis,"chroma","mean")].common_mass for axis in (AXES[2],AXES[3])])
        mm=dict(**meta,method=METHODS[0])
        try:
            aw,bw,alpha,mar=joint(x[a][:,[2,3]],x[b][:,[2,3]],w0,w1,G.STEP,G.H_BIO)
        except ValueError as e:
            if str(e)!="joint_lattice_memory_gate":raise
            out["joint_support"].append(dict(**mm,status=str(e)))
        else:
            merr=float(np.max(abs(mar-oldmar)))
            assert merr<TOL
            assert alpha<=min(oldmar)+TOL
            out["joint_replay"].append(dict(**meta,raw_endpoint_max_error=err,marginal_overlap_max_error=merr,
                marginal_bio4=float(mar[0]),marginal_bio15=float(mar[1]),joint_overlap_upper_bound=float(min(mar))))
            emit(mm,aw,bw,alpha,Y[a],Y[b],w0,w1,u[a],u[b],block[a],block[b],
                dict(marginal_upper_bound=float(min(mar))),out)
        for method,width in zip(METHODS[1:],(1.,.5,2.)):
            aw,bw,alpha,n,unfiltered=coarse(x[a],x[b],u[a],u[b],w0,w1,width)
            emit(dict(**meta,method=method),aw,bw,alpha,Y[a],Y[b],w0,w1,u[a],u[b],block[a],block[b],
                dict(eligible_cells=n,unfiltered_common_mass=unfiltered),out)

def verify_inventory(out,bench):
    for name,keys,cols in (
        ("components",["species","distance_km","range_state","component"],["records","observers","occupied_cells"]),
        ("coverage",["species","distance_km","range_state"],["records","all_components","supported_components","supported_records","sparse_components","sparse_records"])):
        a=pd.DataFrame(out[name]).set_index(keys)[cols].sort_index()
        b=bench[name].set_index(keys)[cols].sort_index()
        pd.testing.assert_frame_equal(a,b,check_dtype=False)
    p=pd.DataFrame(out["pair_support"]).set_index(KEY)
    assert p.index.is_unique and len(p)==74 and set(p.index)==set(bench["pair_support"].index)
    j=pd.DataFrame(out["joint_support"])
    assert len(j)==71*2*4 and not j.duplicated(JKEY+["method"]).any()
    e=pd.DataFrame(out["effects"])
    assert len(e)==12*int((j.status=="descriptive_supported").sum())

def self_test():
    rng=np.random.default_rng(20261212)
    x=rng.normal(size=(500,2));z=rng.normal(size=(200,2))
    w=np.ones(500)/500;v=np.ones(200)/200
    a,b,alpha,mar=joint(x,z,w,v,.25,.5)
    for j in range(2):
        pad=int(np.ceil(4*.5/.25))
        lo=int(np.floor(min(x[:,j].min(),z[:,j].min())/.25))-pad-2
        hi=int(np.floor(max(x[:,j].max(),z[:,j].max())/.25))+pad+3
        def s(t,w):
            d=t/.25-lo;i=np.floor(d).astype(int);f=d-i;n=hi-lo
            a=np.bincount(i,weights=w*(1-f),minlength=n)+np.bincount(i+1,weights=w*f,minlength=n)
            return gaussian_filter1d(a,2.,mode="constant",truncate=4.)
        np.testing.assert_allclose(mar[j],np.minimum(s(x[:,j],w),s(z[:,j],v)).sum(),atol=TOL)
    a,b,alpha,_=joint(x,x,w,w,.25,.5)
    np.testing.assert_allclose([a,b],[w,w],atol=TOL)
    assert abs(alpha-1)<TOL
    a,b,alpha,_=joint(x,x+100,w,w,.25,.5)
    assert alpha==0
    x=np.zeros((100,5));u=np.arange(100);w=np.ones(100)/100
    a,b,alpha,n,_=coarse(x,x,u,u,w,w,1)
    assert n==1 and abs(alpha-1)<TOL
    a,b,alpha,n,_=coarse(x,x,u,np.zeros(100,int),w,w,1)
    assert n==0 and alpha==0
    print("PASS joint mass/adjoint, 1D replay, overlap bound, disjoint support, coarsened gates",flush=True)

def main():
    self_test()
    from analysis.v5 import part2_global_bio4_direction as G
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R,S=G.A,G.N,G.T,G.F,G.R,G.S
    assert tuple(G.J.AXES)==AXES and tuple(G.TRAITS)==TRAITS
    for p,sha in ((PR273,SHA273),(PR218,SHA218)):
        assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
        with ZipFile(p) as z:assert z.testzip() is None
    with ZipFile(PR273) as z:
        assert json.load(z.open("receipt.json"))["source"]==161089
        old=pd.read_csv(z.open("partial.csv"))
        tm=pd.read_csv(z.open("trait_mixture.csv"))
    with ZipFile(PR218) as z:
        assert json.load(z.open("receipt.json"))["cohort"]==161089
        oldov=pd.read_csv(z.open("comparison.csv"))
    f='comparison=="introduced_vs_native" and background=="buffer200km" and adjustment=="raw" and scenario=="full"'
    old=old.query(f).set_index(["species","weight","arm","trait","level"])
    tm=tm.query(f).set_index(["species","weight","trait","level"])
    oldov=oldov.query('comparison=="introduced_vs_native" and scale=="all" and weight in ["record","observer"] and space in ["annual3","trait3"]').set_index(["species","weight","space"])
    assert len(old)==96 and old.index.is_unique and len(tm)==48 and tm.index.is_unique and len(oldov)==8 and oldov.index.is_unique
    bench=load_benchmark()
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    auth=A.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("coverage","components","pair_support","joint_support","effects","replay","joint_replay")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x0,x1=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        n,m=len(sn),len(si)
        assert (n,m)=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=n+m
        frame=pd.concat((sn,si),ignore_index=True)
        y0,y1=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        y=np.vstack((y0,y1));x=np.vstack((x0,x1))
        cut=np.quantile(y0,[.2,.8],axis=0)
        Y=endpoints(y,cut)
        a,b,_=U.pca3(x0,x1)
        spaces=dict(annual3=np.vstack((a,b)),trait3=y)
        names,u=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
        fold=np.array([S.M.fold(v) for v in names])[u]
        ni,ii=np.arange(n),np.arange(n,n+m)
        lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
        block=np.minimum(np.floor((lat+90)/10).astype(int),17)*36+np.floor(((lon+180)%360)/10).astype(int)
        for mode in ("record","observer"):
            for arm,ix in (("reference",ni),("target",ii)):
                w=wgt(u[ix],mode);q,_,_=coefficients(x[ix],Y[ix],w)
                assert q is not None
                mean=w@Y[ix]
                for j,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
                    oldq=old.loc[sp,mode,arm,tr,lev][["intercept"]+list(AXES)].to_numpy(float)
                    oldmean=tm.loc[sp,mode,tr,lev]["NN" if arm=="reference" else "II"]
                    err=max(float(np.max(abs(q[:,j]-oldq))),abs(float(mean[j]-oldmean)))
                    assert err<TOL
                    out["replay"].append(dict(species=sp,weight=mode,check=arm+"_"+tr+"_"+lev,max_error=err))
            for space,z in spaces.items():
                v=U.geometry(U.hdr(z[ni],wgt(u[ni],mode)),U.hdr(z[ii],wgt(u[ii],mode)))
                err=abs(v["overlap"]-oldov.loc[sp,mode,space].overlap)
                assert err<TOL,(sp,mode,space,err)
                out["replay"].append(dict(species=sp,weight=mode,check=space+"_overlap",max_error=err))
        for dist in DISTANCES:
            ng=summarize_partition(sp,dist,"native",ni,frame,u,out)
            ig=summarize_partition(sp,dist,"introduced",ii,frame,u,out)
            def compare(typ,aid,bid,a,b):
                joint_pair(sp,dist,typ,aid,bid,a,b,x,Y,u,block,G,bench,out)
            for gid,g in ig.items():
                compare("introduced_vs_full_native","N_ALL",gid,ni,g)
            for gid,g in ng.items():
                compare("native_leave_component_out","N_REST",gid,np.setdiff1d(ni,g),g)
            if dist==500:
                for (aid,a),(bid,b) in product(ng.items(),ig.items()):
                    compare("native_component_vs_introduced_component",aid,bid,a,b)
                for groups,typ in ((ng,"native_pair"),(ig,"introduced_pair")):
                    for (aid,a),(bid,b) in combinations(groups.items(),2):
                        compare(typ,aid,bid,a,b)
        print(sp,"geographic component and comparison summaries complete",flush=True)
    assert total==161089 and len(out["coverage"])==12 and len(out["replay"])==104
    verify_inventory(out,bench)
    sizes={}
    for k,v in out.items():
        d=pd.DataFrame(v)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","siteid","cell_id","pixel_id"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,
        rows=sizes,geographic_cell_degrees=.5,link_distances_km=list(DISTANCES),
        max_replay_error=max(r["max_error"] for r in out["replay"]),source_free_tests="PASS",
        PR273_SHA256=SHA273,PR218_SHA256=SHA218,PR275_SHA256=SHA275,observed_geographic_components=True,
        joint_support_gate=dict(common_mass=.10,record_ess=50,observer_ess=20,block_ess=3),
        not_independent_introduction_events=True),indent=2,allow_nan=False)+"\n")
    print(json.dumps(sizes),flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
