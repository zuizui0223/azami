"""Part II geography-only components, occupied climate and phenotype contrasts."""
import hashlib
import json
import sys
from itertools import combinations, product
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

ROOT = Path("work/submission")
OUT = ROOT/"part2_disjunct_components"
PR273 = ROOT/"private/pr273_reference.zip"
PR218 = ROOT/"private/pr218_reference.zip"
SHA273 = "14f11ab12dbd3a71f9404bcdf359b016dc36a2ecdf5c3ef42d10846dd9e11f1b"
SHA218 = "ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f"
DISTANCES = (500, 250, 1000)
EARTH = 6371.0088
TRAITS = ("chroma","angle","outline")
LEVELS = ("mean","low","middle","high")
AXES = ("chelsa_bio12","chelsa_bio01","chelsa_bio04","chelsa_bio15","chelsa_rsds_mean")
TOL = 1e-8

def occupied_components(lat,lon,distance):
    assert len(lat)==len(lon) and len(lat)>0
    assert np.isfinite(lat).all() and np.isfinite(lon).all()
    assert (abs(lat)<=90).all() and (abs(lon)<=180).all()
    row=np.minimum(np.floor((lat+90)*2).astype(int),359)
    col=np.floor(((lon+180)%360)*2).astype(int)
    cells,inv=np.unique(np.column_stack((row,col)),axis=0,return_inverse=True)
    y=np.deg2rad((cells[:,0]+.5)/2-90)
    x=np.deg2rad((cells[:,1]+.5)/2-180)
    xyz=np.column_stack((np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)))
    pairs=cKDTree(xyz).query_pairs(2*np.sin(distance/(2*EARTH)),output_type="ndarray")
    n=len(cells)
    graph=coo_matrix((np.ones(len(pairs),dtype=np.int8),(pairs[:,0],pairs[:,1])),shape=(n,n)).tocsr()
    k,lab=connected_components(graph,directed=False)
    size=np.bincount(lab[inv],minlength=k)
    order=np.lexsort((np.arange(k),-size))
    ids=np.empty(k,int);ids[order]=np.arange(k)
    result=ids[lab[inv]]
    assert len(result)==len(lat) and len(np.unique(result))==k
    return result, inv

def wgt(u,mode):
    if mode=="record":
        return np.full(len(u),1/len(u))
    _,iv,c=np.unique(u,return_inverse=True,return_counts=True)
    return 1/(len(c)*c[iv])

def endpoints(y,cut):
    return np.column_stack([v for j in range(3) for v in
        (y[:,j],y[:,j]<cut[0,j],(y[:,j]>=cut[0,j])&(y[:,j]<=cut[1,j]),y[:,j]>cut[1,j])]).astype(float)

def coefficients(x,Y,w):
    X=np.column_stack((np.ones(len(x)),x))
    root=np.sqrt(w)
    coef,_,rank,s=np.linalg.lstsq(X*root[:,None],Y*root[:,None],rcond=None)
    condition=s[0]/s[-1] if s[-1]>0 else np.inf
    return coef if rank==6 and condition<1e6 else None,int(rank),float(condition)

def summarize_partition(sp,dist,range_state,ix,frame,u,out):
    lab,cells=occupied_components(frame.latitude.to_numpy(float)[ix],frame.longitude.to_numpy(float)[ix],dist)
    groups={}
    nsmall=0;msmall=0
    reg=frame.tdwg_level3_code.astype(str).to_numpy()
    cont=frame.tdwg1.astype(str).to_numpy()
    for k in np.unique(lab):
        local=np.flatnonzero(lab==k)
        g=ix[local]
        obs=len(np.unique(u[g]))
        if len(g)<100 or obs<20:
            nsmall+=1;msmall+=len(g);continue
        gid=("N" if range_state=="native" else "I")+f"{int(k)+1:03d}"
        # Report only broad and adequately supported region labels.
        names,counts=np.unique(reg[g],return_counts=True)
        tops=[]
        for j in np.argsort(-counts,kind="stable"):
            if len(np.unique(u[g[reg[g]==names[j]]]))>=10:
                tops.append(names[j])
            if len(tops)==3:break
        cs,cn=np.unique(cont[g],return_counts=True)
        primary=cs[np.argmax(cn)]
        groups[gid]=g
        out["components"].append(dict(species=sp,distance_km=dist,range_state=range_state,component=gid,
            records=len(g),observers=obs,occupied_cells=len(np.unique(cells[local])),
            primary_TDWG1=primary,dominant_TDWG3=";".join(tops)))
    represented=sum(len(g) for g in groups.values())
    assert represented+msmall==len(ix) and len(groups)+nsmall==len(np.unique(lab))
    out["coverage"].append(dict(species=sp,distance_km=dist,range_state=range_state,records=len(ix),
        all_components=len(np.unique(lab)),supported_components=len(groups),
        supported_records=represented,sparse_components=nsmall,sparse_records=msmall))
    return groups

def conditional(meta,x0,x1,y0,y1,w0,w1,cut,G,out):
    step=G.STEP;h=G.H_BIO
    for j in (2,3):
        a,b=x0[:,j],x1[:,j]
        lo=int(np.floor(min(a.min(),b.min())/step))-int(np.ceil(4*h/step))-2
        hi=int(np.floor(max(a.max(),b.max())/step))+int(np.ceil(4*h/step))+3
        n=hi-lo
        p,q=G.smooth(a,w0,lo,n),G.smooth(b,w1,lo,n)
        common=np.minimum(p,q);alpha=float(common.sum())
        for k,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
            u=G.smooth(a,w0*y0[:,k],lo,n);v=G.smooth(b,w1*y1[:,k],lo,n)
            hn=np.divide(u,p,out=np.zeros_like(u),where=p>0)
            ht=np.divide(v,q,out=np.zeros_like(v),where=q>0)
            act=float(w1@y1[:,k]);ref=float(w0@y0[:,k])
            np.testing.assert_allclose([p@hn,q@ht],[ref,act],atol=TOL,rtol=0)
            for floor in ("represented","positive"):
                ok=(p>0)&(p>=1e-4*p.max()) if floor=="represented" else p>0
                predlo,predhi=(np.nan,np.nan) if lev=="mean" else G.bounded(q,hn,ok)
                out["conditional"].append(dict(**meta,axis=AXES[j],trait=tr,level=lev,floor=floor,
                    common_mass=alpha,represented_target_mass=float(q[ok].sum()),
                    reference=ref,target=act,delta=act-ref,
                    common_reference=float(common@hn/alpha) if alpha>TOL else np.nan,
                    common_target=float(common@ht/alpha) if alpha>TOL else np.nan,
                    common_delta=float(common@(ht-hn)/alpha) if alpha>TOL else np.nan,
                    transported_lower=predlo,transported_upper=predhi,
                    residual_lower=act-predhi,residual_upper=act-predlo))

def signed(meta,x0,x1,Y0,Y1,y0,y1,w0,w1,out):
    for name,a,b in zip(AXES,x0.T,x1.T):
        m0,m1=float(w0@a),float(w1@b)
        v0,v1=float(w0@((a-m0)**2)),float(w1@((b-m1)**2))
        out["signed"].extend([dict(**meta,domain="climate",endpoint=name,metric="mean",reference=m0,target=m1,delta=m1-m0),
                              dict(**meta,domain="climate",endpoint=name,metric="variance",reference=v0,target=v1,delta=v1-v0)])
    for k,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
        a,b=float(w0@Y0[:,k]),float(w1@Y1[:,k])
        out["signed"].append(dict(**meta,domain="trait",endpoint=tr,metric=lev,reference=a,target=b,delta=b-a))
    for k,tr in enumerate(TRAITS):
        a,b=y0[:,k],y1[:,k]
        v0=float(w0@((a-w0@a)**2));v1=float(w1@((b-w1@b)**2))
        out["signed"].append(dict(**meta,domain="trait",endpoint=tr,metric="variance",reference=v0,target=v1,delta=v1-v0))

def overlap(meta,a,b,spaces,w0,w1,U,out):
    for space,y in spaces.items():
        try:
            g=U.geometry(U.hdr(y[a],w0),U.hdr(y[b],w1))
            out["overlap"].append(dict(**meta,space=space,status="descriptive",**g))
        except ValueError as e:
            if "lattice memory gate" not in str(e):raise
            out["overlap"].append(dict(**meta,space=space,status="lattice_memory_gate"))

def pair(sp,dist,comparison,aid,bid,a,b,x,y,Y,u,fold,spaces,cut,U,G,out):
    base=dict(species=sp,distance_km=dist,comparison=comparison,reference_component=aid,target_component=bid)
    assert len(np.intersect1d(a,b))==0
    na,nb=len(a),len(b)
    ua,ub=len(np.unique(u[a])),len(np.unique(u[b]))
    ok=min(na,nb)>=100 and min(ua,ub)>=20
    sr=dict(**base,reference_records=na,target_records=nb,reference_observers=ua,target_observers=ub,
        status="descriptive" if ok else "insufficient_support",depth16_available=False)
    if not ok:
        out["pair_support"].append(sr);return
    for mode in ("record","observer"):
        w0,w1=wgt(u[a],mode),wgt(u[b],mode)
        meta=dict(**base,weight=mode)
        signed(meta,x[a],x[b],Y[a],Y[b],y[a],y[b],w0,w1,out)
        overlap(meta,a,b,spaces,w0,w1,U,out)
        conditional(meta,x[a],x[b],Y[a],Y[b],w0,w1,cut,G,out)
    if dist==500:
        g0,g1=U.group(a,u,fold),U.group(b,u,fold)
        meta=dict(species=sp,comparison=comparison,scale=str(dist),region=aid+"__"+bid,continent="all")
        ds=U.depth_draws(sp,meta,g0,g1)
        if ds is not None:
            sr["depth16_available"]=True
            for draw,(aa,bb) in enumerate(ds):
                w=np.full(16,1/16)
                mm=dict(**base,weight="depth16",draw=draw)
                signed(mm,x[aa],x[bb],Y[aa],Y[bb],y[aa],y[bb],w,w,out)
                overlap(mm,aa,bb,spaces,w,w,U,out)
    out["pair_support"].append(sr)

def profiles(sp,dist,groups,x,Y,u,out):
    for gid,ix in groups.items():
        for mode in ("record","observer"):
            w=wgt(u[ix],mode)
            b,rank,cond=coefficients(x[ix],Y[ix],w)
            for j,(tr,lev) in enumerate((t,l) for t in TRAITS for l in LEVELS):
                out["partial"].append(dict(species=sp,distance_km=dist,component=gid,weight=mode,
                    trait=tr,level=lev,status="descriptive" if b is not None else "rank_or_condition_failure",
                    rank=rank,condition=cond,**{name:float(b[k,j]) if b is not None else np.nan
                        for k,name in enumerate(("intercept",)+AXES)}))

def self_test():
    # Pacific antimeridian is contiguous; two far regions remain disjoint.
    lat=np.array([0.,0.,0.,0.,40.,40.])
    lon=np.array([179.8,-179.8,178.,175.,-100.,-100.])
    a,_=occupied_components(lat,lon,500)
    assert len(np.unique(a))==2 and len(np.unique(a[:4]))==1 and a[4]==a[5]!=a[0]
    b,_=occupied_components(lat,lon,250)
    assert len(np.unique(b))>=2
    rng=np.random.default_rng(390)
    X=rng.normal(size=(80,5));beta=rng.normal(size=(6,12))
    y=np.column_stack((np.ones(80),X))@beta
    u=np.repeat(np.arange(40),2);w=wgt(u,"observer")
    q,rank,cond=coefficients(X,y,w)
    np.testing.assert_allclose(q,beta,atol=TOL)
    np.testing.assert_allclose(w.sum(),1.,atol=TOL)
    cut=np.array([[-1.,-1.,-1.],[1.,1.,1.]])
    e=endpoints(rng.normal(size=(80,3)),cut)
    for j in range(3):np.testing.assert_allclose(e[:,4*j+1:4*j+4].sum(1),1)
    print("PASS spherical graph, antimeridian, exclusive components, weights and endpoint identities",flush=True)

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
    out={k:[] for k in ("coverage","components","pair_support","signed","overlap","conditional","partial","replay")}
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
            profiles(sp,dist,{**ng,**ig},x,Y,u,out)
            def compare(typ,aid,bid,a,b):
                pair(sp,dist,typ,aid,bid,a,b,x,y,Y,u,fold,spaces,cut,U,G,out)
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
    sizes={}
    for k,v in out.items():
        d=pd.DataFrame(v)
        assert not set(d)&{"obs_id","user_id","latitude","longitude","siteid","cell_id","pixel_id"}
        d.to_csv(OUT/(k+".csv"),index=False);sizes[k]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,aggregate_only=True,
        rows=sizes,geographic_cell_degrees=.5,link_distances_km=list(DISTANCES),
        max_replay_error=max(r["max_error"] for r in out["replay"]),source_free_tests="PASS",
        PR273_SHA256=SHA273,PR218_SHA256=SHA218,observed_geographic_components=True,
        not_independent_introduction_events=True),indent=2,allow_nan=False)+"\n")
    print(json.dumps(sizes),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
