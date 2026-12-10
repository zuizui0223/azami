"""Continuous phenotype-conditioned observed climatic occupancy, fixed B design.
No morph classes, geographic trait aggregation, outcome-dependent tuning or causal claims.
"""
import sys
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter,map_coordinates
from analysis.v5 import part2_unconditioned_niche_phenotype as U

G,S,T,R,F,A,N=U.G,U.S,U.T,U.R,U.F,U.A,U.N
OUT=A.ROOT/"part2_phenotype_conditioned_climate"
SUBS,LABELS=G.SUBS,G.LABELS
MODES=G.MODES
DOMAINS=("annual5","annual3","flowering3")
AXES=(tuple(str(v) for v in A.AXES),("PC1","PC2","PC3"),
      ("observation_month_prec","observation_month_srad","previous_month_tmax"))
PRED_DOMAINS=(("annual5",slice(0,5)),("flowering3",slice(5,8)))
LIMIT=30000000

def bounds(y):
    b=np.floor(y/G.STEP).astype(np.int64)
    pad=int(np.ceil(4*G.H/G.STEP))+1
    return b.min(0)-pad,b.max(0)+pad+2

def project(a,q):
    dims=tuple(k for k in range(3) if k not in q)
    return a.sum(axis=dims) if dims else a

class Lattice:
    def __init__(self,y,w,extent=None):
        assert y.shape[1]==3 and len(y)==len(w) and len(y)>0
        self.lo,self.hi=bounds(y) if extent is None else extent
        self.shape=tuple(self.hi-self.lo)
        if np.prod(self.shape,dtype=np.int64)>LIMIT:
            raise ValueError("phenotype lattice memory gate")
        self.w=np.asarray(w,float)/np.sum(w)
        v=y/G.STEP;b=np.floor(v).astype(np.int64);f=v-b
        self.parts=[]
        for o in product((0,1),repeat=3):
            a=np.array(o);ind=b+a-self.lo
            k=np.ravel_multi_index(ind.T,self.shape)
            factor=np.prod(np.where(a,f,1-f),axis=1)
            self.parts.append((k,factor))
        self.p=self.smooth(np.ones(len(y)))
        np.testing.assert_allclose(self.p.sum(),1.,atol=1e-8)
        self.marg=[project(self.p,q) for q in SUBS]
        for p in self.marg:
            np.testing.assert_allclose(p.sum(),1.,atol=1e-8)
    def smooth(self,value):
        x=np.zeros(self.shape,float)
        flat=x.ravel()
        v=self.w*np.asarray(value,float)
        for k,factor in self.parts:
            np.add.at(flat,k,v*factor)
        # Same deposition and smoothing as the completed Part I/II TPD runs.
        gaussian_filter(x,sigma=G.H/G.STEP,output=x,mode="constant",truncate=4.)
        return x
    def evaluate(self,a,y,q):
        x=(y[:,list(q)]/G.STEP-self.lo[list(q)]).T
        return map_coordinates(a,x,order=1,mode="constant",cval=0.,prefilter=False)

def decomposition(lattice,x):
    """Diagonal law of total covariance; trace summed separately.
    Z is the smoothed feature-space lattice draw, not a biological morph."""
    w=lattice.w
    xc=x-w@x
    total=w@(xc*xc)
    between=np.zeros((len(SUBS),x.shape[1]))
    within=np.zeros_like(between)
    for j in range(x.shape[1]):
        m=lattice.smooth(xc[:,j])
        s=lattice.smooth(xc[:,j]**2)
        np.testing.assert_allclose(m.sum(),0.,atol=1e-8)
        np.testing.assert_allclose(s.sum(),total[j],rtol=1e-8,atol=1e-9)
        for k,q in enumerate(SUBS):
            p=lattice.marg[k];z=project(m,q);v=project(s,q)
            good=p>0
            b=float(np.sum(z[good]*(z[good]/p[good])))
            a=float(np.sum(v[good]-z[good]*(z[good]/p[good])))
            assert a>=-1e-8 and b>=-1e-8
            between[k,j]=max(0.,b);within[k,j]=max(0.,a)
        del m,s
    np.testing.assert_allclose(within+between,np.broadcast_to(total,between.shape),rtol=1e-8,atol=1e-8)
    for j,q in enumerate(SUBS):
        for k,t in enumerate(SUBS):
            if set(q)<set(t):assert np.all(between[j]<=between[k]+1e-8)
    return total,within,between

def observer_fold(frame):
    names,inv=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
    return np.array([S.M.fold(v) for v in names],int)[inv]

def descriptives(sp,ra,frame,y,spaces,extent,out):
    u=frame.user_id.astype(str).to_numpy()
    scopes=[("all",np.ones(len(frame),bool))]
    if ra=="introduced":
        north=frame.latitude.to_numpy()>=0
        scopes.extend([("north",north),("south",~north)])
    for scope,keep in scopes:
        us=u[keep];n=int(keep.sum());no=len(np.unique(us))
        meta=dict(species=sp,range_state=ra,scope=scope,records=n,observers=no,
                  blocks=len(np.unique(R.block(frame.loc[keep]))))
        for mode in MODES:
            status="descriptive" if n>=20 and no>=10 else "insufficient_support"
            q=dict(**meta,weight=mode,status=status)
            if status=="descriptive":
                try:
                    w=G.weight(us,mode)
                    L=Lattice(y[keep],w,extent)
                    for domain,x,axisnames in zip(DOMAINS,spaces,AXES):
                        tot,wi,be=decomposition(L,x[keep])
                        assert len(tot)==len(axisnames)
                        for k,label in enumerate(LABELS):
                            for j,name in enumerate((*axisnames,"trace")):
                                a=float(tot[j]) if j<len(tot) else float(tot.sum())
                                b=float(wi[k,j]) if j<len(tot) else float(wi[k].sum())
                                c=float(be[k,j]) if j<len(tot) else float(be[k].sum())
                                out["variance"].append(dict(**meta,weight=mode,domain=domain,
                                     subset=label,axis=name,total=a,within=b,between=c,
                                     within_fraction=b/a if a>0 else np.nan,
                                     between_fraction=c/a if a>0 else np.nan))
                    del L
                except ValueError as e:
                    if "lattice memory gate" not in str(e):raise
                    q["status"]="lattice_memory_gate"
            out["partition_support"].append(q)
    print(sp,ra,"continuous moment partition complete",flush=True)

def standardized(a,b,w):
    mu=w@a;sd=np.sqrt(w@((a-mu)**2))
    if not np.isfinite(sd).all() or (sd<1e-9).any():
        raise ValueError("constant training axis")
    return (a-mu)/sd,(b-mu)/sd

def predict(yt,yq,xt,xq,w):
    """One fixed conditional-mean estimator; abstain outside joint training HDR.
    No target climate enters support selection or fitting."""
    y,z=standardized(yt,yq,w)
    x,t=standardized(xt,xq,w)
    L=Lattice(y,w)
    p=L.p;v=np.sort(p.ravel())[::-1];cut=float(v[np.searchsorted(np.cumsum(v),.95)])
    assert cut>0
    den=[L.evaluate(p,z,q) for p,q in zip(L.marg,SUBS)]
    ok=den[-1]>=cut
    for d in den:
        assert (d[ok]>0).all()
    base=t*t
    loss=np.broadcast_to(base[:,None,:],(len(t),len(SUBS),t.shape[1])).copy()
    for j in range(x.shape[1]):
        m=L.smooth(x[:,j])
        np.testing.assert_allclose(m.sum(),0.,atol=1e-8)
        for k,q in enumerate(SUBS):
            num=L.evaluate(project(m,q),z,q)
            # Outside joint trait support, use precisely the no-trait mean.
            pred=np.zeros(len(t));pred[ok]=num[ok]/den[k][ok]
            loss[:,k,j]=(t[:,j]-pred)**2
    assert np.isfinite(base).all() and np.isfinite(loss).all()
    np.testing.assert_allclose(loss[~ok],np.broadcast_to(base[~ok,None,:],loss[~ok].shape),atol=1e-12)
    return base,loss,ok

def scores(meta,u,bl,target,evaluated,supported,base,loss,mode,out):
    # Both endpoints use identical held-out observations and test weights.
    for scope,keep in (("all_evaluated_fallback",target&evaluated),
                       ("joint_HDR_supported",target&evaluated&supported)):
        n=int(keep.sum());no=len(np.unique(u[keep]));nb=len(np.unique(bl[keep]))
        status="descriptive" if n>=20 and no>=10 else "insufficient_support"
        if status=="descriptive" and nb<8:status="limited_spatial_replication"
        if n:
            w=G.weight(u[keep],mode)
            b=w@base[keep];q=np.einsum("n,nkj->kj",w,loss[keep])
        else:
            b=np.full(8,np.nan);q=np.full((len(SUBS),8),np.nan)
        for domain,sl in PRED_DOMAINS:
            b0=float(b[sl].mean())
            for k,label in enumerate(LABELS):
                v=float(q[k,sl].mean())
                out.append(dict(**meta,weight=mode,evaluation=scope,domain=domain,subset=label,
                     target_records=int(target.sum()),evaluated_records=int((target&evaluated).sum()),
                     supported_records=int((target&evaluated&supported).sum()),
                     scored_records=n,scored_observers=no,scored_blocks=nb,status=status,
                     baseline_MSE=b0,conditional_MSE=v,gain=b0-v,
                     relative_gain=(b0-v)/b0 if np.isfinite(b0) and b0>0 else np.nan))

def validation(sp,ra,frame,y,x,out):
    u=frame.user_id.astype(str).to_numpy()
    geo=G.coords(frame);bl=R.block(frame)
    W=S.FD.W
    np.testing.assert_array_equal(bl,W.block(geo))
    folds=W.folds(geo);hf=observer_fold(frame)
    n=len(frame)
    for mode in MODES:
        evaluated=np.zeros(n,bool);supported=np.zeros(n,bool)
        base=np.full((n,x.shape[1]),np.nan)
        loss=np.full((n,len(SUBS),x.shape[1]),np.nan)
        for k in range(3):
            for h in range(2):
                tr=(folds!=k)&(hf!=h);te=(folds==k)&(hf==h)
                assert not np.intersect1d(bl[tr],bl[te]).size
                assert not np.intersect1d(u[tr],u[te]).size
                nt=int(tr.sum());no=len(np.unique(u[tr]));nb=len(np.unique(bl[tr]))
                meta=dict(species=sp,range_state=ra,fold=k,observer_half=h)
                row=dict(**meta,weight=mode,training_records=nt,training_observers=no,
                    training_blocks=nb,target_records=int(te.sum()),target_observers=len(np.unique(u[te])),
                    target_blocks=len(np.unique(bl[te])),supported_records=0,status="insufficient_training_or_target")
                if nt>=40 and no>=16 and nb>=2 and te.any():
                    try:
                        w=G.weight(u[tr],mode)
                        a,b,c=predict(y[tr],y[te],x[tr],x[te],w)
                        assert not evaluated[te].any()
                        evaluated[te]=True;supported[te]=c;base[te]=a;loss[te]=b
                        row.update(supported_records=int(c.sum()),status="evaluated")
                    except ValueError as e:
                        if "lattice memory gate" not in str(e) and "constant training axis" not in str(e):raise
                        row["status"]=str(e)
                out["validation_support"].append(row)
                scores(meta,u,bl,te,evaluated,supported,base,loss,mode,out["heldout_scores"])
        scores(dict(species=sp,range_state=ra,fold=-1,observer_half=-1),u,bl,
               np.ones(n,bool),evaluated,supported,base,loss,mode,out["heldout_scores"])
    print(sp,ra,"observer and spatial fold diagnostic complete",flush=True)

def species(sp,sn,si,x,t,out):
    frame=pd.concat((sn,si),ignore_index=True);n=len(sn)
    y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    a,b,expl=U.pca3(x,t)
    raw,_=S.B.exposure(frame);assert np.isfinite(raw).all()
    s,u=F.zscale(raw[:n],raw[n:])
    ext=bounds(np.vstack((y,z)))
    out["cohort"].append(dict(species=sp,native=n,introduced=len(si),
        annual_PC3_fraction=expl,lattice_cells=int(np.prod(ext[1]-ext[0],dtype=np.int64))))
    for ra,g,yy,spaces in (("native",sn,y,(x,a,s)),("introduced",si,z,(t,b,u))):
        descriptives(sp,ra,g,yy,spaces,ext,out)
        validation(sp,ra,g,yy,np.column_stack((spaces[0],spaces[2])),out)

def self_test():
    rng=np.random.default_rng(6)
    y=rng.normal(size=(120,3));w=np.ones(len(y))/len(y)
    L=Lattice(y,w)
    p=G.lattice(y,w)[-1][2]
    np.testing.assert_allclose(L.p,p,atol=1e-12)
    x=np.column_stack((y[:,0],np.ones(len(y)),rng.normal(size=len(y))))
    t,a,b=decomposition(L,x)
    assert b[0,0]/t[0]>.5
    np.testing.assert_allclose(a[:,1]+b[:,1],0.,atol=1e-10)
    yt=rng.normal(size=(200,3));yq=rng.normal(size=(40,3))
    xt=np.column_stack([yt[:,0]*(j+1)+.2*yt[:,1] for j in range(8)])
    xq=np.column_stack([yq[:,0]*(j+1)+.2*yq[:,1] for j in range(8)])
    base,loss,ok=predict(yt,yq,xt,xq,np.ones(len(yt))/len(yt))
    assert ok.any() and loss[ok,-1].mean()<base[ok].mean()
    print("PASS probability-moment conservation, nested projections and fixed held-out conditional means",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    # Only the existing source and label replay uses historical geographic cells.
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("cohort","partition_support","variance","validation_support","heldout_scores")}
    total=0
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        total+=len(sn)+len(si);species(sp,sn,si,x,t,out)
        for k,v in out.items():
            q=pd.DataFrame(v)
            assert not set(q)&{"obs_id","user_id","latitude","longitude","coordinate","siteid"}
            q.to_csv(OUT/(k+".csv"),index=False)
    assert total==161089
    v=pd.DataFrame(out["variance"])
    np.testing.assert_allclose(v.total,v.within+v.between,rtol=1e-8,atol=1e-8)
    assert not v.duplicated(["species","range_state","scope","weight","domain","subset","axis"]).any()
    T.receipt("receipt",dict(status="COMPLETE",cohort=total,
        domains=DOMAINS,trait_subsets=LABELS,bandwidth=G.H,feature_quadrature=G.STEP,
        no_geographic_trait_aggregation=True,no_annual_core_selection=True,
        decomposition="smoothed phenotype-conditioned observed climate variance, not causal",
        validation="fixed 3 spatial folds x 2 observer halves, train-only scaling, joint trait HDR95 support, constant fallback",
        aggregate_only=True,no_pvalues=True))
    print(v[(v.scope=="all")&(v.axis=="trace")&(v.subset==LABELS[-1])].to_string(index=False),flush=True)
    s=pd.DataFrame(out["heldout_scores"])
    print(s[(s.fold==-1)&(s.subset==LABELS[-1])][["species","range_state","weight","evaluation","domain","scored_records","relative_gain","status"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
