"""Continuous multivariate climate-conditioned scalar phenotype transport.
Exact product KDE on fixed grids; stream phenotype slices; aggregate-only.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
from itertools import combinations,product
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from analysis.v5 import part2_continuous_climate_location_transport as L
P,Q=L.P,L.Q
A,D,N,T,F,R=L.A,L.D,L.N,L.T,L.F,L.R
STEP,H,TOL=L.STEP,L.H,L.TOL
AXES=L.AXES
PROJ=L.PROJ
OUT=A.ROOT/"continuous_multivariate_climate_transport"
MAX_CELLS=3_000_000
KEY=L.SKEY
DOMAINS=tuple(("+".join(AXES[k] for k in pair),pair) for pair in combinations(range(5),2))+(("annual_PC3",None),)

def close(a,b):np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)
def tv(a,b):return float(.5*np.abs(a-b).sum())
def ratio(a,b):return float(a/b) if b>0 else None

class ClimateGrid:
    def __init__(self,x,grids):
        self.shape=tuple(len(g) for g in grids)
        self.size=int(np.prod(self.shape,dtype=np.int64))
        if self.size>MAX_CELLS:raise ValueError("climate_lattice_memory_gate")
        z=x/STEP-np.array([g[0] for g in grids])
        base=np.floor(z).astype(np.int64);frac=z-base
        assert (base>=0).all() and (base+1<np.array(self.shape)).all()
        self.parts=[]
        for off in product((0,1),repeat=x.shape[1]):
            off=np.array(off)
            idx=np.ravel_multi_index((base+off).T,self.shape)
            fac=np.prod(np.where(off,frac,1-frac),axis=1)
            self.parts.append((idx,fac))
    def smooth(self,w):
        z=np.zeros(self.size,float)
        for idx,fac in self.parts:
            z+=np.bincount(idx,weights=w*fac,minlength=self.size)
        z=gaussian_filter(z.reshape(self.shape),H/STEP,mode="constant",truncate=4.).ravel()
        close(z.sum(),w.sum())
        assert z.min()>=0
        return z

def setup(x,z,w,v):
    grids=[Q.grid_for(x[:,k],z[:,k]) for k in range(x.shape[1])]
    a,b=ClimateGrid(x,grids),ClimateGrid(z,grids)
    p,q=a.smooth(w),b.smooth(v)
    for k in range(x.shape[1]):
        axes=tuple(j for j in range(x.shape[1]) if j!=k)
        close(p.reshape(a.shape).sum(axis=axes),Q.kernel(x[:,k],grids[k]).T@w)
        close(q.reshape(a.shape).sum(axis=axes),Q.kernel(z[:,k],grids[k]).T@v)
    return a,b,p,q,grids

def stream(a,b,p,q,t,y,w,v):
    gt=Q.grid_for(t,y);tt=gt*STEP
    kt=Q.kernel(t,gt)*w[:,None];ku=Q.kernel(y,gt)*v[:,None]
    f,g=kt.sum(0),ku.sum(0)
    cm=np.minimum(p,q);beta=float(cm.sum())
    if beta<=0:raise ValueError("no_common_climate_mass")
    # Scalar trait-slice fields; no full climate-by-trait array allocated.
    ncommon=np.zeros(len(gt));icommon=np.zeros(len(gt))
    cp=np.zeros_like(p);cq=np.zeros_like(q)
    ctv=0.
    floors={"positive":p>0,"represented":(p>0)&(p>=1e-4*p.max())}
    pred={k:np.zeros(len(gt)) for k in floors}
    actual={k:np.zeros(len(gt)) for k in floors}
    for j in range(len(gt)):
        n=a.smooth(kt[:,j]);i=b.smooth(ku[:,j])
        close(n.sum(),f[j]);close(i.sum(),g[j])
        cp+=n;cq+=i
        hn=np.divide(n,p,out=np.zeros_like(p),where=p>0)
        hi=np.divide(i,q,out=np.zeros_like(q),where=q>0)
        ncommon[j]=cm@hn/beta;icommon[j]=cm@hi/beta
        ctv+=float(cm@np.abs(hi-hn))/(2*beta)
        for name,ok in floors.items():
            pred[name][j]=q[ok]@hn[ok]
            actual[name][j]=i[ok].sum()
    close(cp,p);close(cq,q)
    close([f.sum(),g.sum(),ncommon.sum(),icommon.sum()],1.)
    shared=beta*(icommon-ncommon)
    excess=g-f-shared
    close(shared.sum(),0.);close(excess.sum(),0.)
    baseline=tv(f,g);event=g>f
    close((g-f)[event].sum(),baseline)
    common_tv=tv(ncommon,icommon)
    assert common_tv<=ctv+TOL
    result=dict(trait_common_mass=float(np.minimum(f,g).sum()),climate_common_mass=beta,
        trait_TV=baseline,common_climate_trait_TV=common_tv,common_mean_conditional_trait_TV=ctv,
        native_trait_mean=float(tt@f),introduced_trait_mean=float(tt@g),
        common_climate_native_trait_mean=float(tt@ncommon),common_climate_intro_trait_mean=float(tt@icommon),
        common_climate_trait_mean_shift=float(tt@(icommon-ncommon)),
        shared_gain_signed=float(shared[event].sum()),excess_gain_signed=float(excess[event].sum()),
        shared_trait_mean_contribution=float(tt@shared),excess_trait_mean_contribution=float(tt@excess))
    trans=[]
    for name,ok in floors.items():
        known=float(q[ok].sum());u=max(0.,1-known);pr=pred[name];act=actual[name]
        close([pr.sum(),act.sum()],known)
        lo=float(np.maximum(pr-g,0).sum());hi=min(1.,lo+u)
        actual_gain=float(g[event].sum());pr_gain=float(pr[event].sum())
        trans.append(dict(floor=name,supported_mass=known,missing_mass=u,
            residual_TV_lower=lo,residual_TV_upper=hi,
            residual_over_baseline_lower=ratio(lo,baseline),
            residual_over_baseline_upper=ratio(hi,baseline),
            supported_only_TV=tv(pr/known,act/known) if known>0 else None,
            supported_prediction_mean=float(tt@pr/known) if known>0 else None,
            supported_actual_mean=float(tt@act/known) if known>0 else None,
            actual_gain_mass=actual_gain,predicted_gain_lower=pr_gain,
            predicted_gain_upper=min(1.,pr_gain+u),
            gain_residual_lower=actual_gain-pr_gain-u,gain_residual_upper=actual_gain-pr_gain))
    return result,trans

def evaluate(meta,x,z,y,t,w,v,e0,e1,old,out):
    for domain,pair in DOMAINS:
        xx,zz=(e0,e1) if pair is None else (x[:,pair],z[:,pair])
        try:a,b,p,q,grids=setup(xx,zz,w,v)
        except ValueError as exc:
            if str(exc)!="climate_lattice_memory_gate":raise
            for tr in PROJ:out["summary"].append(dict(**meta,projection=tr,climate_domain=domain,status="climate_lattice_memory_gate"))
            continue
        beta=float(np.minimum(p,q).sum())
        if pair is not None:
            for j,k in enumerate(pair):
                ax=tuple(h for h in range(2) if h!=j)
                m0=p.reshape(a.shape).sum(axis=ax);m1=q.reshape(a.shape).sum(axis=ax)
                marg=float(np.minimum(m0,m1).sum())
                ref=old.loc[tuple(meta[k] for k in KEY[:-1])+("chroma",AXES[k])]
                close(marg,ref.climate_common_mass)
                assert beta<=marg+TOL
        for j,tr in enumerate(PROJ):
            key=dict(**meta,projection=tr,climate_domain=domain,climate_grid_cells=a.size)
            try:r,tables=stream(a,b,p,q,y[:,j],t[:,j],w,v)
            except ValueError as exc:
                if str(exc)!="no_common_climate_mass":raise
                out["summary"].append(dict(**key,status=str(exc),climate_common_mass=beta));continue
            ref=old.loc[tuple(meta[k] for k in KEY[:-1])+(tr,AXES[0])]
            close([r["trait_common_mass"],r["native_trait_mean"],r["introduced_trait_mean"],r["trait_TV"]],
                [ref.trait_common_mass,ref.native_trait_mean,ref.introduced_trait_mean,ref.trait_TV])
            close(r["climate_common_mass"],beta)
            out["summary"].append(dict(**key,status="COMPLETE",**r))
            out["transport"].extend(dict(**key,**d) for d in tables)
        print(meta["species"],meta["background"],domain,"complete",flush=True)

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

def selftest():
    rng=np.random.default_rng(71)
    for dim in (2,3):
        x=rng.normal(size=(60,dim));z=rng.normal(size=(70,dim))+.3
        t=x[:,0]+rng.normal(size=len(x));y=z[:,0]+rng.normal(size=len(z))+.2
        w=np.ones(len(x))/len(x);v=np.ones(len(z))/len(z)
        a,b,p,q,grids=setup(x,z,w,v)
        # Direct product kernel construction independent of multilinear lattice.
        for arr,wt,den,gr in ((x,w,p,grids),(z,v,q,grids)):
            k=Q.kernel(arr[:,0],gr[0])
            for j in range(1,dim):k=(k[:,:,None]*Q.kernel(arr[:,j],gr[j])[:,None,:]).reshape(len(arr),-1)
            close(k.T@wt,den)
        res,trans=stream(a,b,p,q,t,y,w,v)
        rr,ts=stream(a,a,p,p,t,t,w,w)
        close(rr["trait_TV"],0.);close(rr["common_climate_trait_TV"],0.)
        close(ts[0]["residual_TV_upper"],0.)
        gt=Q.grid_for(t,y);kt=Q.kernel(t,gt)*w[:,None];ku=Q.kernel(y,gt)*v[:,None]
        close(res["trait_TV"],tv(kt.sum(0),ku.sum(0)))
    print("PASS multivariate exact product marginals, streamed conditionals and identical-arm transport",flush=True)

def main():
    old,=L.readzip("continuous_location_reference.zip","f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910",["summary"])
    assert len(old)==90
    old=old.set_index(KEY+["climate_axis"]);assert old.index.is_unique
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
    total=0;out={k:[] for k in ("summary","transport")}
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,old,out)
    assert total==161089 and len(out["summary"])==198
    complete=sum(r["status"]=="COMPLETE" for r in out["summary"])
    assert len(out["transport"])==complete*2
    OUT.mkdir(parents=True,exist_ok=False)
    counts={}
    for name,rows in out.items():
        d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","tdwg1","tdwg_level3_code"}
        d.to_csv(OUT/(name+".csv"),index=False);counts[name]=len(d)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=total,rows=counts,completed_settings=complete,
        max_climate_cells=MAX_CELLS,continuous=True,annual_only=True,record_only=True,
        aggregate_only=True,no_pvalues=True,no_causal_inference=True),indent=2)+"\n")
    print("MULTIVARIATE_RECEIPT",json.dumps(counts),flush=True)
    for r in out["summary"]:print("MULTIVARIATE_SUMMARY",json.dumps(r),flush=True)
    for r in out["transport"]:print("MULTIVARIATE_TRANSPORT",json.dumps(r),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:selftest()
    else:main()
