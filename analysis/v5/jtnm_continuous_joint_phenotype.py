"""Continuous joint floral repertoire x climate directional budget.
Fixed original kernel; exact 4D streaming, 6D numerical integration.
Aggregate-only. No causal inference or new model fit.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from analysis.v5 import part2_continuous_multivariate_climate_transport as M
P,Q,L=M.P,M.Q,M.L
A,D,N,T,F,R=M.A,M.D,M.N,M.T,M.F,M.R
STEP,H,TOL=M.STEP,M.H,M.TOL
OUT=A.ROOT/"continuous_joint_phenotype_climate"
NS=32768
RAD=int(4*H/STEP+.5)
OFF=np.arange(-RAD,RAD+1)
GAUSS=np.exp(-.5*(OFF/(H/STEP))**2);GAUSS/=GAUSS.sum()
EPS=float(np.sqrt(np.log(2*18/.05)/(2*NS)))
DOMAINS=("chelsa_bio15","annual_PC3")
KEY=["species","background","adjustment","weight"]
close=M.close
tv=M.tv

def loadzip(name,sha,member,n):
    f=A.ROOT/"private"/name
    assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
    with ZipFile(f) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE" and r["source"]==161089
        d=pd.read_csv(z.open(member+".csv"))
        assert len(d)==n
        return d

def grids(x,y):
    return [Q.grid_for(x[:,k],y[:,k]) for k in range(x.shape[1])]

def lookup(grid,a):
    idx=np.asarray(a,dtype=np.int64)-np.array([g[0] for g in grid])
    return np.ravel_multi_index(idx.T,tuple(len(g) for g in grid))

def adjoint(obj,ratio,w):
    field=gaussian_filter(np.asarray(ratio).reshape(obj.shape),H/STEP,
                          mode="constant",truncate=4.).ravel()
    result=np.zeros_like(w)
    for idx,fac in obj.parts:result+=fac*field[idx]
    assert result.min()>=-TOL and result.max()<=1+TOL
    result*=w
    close(result.sum(),ratio@obj.smooth(w))
    return result

def ratio(a,m):
    return np.divide(m,a,out=np.zeros_like(a),where=a>0)

def budget(x,y,p,q,a,b,f,g,w,v):
    m=np.minimum(p,q);alpha=float(m.sum())
    r0,r1=ratio(p,m),ratio(q,m)
    u0,u1=adjoint(x,r0,w),adjoint(y,r1,v)
    s0,s1=a.smooth(u0),b.smooth(u1)
    close([s0.sum(),s1.sum()],alpha)
    event=g>f;d=tv(f,g);s=tv(s0,s1);gain=float((s1-s0)[event].sum())
    close(float((g-f)[event].sum()),d)
    assert abs(gain)<=s+TOL
    return dict(alpha=alpha,D=d,S=s,G=gain,X=d-gain),r0,r1,s0,s1

def kernel_values(d):
    return np.where(np.abs(d)<=RAD,GAUSS[np.clip(d+RAD,0,2*RAD)],0.)

class PointEvaluator:
    """Exact mass at selected lattice nodes; search only complete kernel support."""
    def __init__(self,x,w):
        self.pos=np.asarray(x,float)/STEP
        self.base=np.floor(self.pos).astype(np.int64)
        self.frac=self.pos-self.base
        self.w=w
        self.tree=cKDTree(self.pos)
    def mass(self,points):
        out=np.zeros(len(points))
        # Small batches bound memory even when many observations overlap.
        for start in range(0,len(points),8):
            end=min(start+8,len(points));z=points[start:end]
            ids=self.tree.query_ball_point(z,RAD+1+1e-10,p=np.inf,return_sorted=False)
            for j,ind in enumerate(ids):
                if len(ind):
                    idx=np.asarray(ind,dtype=np.int64)
                    d=z[j]-self.base[idx]
                    f=self.frac[idx]
                    k=np.prod((1-f)*kernel_values(d)+f*kernel_values(d-1),axis=1)
                    out[start+j]=self.w[idx]@k
        return out

def sample(x,y,w,v,n,seed):
    rng=np.random.default_rng(seed)
    # Sampling the quadrature masses exactly, not the untruncated continuous Gaussian.
    a=np.vstack((x,y))/STEP
    prob=np.r_[w,v]*.5;close(prob.sum(),1.)
    idx=rng.choice(len(prob),size=n,p=prob/prob.sum())
    b=np.floor(a[idx]).astype(np.int64);f=a[idx]-b
    return b+(rng.random(b.shape)<f)+rng.choice(OFF,size=b.shape,p=GAUSS)

def integrate_mc(x,y,t,z,w,v,eg,tg,fr,rr,seed,n=NS):
    p0,p1=np.column_stack((x,t)),np.column_stack((y,z))
    points=sample(p0,p1,w,v,n,seed)
    # Repeated sampled nodes have identical masses; avoid repeated evaluation.
    nodes,inv=np.unique(points,axis=0,return_inverse=True)
    a=PointEvaluator(p0,w).mass(nodes)[inv]
    b=PointEvaluator(p1,v).mass(nodes)[inv]
    den=a+b;assert np.all(den>0)
    ei=lookup(eg,points[:,:x.shape[1]]);ti=lookup(tg,points[:,x.shape[1]:])
    h=np.column_stack((np.abs(b-a)/den,
        np.abs(fr[1][ei]*b-fr[0][ei]*a)/den,
        np.abs(rr[1][ti]*b-rr[0][ti]*a)/den))
    assert np.isfinite(h).all() and h.min()>=0 and h.max()<=1+TOL
    return h.mean(0),h.std(0,ddof=1)/np.sqrt(n)

def integrate_exact(x,y,w,v,eg,a,b,fr,rr,f,g):
    assert x.shape[1]==y.shape[1]==1
    k=Q.kernel(x[:,0],eg[0])*w[:,None];l=Q.kernel(y[:,0],eg[0])*v[:,None]
    s=np.zeros_like(f);t=np.zeros_like(g);out=np.zeros(3)
    for j in range(k.shape[1]):
        u=a.smooth(k[:,j]);z=b.smooth(l[:,j])
        close([u.sum(),z.sum()],[k[:,j].sum(),l[:,j].sum()])
        s+=u;t+=z
        out+=np.array([tv(u,z),tv(fr[0][j]*u,fr[1][j]*z),
                      tv(rr[0]*u,rr[1]*z)])
    close(s,f);close(t,g)
    return out,np.zeros(3)

def compare(x,y,t,z,w,v,seed,exact=False,mc_n=NS):
    eg,tg=grids(x,y),grids(t,z)
    a,b=M.ClimateGrid(t,tg),M.ClimateGrid(z,tg)
    e,i=M.ClimateGrid(x,eg),M.ClimateGrid(y,eg)
    f,g=a.smooth(w),b.smooth(v);p,q=e.smooth(w),i.smooth(v)
    forward,r0,r1,s0,s1=budget(e,i,p,q,a,b,f,g,w,v)
    reverse,u0,u1,k0,k1=budget(a,b,f,g,e,i,p,q,w,v)
    if exact:est,se=integrate_exact(x,y,w,v,eg,a,b,(r0,r1),(u0,u1),f,g)
    else:est,se=integrate_mc(x,y,t,z,w,v,eg,tg,(r0,r1),(u0,u1),seed,mc_n)
    return dict(forward=forward,reverse=reverse,est=est,se=se,
                climate_grid_cells=e.size,trait_grid_cells=a.size,
                trait_grid=tg,common_trait=(s0,s1),trait_marginal=(f,g),
                exact=exact)

def projected(arr,grid,j):
    axes=tuple(i for i in range(len(grid)) if i!=j)
    return arr.reshape(tuple(len(k) for k in grid)).sum(axis=axes)

def check_scalar(result,ref):
    m=result["forward"]["alpha"];tg=result["trait_grid"];f,g=result["trait_marginal"];p,q=result["common_trait"]
    close(ref.climate_common_mass.to_numpy(),m)
    for j,name in enumerate(("chroma","angle","outline")):
        row=ref.loc[name];a,b=projected(f,tg,j),projected(g,tg,j);s,t=projected(p,tg,j)/m,projected(q,tg,j)/m
        xx=tg[j]*STEP
        close([tv(a,b),tv(s,t),xx@a,xx@b,xx@s,xx@t],
              [row.trait_TV,row.common_climate_trait_TV,row.native_trait_mean,row.introduced_trait_mean,
               row.common_climate_native_trait_mean,row.common_climate_intro_trait_mean])
    return float(m*ref.common_mean_conditional_trait_TV.max()),float(m*ref.common_climate_trait_TV.max())

def summarize(meta,result,ref,joint_ref):
    fr,rr=result["forward"],result["reverse"];est,se=result["est"],result["se"];exact=result["exact"]
    c_scalar,s_scalar=check_scalar(result,ref)
    close(rr["alpha"],joint_ref.common_mass)
    close(fr["D"],joint_ref.trait_TV)
    assert fr["S"]+TOL>=s_scalar
    # Conservative simultaneous numerical integration bounds; never pretend
    # these are biological uncertainty intervals or exact 6D distances.
    eps=0. if exact else EPS
    jlo,jhi=max(0.,est[0]-eps),min(1.,est[0]+eps)
    cflo,cfhi=max(0.,est[1]-eps),min(1.,est[1]+eps)
    crlo,crhi=max(0.,est[2]-eps),min(1.,est[2]+eps)
    jl=max(fr["D"],rr["D"]);cl=max(fr["S"],c_scalar);rl=rr["S"]
    ok=(jhi+TOL>=jl and jlo<=min(1.,rr["D"]+cfhi,fr["D"]+crhi)+TOL
        and cfhi+TOL>=cl and cflo<=fr["alpha"]+TOL
        and crhi+TOL>=rl and crlo<=rr["alpha"]+TOL)
    if exact:assert ok
    row=dict(**meta,status="COMPLETE" if ok else "NUMERICAL_INTERVAL_CONSTRAINT_FLAG",
             integration="exact_slices" if exact else "fixed_mixture_MC",numerical_draws=0 if exact else NS,
             simultaneous_numeric_halfwidth=eps,climate_grid_cells=result["climate_grid_cells"],
             trait_grid_cells=result["trait_grid_cells"],joint_TV=float(est[0]),joint_TV_MC_SE=float(se[0]),
             joint_TV_numeric_lower=jlo,joint_TV_numeric_upper=jhi,
             joint_TV_deterministic_lower=jl,
             max_scalar_forward_C=c_scalar,max_scalar_forward_S=s_scalar,
             joint_forward_S_minus_max_scalar=fr["S"]-s_scalar,
             joint_forward_C_minus_max_scalar=float(est[1]-c_scalar))
    for prefix,r,k,lo,hi in (("forward",fr,1,cflo,cfhi),("reverse",rr,2,crlo,crhi)):
        row.update({prefix+"_"+key:val for key,val in r.items()})
        c=float(est[k]);s=r["S"];g=r["G"]
        row.update({prefix+"_C":c,prefix+"_C_MC_SE":float(se[k]),prefix+"_C_numeric_lower":lo,
             prefix+"_C_numeric_upper":hi,prefix+"_C_deterministic_lower":cl if k==1 else rl,
             prefix+"_C_deterministic_upper":r["alpha"],
             prefix+"_cancellation":c-s,prefix+"_misalignment":s-g,
             prefix+"_alignment_ratio":g/c if c>0 else None,
             prefix+"_conditional_TV":c/r["alpha"] if r["alpha"]>0 else None,
             prefix+"_pooled_TV":s/r["alpha"] if r["alpha"]>0 else None})
        close(r["D"],c-(c-s)-(s-g)+r["X"])
    return row

def evaluate(meta,x,z,y,t,w,v,e0,e1,old,out):
    single,multi,joint=old
    k=tuple(meta[k] for k in KEY)
    for domain in DOMAINS:
        key=dict(**meta,climate_domain=domain)
        a,b=(e0,e1) if domain=="annual_PC3" else (x[:,[M.AXES.index(domain)]],z[:,[M.AXES.index(domain)]])
        seed=int.from_bytes(hashlib.sha256(repr(k+(domain,)).encode()).digest()[:8],"little")
        try:r=compare(a,b,y,t,w,v,seed,exact=domain!="annual_PC3")
        except ValueError as exc:
            if str(exc)!="climate_lattice_memory_gate":raise
            out.append(dict(**key,status="MEMORY_GATE"));continue
        ref=(multi if domain=="annual_PC3" else single).loc[k+(domain,)].set_index("projection")
        out.append(summarize(key,r,ref,joint.loc[k]))
        print("JOINT_RESULT",json.dumps(out[-1],allow_nan=False),flush=True)

def selftest():
    # Exact slice comparison against independent dense 4D product-kernel summation.
    rng=np.random.default_rng(617);n=18;m=20
    x=rng.normal(0,.25,(n,1));y=rng.normal(.1,.25,(m,1))
    t=rng.normal(0,.25,(n,3));z=rng.normal(.1,.25,(m,3))
    w=np.ones(n)/n;v=np.ones(m)/m
    res=compare(x,y,t,z,w,v,9,exact=True)
    eg,tg=grids(x,y),grids(t,z);gg=eg+tg
    # Direct independent dense product-kernel sums on this small grid.
    def dense(x,t,w):
        a=np.column_stack((x,t));j=Q.kernel(a[:,0],gg[0])
        for k in range(1,a.shape[1]):
            j=(j[:,:,None]*Q.kernel(a[:,k],gg[k])[:,None,:]).reshape(len(a),-1)
        return (w@j).reshape(len(eg[0]),-1)
    a,b=dense(x,t,w),dense(y,z,v)
    p,q=a.sum(1),b.sum(1);f,g=a.sum(0),b.sum(0)
    m0=np.minimum(p,q);m1=np.minimum(f,g)
    r0,r1=ratio(p,m0),ratio(q,m0);u0,u1=ratio(f,m1),ratio(g,m1)
    want=np.array([tv(a,b),tv(r0[:,None]*a,r1[:,None]*b),tv(u0[None,:]*a,u1[None,:]*b)])
    close(res["est"],want)
    close(res["forward"]["S"],tv(r0@a,r1@b))
    close(res["reverse"]["S"],tv(a@u0,b@u1))
    same=compare(x,x,t,t,w,w,9,exact=True);close(same["est"],0.)
    # 6D pointwise exactness versus independent direct kernel sums.
    x6=rng.normal(0,.6,(31,6));y6=rng.normal(.2,.6,(35,6))
    w6=np.ones(len(x6))/len(x6);v6=np.ones(len(y6))/len(y6)
    nodes=sample(x6,y6,w6,v6,256,2)
    def direct(a,w,pts):
        gg=grids(a,a);out=[]
        for pt in pts:
            val=np.ones(len(a))
            for j in range(a.shape[1]):
                hits=np.flatnonzero(gg[j]==pt[j])
                if not len(hits):val*=0;continue
                val*=Q.kernel(a[:,j],gg[j])[:,hits[0]]
            out.append(w@val)
        return out
    close(PointEvaluator(x6,w6).mass(nodes),direct(x6,w6,nodes))
    # Monte Carlo of the already-exact 4D synthetic case.
    mc=compare(x,y,t,z,w,v,123,exact=False,mc_n=8192)
    assert np.max(np.abs(mc["est"]-want))<.06
    # Same one-way trait marginals, opposite pairings.
    a=np.diag([.5,.5]);b=np.fliplr(a)
    close(tv(a.sum(0),b.sum(0)),0.);close(tv(a,b),1.)
    print("PASS exact dense/slice joint densities, both adjoints, 6D kernel evaluation and numerical integral",flush=True)

def main():
    single=loadzip("continuous_location_reference.zip","f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910","summary",90).rename(columns={"climate_axis":"climate_domain"})
    multi=loadzip("continuous_multivariate_reference.zip","ec5ff74b2b505a79d1a740aac68723d9fe9782d7278b1d5ad2e5128158eaf488","summary",198)
    joint=loadzip("continuous_geographic_reference.zip","b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e","summary",40)
    joint=joint[(joint.projection=="joint")&(joint.adjustment!="raw")].set_index(KEY)
    assert len(joint)==6 and joint.index.is_unique
    old=(single.set_index(KEY+["climate_domain"]),multi.set_index(KEY+["climate_domain"]),joint)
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
    assert total==161089 and len(out)==12
    d=pd.DataFrame(out);assert not d.duplicated(KEY+["climate_domain"]).any()
    assert not set(d)&{"obs_id","user_id","latitude","longitude","tdwg1","tdwg_level3_code"}
    OUT.mkdir(parents=True,exist_ok=False);d.to_csv(OUT/"summary.csv",index=False)
    r=dict(status="COMPLETE",source=total,rows=len(d),completed=int(d.status.eq("COMPLETE").sum()),
           numerical_flags=int(d.status.eq("NUMERICAL_INTERVAL_CONSTRAINT_FLAG").sum()),
           memory_gates=int(d.status.eq("MEMORY_GATE").sum()),MC_draws=NS,numeric_halfwidth=EPS,
           aggregate_only=True,record_only=True,continuous=True,annual_only=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2)+"\n");print("JOINT_RECEIPT",json.dumps(r),flush=True)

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
