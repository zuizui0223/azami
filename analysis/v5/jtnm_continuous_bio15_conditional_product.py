"""Exact conditional independent-product comparison on original BIO15 slices."""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import jtnm_continuous_joint_phenotype as J
P,Q,M=J.P,J.Q,J.M
A,D,N,T,F,R=J.A,J.D,J.N,J.T,J.F,J.R
KEY=J.KEY
close,tv=J.close,J.tv
TOL=J.TOL
OUT=A.ROOT/"continuous_bio15_conditional_product"
SHA="5607d7d0eb608195f425a0f01d84edde6d6e939db628770cdad8f2bed4460106"
TRAITS=("chroma","angle","outline")
PAIRS=((0,1),(0,2),(1,2))

def marg(h):
    return [h.sum(axis=tuple(j for j in range(3) if j!=i)) for i in range(3)]
def prod(a):
    return a[0][:,None,None]*a[1][None,:,None]*a[2][None,None,:]

def integrate(p,q,shape,slices):
    alpha=float(np.minimum(p,q).sum())
    if alpha<=0:raise ValueError("no common climate mass")
    v=np.zeros(5);sc=np.zeros(3);pair=np.zeros(3);bounds=np.zeros(2)
    pooled=np.zeros((4,*shape));full=np.zeros((2,*shape));joint=0.
    for j,a,b in slices:
        a=a.reshape(shape);b=b.reshape(shape)
        close([a.sum(),b.sum()],[p[j],q[j]])
        full[0]+=a;full[1]+=b;joint+=tv(a,b)
        m=min(p[j],q[j])
        if m<=0:continue
        h,k=a/p[j],b/q[j]
        hn,hi=marg(h),marg(k)
        u,w=prod(hn),prod(hi)
        c,d=tv(h,k),tv(u,w)
        rn,ri=h-u,k-w
        rr=tv(rn,ri)
        an,ai=.5*abs(rn).sum(),.5*abs(ri).sum()
        ss=np.array([tv(x,y) for x,y in zip(hn,hi)])
        lo,up=ss.max(),1-np.prod(1-ss)
        assert c+TOL>=lo and lo<=d+TOL and d<=up+TOL
        assert abs(c-d)<=rr+TOL and abs(ai-an)<=rr+TOL and rr<=ai+an+TOL
        v+=m*np.array([c,d,rr,an,ai]);sc+=m*ss;bounds+=m*np.array([lo,up])
        for i,(a0,b0) in enumerate(PAIRS):
            ax=3-a0-b0
            pair[i]+=m*tv(rn.sum(axis=ax),ri.sum(axis=ax))
        for i,obj in enumerate((h,k,u,w)):pooled[i]+=m*obj
    close(full.reshape(2,-1).sum(1),1.);close(pooled.reshape(4,-1).sum(1),alpha)
    c,d,r,an,ai=v/alpha
    s=tv(pooled[0],pooled[1])/alpha
    ps=tv(pooled[2],pooled[3])/alpha
    rs=tv(pooled[0]-pooled[2],pooled[1]-pooled[3])/alpha
    sc/=alpha;pair/=alpha;bounds/=alpha
    assert sc.max()<=bounds[0]+TOL and bounds[0]<=d+TOL and d<=bounds[1]+TOL and bounds[1]<=sc.sum()+TOL
    assert max(s,0.)<=c+TOL and ps<=d+TOL and rs<=r+TOL and pair.max()<=r+TOL
    assert abs(s-ps)<=rs+TOL
    return dict(alpha=alpha,trait_TV=tv(full[0],full[1]),joint_TV=joint,
       actual_conditional_TV=c,independent_conditional_TV=d,signed_departure_change_TV=r,
       native_departure_TV=an,introduced_departure_TV=ai,
       actual_minus_independent_TV=c-d,departure_change_lower=abs(c-d),
       actual_pooled_TV=s,independent_pooled_TV=ps,pooled_departure_change_TV=rs,
       actual_cancellation=c-s,independent_cancellation=d-ps,
       scalar_max=float(sc.max()),scalar_sum=float(sc.sum()),pointwise_product_lower=float(bounds[0]),pointwise_product_upper=float(bounds[1]),
       **{f"{t}_conditional_TV":float(sc[i]) for i,t in enumerate(TRAITS)},
       **{f"departure_{TRAITS[a]}_{TRAITS[b]}_TV":float(pair[i]) for i,(a,b) in enumerate(PAIRS)})

def run(x,y,t,z,w,v):
    eg,tg=J.grids(x,y),J.grids(t,z)
    a,b=M.ClimateGrid(t,tg),M.ClimateGrid(z,tg)
    k=Q.kernel(x[:,0],eg[0])*w[:,None];l=Q.kernel(y[:,0],eg[0])*v[:,None]
    p,q=k.sum(0),l.sum(0)
    return integrate(p,q,a.shape,((j,a.smooth(k[:,j]),b.smooth(l[:,j])) for j in range(len(p))))

def evaluate(meta,x,z,y,t,w,v,e0,e1,old,out):
    scalar,joint=old;key=tuple(meta[k] for k in KEY)
    b=M.AXES.index("chelsa_bio15")
    a=x[:,[b]];c=z[:,[b]]
    row=run(a,c,y,t,w,v)
    ref=joint.loc[key];s=scalar.loc[key].set_index("projection").loc[list(TRAITS)]
    close([row[k] for k in ("alpha","trait_TV","joint_TV","actual_conditional_TV","actual_pooled_TV")],
          [ref[k] for k in ("forward_alpha","forward_D","joint_TV","forward_conditional_TV","forward_pooled_TV")])
    close([row[t+"_conditional_TV"] for t in TRAITS],s.common_mean_conditional_trait_TV)
    close(s.climate_common_mass,row["alpha"])
    out.append(dict(**meta,climate_domain="chelsa_bio15",status="COMPLETE",**row))
    print("BIO15_PRODUCT",json.dumps(out[-1],allow_nan=False),flush=True)

def selftest():
    rng=np.random.default_rng(617);n=13;m=15
    x=rng.normal(0,.25,(n,1));y=rng.normal(.1,.25,(m,1))
    t=rng.normal(0,.25,(n,3));z=rng.normal(.1,.25,(m,3))
    w=np.ones(n)/n;v=np.ones(m)/m
    r=run(x,y,t,z,w,v)
    eg,tg=J.grids(x,y),J.grids(t,z);gg=eg+tg
    def dense(x,t,w):
        a=np.column_stack((x,t));j=Q.kernel(a[:,0],gg[0])
        for k in range(1,a.shape[1]):
            j=(j[:,:,None]*Q.kernel(a[:,k],gg[k])[:,None,:]).reshape(len(a),-1)
        return (w@j).reshape(len(eg[0]),*tuple(len(g) for g in tg))
    a,b=dense(x,t,w),dense(y,z,v);p=a.sum(axis=(1,2,3));q=b.sum(axis=(1,2,3))
    s=integrate(p,q,a.shape[1:],((j,a[j],b[j]) for j in range(len(p))))
    for k in r:close(r[k],s[k])
    # Parity: identical scalar and pair conditional marginals, opposite joint pairing.
    a=np.zeros((2,2,2,2));b=a.copy()
    for j,i,k,l in np.ndindex(a.shape):
        (a if (i+k+l)%2==j else b)[j,i,k,l]=1/8
    def calc(a,b):
        return integrate(a.sum(axis=(1,2,3)),b.sum(axis=(1,2,3)),a.shape[1:],
                         ((j,a[j],b[j]) for j in range(len(a))))
    r=calc(a,b)
    close([r[k] for k in ("actual_conditional_TV","independent_conditional_TV","signed_departure_change_TV","actual_pooled_TV")],[1,0,1,0])
    close([r[f"departure_{TRAITS[i]}_{TRAITS[j]}_TV"] for i,j in PAIRS],0.)
    r=calc(a,a);close([r[k] for k in ("actual_conditional_TV","independent_conditional_TV","signed_departure_change_TV")],0.)
    # Conditional independence in both arms.
    a=np.stack([.5*prod([np.array([.7,.3]),np.array([.5,.5]),np.array([.6,.4])])]*2)
    b=np.stack([.5*prod([np.array([.3,.7]),np.array([.5,.5]),np.array([.4,.6])])]*2)
    r=calc(a,b);close(r["actual_conditional_TV"],r["independent_conditional_TV"]);close(r["signed_departure_change_TV"],0.)
    print("PASS exact dense product reference, signed departure, parity and independence tests",flush=True)

def main():
    scalar=J.loadzip("continuous_location_reference.zip","f047a23c01fee12c1e91465c95aa367098195091ff867b21d6874405dfd15910","summary",90)
    joint=J.loadzip("continuous_joint_reference.zip",SHA,"summary",12)
    scalar=scalar[scalar.climate_axis.eq("chelsa_bio15")].set_index(KEY)
    joint=joint[joint.climate_domain.eq("chelsa_bio15")].set_index(KEY)
    assert len(scalar)==18 and len(joint)==6 and joint.index.is_unique
    assert joint.status.eq("COMPLETE").all() and joint.integration.eq("exact_slices").all()
    old=(scalar,joint)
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
    rec=dict(status="COMPLETE",source=total,rows=6,prior_joint_sha256=SHA,exact=True,continuous=True,annual_only=True,record_only=True,aggregate_only=True,no_causal_inference=True)
    (OUT/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("BIO15_PRODUCT_RECEIPT",json.dumps(rec),flush=True)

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
