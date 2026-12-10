"""Direct climate-stratified observed continuous phenotype comparison.
Fixed climate strata and observer halves; only aggregate summaries exported.
"""
import argparse,json
import numpy as np
import pandas as pd
from scipy import sparse
from analysis.v5 import part2_continuous_marked_sdm_hypervolume as P
B,A=P.B,P.A
OUT=P.ROOT/"part2_shared_climate_continuous_distributions"
SEED=20261210
WIDTH=.5
FREQ=512
BOOT=399
GRIDS={"primary":0.,"shifted":.5}
GROUPS=("native_h0","native_h1","introduced_h0","introduced_h1")
TRAIT_NAMES=("angle","chroma","outline")
AXES=("joint","angle","chroma","outline","climate")
DIMS=(3,1,1,1,5)
N0=11
SLICES={name:slice(N0+i*2*FREQ,N0+(i+1)*2*FREQ) for i,name in enumerate(AXES)}
NV=N0+len(AXES)*2*FREQ

def features(z,omega):
    p=z@omega
    return np.concatenate([np.cos(p),np.sin(p)],axis=1)/np.sqrt(omega.shape[1])

def scale_and_weights(f):
    block=B.R.block(f);u=f.user_id.astype(str).to_numpy()
    c=A.cellid(f.latitude,f.longitude,1)
    h=B.E.obs_fold(u);rg=(f.range_state.to_numpy()=="introduced").astype(int)
    g=2*rg+h
    assert set(np.unique(g))==set(range(4))
    assert not set(u[h==0])&set(u[h==1])
    x=f[P.CLIMATE].to_numpy(float);y=f[P.TRAITS].to_numpy(float)
    n=np.flatnonzero(rg==0)
    nw=P.blockweights(f.iloc[n],block[n])
    xm,xs=P.scale(x[n],nw);ym,ys=P.scale(y[n],nw)
    x=(x-xm)/xs;y=(y-ym)/ys
    w=np.zeros(len(f))
    for j in range(4):
        i=np.flatnonzero(g==j);w[i]=P.blockweights(f.iloc[i],block[i])
    np.testing.assert_allclose(np.bincount(g,weights=w),1,atol=1e-10)
    return x,y,w,g,block,c,u

def strata(x,w,g,block,c,u,offset):
    _,sid=np.unique(np.floor(x/WIDTH+offset).astype(int),axis=0,return_inverse=True)
    frame=pd.DataFrame(dict(s=sid,g=g,b=block,c=c,u=u,w=w))
    tab=frame.groupby(["s","g"]).agg(n=("w","size"),users=("u","nunique"),cells=("c","nunique"),mass=("w","sum")).reset_index()
    good=tab[(tab.n>=20)&(tab.users>=8)&(tab.cells>=3)]
    support=good.groupby("s").g.nunique()
    candidates=support[support==4].index.to_numpy()
    z=frame.loc[frame.s.isin(candidates)].copy();z["r"]=z.g//2
    q=z.groupby(["s","r"]).b.nunique().unstack(fill_value=0)
    eligible=q.index[(q.min(axis=1)>=2)&(q.shape[1]==2)].to_numpy() if len(q) else np.array([],int)
    keep=np.isin(sid,eligible)
    index=np.full(len(sid),-1,int)
    if len(eligible):
        index[keep]=np.searchsorted(eligible,sid[keep])
        mass=np.zeros((len(eligible),4));np.add.at(mass,(index[keep],g[keep]),w[keep])
        assert (mass>0).all()
        common=P.norm(mass.min(1))
    else:
        mass=np.empty((0,4));common=np.empty(0)
    return index,keep,common,mass,len(np.unique(sid)),len(candidates)

def weighted_nodes(x,y,w,g,block,index,keep):
    # Full group/block nodes plus matched stratum/group/block nodes.
    full,fc=np.unique(np.column_stack([g,block]),axis=0,return_inverse=True)
    if keep.any():
        part,pc=np.unique(np.column_stack([index[keep],g[keep],block[keep]]),axis=0,return_inverse=True)
    else:
        part=np.empty((0,3),int);pc=np.empty(0,int)
    rr=np.r_[fc,len(full)+pc];cc=np.r_[np.arange(len(w)),np.flatnonzero(keep)];ww=np.r_[w,w[keep]]
    mat=sparse.csr_matrix((ww,(rr,cc)),shape=(len(full)+len(part),len(w)))
    mass=np.asarray(mat.sum(1)).ravel()
    assert (mass>0).all()
    vals=np.zeros((len(mass),NV));vals[:,:N0]=mat@np.column_stack([y,y*y,x])
    rng=np.random.default_rng(SEED)
    for name,dim in zip(AXES,DIMS):
        omega=rng.normal(size=(dim,FREQ))/P.H
        z=y if name=="joint" else x if name=="climate" else y[:,TRAIT_NAMES.index(name):TRAIT_NAMES.index(name)+1]
        dest=vals[:,SLICES[name]]
        for a in range(0,len(w),2048):
            b=min(a+2048,len(w));dest+=mat[:,a:b]@features(z[a:b],omega)
    return full,part,mass,vals

def collapse(code,mult,mass,vals,n):
    a=sparse.csr_matrix((mult,(code,np.arange(len(code)))),shape=(n,len(code)))
    m=np.asarray(a@mass).ravel();v=a@vals
    return m,v

def mean_groups(m,v):
    assert (m>0).all()
    return v/m[...,None]

def cross_metric(q):
    # q group axis is N0,N1,I0,I1; leading dimensions optional.
    a=q[...,2,:]-q[...,0,:];b=q[...,3,:]-q[...,1,:]
    out={}
    for name,s in SLICES.items():out["signed_mmd2_"+name]=np.sum(a[...,s]*b[...,s],axis=-1)
    mu=(a[...,:3]+b[...,:3])/2
    v0=(q[...,0,3:6]+q[...,1,3:6])/2-q[...,0,:3]*q[...,1,:3]
    v1=(q[...,2,3:6]+q[...,3,3:6])/2-q[...,2,:3]*q[...,3,:3]
    for j,t in enumerate(TRAIT_NAMES):
        out["mean_shift_"+t]=mu[...,j]
        out["mean_shift_h0_"+t]=a[...,j];out["mean_shift_h1_"+t]=b[...,j]
        out["variance_shift_"+t]=(v1-v0)[...,j]
    out["variance_trace_shift"]=np.sum(v1-v0,axis=-1)
    for half,delta in enumerate((a[...,6:11],b[...,6:11])):
        out["climate_mean_rms_h"+str(half)]=np.sqrt(np.mean(delta*delta,axis=-1))
        out["climate_mean_max_h"+str(half)]=np.max(np.abs(delta),axis=-1)
        for j in range(5):out["climate_mean_axis"+str(j+1)+"_h"+str(half)]=delta[...,j]
    return out

def stat(full,part,mass,vals,common,blockmult):
    n=len(full);mf,vf=collapse(full[:,0],blockmult[full[:,1]],mass[:n],vals[:n],4)
    if (mf<=0).any():return None
    a=mean_groups(mf,vf);out={"unmatched_full":cross_metric(a)}
    if not len(common):return out
    code=part[:,0]*4+part[:,1]
    mm,vv=collapse(code,blockmult[part[:,2]],mass[n:],vals[n:],len(common)*4)
    mm=mm.reshape(-1,4);vv=vv.reshape(-1,4,NV)
    if (mm<=0).any():return None
    z=mean_groups(mm,vv)
    restricted=mean_groups(mm.sum(0),vv.sum(0))
    pooled=np.einsum("s,sgf->gf",common,z)
    out["common_unstandardized"]=cross_metric(restricted)
    out["common_standardized_pooled"]=cross_metric(pooled)
    local=cross_metric(z)
    out["common_standardized_local"]={k:float(common@v) for k,v in local.items()}
    # Within-bin residual climate RMS is sqrt(weighted squared per-bin RMS).
    for h in (0,1):
        key="climate_mean_rms_h"+str(h)
        out["common_standardized_local"][key]=float(np.sqrt(common@(local[key]**2)))
    out["local_minus_pooled"]={k:out["common_standardized_local"][k]-out["common_standardized_pooled"][k] for k in ("signed_mmd2_joint","signed_mmd2_angle","signed_mmd2_chroma","signed_mmd2_outline")}
    return out

def flatten(v):
    return {(scope,k):float(x) for scope,a in v.items() for k,x in a.items()}

def geometry(x,y,w,g,index,keep,common,mass,grid):
    ww={}
    for j in range(4):
        ww[("unmatched_full",j)]=P.norm(np.where(g==j,w,0.))
        if keep.any():
            v=np.zeros(len(w));i=np.flatnonzero(keep&(g==j))
            v[i]=w[i]*common[index[i]]/mass[index[i],j]
            np.testing.assert_allclose(np.bincount(index[i],weights=v[i],minlength=len(common)),common,atol=1e-10)
            ww[("common_standardized",j)]=P.norm(v)
    rows=[]
    for scope in ("unmatched_full","common_standardized"):
        if (scope,0) not in ww:continue
        for rep in (0,1):
            rng=np.random.default_rng(np.random.SeedSequence([SEED,int(grid=="shifted"),rep]))
            z=np.column_stack([x,y])
            centers=[z[P.systematic(ww[(scope,j)],P.CENTERS,rng)] for j in range(4)]
            for label,a,b in (("cross_h0",0,2),("cross_h1",1,3),("native_halves",0,1),("introduced_halves",2,3)):
                if scope=="unmatched_full" and label.endswith("halves"):continue
                for space,sl in (("climate",slice(0,5)),("trait",slice(5,8)),("joint",slice(0,8))):
                    ans=P.compare_hdr(centers[a][:,sl],centers[b][:,sl],rng)
                    rows.append(dict(grid=grid,scope=scope,comparison=label,space=space,rep=rep,**ans))
    d=pd.DataFrame(rows)
    if not d.empty:
        keys=["grid","scope","comparison","space"]
        for col in ("reference_volume","comparison_volume","intersection_volume","jaccard","density_overlap"):
            q=d.groupby(keys)[col];d[col+"_rep_relative_difference"]=(q.transform("max")-q.transform("min"))/np.maximum(q.transform("mean"),1e-12)
        d["mc_status"]=np.where((d.reference_volume_ess>=100)&(d.comparison_volume_ess>=100)&(d.union_ess>=100)&
            (d.reference_volume_rep_relative_difference<=.2)&(d.comparison_volume_rep_relative_difference<=.2)&
            (d.jaccard_rep_relative_difference<=.2)&(d.density_overlap_rep_relative_difference<=.2)&
            (abs(d.reference_hdr_mass-.95)<=.03)&(abs(d.comparison_hdr_mass-.95)<=.03),"pilot_mc_stable","mc_unstable")
    return d

def evaluate(f,sp):
    x,y,w,g,block,c,u=scale_and_weights(f)
    records=[];support=[];hv=[];diagnostics=[]
    ids=np.unique(block);nblock=int(block.max())+1
    for grid,offset in GRIDS.items():
        index,keep,common,sm,nt,ncandidate=strata(x,w,g,block,c,u,offset)
        nb=len(common)
        for j in range(4):
            q=g==j;s=q&keep
            support.append(dict(species=sp,grid=grid,group=GROUPS[j],records=int(q.sum()),supported_records=int(s.sum()),
                observers=len(np.unique(u[q])),supported_observers=len(np.unique(u[s])),
                cells=len(np.unique(c[q])),supported_cells=len(np.unique(c[s])),
                blocks=len(np.unique(block[q])),supported_blocks=len(np.unique(block[s])),
                supported_base_mass=float(w[s].sum()),all_strata=nt,four_group_gate_strata=ncandidate,
                common_strata=nb,common_strata_ess=P.ess(common) if nb else 0.))
        # Cross-group climate mass equality checked independently of phenotypes.
        if nb:
            for j in range(4):
                q=keep&(g==j);v=w[q]*common[index[q]]/sm[index[q],j]
                np.testing.assert_allclose(np.bincount(index[q],weights=v,minlength=nb),common,atol=1e-10)
        full,part,mass,vals=weighted_nodes(x,y,w,g,block,index,keep)
        obs=stat(full,part,mass,vals,common,np.ones(nblock));assert obs is not None
        est=flatten(obs)
        nN=len(np.unique(block[keep&(g<2)]));nI=len(np.unique(block[keep&(g>=2)]))
        interval_ok=nb>=3 and min(nN,nI)>=8
        boot=[]
        if interval_ok:
            rng=np.random.default_rng(SEED)
            for _ in range(BOOT):
                m=np.ones(nblock);m[ids]=rng.exponential(size=len(ids))
                q=stat(full,part,mass,vals,common,m)
                assert q is not None;boot.append(flatten(q))
            assert all(set(q)==set(est) for q in boot)
        loo=[]
        if nb:
            for b in np.unique(block[keep]):
                mult=np.ones(nblock);mult[b]=0.
                q=stat(full,part,mass,vals,common,mult)
                if q is not None:loo.append(flatten(q))
        for (scope,k),v in est.items():
            if interval_ok:
                z=np.array([b[(scope,k)] for b in boot]);assert np.isfinite(z).all()
                lo,hi=map(float,np.quantile(z,[.025,.975]))
            else:lo=hi=None
            vals_loo=[b[(scope,k)] for b in loo] if scope in ("common_standardized_pooled","common_standardized_local") and k=="signed_mmd2_joint" else []
            records.append(dict(species=sp,grid=grid,scope=scope,metric=k,estimate=v,lo=lo,hi=hi,
                interval_status="conditional_block_multiplier" if interval_ok else "descriptive_only",
                common_strata=nb,native_supported_blocks=nN,introduced_supported_blocks=nI,
                valid_bootstrap=len(boot),loo_valid=len(vals_loo),loo_total=len(np.unique(block[keep])) if scope in ("common_standardized_pooled","common_standardized_local") and k=="signed_mmd2_joint" else 0,
                loo_min=float(min(vals_loo)) if vals_loo else None,loo_max=float(max(vals_loo)) if vals_loo else None))
        maxpool=max(obs["common_standardized_pooled"]["climate_mean_max_h"+str(j)] for j in (0,1)) if nb else None
        maxrms=max(obs["common_standardized_local"]["climate_mean_rms_h"+str(j)] for j in (0,1)) if nb else None
        diagnostics.append(dict(species=sp,grid=grid,common_strata=nb,native_blocks=nN,introduced_blocks=nI,
            pooled_max_axis_difference=maxpool,within_stratum_rms=maxrms,
            climate_balance_pass=bool(nb and maxpool<=.1 and maxrms<=.25),interval_gate=interval_ok,
            loo_candidate_blocks=len(np.unique(block[keep])),loo_valid=len(loo),loo_unavailable=len(np.unique(block[keep]))-len(loo)))
        geo=geometry(x,y,w,g,index,keep,common,sm,grid);geo.insert(0,"species",sp);hv.append(geo)
        print(sp,grid,"eligible strata",nb,"blocks",nN,nI,flush=True)
    return pd.DataFrame(records),pd.DataFrame(support),pd.concat(hv,ignore_index=True),pd.DataFrame(diagnostics)

def self_test():
    rng=np.random.default_rng(85)
    # Exactly matched bin counts, two spatial blocks per range, independent IDs.
    n=48;g=np.repeat(np.arange(4),n);x=np.tile(rng.uniform(.02,.2,size=(n,5)),(4,1))
    y0=rng.normal(size=(n,3));y=np.vstack([y0,y0,y0+.8,y0+.8])
    w=np.full(4*n,1/n);block=g*2+np.tile(np.arange(n)%2,4)
    c=g*100+np.tile(np.arange(n)%4,4);u=np.arange(len(g)).astype(str)
    index,keep,common,sm,_,_=strata(x,w,g,block,c,u,0.)
    assert keep.all() and len(common)==1
    full,part,mass,v=weighted_nodes(x,y,w,g,block,index,keep)
    q=stat(full,part,mass,v,common,np.ones(8))
    assert q["common_standardized_pooled"]["signed_mmd2_joint"]>0
    for scope in ("common_standardized_pooled","common_standardized_local"):
        for t in TRAIT_NAMES:np.testing.assert_allclose(q[scope]["mean_shift_"+t],.8,atol=1e-12)
        np.testing.assert_allclose(q[scope]["signed_mmd2_climate"],0,atol=1e-12)
    np.testing.assert_allclose(q["local_minus_pooled"]["signed_mmd2_joint"],0,atol=1e-12)
    # Same distribution and failed support contracts.
    full,part,mass,v=weighted_nodes(x,np.tile(y0,(4,1)),w,g,block,index,keep)
    q=stat(full,part,mass,v,common,np.ones(8))
    np.testing.assert_allclose(q["common_standardized_pooled"]["signed_mmd2_joint"],0,atol=1e-12)
    x[g>=2]+=10
    _,keep,common,_,_,_=strata(x,w,g,block,c,u,0.);assert not keep.any() and not len(common)
    print("Exact shared stratum weights, independent-half shift/null and support failure checks passed",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--species",choices=["arvense","vulgare"])
    args=ap.parse_args()
    if args.self_test:self_test();return
    if not args.species:ap.error("--species required")
    sp="Cirsium "+args.species;_,marks,_=P.load(sp)
    e,s,h,d=evaluate(marks,sp)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,df in (("effects",e),("support",s),("hypervolume",h),("diagnostics",d)):
        df.to_csv(OUT/(name+".csv"),index=False)
    a=dict(species=sp,source_marks=len(marks),effect_rows=len(e),support_rows=len(s),hypervolume_rows=len(h),
        diagnostics=json.loads(d.to_json(orient="records")),scope="observed coarsened climate common support; not causal or fitness inference")
    (OUT/"summary.json").write_text(json.dumps(a,indent=2,allow_nan=False)+"\n")
    print(json.dumps(a,allow_nan=False),flush=True)
if __name__=="__main__":main()
