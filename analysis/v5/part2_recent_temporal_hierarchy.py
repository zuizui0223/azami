"""Fixed recent distribution hierarchy on verified disjoint-observer support.
No historical age fit, phenological-stage inference or individual trajectory.
"""
import argparse
import json
import numpy as np
import pandas as pd
from analysis.v5 import part2_continuous_marked_sdm_hypervolume as P
from analysis.v5 import part2_temporal_support_audit as A

OUT=P.ROOT/"part2_recent_temporal_hierarchy"
R=P.B.R
SEED=20261210
FREQ=512
H=.5
EXPECTED={
    ("Cirsium arvense","native"):(10450,20533,19,9,53),
    ("Cirsium arvense","introduced"):(9848,17927,24,7,70),
    ("Cirsium vulgare","native"):(6214,11736,16,9,38),
    ("Cirsium vulgare","introduced"):(9761,14396,26,11,67),
}
ENDPOINTS=("joint","angle","chroma","outline","annual5")
TRAITS=("angle","chroma","outline")
DIMS=(3,1,1,1,5)
METRICS=("region","month_within_region","period_within_region_month",
         "total_between_strata","mean_local_mmd2","pooled_mmd2")
WEIGHTS=("observer","record")

def observer_weights(u):
    _,i,n=np.unique(u,return_inverse=True,return_counts=True)
    return P.norm(1./n[i])

def support(f):
    y,m,strict,p=A.date_fields(f)
    reg0=f.tdwg_level3_code.astype("string")
    valid=(reg0.notna()&reg0.str.strip().ne("")).to_numpy(dtype=bool,na_value=False)
    reg=reg0.fillna("").astype(str).to_numpy()
    u=f.user_id.astype(str).to_numpy();v=R.unit(f.latitude,f.longitude);h=P.B.E.obs_fold(u)
    both=np.intersect1d(np.unique(reg[(p==0)&valid]),np.unique(reg[(p==1)&valid]))
    groups=[]
    for region in both:
        for month in range(1,13):
            q=valid&(reg==region)&(m==month)
            a,b=[np.flatnonzero(q&(p==j)) for j in (0,1)]
            a,b=A.symmetric(a,b,v)
            if not A.gate(a,u) or not A.gate(b,u):continue
            x0,y1=A.symmetric(a[h[a]==0],b[h[b]==1],v)
            x1,y0=A.symmetric(a[h[a]==1],b[h[b]==0],v)
            if not all(A.gate(z,u) for z in (x0,x1,y0,y1)):continue
            assert not set(u[x0])&set(u[y1]) and not set(u[x1])&set(u[y0])
            assert all(strict[z].all() for z in (x0,x1,y0,y1))
            groups.append((region,month,((x0,x1),(y0,y1))))
    early=np.concatenate([a for _,_,q in groups for a in q[0]]) if groups else np.empty(0,int)
    late=np.concatenate([a for _,_,q in groups for a in q[1]]) if groups else np.empty(0,int)
    assert len(np.unique(np.r_[early,late]))==len(early)+len(late)
    bl=R.block(f)
    summary=dict(early_records=len(early),late_records=len(late),regions=len({r for r,_,_ in groups}),
                 shared_blocks=len(np.intersect1d(bl[early],bl[late])),strata=len(groups),
                 early_observers=len(np.unique(u[early])),late_observers=len(np.unique(u[late])),
                 repeat_observers=len(set(u[early])&set(u[late])))
    return groups,summary

def weighted_features(z,omega,weights):
    out=np.zeros((len(weights),2*omega.shape[1]))
    for j in range(0,len(z),1024):
        k=min(j+1024,len(z));t=z[j:k]@omega
        a=np.column_stack([np.cos(t),np.sin(t)])/np.sqrt(omega.shape[1])
        out+=weights[:,j:k]@a
    return out

def collect(y,x,u,groups):
    rng=np.random.default_rng(SEED)
    omega=[rng.normal(size=(dim,FREQ))/H for dim in DIMS]
    sources=[y,*[y[:,k:k+1] for k in range(3)],x]
    out=np.empty((2,len(groups),2,2,len(ENDPOINTS),2*FREQ))
    means=np.empty((2,len(groups),2,2,3))
    for j,(_,_,arms) in enumerate(groups):
        for p in (0,1):
            for h in (0,1):
                ix=arms[p][h]
                w=np.stack([observer_weights(u[ix]),np.full(len(ix),1./len(ix))])
                np.testing.assert_allclose(w.sum(1),1,atol=1e-12)
                means[:,j,p,h]=w@y[ix]
                for k,(z,o) in enumerate(zip(sources,omega)):
                    out[:,j,p,h,k]=weighted_features(z[ix],o,w)
    assert np.isfinite(out).all() and np.isfinite(means).all()
    return out,means

def stratum_weights(reg):
    _,inv,n=np.unique(reg,return_inverse=True,return_counts=True)
    w=1./(len(n)*n[inv])
    np.testing.assert_allclose(w.sum(),1,atol=1e-12)
    return w,inv,n

def dot_halves(a):
    # Input last two axes = observer half, finite feature coordinate.
    return np.sum(a[...,0,:]*a[...,1,:],axis=-1)

def partition(f,reg):
    # strata x period x observer-half x feature-coordinate
    assert f.ndim==4 and f.shape[1:3]==(2,2)
    w,inv,n=stratum_weights(reg)
    month=f.mean(1)
    region=np.stack([month[inv==j].mean(0) for j in range(len(n))])[inv]
    grand=np.einsum("s,shk->hk",w,month)
    br=float(w@dot_halves(region-grand))
    bm=float(w@dot_halves(month-region))
    bp=float(w@dot_halves(f-month[:,None]).mean(1))
    bt=float(w@dot_halves(f-grand).mean(1))
    change=f[:,1]-f[:,0]
    local=float(w@dot_halves(change))
    pooled=float(dot_halves(np.einsum("s,shk->hk",w,change)))
    np.testing.assert_allclose(bt,br+bm+bp,atol=1e-10,rtol=1e-8)
    np.testing.assert_allclose(local,4*bp,atol=1e-10,rtol=1e-8)
    return dict(zip(METRICS,(br,bm,bp,bt,local,pooled)))

def shift(f,reg):
    w,_,_=stratum_weights(reg)
    return np.einsum("s,shk->hk",w,f[:,1]-f[:,0])

def evaluate(sp,f):
    u=f.user_id.astype(str).to_numpy()
    rawy=f[P.TRAITS].to_numpy(float);rawx=f[P.CLIMATE].to_numpy(float)
    n=f.range_state.to_numpy()=="native"
    xm,xs=P.scale(rawx[n],observer_weights(u[n]));ym,ys=P.scale(rawy[n],observer_weights(u[n]))
    y=(rawy-ym)/ys;x=(rawx-xm)/xs
    eff=[];means=[];supports=[]
    for rg in P.DOMAINS:
        q=np.flatnonzero(f.range_state.to_numpy()==rg);g=f.iloc[q].reset_index(drop=True)
        groups,s=support(g)
        check=tuple(s[k] for k in ("early_records","late_records","regions","shared_blocks","strata"))
        assert check==EXPECTED[(sp,rg)],("TEMPORAL_ROSTER_REPLAY_FAILURE",sp,rg,check)
        supports.append(dict(species=sp,range=rg,**s))
        a,m=collect(y[q],x[q],u[q],groups)
        reg=np.array([r for r,_,_ in groups]);rs=np.unique(reg)
        for wi,weight in enumerate(WEIGHTS):
            for ei,endpoint in enumerate(ENDPOINTS):
                v=a[wi,:,:,:,ei,:];point=partition(v,reg)
                omit=[partition(v[reg!=r],reg[reg!=r]) for r in rs if np.any(reg!=r)]
                for metric,value in point.items():
                    z=[p[metric] for p in omit]
                    eff.append(dict(species=sp,range=rg,weight=weight,endpoint=endpoint,metric=metric,
                        estimate=value,total_between_strata=point["total_between_strata"],
                        fraction_of_total=(value/point["total_between_strata"] if metric in METRICS[:3] and point["total_between_strata"]>0 else None),
                        loo_n=len(z),loo_min=min(z) if z else None,loo_max=max(z) if z else None))
            v=m[wi];point=shift(v,reg)
            omit=[shift(v[reg!=r],reg[reg!=r]).mean(0) for r in rs if np.any(reg!=r)]
            for k,t in enumerate(TRAITS):
                z=[a[k] for a in omit]
                means.append(dict(species=sp,range=rg,weight=weight,trait=t,half0=float(point[0,k]),
                    half1=float(point[1,k]),mean_shift=float(point[:,k].mean()),loo_n=len(z),
                    loo_min=float(min(z)) if z else None,loo_max=float(max(z)) if z else None))
    return eff,means,supports

def self_test():
    reg=np.array(["A","A","B","B"])
    f=np.zeros((4,2,2,2))
    for k in range(3):
        q=f.copy()
        if k==0:q[2:,:,:,0]=2
        if k==1:q[[1,3],:,:,0]=2
        if k==2:q[:,1,:,0]=2
        z=partition(q,reg)
        np.testing.assert_allclose([z[a] for a in METRICS[:3]],np.eye(3)[k],atol=1e-12)
    # Negative signed cross-half dispersion is retained, not clipped.
    q=f.copy();q[:,1,0,0]=2;q[:,1,1,0]=-2
    assert partition(q,reg)["period_within_region_month"]==-1
    # Identical full kernel feature means for constant input.
    z=np.ones((40,3));omega=np.ones((3,FREQ))
    w=np.stack([np.full(40,1/40),observer_weights(np.repeat(["a","b"],20))])
    ans=weighted_features(z,omega,w);np.testing.assert_allclose(ans[0],ans[1],atol=1e-12)
    A.self_test()
    print("PASS exact region/month/period cross-half identity and known shifts, preserved negative values")

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--species",choices=["arvense","vulgare"]);a=p.parse_args()
    if a.self_test:self_test();return
    if not a.species:p.error("--species required")
    sp="Cirsium "+a.species;_,f,_=P.load(sp)
    e,m,s=evaluate(sp,f)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in (("effects",e),("mean_shifts",m),("support",s)):
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False)
    j=dict(status="DESCRIPTIVE_ONLY",species=sp,records=len(f),effects=len(e),mean_shifts=len(m),support=len(s),
           exact_previous_support_replay=True,independent_observer_halves=True,
           historical_age_inferred=False,annual_climate_is_sampling_composition=True,
           individual_temporal_change_inferred=False,aggregate_only=True)
    (OUT/"receipt.json").write_text(json.dumps(j,indent=2)+"\n")
    print(json.dumps(j,indent=2))
if __name__=="__main__":main()
