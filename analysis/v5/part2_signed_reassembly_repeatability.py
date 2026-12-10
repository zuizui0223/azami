"""Signed, split-observer redistribution across introduced destinations.
Fixed source, local support and contrasts; no original rows leave runner.
"""
import argparse
import json
import numpy as np
import pandas as pd
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_cross_introduced_resemblance as Q
from analysis.v5.part2_regional_r4_observations import local_support

R,E=B.R,B.E
OUT=B.ROOT/"part2_signed_reassembly_repeatability"
SEED=20261210
BOOT=399
MIN_USERS=8
TRAITS=B.TRAITS
CLIMATE=B.CLIMATE
TYPES=("joint_embedding","joint_frequency","marginal_frequency","trait_mean")
CAT_NAMES=("low","middle","high")
CATS=np.array(list(np.ndindex(3,3,3)))
MARG=np.column_stack([(CATS[:,k]==j).astype(float) for k in range(3) for j in range(3)])
END_NAMES=["joint_"+"_".join(CAT_NAMES[j] for j in v) for v in CATS]+["trait_"+str(k+1)+"_"+s for k in range(3) for s in CAT_NAMES]

def bins(z,cut):
    a=np.where(z<cut[0],0,np.where(z>=cut[1],2,1))
    return np.eye(27)[a@np.array([9,3,1])]

def representations(f,s,cut,omega):
    y=(f[TRAITS].to_numpy(float)-s[0])/s[1]
    c=(f[CLIMATE].to_numpy(float)-s[2])/s[3]
    j=bins(y,cut)
    return (Q.features(y,omega),j,j@MARG,y),c

def support(si):
    lab=si.core95.to_numpy()
    dest=si.tdwg1.astype(str).to_numpy()
    bl=R.block(si)
    key=np.array([d+":"+str(b) for d,b in zip(dest,bl)])
    keep=local_support(si,lab,key)
    user=si.user_id.to_numpy()
    h=E.obs_fold(user)
    eligible=[];rows=[]
    for k in np.unique(key):
        all_ix=key==k
        ix=np.flatnonzero(all_ix&keep)
        a=[[ix[(lab[ix]==j)&(h[ix]==i)] for j in (0,1)] for i in (0,1)]
        counts=np.array([[len(set(user[v])) for v in x] for x in a])
        ok=counts.min()>=MIN_USERS
        d=str(dest[np.flatnonzero(all_ix)[0]])
        b=int(bl[np.flatnonzero(all_ix)[0]])
        rows.append(dict(dest=d,block=b,records_all0=int((all_ix&(lab==0)).sum()),
                         records_all1=int((all_ix&(lab==1)).sum()),
                         records_local0=int(sum(len(v[0]) for v in a)),
                         records_local1=int(sum(len(v[1]) for v in a)),
                         eligible=bool(ok),records_used0=int(sum(len(v[0]) for v in a)) if ok else 0,
                         records_used1=int(sum(len(v[1]) for v in a)) if ok else 0))
        if not ok:continue
        assert not set(user[np.r_[a[0][0],a[0][1]]])&set(user[np.r_[a[1][0],a[1][1]]])
        eligible.append((d,b,a))
    return eligible,rows

def local_responses(si,s,cut,omega):
    eligible,raw=support(si)
    rep,c=representations(si,s,cut,omega)
    user=si.user_id.to_numpy()
    vectors=[];climate=[];dest=[];bl=[]
    for d,b,a in eligible:
        rr=[];cc=[]
        for h in (0,1):
            ww=[E.weights(user[ix]) for ix in a[h]]
            rr.append([ww[1]@v[a[h][1]]-ww[0]@v[a[h][0]] for v in rep])
            cm=[ww[j]@c[a[h][j]] for j in (0,1)]
            cc.append(np.stack([cm[0],cm[1]-cm[0]]))
        for h in (0,1):
            np.testing.assert_allclose(rr[h][1].sum(),0,atol=1e-10)
            np.testing.assert_allclose(rr[h][1]@MARG,rr[h][2],atol=1e-10)
        dest.append(d);bl.append(b);vectors.append(rr);climate.append(cc)
    d=np.array(dest);b=np.array(bl,dtype=int)
    if not len(d):return d,b,[],np.empty((0,2,2,5)),raw
    v=[np.stack([[r[h][i] for h in (0,1)] for r in vectors]) for i in range(len(TYPES))]
    return d,b,v,np.stack(climate),raw

def average_dest(values,d,w):
    unique=np.unique(d[w>0])
    if not len(unique):return None
    return np.mean([np.average(values[(d==k)&(w>0)],axis=0,weights=w[(d==k)&(w>0)]) for k in unique],axis=0)

def prepare_transfer(d,b,c):
    """Immutable donor roster for each heldout stratum/half; climate only."""
    n=len(d)
    w1=np.zeros((n,2,n));w2=np.zeros_like(w1)
    for i in range(n):
        donors=(d!=d[i])&(b!=b[i])
        for h in (0,1):
            w1[i,h]=donors.astype(float)
            delta=c[:,1-h]-c[i,h]
            rms=np.sqrt(np.mean(delta*delta,axis=2))
            ok=donors&(rms<=1).all(axis=1)
            if len(set(b[ok]))>=4 and len(set(d[ok]))>=2:
                w2[i,h,ok]=np.exp(-.5*np.sum(rms[ok]**2,axis=1))
    return w1,w2

def scores(d,b,v,w1,w2,count,subset,mode,interval=False):
    """Refit donor averages under the resampled block counts, same target roster.
    Returns per-target, half-averaged M0/M1(/M2) losses in each representation.
    """
    n=len(d);m=2 if mode=="common" else 3
    out=np.full((n,len(TYPES),m),np.nan)
    for i in np.flatnonzero(subset&(count>0)):
        fold=[]
        for h in (0,1):
            base=count*w1[i,h]
            climate=count*w2[i,h]
            if len(set(d[base>0])) < (2 if interval else 1):return None
            if mode!="common" and len(set(d[climate>0]))<2:return None
            a=[]
            for z in v:
                target=z[i,h];train=z[:,1-h]
                pred=average_dest(train,d,base)
                if pred is None:return None
                losses=[float(target@target),float(np.sum((target-pred)**2))]
                if mode!="common":
                    pred=average_dest(train,d,climate)
                    if pred is None:return None
                    losses.append(float(np.sum((target-pred)**2)))
                a.append(losses)
            fold.append(a)
        out[i]=np.mean(fold,axis=0)
    return out

def gains(loss):
    return np.stack([loss[...,0],loss[...,1],loss[...,0]-loss[...,1]]+
                    ([loss[...,2],loss[...,1]-loss[...,2],loss[...,0]-loss[...,2]] if loss.shape[-1]==3 else []),axis=-1)

def transfer(sp,d,b,v,c):
    out=[];regional=[];coverage=[];align=[]
    if not len(d):
        v=[np.empty((0,2,1)) for _ in TYPES]
    # A destination must contribute >=2 distinct blocks to transfer.
    good=np.array([len(set(b[d==k]))>=2 for k in d],dtype=bool)
    d=d[good];b=b[good];c=c[good];v=[z[good] for z in v]
    n=len(d);roster=np.unique(d)
    if n:
        w1,w2=prepare_transfer(d,b,c)
    else:
        w1=w2=np.zeros((0,2,0))
    for k,a in enumerate(v):
        means={r:a[d==r].mean(axis=0) for r in roster}
        for r in roster:
            for q in roster:
                if r>=q:continue
                x,y=means[r],means[q]
                val=float((x[0]@y[1]+x[1]@y[0])/2)
                align.append(dict(species=sp,destination_a=r,destination_b=q,representation=TYPES[k],signed_cross_half_dot=val))
    # All eligible common targets vs fixed climate donor-support intersection.
    common=np.all(w1.sum(2)>0,axis=1)
    specific=common&np.all(w2.sum(2)>0,axis=1)
    for mode,subset in (("common",common),("climate",specific)):
        ds=np.unique(d[subset]);bs=np.unique(b[subset])
        m=dict(species=sp,mode=mode,strata=int(subset.sum()),blocks=len(bs),destinations=len(ds))
        labels=["loss_zero","loss_common","gain_common_vs_zero"]
        if mode=="climate":labels+=["loss_climate","gain_climate_vs_common","gain_climate_vs_zero"]
        status="insufficient_support";valid=0
        pt=np.full((len(TYPES),len(labels)),np.nan);lo=pt.copy();hi=pt.copy()
        if len(ds)>=2:
            loss=scores(d,b,v,w1,w2,np.ones(n),subset,mode)
            assert loss is not None
            z=gains(loss)
            pt=average_dest(z,d,subset.astype(float))
            status="descriptive_only"
            for k in ds:
                keep=subset&(d==k)
                a=z[keep].mean(axis=0)
                for i,t in enumerate(TYPES):
                    for j,name in enumerate(labels):
                        regional.append(dict(**m,destination_code=k,representation=t,metric=name,
                            target_strata=int(keep.sum()),estimate=float(a[i,j])))
            if len(ds)>=3 and len(bs)>=8:
                allb=np.unique(b);idx=np.searchsorted(allb,b)
                rng=np.random.default_rng(SEED)
                draws=rng.multinomial(len(allb),np.ones(len(allb))/len(allb),size=BOOT)
                samples=[]
                for draw in draws:
                    count=draw[idx];keep=subset&(count>0)
                    if len(set(d[keep]))!=len(ds):continue
                    q=scores(d,b,v,w1,w2,count,subset,mode,interval=True)
                    if q is None:continue
                    qq=average_dest(gains(q),d,count*subset)
                    if qq is not None and np.isfinite(qq).all():samples.append(qq)
                valid=len(samples)
                if valid>=.95*BOOT:
                    lo,hi=np.quantile(samples,[.025,.975],axis=0)
                    status="conditional_pointwise"
            for j,(x,y) in enumerate([(0,1)]):
                np.testing.assert_allclose(pt[:,2],pt[:,x]-pt[:,y],atol=1e-10)
            if mode=="climate":
                np.testing.assert_allclose(pt[:,4],pt[:,1]-pt[:,3],atol=1e-10)
                np.testing.assert_allclose(pt[:,5],pt[:,0]-pt[:,3],atol=1e-10)
        coverage.append(dict(**m,status=status,valid_bootstrap=valid))
        for i,t in enumerate(TYPES):
            for j,name in enumerate(labels):
                out.append(dict(**m,representation=t,metric=name,status=status,estimate=pt[i,j],lo=lo[i,j],hi=hi[i,j]))
    return out,regional,coverage,align

def full_profiles(f,s,cut,omega,is_native):
    joint=bins((f[TRAITS].to_numpy(float)-s[0])/s[1],cut)
    d=np.repeat("native",len(f)) if is_native else f.tdwg1.astype(str).to_numpy()
    b=R.block(f);u=f.user_id.to_numpy();h=E.obs_fold(u)
    rows={}
    for k in np.unique(d):
        prof=[]
        for bb in np.unique(b[d==k]):
            ix=[np.flatnonzero((d==k)&(b==bb)&(h==j)) for j in (0,1)]
            if min(len(set(u[a])) for a in ix)<MIN_USERS:continue
            prof.append(np.stack([E.weights(u[a])@joint[a] for a in ix]))
        if prof:rows[k]=(np.mean(prof,axis=0),len(prof))
    return rows

def profile_rows(sp,d,b,v,fulln,fulli):
    rows=[]
    def add(scope,dest,n,x):
        for h in (0,1,2):
            a=x[h] if h<2 else x.mean(0)
            np.testing.assert_allclose(a.sum(),0,atol=1e-10)
            for j,k in enumerate(END_NAMES):
                z=np.r_[a,a@MARG][j]
                rows.append(dict(species=sp,scope=scope,destination_code=dest,eligible_blocks=n,
                    observer_half="both" if h==2 else str(h),endpoint=k,delta=float(z)))
    if len(d):
        for k in np.unique(d):
            add("local_core95_exterior_minus_inside",k,len(set(b[d==k])),v[1][d==k].mean(0))
    if "native" in fulln:
        for k,(a,n) in fulli.items():
            add("whole_introduced_minus_native",k,n,a-fulln["native"][0])
    return rows

def aggregate_support(sp,raw,d,b):
    a=pd.DataFrame(raw);out=[]
    for k,f in a.groupby("dest"):
        ok=f.eligible
        out.append(dict(species=sp,destination_code=k,strata_total=len(f),
            strata_eligible=int(ok.sum()),blocks_eligible=int(f.loc[ok,"block"].nunique()),
            transfer_destination=bool(len(set(b[d==k]))>=2),records_all0=int(f.records_all0.sum()),
            records_all1=int(f.records_all1.sum()),records_local0=int(f.records_local0.sum()),
            records_local1=int(f.records_local1.sum()),records_used0=int(f.records_used0.sum()),
            records_used1=int(f.records_used1.sum())))
    return out

def self_test():
    rng=np.random.default_rng(5)
    d=np.repeat(np.array(["a","b","c","d"]),6);b=np.arange(len(d))
    c=np.zeros((len(d),2,2,5))
    z=np.tile(np.array([1.,-1.]),(len(d),2,1))
    v=[z.copy() for _ in TYPES]
    w1,w2=prepare_transfer(d,b,c)
    assert np.all(w2.sum(2)>0)
    q=scores(d,b,v,w1,w2,np.ones(len(d)),np.ones(len(d),bool),"climate")
    np.testing.assert_allclose(q[:,:,0],2)
    np.testing.assert_allclose(q[:,:,1:],0,atol=1e-12)
    rows,regional,cov,al=transfer("synthetic",d,b,v,c)
    assert len(rows)==36 and len(al)==24 and all(x["status"]=="conditional_pointwise" for x in cov)
    a=bins(np.array([[-1.,0.,1.],[1.,-1.,0.]]),np.array([[-.5]*3,[.5]*3]))
    assert (a.sum(1)==1).all() and (a@MARG).sum()==6
    # opposite-signed transfer must not improve over zero
    d=np.repeat(["a","b"],2);b=np.arange(4);c=np.zeros((4,2,2,5))
    v=[np.concatenate([z[:2],-z[:2]],axis=0) for _ in TYPES]
    w1,w2=prepare_transfer(d,b,c);q=scores(d,b,v,w1,w2,np.ones(4),np.ones(4,bool),"common")
    assert (q[:,:,1]>q[:,:,0]).all() and not w2.any()
    print("PASS signed frequency mass, heldout transfer direction, block/destination support, bootstrap",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    sn,si=B.load(sp);s=Q.scales(sn);cut=np.quantile((sn[TRAITS].to_numpy(float)-s[0])/s[1],[.2,.8],axis=0)
    o=Q.frequencies()["joint"]
    d,b,v,c,raw=local_responses(si,s,cut,o)
    results,regional,cov,align=transfer(sp,d,b,v,c)
    nref=full_profiles(sn,s,cut,o,True);iref=full_profiles(si,s,cut,o,False)
    profile=profile_rows(sp,d,b,v,nref,iref)
    sup=aggregate_support(sp,raw,d,b)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in (("support",sup),("transfer_support",cov),("scores",results),
                      ("destination_scores",regional),("signed_profiles",profile),("alignment",align)):
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","block","observer","cell"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name in ("support","transfer_support","scores","destination_scores"):print(name+"\n"+df.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,native=len(sn),introduced=len(si),
        trait_order=TRAITS,climate_order=CLIMATE,h=Q.H,frequency_pairs=Q.FREQ,bootstrap=BOOT,min_users_per_arm_half=MIN_USERS,
        scope="local core95 all; same TDWG1 and 20 degree block within 100 km opposite arm; whole-range context separate",
        limitations="conditional transfer of cross-sectional signed contrasts, not temporal change, origin, fitness, selection or evolutionary convergence",
        aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":main()
