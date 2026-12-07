"""Final geographic robustness of observed photographic heterogeneity.
No climate significance search, no observation, taxon, grid or pair IDs exported.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_common_scale_bridge_stage2 as S

BOOT=1999
DRAWS=400000
RADIUS=6371.0072
ENDS=("joint3","joint2_angle_chroma")+B.TRAITS
BINS=("same_coordinate","0_to_10km","10_to_100km","100_to_500km","over_500km")

def area_xy(geo):
    lat,lon=np.radians(geo).T
    c=np.cos(np.pi/6)
    return RADIUS*np.column_stack([lon*c,np.sin(lat)/c])

def grid_codes(geo,kind,size,ox=0.,oy=0.):
    if kind=="degree":return B.codes(geo,size)
    return np.floor(area_xy(geo)/size+np.array([ox,oy])).astype(int)

def grid_stats(y,w,keys):
    _,idx=np.unique(keys,axis=0,return_inverse=True)
    n=idx.max()+1
    mass=np.bincount(idx,weights=w)
    count=np.bincount(idx)
    mu=np.column_stack([np.bincount(idx,weights=w*y[:,j]) for j in range(3)])/mass[:,None]
    d=y-mu[idx]
    local=d.T@(w[:,None]*d)
    regional=B.cov(mu,mass)
    np.testing.assert_allclose(local+regional,B.cov(y,w),atol=1e-9)
    return local,regional,n,int(np.sum(count==1)),float(mass[count==1].sum())

def endpoint_diag(m):
    d=np.diagonal(m,axis1=-2,axis2=-1)
    return np.concatenate([d.sum(-1,keepdims=True),d[...,:2].sum(-1,keepdims=True),d],axis=-1)

def boot_weights(n,seed):
    w=np.vstack([np.ones(n),np.random.default_rng(seed).multinomial(n,np.full(n,1/n),size=BOOT)])
    return w/w.sum(1,keepdims=True)

def describe(v):
    v=np.asarray(v);q=v[1:][np.isfinite(v[1:])]
    lo,hi=np.quantile(q,[.025,.975]) if len(q)>=.9*BOOT else (np.nan,np.nan)
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),valid=len(q))

def prep(taxa,mean,sd):
    return [dict(y=(t["z"][:,5:]-mean[5:])/sd[5:],geo=t["geo"],w=t["w"]) for t in taxa]

def partitions(taxa,W,variant):
    specs=[("degree",1,0.,0.),("degree",5,0.,0.)]+[( "equal_area",s,x,y) for s in (50,100,250,500) for x,y in ((0.,0.),(.5,0.),(0.,.5),(.5,.5))]
    mu=np.stack([t["w"]@t["y"] for t in taxa])
    within=B.aggregate(np.stack([B.cov(t["y"],t["w"]) for t in taxa]),W)
    between=B.batched_cov(mu,W)
    total=within+between
    den=endpoint_diag(total)
    rows=[];coverage=[]
    for kind,size,x,y in specs:
        stats=[grid_stats(t["y"],t["w"],grid_codes(t["geo"],kind,size,x,y)) for t in taxa]
        local=B.aggregate(np.stack([s[0] for s in stats]),W)
        regional=B.aggregate(np.stack([s[1] for s in stats]),W)
        np.testing.assert_allclose(local+regional+between,total,atol=1e-9)
        for level,m in (("local",local),("regional",regional),("within_taxon",within),("among_taxa",between)):
            v=np.divide(endpoint_diag(m),den,out=np.full_like(den,np.nan),where=den>1e-12)
            for j,e in enumerate(ENDS):
                rows.append(dict(variant=variant,grid=kind,size=size,offset_x=x,offset_y=y,level=level,trait=e,**describe(v[:,j])))
        coverage.append(dict(variant=variant,grid=kind,size=size,offset_x=x,offset_y=y,taxa=len(taxa),
            records=sum(len(t["y"]) for t in taxa),cells=sum(s[2] for s in stats),singletons=sum(s[3] for s in stats),
            singleton_mass=float(np.mean([s[4] for s in stats]))))
    return rows,coverage

def separation(a,b):
    km=B.great_circle(a,b)
    same=np.all(a==b,axis=-1)
    return np.where(same,0,np.select([km<=10,km<=100,km<=500],[1,2,3],default=4))

def pair_summary(t,seed,draws=DRAWS):
    r=np.random.default_rng(seed);w=t["w"];y=t["y"];geo=t["geo"];n=len(y)
    _,coord=np.unique(geo,axis=0,return_inverse=True)
    vals=np.full((5,5),np.nan);half=np.full((2,5,5),np.nan)
    count=np.zeros((2,5),int);distinct=np.zeros(5,int);locs=np.zeros(5,int)
    ss=np.zeros((2,5,5))
    pairkeys=[[] for _ in BINS];sitekeys=[[] for _ in BINS]
    for k in range(2):
        a=r.choice(n,draws//2,p=w);b=r.choice(n,draws//2,p=w)
        keep=a!=b;a=a[keep];b=b[keep]
        bb=separation(geo[a],geo[b])
        diff=(y[a]-y[b])**2
        ev=np.column_stack([diff.sum(1),diff[:,:2].sum(1),diff])
        for j in range(5):
            ix=bb==j;count[k,j]=ix.sum()
            if not ix.any():continue
            ss[k,j]=ev[ix].sum(0)
            aa,cc=a[ix],b[ix]
            pairkeys[j].append(np.minimum(aa,cc).astype(np.int64)*n+np.maximum(aa,cc))
            sitekeys[j].append(np.r_[coord[aa],coord[cc]])
    den=2*endpoint_diag(B.cov(y,w))/(1-w@w)
    for j in range(5):
        if pairkeys[j]:
            distinct[j]=len(np.unique(np.concatenate(pairkeys[j])))
            locs[j]=len(np.unique(np.concatenate(sitekeys[j])))
        if np.min(count[:,j])<100 or distinct[j]<20 or locs[j]<10:continue
        if np.any(den<=1e-12):continue
        vals[j]=ss[:,j].sum(0)/count[:,j].sum()/den
        half[:,j]=ss[:,j]/count[:,j,None]/den
    return vals,half,count,distinct,locs

def pairs(taxa,variant,seed):
    data=[pair_summary(t,seed+i) for i,t in enumerate(taxa)]
    v=np.stack([d[0] for d in data])
    h=np.stack([d[1] for d in data])
    ct=np.stack([d[2] for d in data])
    distinct=np.stack([d[3] for d in data]);locs=np.stack([d[4] for d in data])
    valid=np.isfinite(v).all(-1)
    common=valid[:,1:].all(1)
    rows=[];support=[]
    for scope in ("bin_specific","common_positive_bins"):
        for b,label in enumerate(BINS):
            if scope=="common_positive_bins" and b==0:continue
            ix=valid[:,b] if scope=="bin_specific" else common
            n=int(ix.sum())
            support.append(dict(variant=variant,scope=scope,bin=label,taxa=n,
                sampled_pairs=int(ct[ix,:,b].sum()),distinct_record_pairs=int(distinct[ix,b].sum()),
                median_coordinate_positions=float(np.median(locs[ix,b])) if n else np.nan,
                status="estimated" if n>=15 else "insufficient_taxa"))
            if n<15:continue
            W=boot_weights(n,seed+5000)
            for j,e in enumerate(ENDS):
                a=W@v[ix,b,j]
                rows.append(dict(variant=variant,scope=scope,bin=label,trait=e,taxa=n,
                    half1=float(h[ix,0,b,j].mean()),half2=float(h[ix,1,b,j].mean()),**describe(a)))
    n=int(common.sum())
    if n>=15:
        W=boot_weights(n,seed+5000)
        for j,e in enumerate(ENDS):
            d=v[common,1,j]-v[common,4,j]
            hh=h[common,:,1,j]-h[common,:,4,j]
            rows.append(dict(variant=variant,scope="common_positive_bins",bin="near_minus_far",trait=e,taxa=n,
                half1=float(hh[:,0].mean()),half2=float(hh[:,1].mean()),**describe(W@d)))
    return rows,support

def omission(taxa,mean,sd):
    # Delete a shared geographic block; never output which block or which taxa.
    blocks=np.unique(np.concatenate([B.codes(t["geo"],20) for t in taxa]),axis=0)
    out=[]
    keys=[B.codes(t["geo"],20) for t in taxa]
    for block in blocks:
        sub=[]
        for t,k in zip(taxa,keys):
            keep=np.any(k!=block,axis=1)
            if keep.sum()<40:continue
            q=S.subset(t,keep)
            if S.eligible(q):sub.append(q)
        if len(sub)<15:continue
        ts=prep(sub,mean,sd)
        mu=np.stack([t["w"]@t["y"] for t in ts])
        total=np.mean([B.cov(t["y"],t["w"]) for t in ts],axis=0)+B.cov(mu,np.full(len(ts),1/len(ts)))
        for kind,size in (("degree",1),("equal_area",100)):
            local=np.mean([grid_stats(t["y"],t["w"],grid_codes(t["geo"],kind,size))[0] for t in ts],axis=0)
            v=endpoint_diag(local)/endpoint_diag(total)
            for j,e in enumerate(ENDS):
                out.append(dict(grid=kind,size=size,trait=e,taxa=len(ts),records=sum(len(t["y"]) for t in ts),share=float(v[j])))
    rows=[]
    for kind,size in (("degree",1),("equal_area",100)):
        for e in ENDS:
            for scope in ("eligible_after_deletion","all_30_retained"):
                q=[d for d in out if d["grid"]==kind and d["trait"]==e and (scope!="all_30_retained" or d["taxa"]==30)]
                vals=np.array([d["share"] for d in q])
                rows.append(dict(grid=kind,size=size,trait=e,scope=scope,total_occupied_blocks=len(blocks),
                    supported_deletions=len(q),above_half=int(np.sum(vals>.5)),
                    min_share=float(vals.min()) if len(vals) else np.nan,median_share=float(np.median(vals)) if len(vals) else np.nan,
                    max_share=float(vals.max()) if len(vals) else np.nan,min_taxa=min((d["taxa"] for d in q),default=0),
                    max_taxa=max((d["taxa"] for d in q),default=0),min_records=min((d["records"] for d in q),default=0)))
    return rows

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    c1,_=B.geo_aggregate(d,1,B.EXTRA);c5,_=B.geo_aggregate(d,5,B.EXTRA)
    common=set(c1.accepted_key)&set(c5.accepted_key)
    assert (len(set(c1.accepted_key)),len(set(c5.accepted_key)),len(common))==(63,31,31)
    d=d[d.accepted_key.isin(common)];assert len(d)==132998
    full,mean,sd=B.prepare(d,"density100")
    np.testing.assert_allclose(sd,[654.5956734273515,6.177209550004056,3.2156570083300156,292.0144549507852,23.558244033102213,42.7696742691359,13.542973597829107,.15286806112731482],rtol=1e-10)
    ts=S.select(full);assert len(ts)==30 and sum(len(t["z"]) for t in ts)==126671
    A=[];C=[];P=[];Q=[]
    for pop,taxa in (("full",full),("supported",ts)):
        W=boot_weights(len(taxa),202612081)
        for name,t in (("density100",taxa),("photo_equal",S.equal(taxa))):
            v=pop+"_"+name;t=prep(t,mean,sd)
            r,c=partitions(t,W,v);A+=r;C+=c
            r,q=pairs(t,v,202612082);P+=r;Q+=q
            print("PASS fixed grid and grid-free pair descriptions",v,len(t),flush=True)
    O=omission(ts,mean,sd)
    frames={"partition":pd.DataFrame(A),"grid_support":pd.DataFrame(C),"pairs":pd.DataFrame(P),
            "pair_support":pd.DataFrame(Q),"block_deletion":pd.DataFrame(O)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys","block_id"}
        f.to_csv(a.out/(k+".csv"),index=False)
        if k=="partition":f=f[(f.level=="local")&(f.trait.isin(["joint3","joint2_angle_chroma"]))]
        elif k=="pairs":f=f[f.trait.isin(["joint3","joint2_angle_chroma"])]
        elif k=="block_deletion":f=f[f.trait.isin(["joint3","joint2_angle_chroma"])]
        print(k.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="exploratory_stage4_spatial_robustness",source=prov,common_records=len(d),supported_records=126671,
        supported_taxa=30,scale_same_stage1=True,bootstrap=BOOT,pair_draws_per_taxon=DRAWS,
        descriptive_only=True,grid_sizes_km=[50,100,250,500],origin_offsets=[0,.5],
        near_pairs="distinct observation records, not independent plants; repeated pair samples not independent",
        no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS Stage 4 geographic robustness",flush=True)
if __name__=="__main__":main()
