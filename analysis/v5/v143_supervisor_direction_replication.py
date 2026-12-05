"""Geographically blocked validation of positive/negative group contrasts.
Aggregate-only exploratory test; no new thresholds or primary inference changes.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from analysis.v5 import v143_supervisor_result1_depth as d
OUT=Path("work/submission/supervisor_direction_replication")
SPLITS=24
TOL=1e-10

def collect(taxa,ids,cross):
    out={}
    for i,j in cross:
        if len(ids[i])<2 or len(ids[j])<2:continue
        v,_,_=d.stats(taxa[i],taxa[j],ids[i],ids[j],False)
        if v is not None:out[i,j]=v
    return out

def residual(v,gamma):
    return v[:,18]-gamma[...,0,None]*v[:,19]-gamma[...,1,None]*v[:,20]

def nuisance(v,w):
    # Reproduce original centered inverse-analogue weighted regression.
    w=np.asarray(w,float)
    den=w.sum(1)
    m=(w@v)/np.where(den>0,den,1)[:,None]
    a=m[:,:16].reshape(-1,4,4)/np.where(m[:,17]>0,m[:,17],1)[:,None,None]
    xx=a[:,:3,:3];xy=a[:,:3,3]
    sd=np.sqrt(np.maximum(np.diagonal(xx,axis1=-2,axis2=-1),0))
    safe=np.where(sd>1e-12,sd,1.)
    cor=xx/safe[:,None,:]/safe[:,:,None]
    eig=np.linalg.eigvalsh(cor)
    ok=(den>0)&(sd>1e-12).all(1)&(eig[:,0]>0)&(eig[:,0]*1e12>eig[:,-1])&(a[:,3,3]>1e-12)
    co=np.full((len(w),3),np.nan)
    if ok.any():co[ok]=np.linalg.solve(cor[ok],(xy[ok]/safe[ok])[...,None])[...,0]/safe[ok]
    return co,ok,m

def validate(v0,v1,w):
    c0,k0,m0=nuisance(v0,w);c1,k1,m1=nuisance(v1,w)
    a=residual(v0,c0[:,1:]);b=residual(v1,c1[:,1:])
    den=w.sum(1)
    good=k0&k1
    for v,m,c,z in [(v0,m0,c0,a),(v1,m1,c1,b)]:
        np.testing.assert_allclose((w[good]*z[good]).sum(1)/den[good],
             m[good,16]*c[good,0],atol=1e-8,rtol=1e-8)
    means=[];sizes=[]
    for sign in (1,-1):
        both=[];nn=[]
        for train,test in [(a,b),(b,a)]:
            mask=sign*train>TOL
            ww=w*mask;cnt=ww.sum(1)
            good&=cnt>0
            both.append(np.divide((ww*test).sum(1),cnt,out=np.full(len(w),np.nan),where=cnt>0))
            nn.append(mask.sum(1))
        means.append((both[0]+both[1])/2)
        sizes.append(nn)
    res=np.column_stack(means)
    res[~good]=np.nan
    return res,good,a,b,sizes

def selftest():
    rng=np.random.default_rng(321)
    # Multiple groups, both climate categories, fixed nonzero geo coefficients.
    vv=[]
    for i in range(30):
        z=rng.uniform(10,4000,100)
        mask=rng.random(100)>.5
        l=np.log1p(z/100)
        y=2+(~mask)*(1 if i<15 else -1)+.3*l-.05*l*l
        from analysis.v5.v143_supervisor_result1_aligned import group_statistics
        vv.append(group_statistics(mask,z,y))
    v=np.stack(vv);w=np.ones((2,len(v)))
    c,ok,m=nuisance(v,w)
    base=d.base_result(v.mean(0))
    assert ok.all()
    np.testing.assert_allclose(c[0],[base["adjusted_beta"],base["geo_linear"],base["geo_quadratic"]],atol=1e-9)
    r,ok,a,b,n=validate(v,v,w)
    assert ok.all() and (r[:,0]>0).all() and (r[:,1]<0).all()
    print("Nuisance replay and held-out algebra self-test passed.",flush=True)

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    frame=d.recover_native()
    cells,_=d.geo_aggregate(frame,1,d.EXTRA)
    z,_=d.standardise_cells(cells,d.EXTRA)
    taxa=d.h.eligible_taxa(z)
    assert (len(taxa),len(cells),int(cells.n_photos.sum()))==d.EXPECTED[1]
    block=[]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
        lat,lon=t["geo"].T
        a=np.clip(np.floor((lat+90)/5).astype(int),0,35)
        b=np.clip(np.floor((lon+180)/5).astype(int),0,71)
        block.append(a*72+b)
    k=len(taxa)
    cross=[(i,j) for i in range(k) for j in range(i+1,k) if taxa[i]["sector"]!=taxa[j]["sector"]]
    full=collect(taxa,[np.arange(len(t["x"])) for t in taxa],cross)
    assert len(full)==469
    base=d.base_result(np.mean(list(full.values()),0))
    np.testing.assert_allclose([base["original_observed"],base["adjusted_original_scale"]],[-.0672175393630628,-.0587291492358925],atol=1e-8)
    blocks=np.unique(np.concatenate(block))
    print("Full-cell benchmark reproduced.",flush=True)
    rng=np.random.default_rng(20261206)
    mult=np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=d.B)
    splitrows=[];point=[];boot=[]
    for s in range(SPLITS):
        chosen=rng.permutation(blocks)[:len(blocks)//2]
        a=[np.flatnonzero(np.isin(bb,chosen)) for bb in block]
        b=[np.flatnonzero(~np.isin(bb,chosen)) for bb in block]
        assert all(len(np.intersect1d(i,j))==0 for i,j in zip(a,b))
        f0=collect(taxa,a,cross);f1=collect(taxa,b,cross)
        keys=sorted(set(f0)&set(f1))
        assert set(keys)<=set(full)
        ns=len(set(i for ij in keys for i in ij))
        sec=len(set(tuple(sorted((taxa[i]["sector"],taxa[j]["sector"]))) for i,j in keys))
        meta=dict(split=s+1,blocks_A=len(chosen),blocks_B=len(blocks)-len(chosen),
             cells_A=sum(map(len,a)),cells_B=sum(map(len,b)),eligible_A=len(f0),eligible_B=len(f1),
             common_groups=len(keys),represented_taxa=ns,sector_types=sec)
        if len(keys)<40 or ns<25 or sec<2:
            meta["status"]="insufficient_climate_support";splitrows.append(meta);continue
        v0=np.stack([f0[ij] for ij in keys]);v1=np.stack([f1[ij] for ij in keys])
        r,good,x,y,sizes=validate(v0,v1,np.ones((1,len(keys))))
        for sign,nn in zip(("positive","negative"),sizes):
            meta[sign+"_A"]=int(nn[0][0]);meta[sign+"_B"]=int(nn[1][0])
        if not good[0] or min(int(nn[0]) for ss in sizes for nn in ss)<10:
            meta["status"]="insufficient_direction_support";splitrows.append(meta);continue
        meta.update(status="qualified",heldout_positive=r[0,0],heldout_negative=r[0,1],
            same_sign_fraction=float(((x[0]>TOL)&(y[0]>TOL)| (x[0]<-TOL)&(y[0]<-TOL)).mean()),
            mean_adjusted_T=float((x[0].mean()+y[0].mean())/2))
        i,j=np.array(keys).T
        w=mult[:,i].astype(float)*mult[:,j]
        z0,k0,_,_,_=validate(v0,v1,w)
        meta["bootstrap_valid"]=int(k0.sum())
        splitrows.append(meta);point.append(r[0]);boot.append(z0)
        print(f"split {s+1}: qualified; common groups={len(keys)}",flush=True)
    df=pd.DataFrame(splitrows);df.to_csv(OUT/"split_coverage.csv",index=False)
    assert len(df)==SPLITS
    receipt=dict(status="INSUFFICIENT_GEOGRAPHIC_SPLIT_SUPPORT",source_records=len(frame),
                 source_rows_exported=0,full_groups=len(full),qualified_splits=len(point),
                 planned_splits=SPLITS,bootstrap=d.B,block_degrees=5)
    rows=[]
    if len(point)>=12:
        p=np.mean(point,0);arr=np.stack(boot)
        keep=np.isfinite(arr).all(axis=(0,2))
        receipt.update(bootstrap_valid=int(keep.sum()))
        if keep.sum()>=.95*d.B:
            vals=arr[:,keep,:].mean(0)
            ci=np.quantile(vals,[.025,.975,.0125,.9875],axis=0)
            for j,name in enumerate(("training_positive","training_negative")):
                rows.append(dict(direction=name,heldout_mean=p[j],pointwise_lo=ci[0,j],
                                 pointwise_hi=ci[1,j],bonf2_lo=ci[2,j],bonf2_hi=ci[3,j],
                                 supported=bool(ci[2,j]>0 if j==0 else ci[3,j]<0)))
            receipt.update(status="DIRECTION_REPLICATION_COMPLETE",
                           bidirectional_supported=bool(all(r["supported"] for r in rows)))
        else:
            receipt["status"]="INSUFFICIENT_BOOTSTRAP_SUPPORT"
            rows=[dict(direction=name,heldout_mean=p[j],supported=False) for j,name in enumerate(("training_positive","training_negative"))]
    pd.DataFrame(rows,columns=["direction","heldout_mean","pointwise_lo","pointwise_hi","bonf2_lo","bonf2_hi","supported"]).to_csv(OUT/"direction_replication.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)
if __name__=="__main__":main()
