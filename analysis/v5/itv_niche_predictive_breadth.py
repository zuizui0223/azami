"""Frozen Stage B: spatially disjoint donor ITV vs target climate trace.

Only aggregate scores are exported; use authenticated S1 input. No observer
metadata access. Fixed roster, rarefaction, section-group holdout, ridge.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from analysis.v5 import itv_niche_support as A

DRAWS = 96
BOOT = 3999
PENALTY = .1
NCLIM = 5
NTRAIT = 3
DIMENSIONS = ("joint3", "angle_chroma")
MODEL_NAMES = ("M0", "M1", "M2")
MIN_TRAIN = 12
MIN_GROUPS = 3


def rng_for(key, side):
    raw = json.dumps(["azami-itv-niche-stage-b-v1",str(key),int(side)],
                     separators=(",",":")).encode()
    return np.random.default_rng(int.from_bytes(hashlib.sha256(raw).digest()[:8],"big"))


def xyz(geo):
    lat, lon = np.deg2rad(geo).T
    return np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])


def partition(draws):
    # draws: draw x 4 cells x 4 observations x features
    assert draws.ndim==4 and draws.shape[1:3]==(4,4)
    mu = draws.mean((1,2))
    cm = draws.mean(2)
    total = ((draws-mu[:,None,None,:])**2).mean((1,2))
    within = ((draws-cm[:,:,None,:])**2).mean((1,2))
    among = ((cm-mu[:,None,:])**2).mean(1)
    np.testing.assert_allclose(total, within+among, rtol=1e-9,atol=1e-10)
    return dict(mean=mu.mean(0), second=(draws**2).mean((0,1,2)),
                total=total.mean(0),within=within.mean(0),among=among.mean(0),
                max_identity_error=float(np.max(np.abs(total-within-among))))


def eligible_blocks(g):
    blocks=[]
    for _, b in g.groupby(["block_y","block_x"],sort=True):
        cells=[]
        for _, c in b.groupby(["cell_y","cell_x"],sort=True):
            if len(c)>=A.MIN_RECORDS:
                cells.append(c.sort_values("obs_id").row_index.to_numpy(int))
        if len(cells)>=A.MIN_CELLS:
            blocks.append(cells)
    return blocks


def rarefy(blocks, values, key, side):
    assert len(blocks)>=2
    rng=rng_for(key,side)
    ix=np.empty((DRAWS,4,4),int)
    for r in range(DRAWS):
        k=0
        for bi in rng.choice(len(blocks),2,replace=False):
            b=blocks[bi]
            for ci in rng.choice(len(b),2,replace=False):
                ix[r,k]=rng.choice(b[ci],4,replace=False)
                k+=1
    assert all(len(np.unique(i))==A.FIXED_DEPTH for i in ix)
    m=partition(values[ix])
    m["counts"]=np.array([len(blocks),sum(map(len,blocks)),
                          sum(len(c) for b in blocks for c in b)],float)
    return m


def donor_scale(m, train):
    mu=np.mean([m[i]["mean"][:8] for i in train],axis=0)
    s=np.mean([m[i]["second"][:8] for i in train],axis=0)-mu**2
    if not np.isfinite(s).all() or (s<=1e-12).any():
        raise ValueError("TRAIN_DONOR_ZERO_OR_INVALID_SCALE")
    return s


def features(m, target, scale, dim):
    ti=slice(5,8 if dim=="joint3" else 7)
    base=np.array([np.sum(m["total"][:5]/scale[:5]),
                   np.log1p(6371*np.sqrt(np.sum(m["total"][8:]))),
                   *np.log1p(m["counts"])])
    w=np.sum(m["within"][ti]/scale[ti])
    a=np.sum(m["among"][ti]/scale[ti])
    t=np.sum(m["total"][ti]/scale[ti])
    np.testing.assert_allclose(t,w+a,rtol=1e-9,atol=1e-10)
    y=float(np.sum(target["total"][:5]/scale[:5]))
    return [base,np.r_[base,t],np.r_[base,w,a]],y


def ridge_predict(x,y,test):
    x=np.asarray(x,float);y=np.asarray(y,float);test=np.asarray(test,float)
    mu=x.mean(0);sd=x.std(0);good=sd>1e-12
    z=np.zeros_like(x);z[:,good]=(x[:,good]-mu[good])/sd[good]
    zz=np.zeros_like(test);zz[:,good]=(test[:,good]-mu[good])/sd[good]
    yc=y-y.mean()
    beta=np.linalg.solve(z.T@z/len(z)+PENALTY*np.eye(x.shape[1]),z.T@yc/len(z))
    return y.mean()+zz@beta


def predict(moments,groups):
    n=len(groups)
    unique=np.unique(groups)
    assert moments.shape==(n,2)
    out=np.full((2,2,n,3),np.nan)
    truth=np.full((2,n),np.nan)
    train_sizes=[]
    for g in unique:
        test=np.flatnonzero(groups==g)
        train=np.flatnonzero(groups!=g)
        nt=len(train);ng=len(np.unique(groups[train]))
        train_sizes.append((nt,ng))
    if any(nt<MIN_TRAIN or ng<MIN_GROUPS for nt,ng in train_sizes):
        return None,None,train_sizes
    for h in range(2):
        for g in unique:
            train=np.flatnonzero(groups!=g);test=np.flatnonzero(groups==g)
            donor=moments[:,h];target=moments[:,1-h]
            scale=donor_scale(donor,train)
            for j,dim in enumerate(DIMENSIONS):
                xy=[features(donor[i],target[i],scale,dim) for i in range(n)]
                y=np.array([v[1] for v in xy])
                if j==0:
                    truth[h,test]=y[test]
                else:
                    np.testing.assert_allclose(truth[h,test],y[test],atol=1e-12,rtol=0)
                for k in range(3):
                    x=np.stack([v[0][k] for v in xy])
                    out[j,h,test,k]=ridge_predict(x[train],y[train],x[test])
    assert np.isfinite(out).all() and np.isfinite(truth).all()
    np.testing.assert_allclose(out[0,:,:,0],out[1,:,:,0],atol=1e-12,rtol=0)
    return out,truth,train_sizes


def aggregate_scores(pred,truth,groups):
    n=len(groups);uniq,gi=np.unique(groups,return_inverse=True)
    ng=len(uniq);cnt=np.bincount(gi)
    rng=np.random.default_rng(2026121004)
    counts=rng.multinomial(ng,np.full(ng,1/ng),size=BOOT)
    bw=counts[:,gi].astype(float)
    # Paired conditional resampling of section-or-unmapped groups; no refits.
    rows=[]
    for dim,j in zip(DIMENSIONS,range(2)):
        err=pred[j]-truth[:,:,None]
        for loss,l in (("mse",err**2),("mae",abs(err))):
            for direction,sl in (("pooled",l.mean(0)),("A_to_B",l[0]),("B_to_A",l[1])):
                for weight,w in (("taxon_equal",np.ones(n)),("group_equal",1/cnt[gi])):
                    w=w/w.sum()
                    mean=w@sl
                    for a,b in ((0,1),(1,2),(0,2)):
                        gain=sl[:,a]-sl[:,b]
                        val=float(w@gain)
                        row=dict(traits=dim,loss=loss,direction=direction,weight=weight,
                                 simpler=MODEL_NAMES[a],complex=MODEL_NAMES[b],
                                 taxa=n,groups=ng,simpler_loss=float(mean[a]),
                                 complex_loss=float(mean[b]),gain=val,
                                 relative_gain=float(val/mean[a]) if mean[a]>0 else None,
                                 conditional_lo=None,conditional_hi=None)
                        if loss=="mse" and direction=="pooled" and weight=="taxon_equal":
                            ww=bw*w[None,:]
                            bg=(ww@gain)/ww.sum(1)
                            lo,hi=np.quantile(bg,[.025,.975])
                            row.update(conditional_lo=float(lo),conditional_hi=float(hi))
                        rows.append(row)
    return rows


def selftest():
    rng=np.random.default_rng(9)
    a=rng.normal(size=(DRAWS,4,4,11))
    m=partition(a)
    np.testing.assert_allclose(m["total"],m["within"]+m["among"],atol=1e-12)
    vals=rng.normal(size=(40,11))
    blocks=[[np.arange(j,j+4) for j in (i,i+4)] for i in (0,8,16,24)]
    r=rarefy(blocks,vals,"synthetic",0)
    rr=rarefy(blocks,vals,"synthetic",0)
    np.testing.assert_allclose(r["total"],rr["total"],atol=0,rtol=0)
    np.testing.assert_array_equal(r["counts"],[4,8,32])
    ms=np.empty(3,object)
    for i in range(3):
        ms[i]=partition(rng.normal(size=(DRAWS,4,4,11)))
    s=donor_scale(ms,[0,1])
    ms[2]=partition(rng.normal(size=(DRAWS,4,4,11))*100)
    np.testing.assert_allclose(s,donor_scale(ms,[0,1]),atol=0,rtol=0)
    x=np.arange(20,dtype=float).reshape(-1,1)
    y=2*x[:,0]
    base=np.zeros_like(x)
    pred0=ridge_predict(base[:16],y[:16],base[16:])
    pred1=ridge_predict(x[:16],y[:16],x[16:])
    assert np.mean((pred1-y[16:])**2)<np.mean((pred0-y[16:])**2)
    np.testing.assert_allclose(ridge_predict(x[:16],np.ones(16),x[16:]),1)
    # All effects are zero when predictions are identical.
    p=np.ones((2,2,8,3));t=np.zeros((2,8));g=np.arange(8)//2
    r1=aggregate_scores(p,t,g);r2=aggregate_scores(p,t,g)
    assert r1==r2 and len(r1)==72 and all(r["gain"]==0 for r in r1)
    print("PASS rarefaction identity/determinism, training-only scale, ridge signal/null, score resampling",flush=True)


def execute(source,receipt,out):
    from analysis.v5 import part1_common_scale_bridge as B
    from analysis.v5.part1_section_integration import resolve
    from analysis.v5.part1_section_workflow import MAP

    d,prov=B.load_source(source,receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,usecols=["obs_id","accepted_key","taxon_name","latitude","longitude"],
                    dtype={"obs_id":str},low_memory=False)
    q=raw.loc[d.index].copy()
    assert q.obs_id.is_unique and q.obs_id.notna().all()
    np.testing.assert_array_equal(q.accepted_key.to_numpy(),d.accepted_key.to_numpy())
    np.testing.assert_array_equal(q[["latitude","longitude"]].to_numpy(),d[["latitude","longitude"]].to_numpy())
    keys=sorted(d.accepted_key.unique())
    m=pd.read_csv(MAP)
    assert len(m)==174 and m.species.is_unique
    lab=resolve(raw,keys,dict(zip(m.species,m.scheme+":"+m.section)))
    labels=dict(zip(keys,lab))
    assert int((lab!="unmapped").sum())==100
    q["user_id"]=pd.NA
    x=A.spatial_index(q)
    audit=A.support(x,labels,"geography")
    expect=(26,126427,417,3371,24,8)
    got=tuple(audit[k] for k in ("taxa_both","eligible_records_before_rarefaction","eligible_blocks",
                "eligible_cells","mapped_taxa","section_or_unmapped_taxon_groups"))
    assert got==expect and audit["gate"],"FROZEN_STAGE_A_SUPPORT_DRIFT"
    # A.spatial_index preserves identities; map through observation ID, not merge order.
    index=pd.Series(np.arange(len(q)),index=q.obs_id)
    x["row_index"]=x.obs_id.map(index)
    assert x.row_index.is_unique and x.row_index.notna().all()
    cols=list(B.CLIMATE+B.EXTRA)+list(B.PHENOTYPE)
    assert len(cols)==8
    values=np.column_stack([d[cols].to_numpy(float),xyz(q[["latitude","longitude"]].to_numpy(float))])
    assert np.isfinite(values).all()
    roster=[]
    for key,g in x.groupby("accepted_key",sort=True):
        bs=[eligible_blocks(g.loc[g.side.eq(h)]) for h in (0,1)]
        if min(map(len,bs))<2:continue
        i0={int(i) for b in bs[0] for c in b for i in c}
        i1={int(i) for b in bs[1] for c in b for i in c}
        assert not (i0&i1)
        group="section:"+labels[key] if labels[key]!="unmapped" else "taxon:"+str(key)
        roster.append((group,[rarefy(bs[h],values,key,h) for h in (0,1)]))
    assert len(roster)==26
    groups=np.array([z[0] for z in roster])
    moments=np.empty((len(roster),2),object)
    for i,z in enumerate(roster):
        moments[i,:]=z[1]
    assert len(np.unique(groups))==8
    pred,truth,sizes=predict(moments,groups)
    rec=dict(status="COMPLETE" if pred is not None else "INSUFFICIENT_TRAIN_FOLD",
             aggregate_only=True,source=prov,stage_a_counts=list(got),taxa=len(roster),
             groups=len(sizes),min_training_taxa=min(s[0] for s in sizes),
             min_training_groups=min(s[1] for s in sizes),
             draws=DRAWS,records_per_half=A.FIXED_DEPTH,lambda_ridge=PENALTY,
             observer_independent=False,geographic_within_taxon_disjoint=True,
             max_variance_identity_error=max(m["max_identity_error"] for m in moments.flat),
             score_bootstrap=BOOT,score_interval_type="conditional_group_resampling_no_refit")
    out.mkdir(parents=True,exist_ok=False)
    if pred is not None:
        rows=aggregate_scores(pred,truth,groups)
        assert len(rows)==72
        pd.DataFrame(rows).to_csv(out/"scores.csv",index=False)
        rec["score_rows"]=len(rows)
        for r in rows:
            if r["direction"]=="pooled" and r["loss"]=="mse" and r["weight"]=="taxon_equal":
                print("ITV_PREDICTIVE_SCORE",json.dumps(r),flush=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("ITV_PREDICTIVE_RECEIPT",json.dumps(rec),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    for name in ("source","receipt","out"):
        p.add_argument("--"+name,type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:execute(a.source,a.receipt,a.out)
