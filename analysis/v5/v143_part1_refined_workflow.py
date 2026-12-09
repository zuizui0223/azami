"""V14.3 workflow refinement, with unchanged primary estimator and private blocks.

Run both historical replays and their seven-table audit first. Separately
audit R2 all_cells:within_pair by an exact endpoint-moment implementation and
a conditional shared geographic-block multiplier sensitivity. No new primary
test, geography-adjusted coefficient, phylogenetic correction or model search.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5.v143_part1_processed_inputs import read_processed, EXPECTED
from analysis.v4 import s1_h3_climate_analogue_alignment as h

AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
TRAITS=("angle","chroma","outline")
B=1999
SEED=20261209
N_BLOCKS=9*18
DRAWS=24
REFERENCE=Path("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv")

def geographic_blocks(coords):
    """Fixed 20-degree blocks anchored at -90/-180, not selected by results."""
    a=np.asarray(coords,float)
    if a.ndim!=2 or a.shape[1]!=2 or not np.isfinite(a).all():
        raise ValueError("Invalid cell representative coordinates")
    if (np.abs(a[:,0])>90).any() or (np.abs(a[:,1])>180).any():
        raise ValueError("Invalid coordinate extent")
    lat=np.minimum(8,np.floor((a[:,0]+90)/20).astype(int))
    lon=np.minimum(17,np.floor((a[:,1]+180)/20).astype(int))
    return (lat*18+lon).astype(np.int64)

def endpoint_moments(x,y,w):
    """Weighted covariance for each taxon; cross-endpoint covariance of a
    signed difference equals the sum of the two endpoint covariances when
    all combinations have product weights and are centered within a pair."""
    w=np.asarray(w,float)
    w=w/w.sum(axis=-1,keepdims=True)
    mx=np.einsum("bkn,kni->bki",w,x)
    my=np.einsum("bkn,kni->bki",w,y)
    xc=x[None,:,:,:]-mx[:,:,None,:]
    yc=y[None,:,:,:]-my[:,:,None,:]
    xx=np.einsum("bkn,bkni,bknj->bkij",w,xc,xc,optimize=True)
    xy=np.einsum("bkn,bkni,bknj->bkij",w,xc,yc,optimize=True)
    return xx,xy

def node_weights(mult,i,j,k):
    group=mult[:,i].astype(float)*mult[:,j]
    d=group.sum(axis=1)
    ok=d>0
    inc=np.zeros((len(i),k))
    inc[np.arange(len(i)),i]=1
    inc[np.arange(len(i)),j]=1
    nw=(group/np.where(ok,d,1)[:,None])@inc
    return nw,ok

def pool(nw,m):
    if m.shape[0]==1:
        return np.einsum("bk,kij->bij",nw,m[0],optimize=True)
    return np.einsum("bk,bkij->bij",nw,m,optimize=True)

def fit(xx,xy,ok):
    finite=np.isfinite(xx).all(axis=(1,2))&np.isfinite(xy).all(axis=(1,2))
    ids=np.flatnonzero(ok&finite)
    eigen=np.linalg.eigvalsh(xx[ids])
    ids=ids[(eigen[:,-1]>0)&(eigen[:,0]>1e-12*eigen[:,-1])]
    out=np.full_like(xy,np.nan)
    out[ids]=np.linalg.solve(xx[ids],xy[ids])
    return out

def selftest():
    rng=np.random.default_rng(34)
    x=rng.normal(size=(3,8,5))
    y=rng.normal(size=(3,8,3))
    i,j=np.array([0,1]),np.array([1,2])
    mult=np.array([[1,2,1],[2,1,2]])
    w=rng.uniform(.2,2,size=(2,3,8))
    xx,xy=endpoint_moments(x,y,w)
    nw,ok=node_weights(mult,i,j,3)
    px,py=pool(nw,xx),pool(nw,xy)
    assert ok.all()
    for b in range(2):
        gw=mult[b,i]*mult[b,j];gw=gw/gw.sum()
        dxs=[];dys=[]
        for a,c in zip(i,j,strict=True):
            weights=np.outer(w[b,a],w[b,c]).ravel()
            weights/=weights.sum()
            dx=(x[a,:,None,:]-x[c,None,:,:]).reshape(64,5)
            dy=(y[a,:,None,:]-y[c,None,:,:]).reshape(64,3)
            dx-=weights@dx
            dy-=weights@dy
            dxs.append((dx*weights[:,None]).T@dx)
            dys.append((dx*weights[:,None]).T@dy)
        np.testing.assert_allclose(px[b],np.einsum("g,gij->ij",gw,dxs),atol=1e-12)
        np.testing.assert_allclose(py[b],np.einsum("g,gij->ij",gw,dys),atol=1e-12)
    a,c=endpoint_moments(x,y,np.ones((1,3,8)))
    b,d=endpoint_moments(x,y,np.broadcast_to(np.arange(1,4)[None,:,None],(2,3,8)))
    np.testing.assert_allclose(np.broadcast_to(a,b.shape),b,atol=1e-12)
    np.testing.assert_allclose(np.broadcast_to(c,d.shape),d,atol=1e-12)
    np.testing.assert_array_equal(geographic_blocks([[-90,-180],[90,180],[0,0]]),[0,161,81])
    print("Synthetic direct-dyad equivalence, weight normalization, and block boundaries passed.",flush=True)

def sidecar(path,grain,k,n):
    matrix=path/f"grain_{grain}.npz"
    with np.load(path/f"grain_{grain}_blocks.npz",allow_pickle=False) as f:
        if set(f.files)!={"blocks","matrix_sha256"}:
            raise ValueError("Unexpected private sidecar schema")
        b=f["blocks"]
        digest=str(f["matrix_sha256"].item())
    if digest!=hashlib.sha256(matrix.read_bytes()).hexdigest():
        raise ValueError("Private sidecar not aligned to replay input")
    if b.dtype.kind not in "iu" or b.shape!=(n,) or not ((b>=0)&(b<N_BLOCKS)).all():
        raise ValueError("Invalid block support")
    with np.load(matrix,allow_pickle=False) as f:
        o=f["offsets"]
    if len(o)!=k+1:
        raise ValueError("Taxon offsets mismatch")
    return [b[o[t]:o[t+1]] for t in range(k)]

def diagnostic(path,grain,reference):
    taxa,n,_=read_processed(path/f"grain_{grain}.npz",grain)
    k=len(taxa)
    blocks=sidecar(path,grain,k,n)
    sectors=np.array([t["sector"] for t in taxa])
    # Exactly the historical draw and taxon-bootstrap streams.
    rng=np.random.default_rng(20261109)
    oldmult=np.vstack([np.ones(k),np.random.default_rng(20261112).multinomial(k,np.full(k,1/k),size=499)])
    mult=np.random.default_rng(SEED+grain).multinomial(k,np.full(k,1/k),size=B)
    # Identical global block weights shared across taxa, endpoints and draws.
    blockmult=np.random.default_rng(SEED).exponential(size=(B,N_BLOCKS))
    modes={"old":oldmult,"taxon":mult,"crossed":mult}
    acc={key:[np.zeros((len(m),5,5)),np.zeros((len(m),5,3)),np.ones(len(m),bool)] for key,m in modes.items()}
    used=set()
    groups=[]
    for _ in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,picks,strict=True)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,picks,strict=True)])
        b=np.stack([v[a] for v,a in zip(blocks,picks,strict=True)])
        p,s=h.matched_pairs(x,y,sectors,h.CLIMATE_ANALOG_Z*np.sqrt(5/3))
        if s["status"]!="qualified":
            raise ValueError("Original draw support drift")
        i,j=p["i"],p["j"]
        used.update(b[np.unique(np.r_[i,j])].ravel().tolist())
        groups.append(len(i))
        base=endpoint_moments(x,y,np.ones((1,k,8)))
        crossed=endpoint_moments(x,y,blockmult[:,b])
        for key,m in modes.items():
            nw,ok=node_weights(m,i,j,k)
            cx,cy=crossed if key=="crossed" else base
            acc[key][0]+=pool(nw,cx)/DRAWS
            acc[key][1]+=pool(nw,cy)/DRAWS
            acc[key][2]&=ok
    fits={key:fit(*v) for key,v in acc.items()}
    old=fits["old"]
    if not np.isfinite(old).all():
        raise ValueError("Original 499-draw fit drift")
    point=old[0]
    oldlo,oldhi=np.quantile(old[1:],[.025,.975],axis=0)
    ref=reference[(reference.degrees==grain)&(reference["sample"]=="all_cells")&(reference.scale=="within_pair")].set_index(["axis","trait"])
    if len(ref)!=15:
        raise ValueError("Original signed reference schema drift")
    # A separate algebraic implementation must reproduce every focal-family row.
    for a,axis in enumerate(AXES):
        for t,trait in enumerate(TRAITS):
            v=ref.loc[(axis,trait)]
            np.testing.assert_allclose([point[a,t],oldlo[a,t],oldhi[a,t]],[v.beta,v.lo,v.hi],rtol=1e-8,atol=1e-10)
    intervals={}
    valid={}
    for key in ("taxon","crossed"):
        q=fits[key]
        good=np.isfinite(q).all(axis=(1,2))
        valid[key]=int(good.sum())
        if valid[key]<.95*B:
            raise ValueError("Insufficient conditional multiplier support")
        intervals[key]=np.quantile(q[good],[.025,.975],axis=0)
    rows=[]
    for a,axis in enumerate(AXES):
        for t,trait in enumerate(TRAITS):
            rows.append(dict(degrees=grain,axis=axis,trait=trait,beta=point[a,t],
                original_lo=oldlo[a,t],original_hi=oldhi[a,t],
                taxon_only_lo=intervals["taxon"][0,a,t],taxon_only_hi=intervals["taxon"][1,a,t],
                crossed_lo=intervals["crossed"][0,a,t],crossed_hi=intervals["crossed"][1,a,t]))
    support=dict(degrees=grain,taxa=k,cells=n,draws=DRAWS,original_bootstrap=499,
        new_replicates=B,valid_taxon=valid["taxon"],valid_crossed=valid["crossed"],
        represented_blocks=len(used),mean_pairs=float(np.mean(groups)),minimum_pairs=min(groups))
    print(f"Grain {grain}: all 15 original R2 estimates and intervals reproduced; conditional geographic sensitivity complete.",flush=True)
    return rows,support

def run_module(name,*args):
    subprocess.run([sys.executable,"-m",name,*map(str,args)],check=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--input",type=Path,default=Path("work/v143_part1_private_inputs"))
    p.add_argument("--replay",type=Path,default=Path("work/v143_refined_recomputed"))
    p.add_argument("--output",type=Path,default=Path("work/v143_refined_aggregate"))
    args=p.parse_args()
    selftest()
    if args.self_test:
        return
    roots=[x.resolve() for x in (args.input,args.replay,args.output)]
    if any(a==b or a in b.parents or b in a.parents for i,a in enumerate(roots) for b in roots[i+1:]):
        raise ValueError("Private and output directories must be separate")
    if args.replay.exists() or args.output.exists():
        raise ValueError("Refuse stale output; use new paths")
    for g in EXPECTED:
        taxa,n,_=read_processed(args.input/f"grain_{g}.npz",g)
        sidecar(args.input,g,len(taxa),n)
    run_module("analysis.v5.v143_part1_replay_kernel","--input",args.input,"--output",args.replay)
    run_module("analysis.v5.v143_part1_replay_kernel","--input",args.input,"--output",args.replay,"--matched-three")
    run_module("analysis.v5.v143_part1_replay_audit","--input",args.input,"--replay",args.replay,"--output",args.output)
    reference=pd.read_csv(REFERENCE)
    rows=[];support=[]
    for g in EXPECTED:
        a,b=diagnostic(args.input,g,reference)
        rows.extend(a);support.append(b)
    assert len(rows)==30 and len(support)==2
    pd.DataFrame(rows).to_csv(args.output/"r2_fixed_support_block_sensitivity.csv",index=False)
    pd.DataFrame(support).to_csv(args.output/"r2_block_support.csv",index=False)
    (args.output/"workflow_receipt.json").write_text(json.dumps(dict(
        status="REFINED_WORKFLOW_VERIFIED",original_tables=7,original_rows=240,
        r2_original_point_and_interval_replay_rows=30,bootstrap=B,
        original_point_estimates_unchanged=True,original_p_and_holm_unchanged=True,
        sensitivity="Fixed original cell draws, taxon-pair eligibility and five-axis estimand; whole taxon resampling and positive shared 20-degree geographic block weights on endpoints; recompute within-pair centering. Equal group/draw weighting retained.",
        limitations="Conditional pointwise intervals, not a calibrated spatial null, not full spatial or phylogenetic correction. Fixed original roster, selected cells and pair eligibility; no raw source, coordinates or blocks exported. No new primary tests, no manuscript or Part II changes."
    ),indent=2)+"\n")
    print("Refined workflow passed: seven frozen tables/240 rows; all 30 signed R2 points and original intervals matched.",flush=True)

if __name__=="__main__":
    main()
