"""Supplemental direct contrast of frozen native Part I within/cross-sector
distance effects. Preserve V14.3 estimates and the December 7 distance
family; no new scale, roster, climate variables, pair selection or model.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v4.s1_climate_trait_hypervolume import geo_aggregate, standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.v143_part1_processed_inputs import read_processed, EXTRA
from analysis.v5 import part1_bidirectional_distance as bd

BOOT=19999
CHUNK=256
TERMS=bd.EFFECTS
REF=Path("analysis/v5/results/v143_hierarchical_contrast/frozen_distance_joint.csv")
SOURCE=Path("analysis/v5/part1_bidirectional_distance.py")
SOURCE_BLOB="742a17ea89af36f66ddaf615f6e57f21b64d1d47"

def blob(path):
    raw=path.read_bytes()
    return hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()

def fit_joint(assembly,nodes,within):
    i,j=assembly["i"],assembly["j"]
    ok=assembly["ok"]
    assert bd.support(i,j,np.ones(len(i),bool)) and bd.support(i,j,ok)
    raw=[];standard=[]
    for start in range(0,len(nodes),CHUNK):
        v=nodes[start:start+CHUNK]
        w=v[:,i].astype(float)
        if not within:w*=v[:,j]
        den=w.sum(1)
        n=np.divide(w,den[:,None],out=np.zeros_like(w),where=den[:,None]>0)
        # Joint endpoint only. Within-group moments and original group weights.
        xx=(n@assembly["xx"].reshape(len(i),4)).reshape(-1,2,2)
        xy=n@assembly["xy"][:,:,0]
        yy=n@assembly["yy"][:,0]
        sd=np.sqrt(np.maximum(np.diagonal(xx,axis1=1,axis2=2),0))
        safe=np.where(sd>1e-12,sd,1.)
        cor=xx/safe[:,:,None]/safe[:,None,:]
        ev=np.linalg.eigvalsh(cor)
        good=(den>0)&(sd>1e-12).all(1)&(ev[:,0]>1e-9)&(ev[:,0]*1e9>ev[:,1])&(yy>1e-12)
        b=np.full((len(v),3),np.nan)
        if good.any():
            b[good,:2]=np.linalg.solve(cor[good],(xy[good]/safe[good])[...,None])[...,0]/safe[good]
        # Identical matched analogue-control contrast and recurrent support.
        ww=w*ok[None,:];d=ww.sum(1)
        b[:,2]=np.divide(ww@np.nan_to_num(assembly["ac"][:,0]),d,out=np.full(len(v),np.nan),where=d>0)
        s=b.copy()
        s[:,:2]=np.divide(b[:,:2]*sd,np.sqrt(np.maximum(yy,0))[:,None],
                          out=np.full_like(b[:,:2],np.nan),where=yy[:,None]>1e-12)
        raw.append(b);standard.append(s)
    return np.concatenate(raw),np.concatenate(standard)

def summary(v):
    p=float(v[0]);x=v[1:];x=x[np.isfinite(x)]
    if not np.isfinite(p) or len(x)<.9*BOOT:return dict(estimate=p,lo=np.nan,hi=np.nan,p=np.nan,valid=len(x))
    lo,hi=np.quantile(x,[.025,.975])
    return dict(estimate=p,lo=float(lo),hi=float(hi),
                p=float((1+np.count_nonzero(abs(x-p)>=abs(p)))/(1+len(x))),valid=len(x))

def verify(deg,within,assembly,std,ref):
    i,j=assembly["i"],assembly["j"]
    lev="within_taxon" if within else "cross_sector_taxon_pair"
    rows=[]
    for k,term in enumerate(TERMS):
        keep=assembly["ok"] if k==2 else np.ones(len(i),bool)
        n=len(np.unique(np.r_[i[keep],j[keep]]));g=int(keep.sum())
        q=ref[(ref.degrees==deg)&(ref.level==lev)&(ref.term==term)]
        assert len(q)==1
        q=q.iloc[0]
        assert (n,g)==(int(q.taxa),int(q.groups))
        s=summary(std[:,k])
        np.testing.assert_allclose([s["estimate"],s["lo"],s["hi"]],
                                   [q.estimate,q.lo,q.hi],rtol=1e-8,atol=1e-8)
        assert s["valid"]==q.valid
        # Centered bootstrap p is approximate; historical values remain frozen.
        np.testing.assert_allclose(s["p"],q.p,rtol=0,atol=1/(BOOT+1)+1e-10)
        rows.append(dict(degrees=deg,level=lev,term=term,taxa=n,groups=g,
            replayed_estimate=s["estimate"],replayed_lo=s["lo"],replayed_hi=s["hi"],
            replayed_p=s["p"],frozen_estimate=q.estimate,frozen_lo=q.lo,frozen_hi=q.hi,
            frozen_p=q.p,frozen_holm=q.holm_final,valid=s["valid"]))
    return rows

def evaluate(frame,matrix_dir,output):
    assert blob(SOURCE)==SOURCE_BLOB
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    output=Path(output);matrix_dir=Path(matrix_dir)
    if output.exists():raise ValueError("Refuse stale output")
    ref=pd.read_csv(REF)
    assert len(ref)==12
    contrasts=[];replay=[];levels=[]
    for deg in (1,5):
        c,_=geo_aggregate(frame,deg,EXTRA);z,_=standardise_cells(c,EXTRA)
        taxa=h.eligible_taxa(z)
        prior,n,_=read_processed(matrix_dir/f"grain_{deg}.npz",deg)
        assert len(z)==n and len(taxa)==len(prior)
        for t,p,(key,g) in zip(taxa,prior,z.groupby("accepted_key",sort=True),strict=True):
            assert t["taxon"]==str(key) and t["sector"]==p["sector"]
            t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
            t["geo"]=g[["latitude","longitude"]].to_numpy()
            np.testing.assert_array_equal(t["x"],p["x"])
            np.testing.assert_array_equal(t["y"],p["y"])
        sec=np.array([t["sector"] for t in taxa])
        # One shared resampling stream, not independent within/cross draws.
        node=bd.taxon_weights(sec,BOOT,np.random.default_rng(bd.SEED))
        a={within:bd.assemble(taxa,within) for within in (True,False)}
        fits={within:fit_joint(a[within],node,within) for within in (True,False)}
        for within in (True,False):
            raw,std=fits[within]
            replay+=verify(deg,within,a[within],std,ref)
            for k,term in enumerate(TERMS):
                s=summary(raw[:,k])
                levels.append(dict(degrees=deg,level="within" if within else "cross_sector",
                    term=term,common_units_estimate=s["estimate"],lo=s["lo"],hi=s["hi"],valid=s["valid"]))
        raww,stdw=fits[True];rawc,stdc=fits[False]
        for k,term in enumerate(TERMS):
            # Raw slope units are common within a grain; restandardized
            # slopes have level-specific SD and are descriptive sensitivity.
            s=summary(raww[:,k]-rawc[:,k])
            std=summary(stdw[:,k]-stdc[:,k])
            contrasts.append(dict(degrees=deg,term=term,
                within=raww[0,k],cross_sector=rawc[0,k],**s,
                standardized_difference=std["estimate"],
                standardized_difference_lo=std["lo"],standardized_difference_hi=std["hi"],
                standardized_difference_valid=std["valid"]))
        print(f"Grain {deg}: six original point estimates and intervals reproduced; paired level differences computed.",flush=True)
    q=pd.DataFrame(contrasts)
    assert len(q)==6 and len(replay)==len(levels)==12
    q["holm6"]=np.where(q.p.notna(),multipletests(q.p.fillna(1),method="holm")[1],np.nan)
    output.mkdir(parents=True)
    q.to_csv(output/"direct_level_contrasts.csv",index=False)
    pd.DataFrame(replay).to_csv(output/"historical_replay.csv",index=False)
    pd.DataFrame(levels).to_csv(output/"level_common_units.csv",index=False)
    (output/"receipt.json").write_text(json.dumps(dict(
        status="FROZEN_LEVEL_CONTRAST_COMPLETE",source_records=157822,source_taxa=242,
        reference_commit="10629c2b61bb35bfcc1e9cd089ea9151f7cca9f7",reference_table_blob="403ac455f4df0d2a4aa7c50beabeff9de05351f0",
        original_distance_implementation_blob=SOURCE_BLOB,original_rows_replayed=12,
        contrast_rows=6,bootstrap=BOOT,draws=24,rarefy=8,
        comparison="Within-taxon minus cross-sector taxon-pair estimates, common within-grain trait z-distance units. Climate RMS distance and log(1+km/100) slope; matched analogue minus control distance. Same node multiplicities and original group weights.",
        interpretation="Exploratory difference of two existing conditional estimands; different pair supports and geographic/taxonomic composition, not a pure effect of taxonomic level, phylogenetic correction, evolution or causal climate response. Centered conditional node-bootstrap tail approximations; six Holm contrasts, pointwise intervals. No full spatial-null calibration. Original 12 marginal estimates and inference untouched. No new primary ecological claims or scale selection."
    ),indent=2)+"\n")
    print("CONTRAST_RESULTS_BEGIN\n"+q.to_csv(index=False,float_format="%.10g")+"CONTRAST_RESULTS_END",flush=True)

def selftest():
    assert blob(SOURCE)==SOURCE_BLOB
    rng=np.random.default_rng(4)
    x=rng.normal(size=(4,28,2))
    y=x[:,:,0]*.5+x[:,:,1]*.8
    x-=x.mean(1,keepdims=True);y-=y.mean(1,keepdims=True)
    a=dict(i=np.arange(4),j=np.arange(4),ok=np.ones(4,bool),
           xx=np.einsum("gni,gnj->gij",x,x)/28,
           xy=(np.einsum("gni,gn->gi",x,y)/28)[:,:,None],
           yy=np.mean(y*y,axis=1)[:,None],ac=np.ones((4,1))*.2)
    # Repeat independent groups to pass historical numerical group support.
    a={k:np.tile(v,(5,)+(1,)*(v.ndim-1)) for k,v in a.items()}
    a["i"]=a["j"]=np.arange(20)
    b,s=fit_joint(a,np.ones((1,20)),True)
    np.testing.assert_allclose(b,[[.5,.8,.2]],atol=1e-12)
    assert np.isfinite(s).all()
    print("Shared-weight joint fit and common-unit coefficient test passed.",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true",required=True)
    p.parse_args()
    selftest()
