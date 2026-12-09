"""V19 grid-free R1: observed Wendland-weighted local distributions, and
a climate-free cross-fitted spatial-field diagnostic on identical support.
No angular phenotype cells; 20-degree blocks only define model holdouts.
Adaptive observation-only neighbourhoods, not fitted ecological ranges.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import v19_continuous_wendland as S
from analysis.v5 import v19_observed_regional_distribution as R
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector

B,D,F,J=S.B,R.D,S.F,S.J
SEED=20261209
K=16
MIN_H=1.
MAX_H=100. # previous fixed Part II local comparison radius, not an estimated range
MIN_EFFECTIVE=4.
MAX_CANDIDATES=128
MAX_ANCHORS=64
MIN_PAIRS=8
SCOPES=("observed_all","observed_same_fold","space_only_residual_same_fold")
METRICS=R.METRICS

def chord(km):return 2*np.sin(np.asarray(km)/(2*F.EARTH))
def arc(d):return 2*F.EARTH*np.arcsin(np.clip(np.asarray(d)/2,0,1))

def farthest_candidates(geo):
    """Fixed maximin geographic support; outcome-free, one center per distinct
    coordinate. No claim that anchor density represents occupied range area."""
    v=np.unique(geo,axis=0)
    xyz=F.unit(v)
    if not len(v):return v
    center=xyz.mean(0)
    k=int(np.argmax(xyz@center))
    nearest=np.full(len(v),np.inf)
    ids=[]
    for _ in range(min(len(v),MAX_CANDIDATES)):
        ids.append(k)
        nearest=np.minimum(nearest,np.sum((xyz-xyz[k])**2,axis=1))
        nearest[ids]=-1
        k=int(np.argmax(nearest))
    return v[ids]

def weighted_median(x,w):
    ans=[]
    for j in range(x.shape[1]):
        ix=np.argsort(x[:,j],kind="stable")
        a=np.cumsum(w[ix]);p=np.searchsorted(a,.5*a[-1])
        ans.append(x[ix[min(p,len(ix)-1)],j])
    return np.asarray(ans)

def anchors_for_taxon(geo,x,y,residual,fold):
    """Adaptive local Wendland empirical measure. Radius depends on the
    16th nearest observation, bounded to 1..100 km; effective support >=4.
    It is distinct from the fitted 900/2000-km spatial mean field.
    """
    xyz=F.unit(geo);tree=cKDTree(xyz);out=[]
    for a in farthest_candidates(geo):
        z=F.unit(a[None,:])[0]
        distance,_=tree.query(z,k=min(K,len(geo)))
        h=float(np.clip(1.5*arc(np.max(distance)),MIN_H,MAX_H))
        radius=float(chord(h))
        ix=np.asarray(tree.query_ball_point(z,radius),int)
        u=np.linalg.norm(xyz[ix]-z,axis=1)/radius
        use=u<1
        ix=ix[use];u=u[use]
        if len(ix)<4:continue
        w=(1-u)**4*(1+4*u);w=w/w.sum()
        eff=float(1/(w@w))
        if eff<MIN_EFFECTIVE:continue
        folds=np.unique(fold[ix])
        out.append(dict(ix=ix,w=w,h=h,eff=eff,geo=a,x=weighted_median(x[ix],w),
                        med=weighted_median(y[ix],w),rmed=weighted_median(residual[ix],w),
                        fold=int(folds[0]) if len(folds)==1 else -1))
        if len(out)==MAX_ANCHORS:break
    return out

def prepare(d,x,y,residual,fold,g):
    geo=d[["latitude","longitude"]].to_numpy(float)
    taxa=[];all_anchors=0;taxa_any=0
    for k in np.unique(g):
        ii=np.flatnonzero(g==k)
        if len(ii)<R.MIN_TAXON:continue
        local=anchors_for_taxon(geo[ii],x[ii],y[ii],residual[ii],fold[ii])
        all_anchors+=len(local);taxa_any+=bool(local)
        if len(local)<R.RARE:continue
        count=len(np.unique(np.concatenate([a["ix"] for a in local])))
        if count<R.MIN_TAXON:continue
        sector=int(np.bincount(geographic_sector(np.array([a["geo"][1] for a in local])),minlength=3).argmax())
        taxa.append(dict(anchors=local,y=y[ii],residual=residual[ii],sector=sector,records=count))
    a=[a for t in taxa for a in t["anchors"]]
    q=lambda k,p:float(np.quantile([z[k] for z in a],p)) if a else None
    return taxa,dict(candidate_taxa=int(np.unique(g).size),source_records=len(d),
        taxa_with_any_anchor=taxa_any,all_supported_candidate_anchors=all_anchors,
        eligible_taxa=len(taxa),eligible_anchors=len(a),eligible_unique_records=sum(t["records"] for t in taxa),
        same_fold_anchors=sum(z["fold"]>=0 for z in a),
        radius_q10=q("h",.1),radius_median=q("h",.5),radius_q90=q("h",.9),
        effective_n_q10=q("eff",.1),effective_n_median=q("eff",.5),effective_n_q90=q("eff",.9))

def sample_summary(y,med):
    # Independent MC draws from the fixed weighted empirical distribution.
    # Distinct draw indices remove MC self-pair bias, not original photo error.
    m=len(y);delta=np.abs(y[:,None,:]-y[None,:,:])
    w=np.r_[np.linalg.norm(delta,axis=-1).sum(),delta.sum((0,1))]/(m*(m-1))
    h=m//2;aa,bb=y[:h],y[h:]
    return dict(z=y,mask=np.ones(m,bool),m=m,within=w,median=med,
                mu1=aa.mean(0),mu2=bb.mean(0),c1=np.cov(aa,rowvar=False),c2=np.cov(bb,rowvar=False))

def draw(taxa,rng):
    obs=[];res=[];meta=[]
    for t in taxa:
        for j in rng.choice(len(t["anchors"]),R.RARE,replace=False):
            a=t["anchors"][j]
            ix=rng.choice(a["ix"],R.CAP,replace=True,p=a["w"])
            obs.append(sample_summary(t["y"][ix],a["med"]))
            res.append(sample_summary(t["residual"][ix],a["rmed"]))
            meta.append({k:a[k] for k in ("x","geo","h","fold")})
    stack=lambda z:{k:np.stack([r[k] for r in z]) for k in z[0]}
    return stack(obs),stack(res),stack(meta)

def pair_masks(km,hi,hj,fi,fj,within):
    # Disjoint same-taxon physical support. Different taxa cannot share rows.
    valid=(km>hi+hj+1e-8) if within else np.ones(len(km),bool)
    same=valid&(fi>=0)&(fi==fj)
    return valid,same

def group_stats(obs,res,meta,a,b,within):
    uv=np.triu_indices(R.RARE,1) if within else np.indices((R.RARE,R.RARE)).reshape(2,-1)
    n=len(uv[0])
    i=(a[:,None]*R.RARE+uv[0]).ravel();j=(b[:,None]*R.RARE+uv[1]).ravel()
    km=D.great_circle(meta["geo"][i],meta["geo"][j])
    valid,same=pair_masks(km,meta["h"][i],meta["h"][j],meta["fold"][i],meta["fold"][j],within)
    x=np.column_stack((np.linalg.norm(meta["x"][i]-meta["x"][j],axis=1)/np.sqrt(5),
                       np.log1p(km/100))).reshape(len(a),n,2)
    yo=R.metrics(obs,i,j).reshape(len(a),n,len(METRICS))
    yr=R.metrics(res,i,j).reshape(len(a),n,len(METRICS))
    out=[]
    for y,mask in ((yo,valid),(yo,same),(yr,same)):
        mask=mask.reshape(len(a),n)
        q=np.zeros((len(a),2,2));r=np.zeros((len(a),2,len(METRICS)))
        ac=np.zeros((len(a),len(METRICS)));nc=np.zeros(len(a),int);counts=mask.sum(1)
        for k in np.flatnonzero(counts>=MIN_PAIRS):
            xx=x[k,mask[k]];yy=y[k,mask[k]]
            u=xx-xx.mean(0);v=yy-yy.mean(0)
            q[k]=u.T@u/len(xx);r[k]=u.T@v/len(xx)
            m=D.analogue_contrast(xx,yy)
            if m is not None:ac[k],nc[k]=m
        out.append((q,r,ac,nc,counts))
    return out

def analyze(taxa):
    if not taxa:return []
    sectors=np.array([t["sector"] for t in taxa])
    W=D.taxon_weights(sectors,R.BOOT,np.random.default_rng(SEED))
    rng=np.random.default_rng(SEED+101)
    specs=[]
    for within in (True,False):
        a,b=D.groups_for(sectors,within)
        n=len(a);s=[]
        for scope in SCOPES:
            s.append(dict(xx=np.zeros((n,2,2)),xy=np.zeros((n,2,len(METRICS))),
               ac=np.zeros((n,len(METRICS))),nr=np.zeros(n,int),na=np.zeros(n,int),
               matches=np.zeros(n,int),pairs=np.zeros(n,int)))
        specs.append((within,a,b,s))
    for z in range(R.DRAWS):
        obs,res,meta=draw(taxa,rng)
        for within,a,b,ss in specs:
            for start in range(0,len(a),24):
                sl=slice(start,min(start+24,len(a)))
                for s,(q,r,ac,n,counts) in zip(ss,group_stats(obs,res,meta,a[sl],b[sl],within)):
                    ok=counts>=MIN_PAIRS
                    s["xx"][sl]+=q;s["xy"][sl]+=r;s["ac"][sl]+=ac
                    s["nr"][sl]+=ok;s["na"][sl]+=n>0
                    s["matches"][sl]+=n;s["pairs"][sl]+=np.where(ok,counts,0)
        if (z+1)%8==0:print("grid-free draws",z+1,flush=True)
    rows=[]
    for within,a,b,ss in specs:
        for scope,s in zip(SCOPES,ss):
            keep=s["nr"]>=R.DRAWS//2
            ok=s["na"]>=R.DRAWS//2
            if keep.any():
                nr=s["nr"][keep]
                ac=s["ac"][keep]/np.maximum(s["na"][keep],1)[:,None]
                v=R.pooled(s["xx"][keep]/nr[:,None,None],s["xy"][keep]/nr[:,None,None],
                           ac,ok[keep],a[keep],b[keep],W)
            else:v=np.full((R.BOOT+1,3,len(METRICS)),np.nan)
            for k,term in enumerate(R.TERMS):
                support=keep&(ok if k==2 else True)
                for j,metric in enumerate(METRICS):
                    zz=v[1:,k,j];zz=zz[np.isfinite(zz)]
                    lo,hi=np.quantile(zz,[.025,.975]) if len(zz)>=.9*R.BOOT and np.isfinite(v[0,k,j]) else (np.nan,np.nan)
                    rows.append(dict(scope=scope,level="within_taxon" if within else "cross_sector_taxon_pair",
                        term=term,metric=metric,estimate=v[0,k,j],lo=lo,hi=hi,bootstrap_valid=len(zz),
                        groups=int(support.sum()),taxa=int(np.unique(np.r_[a[support],b[support]]).size),
                        eligible_pair_draws=int(s["pairs"][support].sum()),
                        matched_pair_draws=int(s["matches"][support].sum()) if k==2 else 0))
    return rows

def space_residual(d,x,yraw,center,sd,g,sections,geo):
    """M0 only, no climate effects on mean. Identical stage1 final-fold
    training, then return residuals in common raw trait SD units.
    Cross-fold comparisons of residuals are intentionally prohibited.
    """
    X,_,_=J.hierarchy_design(geo,g,x,sections)
    fold=F.folds(geo)
    residual=np.empty_like(yraw);err=np.empty(len(yraw));cert=[]
    for k in range(F.NFOLD):
        train=fold!=k;test=~train
        cy,sy=S.train_scale(yraw,g,train)
        yy=(yraw-cy)/sy
        b,di=S.fit(X[train],yy[train])
        e=yy[test]-X[test]@b
        err[test]=np.mean(e*e,axis=1)
        residual[test]=e*sy/sd[5:]
        cert.append(dict(fold=k,**di))
    mse={k:float(np.average(err,weights=w)) for k,w in J.weights(g).items()}
    for k,ref in (("record",1.338293),("equal_group",1.077789)):
        if abs(mse[k]-ref)>2e-5:raise RuntimeError("STAGE1_M0_REPLAY_FAILED")
    return residual,fold,cert,mse

def self_test():
    rng=np.random.default_rng(19)
    geo=np.column_stack((np.zeros(24),np.linspace(0,.10,24)))
    x=rng.normal(size=(24,5));y=rng.normal(size=(24,3))
    z=anchors_for_taxon(geo,x,y,y,np.zeros(24,int))
    assert z and all(1<=a["h"]<=100 and a["eff"]>=4 and np.isclose(a["w"].sum(),1) for a in z)
    valid,same=pair_masks(np.array([20.,201.,201.]),np.full(3,100.),np.full(3,100.),
                         np.array([0,1,0]),np.array([0,1,1]),True)
    np.testing.assert_array_equal(valid,[False,True,True])
    np.testing.assert_array_equal(same,[False,True,False])
    a=np.tile([0.,0.,0.],(R.CAP,1));b=np.tile([1.,2.,3.],(R.CAP,1))
    cc=[sample_summary(t,t[0]) for t in (a,b)]
    c={k:np.stack([t[k] for t in cc]) for k in cc[0]}
    np.testing.assert_allclose(R.metrics(c,np.array([0]),np.array([1]))[0],
                               [2*np.sqrt(14),2,4,6,14,0,0,np.sqrt(14)])
    # Complete pair engine including paired scopes with synthetic support.
    taxa=[]
    for t in range(2):
        anchors=[]
        for j in range(R.RARE):
            anchors.append(dict(ix=np.arange(24),w=np.full(24,1/24),h=10.,geo=np.array([0.,j*3.+t*.1]),
                x=np.full(5,j*.2),med=np.zeros(3),rmed=np.zeros(3),fold=0))
        taxa.append(dict(anchors=anchors,y=y,residual=y,sector=t))
    obs,res,meta=draw(taxa,rng)
    q=group_stats(obs,res,meta,np.array([0]),np.array([1]),False)
    for k in range(1,3):
        for aa,bb in zip(q[0],q[k]):np.testing.assert_allclose(aa,bb)
    print("PASS adaptive kernel, disjoint support, same-fold control, continuous metric and paired-scope checks",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    yraw=d[list(B.PHENOTYPE)].to_numpy(float);y=(yraw-center[5:])/sd[5:]
    g,keys=pd.factorize(d.accepted_key,sort=True)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    sections=S.resolve(raw,list(keys),dict(zip(table.species,table.scheme+":"+table.section)))
    geo=d[["latitude","longitude"]].to_numpy(float)
    residual,fold,cert,mse=space_residual(d,x,yraw,center,sd,g,sections,geo)
    print("M0 replay",mse,flush=True)
    taxa,coverage=prepare(d,x,y,residual,fold,g)
    print("coverage",coverage,flush=True)
    rows=analyze(taxa)
    if not rows:raise RuntimeError("NO_SUPPORTED_ANCHOR_GROUPS")
    f=pd.DataFrame(rows)
    a.out.mkdir(parents=True,exist_ok=True)
    f.to_csv(a.out/"grid_free_distances.csv",index=False)
    pd.DataFrame([coverage]).to_csv(a.out/"coverage.csv",index=False)
    pd.DataFrame(cert).to_csv(a.out/"m0_fit_certificates.csv",index=False)
    print(f.to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",source_records=len(d),candidate_taxa=242,m0_stage1_mse_replay=mse,
        anchors="observed locations; maximin geographic candidates, adaptive Wendland empirical measures",
        radius_rule="1.5 x distance to 16th nearest record, bounded 1..100km; effective n >=4",
        field="original climate-free shared/taxon Wendland 900/2000km M0",
        within_pairs="nonoverlapping kernel supports only",
        residual_diagnostic="pure same-fold neighborhoods and pairs only, identical observed comparator",
        uncertainty="conditional shared taxon-node resampling; no source refit, no calibrated spatial null",
        energy="MC U estimate of fixed empirical measure, not correction for photographic sampling",
        no_new_significance_test=True,aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
