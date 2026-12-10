"""Fixed native S1 cohort. Aggregate-only matched annual/seasonal hierarchy."""
import argparse, io, json, os
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import seasonal_exposure as WC
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked, ORIGINAL_SHA, ORIGINAL_SEALED_SHA, ORIGINAL_AAD)

AXES=("prec","srad","previous_tmax")
TRAITS=("angle","chroma","outline")
MODES=("annual","observed_month","annual_plus_deviation")
LEVELS=("among_taxa","among_cells_within_taxon","within_cell")
BOOT=399
TOL=1e-9
SEED=20261210
# Columns: A (3), D=M-A (3), nuisance (12), standardized traits (3).
NX=6; NC=12; NY=3; P=NX+NC+NY

def load(source,receipt,metadata):
    d,prov=B.load_source(source,receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,usecols=["obs_id","accepted_key","latitude","longitude",*B.PHENOTYPE],
                    dtype={"obs_id":str},low_memory=False)
    q=raw.loc[d.index]
    assert q.obs_id.is_unique and np.array_equal(q.accepted_key.to_numpy(),d.accepted_key.to_numpy())
    np.testing.assert_allclose(q[["latitude","longitude",*B.PHENOTYPE]],d[["latitude","longitude",*B.PHENOTYPE]],atol=0,rtol=0)
    d=d.copy();d["obs_id"]=q.obs_id
    clear=decrypt_checked(metadata.read_bytes(),os.environ["AZAMI_METADATA_KEY"],
                          ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD)
    with ZipFile(io.BytesIO(clear)) as archive,archive.open("photo_metadata_merged.csv") as fh:
        dates=pd.read_csv(fh,usecols=["obs_id","observed_on","user_id"],dtype={"obs_id":str,"user_id":str},low_memory=False)
    dates=dates[dates.obs_id.isin(d.obs_id)].drop_duplicates()
    assert dates.obs_id.is_unique,"CONFLICTING_DATE_OR_OBSERVER"
    d=d.merge(dates,on="obs_id",how="left",validate="one_to_one",indicator=True)
    assert len(d)==157822 and d.obs_id.is_unique
    return d,prov

def climate(d,folder):
    folder.mkdir(parents=True,exist_ok=True)
    m=WC.normals(d,folder)
    x=np.stack([m["prec"],m["srad"],np.roll(m["tmax"],1,axis=1)],axis=2)
    date=pd.to_datetime(d.observed_on,format="mixed",errors="coerce",utc=True)
    month=date.dt.month.fillna(0).to_numpy(int)-1
    year=date.dt.year.fillna(0).to_numpy(int)
    keep=(month>=0)&(year>0)&np.isfinite(x).all((1,2))&d.user_id.notna().to_numpy()
    cov=dict(original_records=len(d),original_taxa=d.accepted_key.nunique(),metadata_matched=int((d._merge=="both").sum()),
        valid_dates=int((month>=0).sum()),valid_observers=int(d.user_id.notna().sum()),
        monthly_complete=int(np.isfinite(x).all((1,2)).sum()),retained=int(keep.sum()),
        retained_taxa=int(d.loc[keep,"accepted_key"].nunique()))
    print("COVERAGE",json.dumps(cov),flush=True)
    return d.loc[keep].reset_index(drop=True),x[keep],month[keep],year[keep],cov

def observation_weights(d,mode):
    if mode=="record":
        n=d.groupby("accepted_key",sort=False).obs_id.transform("size").to_numpy(float)
        return 1/n
    if mode=="observer":
        n=d.groupby(["accepted_key","user_id"],sort=False).obs_id.transform("size").to_numpy(float)
        nu=d.groupby("accepted_key",sort=False).user_id.transform("nunique").to_numpy(float)
        return 1/(n*nu)
    raise ValueError(mode)

def scale(d,x):
    w=observation_weights(d,"record");w=w/w.sum()
    a=x.mean(1);a2=(x*x).mean(1)
    mu=w@a;sd=np.sqrt(w@a2-mu*mu)
    y=d[list(B.PHENOTYPE)].to_numpy(float);ym=w@y;ys=np.sqrt(w@(y*y)-ym*ym)
    assert np.isfinite(np.r_[mu,sd,ym,ys]).all() and (np.r_[sd,ys]>1e-8).all()
    return mu,sd,ym,ys

def nuisance(geo,month,year):
    lat,lon=np.deg2rad(geo).T
    phase=(month+6*(lat<0))*2*np.pi/12
    h=np.column_stack([np.sin(phase),np.cos(phase),np.sin(2*phase),np.cos(2*phase)])
    return np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat),
                           h,h*(abs(lat)/(np.pi/2))[:,None],(year-2020)/10])

def values(d,x,month,year,sc):
    mu,sd,ym,ys=sc
    A=(x.mean(1)-mu)/sd
    M=(x[np.arange(len(x)),month]-mu)/sd
    y=(d[list(B.PHENOTYPE)].to_numpy(float)-ym)/ys
    z=np.column_stack([A,M-A,nuisance(d[["latitude","longitude"]].to_numpy(float),month,year),y])
    assert z.shape==(len(d),P) and np.isfinite(z).all()
    return z

def wcov(x,w):
    assert np.isclose(w.sum(),1)
    m=w@x;e=x-m
    return m,(e*w[:,None]).T@e

def taxon_partition(z,geo,keys,w,degree):
    # Each taxon mass is 1. Cell means use original record/observer weights.
    code=np.floor((geo+[90,180])/degree).astype(int)
    mus=[];local=[];regional=[];counts=[]
    for key in np.unique(keys):
        use=np.flatnonzero(keys==key);a=z[use];v=w[use];v=v/v.sum()
        mu,whole=wcov(a,v)
        _,i=np.unique(code[use],axis=0,return_inverse=True)
        mass=np.bincount(i,weights=v)
        cm=np.column_stack([np.bincount(i,weights=v*a[:,j]) for j in range(P)])/mass[:,None]
        e=a-cm[i];c=(e*v[:,None]).T@e
        _,r=wcov(cm,mass)
        np.testing.assert_allclose(c+r,whole,atol=1e-9)
        mus.append(mu);local.append(c);regional.append(r);counts.append((len(use),len(mass)))
    return np.stack(mus),np.stack(regional),np.stack(local),np.array(counts)

def matrices(mu,r,l,W):
    mm=W@mu
    outer=np.einsum("ni,nj->nij",mu,mu)
    C=W@outer.reshape(len(mu),-1)
    C=C.reshape(-1,P,P)-np.einsum("bi,bj->bij",mm,mm)
    R=(W@r.reshape(len(r),-1)).reshape(-1,P,P)
    L=(W@l.reshape(len(l),-1)).reshape(-1,P,P)
    return C,R,L

def standard_pinv(a):
    a=(a+a.T)/2
    # Remove zero axes, use correlation eigen cutoff; returns inverse in raw units.
    sd=np.sqrt(np.maximum(0,np.diag(a)));good=sd>1e-12
    inv=np.zeros_like(a)
    if not good.any():return inv
    s=sd[good];q=a[np.ix_(good,good)]/s[:,None]/s
    ev,V=np.linalg.eigh(q);ok=ev>TOL*max(1,ev.max())
    if ok.any():
        inv[np.ix_(good,good)]=(V[:,ok]/ev[ok])@V[:,ok].T/s[:,None]/s
    return inv

def residual(C):
    # Residualize A,D,Y on common calendar/geographic nuisance by covariance.
    f=np.r_[np.arange(NX),np.arange(NX+NC,P)]
    k=np.arange(NX,NX+NC)
    out=C[np.ix_(f,f)]-C[np.ix_(f,k)]@standard_pinv(C[np.ix_(k,k)])@C[np.ix_(k,f)]
    return (out+out.T)/2

def fit_cov(C):
    # Return all coefficients, joint and per-trait R2 on identical residual support.
    Q=residual(C)
    trans=(np.vstack([np.eye(3),np.zeros((3,3))]),
           np.vstack([np.eye(3),np.eye(3)]),np.eye(6))
    beta=np.full((3,6,3),np.nan);r2=np.full((3,4),np.nan)
    yvar=np.diag(Q)[6:]
    if (yvar<=1e-12).any():return beta,r2
    for j,T in enumerate(trans):
        V=T.T@Q[:6,:6]@T
        V=(V+V.T)/2
        sd=np.sqrt(np.maximum(0,np.diag(V)))
        if (sd<=1e-10).any():continue
        corr=V/sd[:,None]/sd
        e=np.linalg.eigvalsh(corr)
        if e.min()<=TOL*max(1,e.max()):continue
        XY=T.T@Q[:6,6:]
        b=np.linalg.solve(corr,XY/sd[:,None])/sd[:,None]
        explained=np.sum(XY*b,axis=0)
        if explained.min()<-1e-8 or np.max(explained-yvar)>1e-8:raise ValueError("VARIANCE_IDENTITY")
        beta[j,:len(b)]=b
        r2[j]=np.r_[explained.sum()/yvar.sum(),explained/yvar]
    if np.isfinite(r2).all():
        assert np.all(r2[2]>=r2[0]-1e-8) and np.all(r2[2]>=r2[1]-1e-8)
    return beta,r2

def interval(x,n):
    a=np.asarray(x);b=a[1:][np.isfinite(a[1:])]
    lo=hi=np.nan
    if n>=8 and len(b)>=.95*BOOT and np.isfinite(a[0]):
        lo,hi=np.quantile(b,[.025,.975])
    return dict(estimate=a[0],lo=lo,hi=hi,valid_bootstrap=len(b),contributing_taxa=n,
                status="conditional_taxon_interval" if np.isfinite(lo) else ("descriptive" if np.isfinite(a[0]) else "rank_or_variance_gate"))

def analyze(d,x,month,year,sc):
    z=values(d,x,month,year,sc);g=d.accepted_key.to_numpy();geo=d[["latitude","longitude"]].to_numpy()
    n=len(np.unique(g))
    rng=np.random.default_rng(SEED)
    W=np.vstack([np.full(n,1/n),rng.multinomial(n,np.full(n,1/n),size=BOOT)/n])
    outputs={k:[] for k in ("slopes","variance","support")}
    for weight in ("record","observer"):
        w=observation_weights(d,weight)
        for degree in (1,5):
            mu,r,l,counts=taxon_partition(z,geo,g,w,degree)
            cov=matrices(mu,r,l,W)
            # Exact full covariance on equal taxon total mass.
            _,total=wcov(z,w/w.sum())
            np.testing.assert_allclose(sum(a[0] for a in cov),total,atol=1e-9)
            contributing=(n,int(np.sum(np.trace(r,axis1=1,axis2=2)>1e-10)),int(np.sum(np.trace(l,axis1=1,axis2=2)>1e-10)))
            for level,C,nt in zip(LEVELS,cov,contributing):
                vals=[fit_cov(a) for a in C]
                beta=np.stack([v[0] for v in vals]);r2=np.stack([v[1] for v in vals])
                prefix=dict(weight=weight,degree=degree,level=level)
                outputs["support"].append(dict(**prefix,taxa=n,contributing_taxa=nt,records=len(d),
                    cells=int(counts[:,1].sum()),trait_trace=float(np.trace(C[0,-3:,-3:])),rank_complete=int(np.isfinite(r2[:,2]).all(1).sum())))
                for j,mode in enumerate(MODES):
                    axes=AXES if j<2 else tuple("annual_"+a for a in AXES)+tuple("deviation_"+a for a in AXES)
                    for i,axis in enumerate(axes):
                        for k,trait in enumerate(TRAITS):
                            outputs["slopes"].append(dict(**prefix,model=mode,axis=axis,trait=trait,**interval(beta[:,j,i,k],nt)))
                for mode,v in zip(MODES+("monthly_minus_annual","increment_deviation_over_annual"),(r2[:,0],r2[:,1],r2[:,2],r2[:,1]-r2[:,0],r2[:,2]-r2[:,0])):
                    for k,trait in enumerate(("joint",)+TRAITS):
                        outputs["variance"].append(dict(**prefix,model=mode,trait=trait,**interval(v[:,k],nt)))
    return outputs

def self_test():
    rng=np.random.default_rng(71)
    x=rng.normal(size=(400,P));x[:,-3:]=x[:,3:6]+.2*rng.normal(size=(400,3))
    _,C=wcov(x,np.ones(len(x))/len(x));b,r=fit_cov(C)
    assert np.all(r[2,1:]>.90) and r[2,0]>=r[0,0]
    keys=np.repeat(np.arange(10),40);geo=rng.normal(size=(400,2))*3
    mu,a,l,n=taxon_partition(x,geo,keys,np.ones(400)/40,1)
    c=matrices(mu,a,l,np.ones((1,10))/10)
    np.testing.assert_allclose(sum(t[0] for t in c),C,atol=1e-10)
    assert n[:,0].sum()==400
    q=np.zeros((P,P));_,r=fit_cov(q);assert np.isnan(r).all()
    print("PASS exact hierarchical covariance, nuisance residualization and nested seasonal fit")

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","metadata","out","climate-cache"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:self_test();return
    if any(v is None for v in (a.source,a.receipt,a.metadata,a.out,a.climate_cache)):p.error("source, receipt, metadata, out, climate-cache required")
    d,prov=load(a.source,a.receipt,a.metadata)
    d,x,m,y,coverage=climate(d,a.climate_cache)
    assert len(d)>50000 and d.accepted_key.nunique()>=75
    sc=scale(d,x);outputs=analyze(d,x,m,y,sc)
    a.out.mkdir(parents=True,exist_ok=False)
    for k,rows in outputs.items():
        tab=pd.DataFrame(rows);assert not set(tab)&{"accepted_key","obs_id","user_id","latitude","longitude","block","cell"}
        tab.to_csv(a.out/(k+".csv"),index=False)
        if k=="variance":print(tab[(tab.trait=="joint")&(tab.degree==1)&(tab.weight=="record")].to_string(index=False),flush=True)
    pd.DataFrame([coverage]).to_csv(a.out/"coverage.csv",index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source=prov,coverage=coverage,scales=[a.tolist() for a in sc],
        climate_axes=AXES,bootstrap=BOOT,aggregate_only=True,
        interpretation="conditional matched-variable covariance associations, not heldout prediction or evolutionary/phenological causality"),indent=2)+"\n")
if __name__=="__main__":main()
