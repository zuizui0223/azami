"""Prespecified supplementary wet-day test; unchanged V14.3 support and outcome.
No model choice by significance; public outputs are aggregate only.
"""
import argparse
import hashlib
import json
import gzip
import shutil
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import geo_aggregate,standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.v143_part1_processed_inputs import read_processed,EXPECTED,EXTRA
from analysis.v5.v143_part1_refined_workflow import (
    AXES,REFERENCE,endpoint_moments,node_weights,pool,fit,sidecar,diagnostic,geographic_blocks
)
from statsmodels.stats.multitest import multipletests

BASE="https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.09/cruts.2503051245.v4.09/wet/"
DECADES=((1981,1990),(1991,2000),(2001,2010))
B=1999
MIN_CELL_COVERAGE=.80
MIN_PAIR_COVERAGE=.80
SEED=20261209

def download(root):
    import requests
    root.mkdir(parents=True,exist_ok=False)
    receipts=[]
    for a,b in DECADES:
        name=f"cru_ts4.09.{a}.{b}.wet.dat.nc.gz"
        path=root/name
        digest=hashlib.sha256()
        with requests.get(BASE+name,stream=True,timeout=(30,180)) as r:
            r.raise_for_status()
            with path.open("wb") as f:
                for chunk in r.iter_content(1024*1024):
                    digest.update(chunk)
                    f.write(chunk)
        with gzip.open(path,"rb") as a, path.with_suffix("").open("wb") as b:
            shutil.copyfileobj(a,b)
        receipts.append(dict(filename=name,url=BASE+name,sha256=digest.hexdigest(),bytes=path.stat().st_size))
        path.unlink()
    (root/"source.json").write_text(json.dumps(receipts,indent=2)+"\n")

def climate(root):
    import xarray as xr
    sums=np.zeros((12,360,720),float)
    counts=np.zeros_like(sums,dtype=np.int16)
    stns=np.zeros_like(counts)
    for a,b in DECADES:
        p=root/f"cru_ts4.09.{a}.{b}.wet.dat.nc"
        with xr.open_dataset(p,engine="netcdf4",decode_times=True) as d:
            np.testing.assert_allclose(d.lat.values,np.arange(-89.75,90,.5))
            np.testing.assert_allclose(d.lon.values,np.arange(-179.75,180,.5))
            t=pd.DatetimeIndex(d.time.values)
            assert len(t)==120 and list(t.to_period("M"))==list(pd.period_range(f"{a}-01",f"{b}-12",freq="M"))
            wet=d["wet"].transpose("time","lat","lon").values
            stn=d["stn"].transpose("time","lat","lon").values
            assert wet.shape==stn.shape==(120,360,720)
            for i,m in enumerate(t.month-1):
                w=wet[i].astype(float)
                days=t[i].days_in_month
                ok=np.isfinite(w)&(w>=0)&(w<=days+.01)
                sums[m]+=np.where(ok,w/days,0)
                counts[m]+=ok
                stns[m]+=ok&np.isfinite(stn[i])&(stn[i]>0)
    v=np.where(counts==30,sums/30,np.nan)
    station=np.where(counts==30,stns/30,np.nan)
    assert np.isfinite(v).any() and np.nanmin(v)>=0 and np.nanmax(v)<=1.001
    return v,station

def exposures(df,v,station):
    # Exact calendar month of recorded observation; no imputation, no window search.
    raw=df.observed_on.astype("string")
    date=pd.to_datetime(raw.where(raw.str.fullmatch(r"\d{4}-\d{2}-\d{2}",na=False)),format="%Y-%m-%d",errors="coerce")
    m=date.dt.month.fillna(1).to_numpy(int)-1
    la=df.latitude.to_numpy(float);lo=df.longitude.to_numpy(float)
    assert np.isfinite(la).all() and np.isfinite(lo).all() and (np.abs(la)<=90).all() and (np.abs(lo)<=180).all()
    i=np.minimum(359,np.floor((la+90)*2).astype(int))
    j=np.minimum(719,np.floor((lo+180)*2).astype(int))
    valid=date.notna().to_numpy()
    return np.where(valid,v[m,i,j],np.nan),np.where(valid,station[m,i,j],np.nan)

def aligned(df,grain,root):
    cells,_=geo_aggregate(df,grain,EXTRA)
    z,_=standardise_cells(cells,EXTRA)
    taxa,n,_=read_processed(root/f"grain_{grain}.npz",grain)
    d=df.assign(_latcell=np.floor((df.latitude+90)/grain).astype(int),
                _loncell=np.floor((df.longitude+180)/grain).astype(int))
    keys=["accepted_key","_latcell","_loncell"]
    agg=d.groupby(keys,sort=True).agg(wet=("wet","median"),coverage=("wet","count"),n=("wet","size"),station=("station","mean"))
    c=z.set_index(keys).join(agg,validate="one_to_one").reset_index()
    assert (c.n==c.n_photos).all()
    c["coverage"]=c.coverage/c.n
    c.loc[c.coverage<MIN_CELL_COVERAGE,"wet"]=np.nan
    ok=c.wet.notna()
    # New predictor only: equal taxon total weight among measurable cells.
    w=1/c.loc[ok].groupby("accepted_key").wet.transform("size").to_numpy(float)
    vals=c.loc[ok,"wet"].to_numpy()
    if len(vals)<8:
        raise ValueError("Insufficient wet-day support")
    mean=np.average(vals,weights=w)
    sd=np.sqrt(np.average((vals-mean)**2,weights=w))
    if not np.isfinite(sd) or sd<=1e-10:raise ValueError("Degenerate wet-day predictor")
    c["wet_z"]=(c.wet-mean)/sd
    wet=[]
    for t,(_,p) in zip(taxa,c.groupby("accepted_key",sort=True),strict=True):
        np.testing.assert_array_equal(t["x"],p[["_z0","_z1","_z2","_z6","_z7"]].to_numpy())
        np.testing.assert_array_equal(t["y"],p[["_z3","_z4","_z5"]].to_numpy())
        wet.append(p.wet_z.to_numpy())
    support=dict(degrees=grain,taxa=len(taxa),cells=n,covered_cells=int(ok.sum()),
                 eligible_observations=int(c.n.sum()),wet_mean=mean,wet_sd=sd,
                 mean_station_positive_fraction=float(c.loc[ok,"station"].mean()))
    return taxa,wet,support

def analyze(grain,taxa,wet,root,support):
    k=len(taxa);sectors=np.array([t["sector"] for t in taxa])
    blocks=sidecar(root,grain,k,support["cells"])
    rng=np.random.default_rng(20261109)
    m=np.vstack([np.ones(k),np.random.default_rng(SEED+grain).multinomial(k,np.full(k,1/k),size=B)])
    bm=np.vstack([np.ones(162),np.random.default_rng(SEED).exponential(size=(B,162))])
    acc={w:[np.zeros((B+1,w,w)),np.zeros((B+1,w,1)),np.ones(B+1,bool)] for w in (5,6)}
    proportions=[];counts=[];types=[];cond=[]
    for _ in range(24):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,picks,strict=True)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,picks,strict=True)])
        b=np.stack([v[a] for v,a in zip(blocks,picks,strict=True)])
        z=np.stack([v[a] for v,a in zip(wet,picks,strict=True)])
        p,s=h.matched_pairs(x,y,sectors,h.CLIMATE_ANALOG_Z*np.sqrt(5/3))
        if s["status"]!="qualified":raise ValueError("Original draw support drift")
        good=np.isfinite(z).all(axis=1)
        keep=good[p["i"]]&good[p["j"]]
        i,j=p["i"][keep],p["j"][keep]
        proportions.append(float(keep.mean()))
        counts.append(len(i))
        types.append(len({tuple(sorted((int(sectors[a]),int(sectors[b])))) for a,b in zip(i,j)}))
        if len(i)<40 or proportions[-1]<MIN_PAIR_COVERAGE or types[-1]<2:
            continue
        nw,ok=node_weights(m,i,j,k)
        # Excluded taxa have no pair weight; replace missing entries only for
        # arithmetic after determining complete pair eligibility (not imputation).
        z0=np.where(np.isfinite(z),z,0.)
        for w,xx in [(5,x),(6,np.concatenate([x,z0[:,:,None]],axis=2))]:
            a,c=endpoint_moments(xx,y[:,:,:1],bm[:,b])
            acc[w][0]+=pool(nw,a)/24
            acc[w][1]+=pool(nw,c)/24
            acc[w][2]&=ok
    support.update(min_pair_retention=min(proportions),mean_pair_retention=float(np.mean(proportions)),
                   min_pairs=min(counts),min_sector_pair_types=min(types),draws=24)
    if min(proportions)<MIN_PAIR_COVERAGE or min(counts)<40 or min(types)<2:
        support["status"]="coverage_gate_failed";return [],support
    fits={w:fit(*v)[:,:,0] for w,v in acc.items()}
    good=np.isfinite(fits[5]).all(axis=1)&np.isfinite(fits[6]).all(axis=1)
    n=int(good[1:].sum())
    if not good[0] or n<.95*B:
        support.update(status="numerical_gate_failed",valid_bootstrap=n);return [],support
    support.update(status="estimated",valid_bootstrap=n,
                   augmented_gram_condition=float(np.linalg.cond(acc[6][0][0])))
    rows=[]
    def row(label,axis,point,boot,primary=False):
        lo,hi=np.quantile(boot,[.025,.975])
        # Centered multiplier tail diagnostic, not a calibrated spatial null.
        p=(1+np.sum(np.abs(boot-point)>=abs(point)))/(1+len(boot)) if primary else np.nan
        rows.append(dict(degrees=grain,model=label,axis=axis,beta=point,lo=lo,hi=hi,p=p))
    for w,f in fits.items():
        for a,axis in enumerate(list(AXES)+(["observation_month_wet_fraction"] if w==6 else [])):
            row("original_matched" if w==5 else "add_wet_fraction",axis,f[0,a],f[1:][good[1:],a],w==6 and a==5)
    diff=fits[6][:,0]-fits[5][:,0]
    row("paired_change","annual_rain",diff[0],diff[1:][good[1:]])
    return rows,support

def run(native,root,climate_root,out):
    out.mkdir(parents=True,exist_ok=False)
    v,station=climate(climate_root)
    native=native.copy()
    native["wet"],native["station"]=exposures(native,v,station)
    coverage=dict(original_records=len(native),covered_records=int(native.wet.notna().sum()),
                  covered_taxa=int(native.loc[native.wet.notna(),"accepted_key"].nunique()),
                  fraction_with_positive_station_support=float((native.loc[native.wet.notna(),"station"]>0).mean()))
    ref=pd.read_csv(REFERENCE)
    original=[];rows=[];support=[]
    for grain in EXPECTED:
        a,_=diagnostic(root,grain,ref)  # exact 30 original points and intervals gate
        original.extend(a)
        taxa,wet,s=aligned(native,grain,root)
        r,s=analyze(grain,taxa,wet,root,s)
        rows.extend(r);support.append(s)
    table=pd.DataFrame(rows,columns=["degrees","model","axis","beta","lo","hi","p"])
    pvals=[]
    for g in EXPECTED:
        selected=table[(table.degrees==g)&(table.axis=="observation_month_wet_fraction")]
        pvals.append(float(selected.p.iloc[0]) if len(selected)==1 else 1.)
    holm=multipletests(pvals,method="holm")[1]
    table["holm2"]=np.nan
    for g,p in zip(EXPECTED,holm):
        table.loc[(table.degrees==g)&(table.axis=="observation_month_wet_fraction"),"holm2"]=p
    pd.DataFrame(original).to_csv(out/"original30_replay.csv",index=False)
    table.to_csv(out/"wetday_angle.csv",index=False)
    pd.DataFrame(support).to_csv(out/"support.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(
        source=json.loads((climate_root/"source.json").read_text()),coverage=coverage,
        original_replay_rows=len(original),original_unchanged=True,primary_family=2,
        status="estimated" if all(s["status"]=="estimated" for s in support) else "partial_or_coverage_only",
        caveat="CRU WET partly synthesized from PRE; includes solid precipitation; monthly climatology and photo month are exposure proxies. Conditional multiplier tails not calibrated spatial tests. No independent causal inference."
    ),indent=2)+"\n")
    print("Wet-day aggregate support and coefficients:")
    print(pd.DataFrame(support).to_csv(index=False))
    print(table.to_csv(index=False))

def selftest():
    rng=np.random.default_rng(23)
    x=rng.normal(size=(4,8,6));y=x[:,:,5:6]*.4+x[:,:,:1]*.2
    xx,xy=endpoint_moments(x,y,np.ones((1,4,8)))
    nw,ok=node_weights(np.ones((1,4)),np.array([0,1,2]),np.array([1,2,3]),4)
    np.testing.assert_allclose(fit(pool(nw,xx),pool(nw,xy),ok)[0,:,0],[.2,0,0,0,0,.4],atol=1e-10)
    df=pd.DataFrame(dict(observed_on=["2020-02-29","2020","2020-01-01"],latitude=[0,0,90],longitude=[0,0,180]))
    v=np.zeros((12,360,720));v[1,180,360]=.25;v[0,359,719]=.8
    a,b=exposures(df,v,v)
    np.testing.assert_allclose(a,[.25,np.nan,.8],equal_nan=True)
    np.testing.assert_allclose(b,a,equal_nan=True)
    print("Synthetic signed moment, date and grid boundary checks passed.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--download",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:selftest()
    elif a.download:download(a.download)
    else:p.error("choose --download or --self-test")
