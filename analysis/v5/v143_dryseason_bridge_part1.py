"""Targeted V14.3 supervisor follow-up; never export observations or cell rows.

Use authenticated source restoration, exact original annual cohort and original
Part I signed-pair estimator. Compare common support and fixed annual-based
pair selection. Monthly normals are WorldClim 2.1 (1970–2000, 10 arc-minutes).
This is post-result exploration, not selection on independent data.
"""
import hashlib,io,json,os
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import requests
import rasterio
from analysis.v4.native_introduced_opportunity import (
    decrypt_checked,ORIGINAL_SHA,ORIGINAL_SEALED_SHA,ORIGINAL_AAD,
    MEASUREMENT_SHA,MEASUREMENT_SEALED_SHA,MEASUREMENT_AAD,
    source_photos,source_roster,authority_source,angular_cells,
)
from analysis.v4.native_cached_climate import VARIABLES
from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE,geo_aggregate,standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.native_pca_env_fullcoverage import apply_original_five_CHELSA
from analysis.v5.native_pca_env import background_mesh
from analysis.v5.novel_head_overlap import T

ROOT=Path("work/submission")
PRIVATE=ROOT/"private"
OUT=ROOT/"dryseason_bridge_part1"
EXTRA=("chelsa_bio04","chelsa_bio15")
MONTHLY=("wc_annual","wc_month","wc_month_prev","wc_dryquarter","wc_drymonth")
AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
PREC_SHA="1090f578f6402672a2b6438e252156f6cf867a25002a8ad6ffcbfa19e516ddc6"
EXPECTED={1:(63,7117,153843),5:(31,814,132998)}


def recover_native():
    photos=source_photos(decrypt_checked((PRIVATE/"original-metadata.aesgcm").read_bytes(),
        os.environ["AZAMI_METADATA_KEY"],ORIGINAL_SEALED_SHA,ORIGINAL_SHA,ORIGINAL_AAD))
    dates=photos[["obs_id","observed_on"]].drop_duplicates()
    assert dates.obs_id.is_unique
    auth=authority_source((PRIVATE/"authority350.zip").read_bytes())
    roster=source_roster(photos,auth)
    del photos,dates
    native=roster.loc[roster.native_primary,["obs_id","accepted_key","latitude","longitude","observed_on"]].copy()
    assert len(native)==313350 and native.obs_id.is_unique
    del roster
    counts=[t.removesuffix("_median")+"_n_usable_heads" for t in T]
    clear=decrypt_checked((PRIVATE/"original-measurements.aesgcm").read_bytes(),
        os.environ["AZAMI_MEASUREMENTS_KEY"],MEASUREMENT_SEALED_SHA,MEASUREMENT_SHA,MEASUREMENT_AAD)
    raw=pd.read_csv(io.BytesIO(clear),usecols=["obs_id",*T,*counts],dtype={"obs_id":str},low_memory=False)
    del clear
    assert len(raw)==406582 and raw.obs_id.is_unique
    native=native.merge(raw,on="obs_id",how="left",validate="one_to_one")
    for canonical,trait,count in zip(PHENOTYPE,T,counts,strict=True):
        native[canonical]=native[trait].where(native[count]>0)
    native=native.loc[np.isfinite(native[list(PHENOTYPE)]).all(axis=1)&native[PHENOTYPE[0]].between(0,180)].copy()
    sites,_,audit=apply_original_five_CHELSA(native[["latitude","longitude"]].reset_index(drop=True),
        background_mesh(auth),source_meta=Path("analysis/v4/environment_source_metadata.json"),work=PRIVATE/"rasters")
    for v in VARIABLES:
        native[v]=sites[v].to_numpy()
    native=native.loc[np.isfinite(native[list(VARIABLES)+list(PHENOTYPE)]).all(axis=1)].copy()
    assert (len(native),native.accepted_key.nunique())==(157822,242)
    return native


def monthly_precip(native):
    target=PRIVATE/"wc2.1_10m_prec.zip"
    if not target.exists():
        response=requests.get("https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_prec.zip",timeout=(30,240))
        response.raise_for_status()
        target.write_bytes(response.content)
    assert hashlib.sha256(target.read_bytes()).hexdigest()==PREC_SHA
    lat,lon=native.latitude.to_numpy(),native.longitude.to_numpy()
    a=[]
    for m in range(1,13):
        with rasterio.open(f"zip://{target.resolve()}!wc2.1_10m_prec_{m:02d}.tif") as src:
            rr,cc=rasterio.transform.rowcol(src.transform,lon,lat)
            rr=np.asarray(rr);cc=np.asarray(cc)
            r=np.clip(rr,0,src.height-1);c=np.clip(cc,0,src.width-1)
            v=src.read(1,masked=True).astype("float32").filled(np.nan)[r,c].astype(float)
            v[(r!=rr)|(c!=cc)|(v<0)]=np.nan
            a.append(v)
    a=np.stack(a,axis=1)
    month=pd.to_datetime(native.observed_on,errors="coerce",format="mixed").dt.month
    m=month.fillna(1).astype(int).to_numpy()-1
    i=np.arange(len(native))
    valid=month.notna().to_numpy()&np.isfinite(a).all(1)
    quarter=np.stack([np.roll(a,-j,axis=1) for j in range(3)]).sum(0).min(1)
    for label,v in zip(MONTHLY,[a.sum(1),a[i,m],a[i,m]+a[i,(m-1)%12],quarter,a.min(1)]):
        native[label]=np.where(valid,v,np.nan)
    return native.loc[valid].copy()


def fit_moments(xx,xy,yy):
    # All coefficients are standardized. Pair-centered outcome variance is yy.
    coef=np.linalg.solve(xx,xy)
    resid=np.maximum(yy-np.einsum("bij,bij->bj",coef,xy),0)
    r2=1-resid/yy
    inv=np.linalg.inv(xx)
    partial=np.empty_like(coef)
    for a in range(xx.shape[1]):
        extra=coef[:,a,:]**2/inv[:,a,a,None]
        partial[:,a,:]=extra/(resid+extra)
    return coef,r2,partial


def calculate(frame,grain,common):
    extra=EXTRA+MONTHLY if common else EXTRA
    cells,_=geo_aggregate(frame,grain,extra)
    z,_=standardise_cells(cells,extra)
    taxa=h.eligible_taxa(z)
    if not common:
        assert (len(taxa),len(cells),int(cells.n_photos.sum()))==EXPECTED[grain]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        if common:
            t["month"]=g[["_z8","_z9","_z10","_z11","_z12"]].to_numpy()
    # All candidate regressions use identical retained annual-climate taxon
    # pairs, rarefaction picks and within-pair centering.
    specs={"chelsa_annual":[0,1,2,3,4]}
    if common:
        specs.update(wc_annual=[5,1,2,3,4],wc_month=[6,1,2,3,4],
                     wc_month_prev=[7,1,2,3,4],
                     wc_annual_plus_dryquarter=[5,1,2,3,4,8],
                     wc_annual_plus_drymonth=[5,1,2,3,4,9],
                     wc_annual_plus_month_prev=[5,1,2,3,4,7])
    rng=np.random.default_rng(20261109)
    mult=np.random.default_rng(20261112).multinomial(len(taxa),np.full(len(taxa),1/len(taxa)),size=499)
    mult=np.vstack([np.ones(len(taxa)),mult])
    acc={name:[] for name in specs}
    pair_counts=[]
    for rep in range(24):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][ids] for t,ids in zip(taxa,picks)])
        y=np.stack([t["y"][ids] for t,ids in zip(taxa,picks)])
        sector=np.array([t["sector"] for t in taxa])
        p,support=h.matched_pairs(x,y,sector,h.CLIMATE_ANALOG_Z*np.sqrt(5/3))
        if support["status"]!="qualified":
            continue
        i,j=p["i"],p["j"]
        pair_counts.append(len(i))
        if common:
            x=np.concatenate([x,np.stack([t["month"][ids] for t,ids in zip(taxa,picks)])],axis=2)
        dx=(x[i,:,None,:]-x[j,None,:,:]).reshape(len(i),64,x.shape[-1])
        dy=(y[i,:,None,:]-y[j,None,:,:]).reshape(len(i),64,3)
        dx-=dx.mean(1,keepdims=True);dy-=dy.mean(1,keepdims=True)
        weights=mult[:,i]*mult[:,j]
        if np.any(weights.sum(1)==0):raise ValueError("taxon bootstrap lacks pair support")
        weights=weights/weights.sum(1,keepdims=True)
        yy=weights@(dy**2).mean(1)
        for name,axes in specs.items():
            a=dx[:,:,axes]
            xx=np.einsum("nka,nkb->nab",a,a)/64
            xy=np.einsum("nka,nkb->nab",a,dy)/64
            acc[name].append((weights@xx.reshape(len(i),-1),weights@xy.reshape(len(i),-1),yy))
    if len(pair_counts)<12:raise ValueError("insufficient original annual pair draws")
    rows=[];fits={}
    for name,axes in specs.items():
        k=len(axes);xx=np.mean([v[0] for v in acc[name]],axis=0).reshape(-1,k,k)
        xy=np.mean([v[1] for v in acc[name]],axis=0).reshape(-1,k,3)
        yy=np.mean([v[2] for v in acc[name]],axis=0)
        coef,r2,partial=fit_moments(xx,xy,yy)
        fits[name]=(coef,r2,partial)
        labels=list(AXES);labels[0]=("annual_rain" if axes[0]==0 else MONTHLY[axes[0]-5])
        if k==6:labels.append(MONTHLY[axes[-1]-5])
        for j,axis in enumerate(labels):
            for l,trait in enumerate(("angle","chroma","outline")):
                lo,hi=np.quantile(coef[1:,j,l],[.025,.975])
                plo,phi=np.quantile(partial[1:,j,l],[.025,.975])
                rows.append(dict(grain=grain,sample="monthly_common" if common else "full_original",
                    specification=name,axis=axis,trait=trait,beta=coef[0,j,l],lo=lo,hi=hi,
                    partial_r2=partial[0,j,l],partial_r2_lo=plo,partial_r2_hi=phi,
                    total_r2=r2[0,l],draws=len(pair_counts),taxa=len(taxa),cells=len(cells),
                    records=int(cells.n_photos.sum()),pair_draw_total=sum(pair_counts)))
    if not common:
        ref=pd.read_csv("analysis/v5/results/native_seasonality/v5_signed_pairs_seasonal.csv")
        ref=ref[(ref.degrees==grain)&(ref["sample"]=="all_cells")&(ref.scale=="within_pair")]
        d=pd.DataFrame(rows).merge(ref,on=["axis","trait"],suffixes=("","_frozen"),validate="one_to_one")
        assert len(d)==15
        for k in ("beta","lo","hi"):
            np.testing.assert_allclose(d[k],d[k+"_frozen"],atol=1e-9,rtol=1e-7)
    contrasts=[]
    if common:
        for ref in ("chelsa_annual","wc_annual"):
            for cand in ("wc_month","wc_month_prev"):
                # Difference in fit strength, not a comparison of incompatible
                # unstandardized slopes; paired bootstrap draws preserve taxa.
                for j,trait in enumerate(("angle","chroma","outline")):
                    for metric,k in (("total_r2",1),("rain_partial_r2",2)):
                        a=fits[cand][k];b=fits[ref][k]
                        if k==2:a=a[:,0,:];b=b[:,0,:]
                        d=a[:,j]-b[:,j]
                        lo,hi=np.quantile(d[1:],[.025,.975])
                        contrasts.append(dict(grain=grain,reference=ref,candidate=cand,trait=trait,
                            metric=metric,difference=d[0],lo=lo,hi=hi))
        for cand in ("wc_annual_plus_dryquarter","wc_annual_plus_drymonth","wc_annual_plus_month_prev"):
            d=fits[cand][0][:,4,1]-fits["wc_annual"][0][:,4,1]
            lo,hi=np.quantile(d[1:],[.025,.975])
            contrasts.append(dict(grain=grain,reference="wc_annual",candidate=cand,trait="chroma",
                metric="bio15_beta_change",difference=d[0],lo=lo,hi=hi))
    return rows,contrasts


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    native=recover_native()
    print("Authenticated original cohort 157822 records / 242 taxa.",flush=True)
    rows=[];contrasts=[]
    for grain in (1,5):
        a,b=calculate(native,grain,False);rows+=a
    print("Both original full-cohort annual coefficient tables reproduced.",flush=True)
    common=monthly_precip(native)
    assert len(common)==157821, "Previously verified WorldClim complete cohort changed"
    print("WorldClim precipitation complete support:",len(common),flush=True)
    for grain in (1,5):
        a,b=calculate(common,grain,True);rows+=a;contrasts+=b
    pd.DataFrame(rows).to_csv(OUT/"part1_precip_coefficients.csv",index=False)
    pd.DataFrame(contrasts).to_csv(OUT/"part1_precip_paired_fit_contrasts.csv",index=False)
    (OUT/"part1_receipt.json").write_text(json.dumps(dict(status="full_annual_replay_and_monthly_common_support_fit",
        original_records=len(native),original_taxa=native.accepted_key.nunique(),
        common_records=len(common),common_taxa=common.accepted_key.nunique(),
        worldclim_precip_sha256=PREC_SHA,reference="CHELSA 1981–2010 vs WorldClim 1970–2000, 10 arc-minutes",
        interpretation="Monthly climate normals, not actual rainfall; paired taxon bootstrap pointwise, not spatial CV or causal mediation; exploratory."),indent=2)+"\n")
    print("Part I aggregate outputs complete.",flush=True)


if __name__=="__main__":
    main()
