"""Supervisor response: dry-season climate description on frozen S2 pairs.
No new novelty labels, phenotype models, thresholds or significance search.
The original CHELSA niche and matched-cell design are retained. The additional
WorldClim 2.1 10-minute 1970-2000 monthly precipitation product is checksum
pinned by the already used seasonal exposure analysis. No private rows,
locations, observation identifiers or region identifiers are exported.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import rasterio
import requests
from analysis.v5 import phenotype_water_interaction as w
from analysis.v5.phenotype_redistribution import cellkeys
from analysis.v5.seasonal_exposure import HASHES

ROOT=w.ROOT
OUT=ROOT/"supervisor_dry_season"
FIELDS=("wc_annual_prec","wc_driest_month_prec","wc_driest_quarter_prec")
AXES=("chelsa_bio12","chelsa_bio15")+FIELDS
NBOOT=4999
SEED=20261207

def precipitation_metrics(monthly):
    x=np.asarray(monthly,float)
    if x.ndim!=2 or x.shape[1]!=12:raise ValueError("12 monthly values required")
    ok=np.isfinite(x).all(1)&(x>=0).all(1)
    out=np.full((len(x),3),np.nan)
    v=x[ok]
    q=np.stack([v+np.roll(v,-1,axis=1)+np.roll(v,-2,axis=1)],axis=0)[0]
    out[ok]=np.column_stack([v.sum(1),v.min(1),q.min(1)])
    return out

def attach_precipitation(frame):
    folder=ROOT/"temp";folder.mkdir(parents=True,exist_ok=True)
    target=folder/"prec.zip"
    if not target.exists():
        url="https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_prec.zip"
        response=requests.get(url,timeout=(30,180));response.raise_for_status()
        target.write_bytes(response.content)
    assert hashlib.sha256(target.read_bytes()).hexdigest()==HASHES["prec"]
    lat,lon=frame.latitude.to_numpy(float),frame.longitude.to_numpy(float)
    valid=np.isfinite(lat)&np.isfinite(lon)
    cols=[]
    for m in range(1,13):
        name=f"wc2.1_10m_prec_{m:02d}.tif"
        with rasterio.open(f"zip://{target.resolve()}!{name}") as src:
            ri,ci=rasterio.transform.rowcol(src.transform,lon[valid],lat[valid])
            ri,ci=np.asarray(ri),np.asarray(ci)
            r=np.clip(ri,0,src.height-1);c=np.clip(ci,0,src.width-1)
            x=src.read(1,masked=True).astype("float64").filled(np.nan)[r,c]
            x[(r!=ri)|(c!=ci)]=np.nan
            z=np.full(len(frame),np.nan);z[valid]=x;cols.append(z)
    frame=frame.copy()
    frame[list(FIELDS)]=precipitation_metrics(np.column_stack(cols))
    print("PASS checksum-pinned WorldClim monthly precipitation",flush=True)
    return frame

def cell_values(f,c):
    g=f.groupby("cellkey")
    vals=g[list(AXES)].median().reindex(cellkeys(c))
    n=g.size().reindex(cellkeys(c))
    nn=g[list(FIELDS)].count().reindex(cellkeys(c))
    cov=nn.div(n,axis=0)
    return vals.to_numpy(float),cov.to_numpy(float)

def block_interval(delta,blocks,seed=SEED):
    ids=np.unique(blocks)
    if len(ids)<8:return (np.nan,np.nan)
    sums=np.array([delta[blocks==g].sum() for g in ids])
    counts=np.array([(blocks==g).sum() for g in ids])
    rng=np.random.default_rng(seed)
    samples=rng.integers(0,len(ids),size=(NBOOT,len(ids)))
    v=sums[samples].sum(1)/counts[samples].sum(1)
    return tuple(np.quantile(v,[.025,.975]))

def q(x,percentile=.5):
    x=np.asarray(x,float);x=x[np.isfinite(x)]
    return float(np.quantile(x,percentile)) if len(x) else np.nan

def compare(sp,definition,n,c,pairs,fn,fi,rows,gate):
    # Reuse historical coefficient/pair/tail gate, not a new inferential fit.
    w.analyze(sp,definition,n,c,pairs,fn,fi,gate)
    old=gate[(sp,definition)]
    native,cn=cell_values(fn,n); intro,ci=cell_values(fi,c)
    left=np.concatenate([l for l,r in pairs]);right=np.concatenate([r for l,r in pairs])
    blocks=c.iloc[left].block.to_numpy()
    np.testing.assert_array_equal(blocks,old["blocks"])
    for j,name in enumerate(AXES):
        a,b=intro[left,j],intro[right,j]
        ok=np.isfinite(a)&np.isfinite(b)
        d=b[ok]-a[ok];g=blocks[ok]
        if j<2:
            k=list(w.VARIABLES).index(name)
            np.testing.assert_allclose(a,old["left"][:,k],rtol=0,atol=1e-10)
            np.testing.assert_allclose(b,old["right"][:,k],rtol=0,atol=1e-10)
        lo,hi=block_interval(d,g) if len(d) else (np.nan,np.nan)
        native_v=native[:,j]
        rec=dict(species=sp,definition=definition,variable=name,pairs=len(a),
          paired_complete=int(ok.sum()),regions=int(len(np.unique(g))),
          native_cells=len(native_v),native_complete=int(np.isfinite(native_v).sum()),
          native_median=q(native_v),native_q10=q(native_v,.1),native_q90=q(native_v,.9),
          analogous_median=q(a[ok]),novel_median=q(b[ok]),
          analogous_q10=q(a[ok],.1),analogous_q90=q(a[ok],.9),
          novel_q10=q(b[ok],.1),novel_q90=q(b[ok],.9),
          mean_paired_delta=float(d.mean()) if len(d) else np.nan,
          median_paired_delta=q(d),delta_ci_lo=lo,delta_ci_hi=hi,
          fraction_novel_lower=float((d<0).mean()) if len(d) else np.nan,
          fraction_novel_higher=float((d>0).mean()) if len(d) else np.nan)
        if j>=2:
            rec.update(native_mean_record_coverage=float(np.nanmean(cn[:,j-2])),
                analogous_mean_record_coverage=float(np.nanmean(ci[left,j-2])),
                novel_mean_record_coverage=float(np.nanmean(ci[right,j-2])))
        rows.append(rec)

def run_species(sp,sn,si,transform,edges,nat,inv,rows,gate):
    # Identical to the archived water-interaction climate-only pair design.
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    ex=w.EXPECTED[sp]
    assert (len(n),len(full))==ex[:2]
    coords=transform(si)
    uv=np.column_stack([np.searchsorted(e,coords[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[coords[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    labeled=si.loc[inside].copy()
    labeled["novel"]=(~w._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    c=w.make_cells(labeled);c=c.loc[c.novel!=.5].reset_index(drop=True)
    pairs=w.match_cells(c)
    assert sum(len(l) for l,r in pairs)==ex[2]
    compare(sp,"native_core95",n,c,pairs,fn,fi,rows,gate)
    hc=w.head_cells(si,transform,edges)[["i","j","u","v"]]
    c=full.merge(hc,on=["i","j"],validate="one_to_one")
    u,v=c.u.to_numpy(),c.v.to_numpy()
    c=c.loc[inv[u,v]>0].reset_index(drop=True);u,v=c.u.to_numpy(),c.v.to_numpy()
    c["novel"]=(inv[u,v]>nat[u,v]).astype(int)
    pairs=w.match_cells(c)
    assert sum(len(l) for l,r in pairs)==ex[3]
    compare(sp,"density_surplus",n,c,pairs,fn,fi,rows,gate)

def main():
    auth=w.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=w.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=w.background_mesh(auth)
    wild,land,_=w.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=w.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    wild=attach_precipitation(wild)
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    rows=[];gate={}
    for sp,group in wild.groupby("taxon_name"):
        env,_=w._background_species_audit(auth,land.dropna(subset=list(w.VARIABLES)),sp,land)
        complete=group.dropna(subset=list(w.VARIABLES))
        sn=complete.loc[complete.range_state=="native"];si=complete.loc[complete.range_state=="introduced"]
        transform,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
        assert abs(1-abs(nat-inv).sum()/2-frozen["species"][sp]["PCA_env_background_corrected_Schoener_D"])<1e-5
        run_species(sp,sn,si,transform,edges,nat,inv,rows,gate)
    expected={("Cirsium arvense","native_core95"):30,("Cirsium vulgare","native_core95"):146,("Cirsium arvense","density_surplus"):183,("Cirsium vulgare","density_surplus"):316}
    for k,v in gate.items():assert len(v["blocks"])==expected[k]
    result=pd.DataFrame(rows)
    assert len(result)==20 and not result.duplicated(["species","definition","variable"]).any()
    OUT.mkdir(parents=True,exist_ok=True)
    result.to_csv(OUT/"dry_season_profiles.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="descriptive_post_result",worldclim_prec_sha256=HASHES["prec"],
       climate_period="1970-2000",resolution="10 arcmin",novelty="original CHELSA five axes, unchanged",
       bootstrap=NBOOT,interval="pointwise percentile region-block bootstrap of mean paired difference",
       dry_month="min of 12 monthly precipitation normals",dry_quarter="min of 12 consecutive cyclic three-month precipitation totals",
       no_phenotype_refit_except_historical_gate=True,no_new_pvalues=True,no_causal_inference=True),indent=2)+"\n")
    print("DRY_PROFILES_BEGIN\n"+result.to_csv(index=False,float_format="%.9g")+"DRY_PROFILES_END",flush=True)
    print("PASS all four original pair counts, historical coefficients, 20 aggregate climate profiles",flush=True)

if __name__=="__main__":main()
