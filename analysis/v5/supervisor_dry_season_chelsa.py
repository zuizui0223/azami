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

ROOT=w.ROOT
OUT=ROOT/"supervisor_dry_season_chelsa"
FIELDS=("chelsa_bio14","chelsa_bio17")
AXES=("chelsa_bio12","chelsa_bio15")+FIELDS
NBOOT=4999
SEED=20261207

def attach_precipitation(frame):
    # Official original v2.1 BIO14/BIO17 rasters. Record actual SHA-256 and
    # metadata at first acquisition; no previous frozen SHA exists for these.
    from analysis.v5.native_pca_env_fullcoverage import sample_original_pixels
    from analysis.v4.native_cached_climate import digest_file
    folder=ROOT/"private/rasters";folder.mkdir(parents=True,exist_ok=True)
    meta=json.loads(Path("analysis/v4/environment_source_metadata.json").read_text())["chelsa_bio12"]
    receipt={}
    frame=frame.copy()
    for name in FIELDS:
        axis=name.removeprefix("chelsa_")
        filename=f"CHELSA_{axis}_1981-2010_V.2.1.tif"
        urls=[
          "https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/bioclim/"+axis+"/1981-2010/"+filename,
          "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio/"+filename,
          "https://os.zhdk.cloud.switch.ch/envicloud/chelsa/chelsa_V2/GLOBAL/climatologies/1981-2010/bio/"+filename,
        ]
        target=folder/filename
        errors=[]
        for url in urls:
            try:
                target.unlink(missing_ok=True)
                sha=hashlib.sha256();size=0
                with requests.get(url,stream=True,timeout=(25,90)) as response:
                    response.raise_for_status()
                    etag=response.headers.get("ETag")
                    with target.open("wb") as out:
                        for chunk in response.iter_content(1<<22):
                            if not chunk:continue
                            size+=len(chunk)
                            if size>4_500_000_000:raise ValueError("source size cap")
                            sha.update(chunk);out.write(chunk)
                with rasterio.open(target) as ds:
                    tags=ds.tags()
                    assert ds.crs.to_epsg()==4326 and ds.count==1
                    assert (ds.width,ds.height)==(meta["width"],meta["height"])
                    np.testing.assert_allclose(list(ds.transform)[:6],meta["transform"],atol=1e-10,rtol=0)
                    assert str(tags.get("variable","")).lower()==axis, f"wrong variable: {tags.get('variable')}"
                    assert tags.get("datetime")=="1981-2010", f"wrong period: {tags.get('datetime')}"
                    assert tags.get("version")=="2.1" or tags.get("source_id")=="CHELSA_V2.1"
                    scale,offset=float(ds.scales[0]),float(ds.offsets[0])
                    assert scale>0 and np.isfinite(offset)
                    info=dict(url=url,sha256=sha.hexdigest(),size=size,etag=etag,
                          transform=list(ds.transform)[:6],width=ds.width,height=ds.height,
                          scale=scale,offset=offset,nodata=ds.nodata,dtype=ds.dtypes[0],tags=tags)
                vals=sample_original_pixels(target,frame)*scale+offset
                assert np.isfinite(vals).sum()>1000 and np.nanmin(vals)>=0
                frame[name]=vals
                info.update(n_finite=int(np.isfinite(vals).sum()),n_missing=int(np.isnan(vals).sum()))
                receipt[name]=info
                print("CHELSA_SOURCE "+json.dumps({name:info}),flush=True)
                target.unlink(missing_ok=True)
                break
            except (requests.RequestException,OSError,ValueError,AssertionError) as exc:
                errors.append({"url":url,"error":str(exc)[:200]});target.unlink(missing_ok=True)
        else:raise RuntimeError("Official CHELSA source unavailable "+json.dumps(errors))
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"new_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\\n")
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
    assert len(result)==16 and not result.duplicated(["species","definition","variable"]).any()
    OUT.mkdir(parents=True,exist_ok=True)
    result.to_csv(OUT/"dry_season_profiles.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="descriptive_post_result",additional_source_receipt="new_source_receipt.json",
       climate_period="1981-2010",resolution="30 arcsec",novelty="original CHELSA five axes, unchanged",
       bootstrap=NBOOT,interval="pointwise percentile region-block bootstrap of mean paired difference",
       dry_month="official CHELSA BIO14",dry_quarter="official CHELSA BIO17 retained in source units",
       no_phenotype_refit_except_historical_gate=True,no_new_pvalues=True,no_causal_inference=True),indent=2)+"\n")
    print("DRY_PROFILES_BEGIN\n"+result.to_csv(index=False,float_format="%.9g")+"DRY_PROFILES_END",flush=True)
    print("PASS all four original pair counts, historical coefficients, 16 aggregate climate profiles",flush=True)

if __name__=="__main__":main()
