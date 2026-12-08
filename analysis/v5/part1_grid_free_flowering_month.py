"""Matched observation-month normals: all eligible records, no aggregation."""
import argparse,hashlib,io,json,os
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import rasterio
import requests
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_hierarchical_multiscale as M
from analysis.v5.part1_section_integration import resolve

HASHES={
    "tavg":"5e567dcfe94379b94229492849ce91078b1c6e5210aaf435fba449fae6b95405",
    "prec":"1090f578f6402672a2b6438e252156f6cf867a25002a8ad6ffcbfa19e516ddc6",
    "srad":"c72ee7f4f9a0eb4b5f6cd7a003eddc05bda22a2e5666d968ed4e817fd36b9026",
}
SPECS=("chelsa_annual_matched","wc_annual","wc_observation_month","wc_antecedent_window")
EXPECTED={"angle":(170066,244),"chroma":(186439,244),"outline":(176048,243)}
ORIGINAL_SHA="2f216652602a0b3c42b64780d9b31a3ecb2e7fc1300b28b303e8c369b31884ae"
ORIGINAL_SEALED_SHA="dfa98fa162a8029cb6477adf4c26ffc5819cc916a0513d32da14d78d845ab4b0"
ORIGINAL_AAD=b"azami-original-metadata-v1"

def date_column(frame,metadata):
    if "observed_on" in frame:
        return frame.observed_on
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    sealed=metadata.read_bytes()
    assert hashlib.sha256(sealed).hexdigest()==ORIGINAL_SEALED_SHA
    raw=AESGCM(bytes.fromhex(os.environ["AZAMI_METADATA_KEY"])).decrypt(sealed[:12],sealed[12:],ORIGINAL_AAD)
    assert hashlib.sha256(raw).hexdigest()==ORIGINAL_SHA
    with ZipFile(io.BytesIO(raw)) as archive,archive.open("photo_metadata_merged.csv") as f:
        d=pd.read_csv(f,usecols=["obs_id","observed_on"],dtype={"obs_id":str}).drop_duplicates()
    assert d.obs_id.is_unique
    return frame.obs_id.map(d.set_index("obs_id").observed_on)

def monthly_normals(frame,folder):
    folder.mkdir(parents=True,exist_ok=True)
    lat=frame.latitude.to_numpy();lon=frame.longitude.to_numpy();result={}
    for name,digest in HASHES.items():
        path=folder/(name+".zip")
        if not path.exists():
            url=f"https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_{name}.zip"
            with requests.get(url,timeout=(30,240),stream=True) as r:
                r.raise_for_status()
                with path.open("wb") as f:
                    for chunk in r.iter_content(chunk_size=1<<20):f.write(chunk)
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,"WorldClim checksum mismatch"
        out=[]
        for m in range(1,13):
            with rasterio.open(f"zip://{path.resolve()}!wc2.1_10m_{name}_{m:02d}.tif") as ds:
                assert ds.crs.to_epsg()==4326
                ri,ci=rasterio.transform.rowcol(ds.transform,lon,lat)
                ri=np.asarray(ri);ci=np.asarray(ci)
                r=np.clip(ri,0,ds.height-1);c=np.clip(ci,0,ds.width-1)
                v=ds.read(1,masked=True).astype("float64").filled(np.nan)[r,c]
                v[(r!=ri)|(c!=ci)]=np.nan
                out.append(v)
        result[name]=np.column_stack(out)
        print("PASS monthly archive",name,flush=True)
    return result

def climate_design(month,monthly):
    """Annual and observation-month units match; no seasonality of one month."""
    p,t,r=(monthly[k] for k in ("prec","tavg","srad"))
    n=len(month);idx=np.arange(n)
    ok=np.isfinite(month)&(month>=1)&(month<=12)
    ok&=np.isfinite(np.column_stack([p,t,r])).all(1)&(p>=0).all(1)&(r>=0).all(1)
    pm=p.mean(1);ok&=pm>0
    cv=np.divide(p.std(1),pm,out=np.full(n,np.nan),where=pm>0)
    m=np.where(np.isfinite(month),month-1,0).astype(int)
    m=np.clip(m,0,11)
    prev=(m[:,None]-np.arange(3)[None,:])%12
    window_p=np.take_along_axis(p,prev,axis=1)
    window_t=np.take_along_axis(t,prev,axis=1)
    wcv=np.divide(window_p.std(1),pm,out=np.full(n,np.nan),where=pm>0)
    annual=np.column_stack([pm,t.mean(1),r.mean(1),t.std(1),cv])
    bloom=np.column_stack([p[idx,m],t[idx,m],r[idx,m],t.std(1),cv])
    window=np.column_stack([p[idx,m],t[idx,m],r[idx,m],window_t.std(1),wcv])
    out={}
    for name,v in zip(SPECS[1:],(annual,bloom,window)):
        v[~ok]=np.nan;out[name]=v
    assert np.isfinite(annual[ok]).all() and np.isfinite(bloom[ok]).all() and np.isfinite(window[ok]).all()
    return ok,out

def fixed_scales(x,keys):
    w=pd.Series(keys).map(1/pd.Series(keys).value_counts()).to_numpy(float)
    w/=w.sum();mu=w@x;sd=np.sqrt(w@((x-mu)**2))
    assert np.isfinite(sd).all() and (sd>1e-10).all()
    return mu,sd,w

def eligible_masks(frame):
    clim=frame[list(G.CLIM)].to_numpy(float)
    valid=np.isfinite(clim).all(1)&frame.latitude.between(-90,90)&frame.longitude.between(-180,180)
    out={}
    for i,(trait,col) in enumerate(zip(G.TRAITS,B.PHENOTYPE)):
        mask=valid&frame[col+"__eligible"].eq(True)&np.isfinite(frame[col])
        if i==0:mask&=frame[col].between(0,180)
        assert (int(mask.sum()),frame.loc[mask,"accepted_key"].nunique())==EXPECTED[trait]
        out[trait]=mask.to_numpy(bool)
    return out

def prepare(frame,mask,climate,trait,mean,sd,ymean,ysd):
    z=np.column_stack([(climate[mask]-mean)/sd,(frame.loc[mask,B.PHENOTYPE[G.TRAITS.index(trait)]].to_numpy()-ymean)/ysd])
    geo=frame.loc[mask,["latitude","longitude"]].to_numpy(float)
    keys=frame.loc[mask,"accepted_key"].to_numpy()
    taxa=[];names=[]
    for key,ix in pd.Series(np.arange(len(keys))).groupby(keys,sort=True):
        ids=ix.to_numpy()
        taxa.append(dict(z=z[ids],geo=geo[ids],n=len(ids)));names.append(key)
    assert sum(t["n"] for t in taxa)==int(mask.sum())
    return taxa,names

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out","metadata","climate_dir"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--trait",choices=G.TRAITS,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    cols=["obs_id","accepted_key","taxon_name","latitude","longitude",*G.CLIM,*B.PHENOTYPE,*[x+"__eligible" for x in B.PHENOTYPE]]
    available=pd.read_csv(a.source,nrows=0).columns
    frame=pd.read_csv(a.source,usecols=cols+(["observed_on"] if "observed_on" in available else []),dtype={"obs_id":str},low_memory=False)
    assert len(frame)==313350 and frame.obs_id.is_unique
    masks=eligible_masks(frame);joint=np.logical_and.reduce(list(masks.values()))
    assert joint.sum()==157822
    date=pd.to_datetime(date_column(frame,a.metadata),format="mixed",errors="coerce",utc=True)
    # Only original eligible observations enter monthly extraction. Keep others
    # solely for authentic mapping resolution; no geographic grouping.
    union=np.logical_or.reduce(list(masks.values()))
    geo=frame.loc[union,["latitude","longitude"]]
    normals=monthly_normals(geo,a.climate_dir)
    month=date.loc[union].dt.month.to_numpy(float)
    ok,monthly=climate_design(month,normals)
    matched=np.zeros(len(frame),bool);matched[union]=ok
    climate={"chelsa_annual_matched":frame[list(G.CLIM)].to_numpy(float)}
    for name,v in monthly.items():
        x=np.full((len(frame),5),np.nan);x[union]=v;climate[name]=x
    j=joint&matched
    mu,ss,w=fixed_scales(climate["wc_annual"][j],frame.loc[j,"accepted_key"].to_numpy())
    scales=[]
    for name in SPECS:
        center,scale=(mean[:5],sd[:5]) if name==SPECS[0] else (mu,ss)
        x=(climate[name][j]-center)/scale
        base=(climate["wc_annual"][j]-mu)/ss
        m=w@x;v=w@((x-m)**2);bm=w@base;bv=w@((base-bm)**2)
        cor=np.divide(w@((x-m)*(base-bm)),np.sqrt(v*bv),out=np.full(5,np.nan),where=v*bv>0)
        for i,axis in enumerate(B.AXES):
            scales.append(dict(spec=name,axis=axis,matched_joint=int(j.sum()),reference_mean=center[i],reference_sd=scale[i],
                               matched_mean_z=m[i],matched_sd_z=np.sqrt(v[i]),corr_wc_annual=cor[i] if name!=SPECS[0] else np.nan))
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    mp=dict(zip(table.species,table.scheme+":"+table.section))
    trait=a.trait;i=G.TRAITS.index(trait);m=masks[trait];use=m&matched
    taxa,names=prepare(frame,use,climate[SPECS[0]],trait,mean[:5],sd[:5],mean[5+i],sd[5+i])
    lab=resolve(frame,names,mp)
    coverage=[dict(trait=trait,original_records=int(m.sum()),original_taxa=frame.loc[m,"accepted_key"].nunique(),
        dated_records=int((m&date.notna()).sum()),matched_records=int(use.sum()),matched_taxa=len(taxa),
        matched_joint=int(j.sum()),mapped_taxa=int((lab!="unmapped").sum()),
        mapped_records=sum(t["n"] for t,s in zip(taxa,lab) if s!="unmapped"),
        singleton_taxa=sum(t["n"]==1 for t in taxa),sections=len(set(lab)-{"unmapped"}))]
    print("PASS matched coverage",coverage[0],flush=True)
    rows=[];vars=[];diag=[]
    seed=20261208+10000*i
    for name in SPECS:
        center,scale=(mean[:5],sd[:5]) if name==SPECS[0] else (mu,ss)
        t,k=prepare(frame,use,climate[name],trait,center,scale,mean[5+i],sd[5+i])
        assert k==names
        T=H.prepare(t,lab,seed,15)
        theta,_,info,vv,ell=H.estimate(T,True)
        ratio,range_km=np.exp(theta[4:6])
        blocks,ld=H.mixed_grams(T,[H.vecchia_gram(t0,ratio,range_km) for t0 in T],np.exp(theta[:4]))
        det=M.reml_details(blocks,ld,int(use.sum()),True)
        valid=bool(info["converged"]) and det["valid_delete_blocks"]==det["clusters"]
        signed,vr=M.emit(det,theta,True,None,trait,name,15,valid,True)
        for row in signed:
            if name=="wc_antecedent_window" and row["axis"]=="temperature_seasonality":
                row["axis_definition"]="sd_temperature_current_and_previous_2_months"
            elif name=="wc_antecedent_window" and row["axis"]=="precipitation_seasonality":
                row["axis_definition"]="sd_prec_current_and_previous_2_months_divided_by_annual_mean_monthly_prec"
            elif name.startswith("wc_") and row["axis"]=="precipitation_seasonality":row["axis_definition"]="annual_cv_monthly_prec"
            else:row["axis_definition"]=row["axis"]
        rows+=signed;vars+=vr;diag.append(dict(trait=trait,spec=name,fit_valid=valid,condition=det["condition"],
            valid_delete_blocks=det["valid_delete_blocks"],**info))
        print("PASS monthly model attempted",trait,name,valid,flush=True)
        del T
    frames={"coverage":pd.DataFrame(coverage),"scales":pd.DataFrame(scales),"signed":pd.DataFrame(rows),
            "variance":pd.DataFrame(vars),"diagnostics":pd.DataFrame(diag)}
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in frames.items():
        assert not set(v)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        v.to_csv(a.out/(k+".csv"),index=False)
        print(k.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="observation_month_sensitivity",trait=trait,source=prov,
        map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),worldclim_hashes=HASHES,
        matched_joint_records=int(j.sum()),all_records_no_taxon_cutoff=True,no_geographic_cells=True,
        monthly_normals_not_weather=True,common_wc_annual_scale=True,shared_original_trait_scale=True,
        no_raw_exports=True),indent=2)+"\n")

if __name__=="__main__":main()
