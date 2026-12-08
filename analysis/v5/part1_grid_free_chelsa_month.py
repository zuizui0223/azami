"""Same-product CHELSA v2.1 month sensitivity, distinct from the failed WorldClim route."""
import argparse,hashlib,io,json,os,time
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
from analysis.v4.s1_s2_extreme_environment import sample_grid,sha256

SOURCE_TEMPLATE="https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/climatologies/{var}/1981-2010/CHELSA_{var}_{month:02d}_1981-2010_V.2.1.tif"
SOURCE_VARIABLES={"tavg":"tas","prec":"pr","srad":"rsds"}
GRID_CONTRACT=Path("analysis/v4/environment_source_metadata.json")
SPECS=("chelsa_annual_matched","chelsa_derived_annual","chelsa_derived_observation_month","chelsa_derived_antecedent_window")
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

def physical_temperature(v):
    x=v[np.isfinite(v)]
    assert len(x)>0,"temperature no finite samples"
    if x.min()>=150 and x.max()<=350:
        return v-273.15,"K_to_degC"
    if x.min()>=-100 and x.max()<=80:
        return v,"already_degC"
    raise ValueError("CHELSA temperature encoding outside plausible range")

def retrieve_month(url,target):
    started=time.monotonic();n=0;digest=hashlib.sha256()
    tmp=target.with_suffix(".tif.part")
    try:
        with requests.get(url,stream=True,timeout=(30,120),
                          headers={"User-Agent":"azami-chelsa-monthly-sensitivity/20261208"}) as r:
            r.raise_for_status()
            with tmp.open("wb") as f:
                for chunk in r.iter_content(chunk_size=1<<20):
                    if not chunk:continue
                    n+=len(chunk)
                    if n>3500000000 or time.monotonic()-started>900:
                        raise RuntimeError("CHELSA_LAYER_DOWNLOAD_BUDGET")
                    digest.update(chunk);f.write(chunk)
            expected=r.headers.get("Content-Length")
            if expected and r.headers.get("Content-Encoding","identity")=="identity":
                assert n==int(expected),"incomplete download"
        assert n>=10000000,"unexpectedly small CHELSA global TIFF"
        tmp.replace(target)
        return dict(url=url,download_bytes=n,download_sha256=digest.hexdigest())
    finally:
        tmp.unlink(missing_ok=True)

def monthly_normals(frame,folder):
    folder.mkdir(parents=True,exist_ok=True)
    xy=frame[["latitude","longitude"]].to_numpy(dtype="<f8")
    coordinate_digest=hashlib.sha256(xy.tobytes()).hexdigest()
    cache=folder/"monthly_samples.npz";manifest=folder/"monthly_source_receipt.json"
    if cache.exists() and manifest.exists():
        r=json.loads(manifest.read_text())
        assert r["private_coordinate_order_sha256"]==coordinate_digest
        assert r["samples_sha256"]==sha256(cache)
        assert r["source_template"]==SOURCE_TEMPLATE and len(r["layers"])==36
        assert {(d["variable"],d["month"]) for d in r["layers"]}=={(v,m) for v in SOURCE_VARIABLES.values() for m in range(1,13)}
        with np.load(cache,allow_pickle=False) as z:
            out={k:z[k] for k in SOURCE_VARIABLES}
        assert all(v.shape==(len(frame),12) for v in out.values())
        return out,{k:v for k,v in r.items() if k not in ("private_coordinate_order_sha256","samples_sha256")}
    contract=json.loads(GRID_CONTRACT.read_text())["chelsa_bio01"]
    result={k:np.full((len(frame),12),np.nan) for k in SOURCE_VARIABLES}
    layers=[];encodings={}
    for month in range(1,13):
        for name,var in SOURCE_VARIABLES.items():
            url=SOURCE_TEMPLATE.format(var=var,month=month)
            path=folder/(var+"_"+str(month)+".tif")
            print("FETCH monthly CHELSA",var,month,flush=True)
            try:
                rec=retrieve_month(url,path)
                with rasterio.open(path) as ds:
                    assert ds.count==1 and ds.crs.to_epsg()==4326
                    assert ds.width==contract["width"] and ds.height==contract["height"]
                    np.testing.assert_allclose(list(ds.transform)[:6],contract["transform"],rtol=0,atol=1e-9)
                    tags=ds.tags()
                    if tags.get("variable"):assert tags["variable"]==var
                    meta=dict(transform=list(ds.transform)[:6],tags=tags,units=list(ds.units),
                              description=list(ds.descriptions))
                values,diagnostic=sample_grid(path,var,frame)
                # The older extreme BIO helper labels units for its own endpoints;
                # never reuse that label for monthly tas/pr/rsds.
                diagnostic.pop("variable_unit",None)
                if name=="tavg":
                    values,encoding=physical_temperature(values)
                else:
                    finite=values[np.isfinite(values)]
                    assert len(finite)>0 and finite.min()>=0,"nonphysical negative climate value"
                    encoding="native_decoded_monthly_units"
                signature=(diagnostic["scale"],diagnostic["offset"],str(meta["units"]),str(tags.get("variable_unit")),encoding)
                if name in encodings:assert signature==encodings[name],"month-to-month encoding drift"
                else:encodings[name]=signature
                result[name][:,month-1]=values
                finite=values[np.isfinite(values)]
                layers.append(dict(**rec,**diagnostic,**meta,month=month,encoding=encoding,
                                   decoded_quantiles=np.quantile(finite,[0,.01,.5,.99,1]).tolist()))
                print("PASS monthly CHELSA",var,month,"coverage",len(finite),"sha256",rec["download_sha256"],flush=True)
            finally:path.unlink(missing_ok=True)
    assert len(layers)==36
    receipt=dict(source="CHELSA-climatologies-v2.1",reference_period="1981-2010",
                 source_template=SOURCE_TEMPLATE,grid_contract_sha256=sha256(GRID_CONTRACT),
                 layers=layers,annual_reference_same_product=True,no_raster_resampling=True)
    np.savez_compressed(cache,**result)
    manifest.write_text(json.dumps(dict(**receipt,private_coordinate_order_sha256=coordinate_digest,
                                        samples_sha256=sha256(cache)),indent=2)+"\n")
    return result,receipt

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
    normals,climate_receipt=monthly_normals(geo,a.climate_dir)
    month=date.loc[union].dt.month.to_numpy(float)
    ok,monthly=climate_design(month,normals)
    matched=np.zeros(len(frame),bool);matched[union]=ok
    climate={"chelsa_annual_matched":frame[list(G.CLIM)].to_numpy(float)}
    for name,v in monthly.items():
        x=np.full((len(frame),5),np.nan);x[union]=v;climate[name]=x
    j=joint&matched
    mu,ss,w=fixed_scales(climate["chelsa_derived_annual"][j],frame.loc[j,"accepted_key"].to_numpy())
    scales=[]
    for name in SPECS:
        center,scale=(mean[:5],sd[:5]) if name==SPECS[0] else (mu,ss)
        x=(climate[name][j]-center)/scale
        base=(climate["chelsa_derived_annual"][j]-mu)/ss
        m=w@x;v=w@((x-m)**2);bm=w@base;bv=w@((base-bm)**2)
        cor=np.divide(w@((x-m)*(base-bm)),np.sqrt(v*bv),out=np.full(5,np.nan),where=v*bv>0)
        for i,axis in enumerate(B.AXES):
            scales.append(dict(spec=name,axis=axis,matched_joint=int(j.sum()),reference_mean=center[i],reference_sd=scale[i],
                               matched_mean_z=m[i],matched_sd_z=np.sqrt(v[i]),corr_derived_annual=cor[i]))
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
            if name=="chelsa_derived_antecedent_window" and row["axis"]=="temperature_seasonality":
                row["axis_definition"]="sd_temperature_current_and_previous_2_months"
            elif name=="chelsa_derived_antecedent_window" and row["axis"]=="precipitation_seasonality":
                row["axis_definition"]="sd_prec_current_and_previous_2_months_divided_by_annual_mean_monthly_prec"
            elif name.startswith("chelsa_derived_") and row["axis"]=="precipitation_seasonality":row["axis_definition"]="annual_cv_monthly_prec"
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
    (a.out/"receipt.json").write_text(json.dumps(dict(status="chelsa_observation_month_sensitivity",trait=trait,source=prov,
        map_sha256=hashlib.sha256(S.MAP.read_bytes()).hexdigest(),climate_source=climate_receipt,
        matched_joint_records=int(j.sum()),all_records_no_taxon_cutoff=True,no_geographic_cells=True,
        monthly_normals_not_weather=True,common_derived_annual_scale=True,shared_original_trait_scale=True,
        no_raw_exports=True),indent=2)+"\n")

if __name__=="__main__":main()
