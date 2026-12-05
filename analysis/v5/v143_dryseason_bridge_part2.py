"""Fixed original Result 4 pairs: dry-season bridge diagnostic. Aggregate only.
No rematching, novel labels or outcome-dependent variable selection.
"""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import requests,rasterio
from analysis.v5 import part2_matched_continuous as r,phenotype_continuous_enrichment as n
from analysis.v5.v143_core95_boundary_profile import aligned_core,make_joint_cells
from analysis.v5.v143_supervisor_monthly_rain import PREC_SHA

OUT=r.ROOT/"dryseason_bridge_part2"
FIELDS=("chelsa_bio12","chelsa_bio15","wc_annual","wc_dryquarter","wc_drymonth")
EXPECT={"Cirsium arvense":(1366,860,30,9,813,167),
        "Cirsium vulgare":(1113,1139,146,14,2188,2071)}

def precip_archive():
    p=r.ROOT/"private/wc2.1_10m_prec.zip"
    if not p.exists():
        response=requests.get("https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_prec.zip",timeout=(30,240))
        response.raise_for_status()
        p.write_bytes(response.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==PREC_SHA
    return p

def dry_metrics(c,p):
    lat,lon=c.latitude.to_numpy(),c.longitude.to_numpy()
    vals=[]
    for m in range(1,13):
        with rasterio.open(f"zip://{p.resolve()}!wc2.1_10m_prec_{m:02d}.tif") as src:
            rr,cc=rasterio.transform.rowcol(src.transform,lon,lat)
            rr,cc=np.asarray(rr),np.asarray(cc)
            a,b=np.clip(rr,0,src.height-1),np.clip(cc,0,src.width-1)
            v=src.read(1,masked=True).astype("float32").filled(np.nan)[a,b].astype(float)
            v[(rr!=a)|(cc!=b)|(v<0)]=np.nan
            vals.append(v)
    v=np.stack(vals,axis=1)
    ans=np.full(len(c),np.nan);ok=np.isfinite(v).all(1)
    a=v[ok]
    ans[ok]=np.min(a+np.roll(a,-1,axis=1)+np.roll(a,-2,axis=1),axis=1)
    annual=np.full(len(c),np.nan);annual[ok]=a.sum(1)
    month=np.full(len(c),np.nan);month[ok]=a.min(1)
    return {"wc_dryquarter":ans,"wc_annual":annual,"wc_drymonth":month}

def profile(rows,sp,label,c):
    for field in FIELDS:
        v=c[field].to_numpy(float);v=v[np.isfinite(v)]
        q=np.quantile(v,[.1,.5,.9]) if len(v) else [np.nan]*3
        rows.append(dict(species=sp,group=label,variable=field,cells_total=len(c),cells_valid=len(v),
                         mean=np.mean(v) if len(v) else np.nan,q10=q[0],median=q[1],q90=q[2]))

def paired(rows,sp,a,b):
    assert len(a)==len(b)
    np.testing.assert_array_equal(a.block.to_numpy(),b.block.to_numpy())
    for field in FIELDS:
        x,y=a[field].to_numpy(float),b[field].to_numpy(float)
        keep=np.isfinite(x)&np.isfinite(y);x,y=x[keep],y[keep]
        groups=a.block.to_numpy()[keep];delta=y-x;ids=np.unique(groups)
        q=[np.nan,np.nan]
        if len(ids)>=3 and len(delta)>=10:
            m=np.random.default_rng(20261205).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=3999)
            sums=np.array([delta[groups==g].sum() for g in ids])
            ns=np.array([(groups==g).sum() for g in ids])
            q=np.quantile((m@sums)/(m@ns),[.025,.975])
        rows.append(dict(species=sp,variable=field,original_pairs=len(a),complete_pairs=len(delta),regions=len(ids),
            analogous_mean=x.mean() if len(x) else np.nan,novel_mean=y.mean() if len(y) else np.nan,
            difference_mean=delta.mean() if len(delta) else np.nan,median_difference=np.median(delta) if len(delta) else np.nan,
            fraction_increased=np.mean(delta>0) if len(delta) else np.nan,pointwise_lo=q[0],pointwise_hi=q[1],
            interpretation="conditional descriptive climate contrast; groups defined using climate"))

# Same annual baseline as Part I's WorldClim comparison; fixed physical
# units for precipitation and BIO15. Other predictors are nuisance variables.
BASE=("wc_annual","chelsa_bio15","chelsa_bio01","chelsa_bio04","chelsa_rsds_mean")
SPECS={"annual_only":(), "dryquarter":("wc_dryquarter",), "drymonth":("wc_drymonth",)}
SCALES={"wc_annual":500.,"chelsa_bio15":20.,"wc_dryquarter":50.,"wc_drymonth":10.,
        "chelsa_bio01":1.,"chelsa_bio04":1.,"chelsa_rsds_mean":1.}

def fit(x,y):
    # Normalize within training only for numerical conditioning. Back-transform
    # coefficients to the original fixed units. No regularization/tuning.
    if x.shape[1]==0:
        return np.array([y.mean()])
    mu=x.mean(0);sd=x.std(0)
    if np.any(sd<=1e-12):return None
    z=np.column_stack([np.ones(len(x)),(x-mu)/sd])
    coef,_,rank,sing=np.linalg.lstsq(z,y,rcond=None)
    if rank!=z.shape[1] or sing[0]/sing[-1]>1e5:return None
    b=coef[1:]/sd
    return np.r_[coef[0]-mu@b,b]

def predict(x,b):
    return b[0]+x@b[1:]

def cv(x,y,g):
    # Leave one original geographic block out. Report coverage; no partial
    # predictions promoted to full skill. Compare models on identical pairs.
    out=np.full(len(y),np.nan)
    for block in np.unique(g):
        test=g==block;train=~test
        if train.sum()<20 or len(np.unique(g[train]))<7:continue
        b=fit(x[train],y[train])
        if b is not None:out[test]=predict(x[test],b)
    return out

def bridge(rows,skills,sp,a,b,low_a,low_b):
    np.testing.assert_array_equal(a.block.to_numpy(),b.block.to_numpy())
    g=a.block.to_numpy();y=(low_b-low_a)*100.
    # Use a common complete sample across all three fixed models.
    fields=BASE+("wc_dryquarter","wc_drymonth")
    x=np.column_stack([(b[f].to_numpy(float)-a[f].to_numpy(float))/SCALES[f] for f in fields])
    keep=np.isfinite(x).all(1)&np.isfinite(y)
    x,y,g=x[keep],y[keep],g[keep]
    ids=np.unique(g)
    if len(y)<25 or len(ids)<8:
        for name in SPECS:skills.append(dict(species=sp,model=name,status="insufficient_support",pairs=len(y),regions=len(ids)))
        return
    draws=np.random.default_rng(20261205).integers(0,len(ids),size=(3999,len(ids)))
    ix=[np.flatnonzero(g==i) for i in ids]
    predictions={"intercept":cv(x[:,:0],y,g)}
    for name,extra in SPECS.items():
        selected=BASE+extra
        mat=x[:,[fields.index(f) for f in selected]]
        beta=fit(mat,y)
        if beta is None:
            skills.append(dict(species=sp,model=name,status="singular",pairs=len(y),regions=len(ids)))
            continue
        estimates=[]
        for draw in draws:
            k=np.concatenate([ix[i] for i in draw])
            coef=fit(mat[k],y[k])
            if coef is not None:estimates.append(coef)
        arr=np.asarray(estimates)
        valid=len(arr)>=3800
        for j,f in enumerate(("intercept",)+selected):
            q=np.quantile(arr[:,j],[.00625,.025,.975,.99375]) if valid else [np.nan]*4
            rows.append(dict(species=sp,model=name,axis=f,pairs=len(y),regions=len(ids),
                beta_pp=beta[j],pointwise_lo=q[1],pointwise_hi=q[2],
                bonferroni4_lo=q[0],bonferroni4_hi=q[3],
                family_member=bool(f in extra),valid_bootstrap=len(arr),attempted_bootstrap=3999,
                scale=SCALES.get(f,1.)))
        predictions[name]=cv(mat,y,g)
    base=predictions.get("annual_only")
    for name,pr in predictions.items():
        good=np.isfinite(pr)
        row=dict(species=sp,model=name,pairs=len(y),regions=len(ids),
                 predicted_pairs=int(good.sum()),predicted_regions=len(np.unique(g[good])),
                 status="complete" if good.all() else "incomplete_cv")
        if good.all():
            se=(y-pr)**2
            row["mse_pair_equal"]=float(se.mean())
            row["mse_region_equal"]=float(np.mean([se[g==i].mean() for i in ids]))
            if base is not None and np.isfinite(base).all():
                se0=(y-base)**2
                row["delta_mse_vs_annual_pair_equal"]=float(se0.mean()-se.mean())
                row["delta_mse_vs_annual_region_equal"]=float(np.mean([(se0[g==i]-se[g==i]).mean() for i in ids]))
            intercept=predictions["intercept"]
            if np.isfinite(intercept).all():
                si=(y-intercept)**2
                row["skill_vs_intercept_pair_equal"]=float(1-se.mean()/si.mean()) if si.mean()>0 else np.nan
                z0=np.mean([si[g==i].mean() for i in ids])
                row["skill_vs_intercept_region_equal"]=float(1-row["mse_region_equal"]/z0) if z0>0 else np.nan
        skills.append(row)

def synthetic():
    g=np.repeat(np.arange(9),5);rng=np.random.default_rng(5)
    x=rng.normal(size=(45,6));y=2+3*x[:,0]-4*x[:,5]
    np.testing.assert_allclose(fit(x,y),[2,3,0,0,0,0,-4],atol=1e-10)
    np.testing.assert_allclose(cv(x,y,g),y,atol=1e-10)
    assert fit(np.ones((45,1)),y) is None
    assert np.isnan(cv(x[:10],y[:10],g[:10])).all()

def main():
    synthetic()
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    wild=wild.dropna(subset=list(r.AXES)).copy();assert len(wild)==144178
    p=precip_archive()
    old=pd.read_csv("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
    profiles=[];pairs=[];gates=[];coefficients=[];skills=[]
    for sp,f in wild.groupby("taxon_name"):
        sn,si=[f[f.range_state==k] for k in r.RANGES]
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        native=make_joint_cells(sn);full=make_joint_cells(si);c=aligned_core(sn,si,env)
        ex=EXPECT[sp]
        assert (len(native),len(full))==ex[:2]
        assert int((c.novel==1).sum())==(30 if sp.endswith("arvense") else 190)
        matches=n.match_cells(c)
        l=np.concatenate([x for x,y in matches]);h=np.concatenate([y for x,y in matches])
        assert (len(l),len(matches))==ex[2:4]
        nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
        iv,ii,_=n.joint_records(n.eligible(si),c,n.COLS,False)
        cuts,lo,hi=n.native_cuts(nv,nw)
        nc,ok=n.rank_codes(nv,cuts,lo,hi);assert ok.all()
        support=np.bincount(nc,minlength=n.K)>0;assert support.sum()==125
        hist,total,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
        assert (kept[l].sum(),kept[h].sum())==ex[4:]
        j=n.NAMES.index("chroma")
        mask=((np.arange(n.K)//(5**(2-j)))%5)==0
        a=hist[l][:,mask].sum(1);b=hist[h][:,mask].sum(1)
        row=old[(old.species==sp)&(old.contrast=="novel_low_chroma")]
        assert len(row)==1
        np.testing.assert_allclose([a.mean(),b.mean(),(b-a).mean()],row[["reference","comparison","difference"]].iloc[0].to_numpy(float),rtol=1e-8,atol=1e-10)
        gates.append(dict(species=sp,pairs=len(l),regions=len(matches),analogous_records=int(kept[l].sum()),novel_records=int(kept[h].sum()),low_chroma_analogous=a.mean(),low_chroma_novel=b.mean(),low_chroma_difference=(b-a).mean()))
        for table in (native,c):
            for f,v in dry_metrics(table,p).items():table[f]=v
        for label,table in [("native_all",native),("introduced_analogous_all",c[c.novel==0]),("introduced_novel_all",c[c.novel==1]),("matched_analogous",c.iloc[l]),("matched_novel",c.iloc[h])]:
            profile(profiles,sp,label,table)
        paired(pairs,sp,c.iloc[l],c.iloc[h])
        bridge(coefficients,skills,sp,c.iloc[l],c.iloc[h],a,b)
    assert len(profiles)==50 and len(pairs)==10 and len(gates)==2
    pd.DataFrame(coefficients).to_csv(OUT/"dryseason_coefficients.csv",index=False)
    pd.DataFrame(skills).to_csv(OUT/"heldout_region_skill.csv",index=False)
    pd.DataFrame(profiles).to_csv(OUT/"climate_profiles.csv",index=False)
    pd.DataFrame(pairs).to_csv(OUT/"paired_precipitation.csv",index=False)
    pd.DataFrame(gates).to_csv(OUT/"original_tail_replay.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="ORIGINAL_PAIR_DRYSEASON_BRIDGE_COMPLETE",
        original_low_tail_replay=True,worldclim_precip_sha256=PREC_SHA,
        climate_reference="CHELSA BIO12/BIO15 original 1981–2010; WorldClim 2.1 1970–2000 dry-quarter precipitation sampled at representative coordinates of the original cells",
        inference="fixed exploratory OLS on low-tail percentage-point differences; 3999 regional bootstrap draws; Bonferroni-4 intervals for focal dry terms only; heldout region prediction; no new P values or rematching",
        scope="Same original Part II cohorts and R4 pairs; no selection or causal mediation inference."),indent=2)+"\n")
if __name__=="__main__":main()
