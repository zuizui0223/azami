"""Original Result 4 geographic pairs: descriptive precipitation profiles only.
No rematching, new trait regressions or significance searches. WorldClim
dry-quarter climatology at the same cells' representative coordinates; no
historical weather inference. Aggregate-only export.
"""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import requests,rasterio
from analysis.v5 import part2_matched_continuous as r,phenotype_continuous_enrichment as n
from analysis.v5.v143_core95_boundary_profile import aligned_core,make_joint_cells
from analysis.v5.v143_supervisor_monthly_rain import PREC_SHA

OUT=r.ROOT/"supervisor_climate_profile"
FIELDS=("chelsa_bio12","chelsa_bio15","wc_dryquarter")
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

def dryquarter(c,p):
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
    return ans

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

def main():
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
    profiles=[];pairs=[];gates=[]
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
        for table in (native,c):table["wc_dryquarter"]=dryquarter(table,p)
        for label,table in [("native_all",native),("introduced_analogous_all",c[c.novel==0]),("introduced_novel_all",c[c.novel==1]),("matched_analogous",c.iloc[l]),("matched_novel",c.iloc[h])]:
            profile(profiles,sp,label,table)
        paired(pairs,sp,c.iloc[l],c.iloc[h])
    assert len(profiles)==30 and len(pairs)==6 and len(gates)==2
    pd.DataFrame(profiles).to_csv(OUT/"climate_profiles.csv",index=False)
    pd.DataFrame(pairs).to_csv(OUT/"paired_precipitation.csv",index=False)
    pd.DataFrame(gates).to_csv(OUT/"original_tail_replay.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="ORIGINAL_PAIR_CLIMATE_PROFILE_COMPLETE",
        original_low_tail_replay=True,worldclim_precip_sha256=PREC_SHA,
        climate_reference="CHELSA BIO12/BIO15 original 1981–2010; WorldClim 2.1 1970–2000 dry-quarter precipitation sampled at representative coordinates of the original cells",
        inference="descriptive climate summaries, conditional block bootstrap intervals; no new P values, no traits or groups changed",
        scope="Same original Part II cohorts and R4 pairs; no selection or causal mediation inference."),indent=2)+"\n")
if __name__=="__main__":main()
