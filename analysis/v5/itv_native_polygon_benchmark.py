"""Fixed local-ITV prediction of separately sourced native polygon niche breadth.
No occurrence-independence, adaptive-capacity or causal inference.
"""
import argparse, json, math
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from analysis.v5 import itv_austraits_support as A
from analysis.v5 import itv_austraits_population_support as P
from analysis.v5 import itv_independent_niche_target_audit as N

TRAITS=("leaf_mass_per_area","leaf_area")
GROUP=P.P+P.COORD
IND=GROUP+["individual_id"]
TARGETS=("env_area95","bio1_width","bio12_width")
BASE=["range_area","abs_lat","pop_n","site_n","dataset_n","indiv_n","spread"]
MEANS=["mean_lma","mean_area"]
VARS=["itv_lma","itv_area"]
MODELS={"M0":BASE,"M1":BASE+MEANS,"M2":BASE+MEANS+VARS,
        "M2_LMA":BASE+MEANS+VARS[:1],"M2_LA":BASE+MEANS+VARS[1:]}
CONTRASTS=(("M0","M1"),("M1","M2"),("M1","M2_LMA"),("M1","M2_LA"),
           ("M2_LMA","M2"),("M2_LA","M2"),("M0","M2"))
LAMBDA=.1
BOOT=3999
MIN_TAXA=25
MIN_FAMILIES=5
MIN_TRAIN=15
MIN_TRAIN_GROUPS=3

def clean(x):
    return N.norm(x).str.casefold()

def collapse_individuals(g):
    x=g[IND+["value_type","number"]].copy()
    x["raw"]=x.value_type.eq("raw")
    x=x.loc[x.raw.eq(x.groupby(IND,sort=False).raw.transform("max"))]
    # Identical measurement rows do not receive extra weight.
    x=x.drop_duplicates(IND+["number"])
    z=x.groupby(IND,sort=True).number.mean().rename("value").reset_index()
    assert np.isfinite(z.value).all() and (z.value>0).all()
    z["log_value"]=np.log(z.value)
    return z

def population_stats(g):
    x=collapse_individuals(g)
    y=x.groupby(GROUP,sort=True).log_value.agg(n="size",mu="mean",v="var")
    y=y.loc[y.n>=4].copy()
    assert np.isfinite(y[["mu","v"]]).all().all() and (y.v>=0).all()
    return y

def taxon_moments(b,names):
    s=[]
    for tr in TRAITS:
        x=b.loc[b.trait_name.eq(tr)]
        assert len(x.unit.dropna().astype(str).unique())==1 and x.unit.notna().all()
        s.append(population_stats(x))
    j=s[0].join(s[1],how="inner",lsuffix="_lma",rsuffix="_area").reset_index()
    j["name"]=N.norm(j.taxon_name)
    j=j.loc[j.name.isin(names)]
    rows=[]
    for name,g in j.groupby("name",sort=True):
        # First average population estimates at the same rounded coordinate.
        assert g.taxon_name.nunique()==1,"AMBIGUOUS_SOURCE_NAME"
        sites=g.groupby(P.COORD,sort=True)[["mu_lma","mu_area","v_lma","v_area"]].mean()
        loc=g[["dataset_id","location_id"]].drop_duplicates()
        assert len(sites)>=2 and len(loc)>=2 and len(g)>=2
        xy=np.deg2rad(sites.reset_index()[P.COORD].to_numpy(float))
        lat,lon=xy.T
        xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
        spread=6371*np.sqrt(np.mean(np.sum((xyz-xyz.mean(0))**2,axis=1)))
        rows.append(dict(name=name,pop_n=np.log1p(len(g)),site_n=np.log1p(len(sites)),
             dataset_n=np.log1p(g.dataset_id.nunique()),
             indiv_n=np.log1p(g[["n_lma","n_area"]].min(axis=1).mean()),
             spread=np.log1p(spread),mean_lma=sites.mu_lma.mean(),mean_area=sites.mu_area.mean(),
             itv_lma=sites.v_lma.mean(),itv_area=sites.v_area.mean(),
             populations=len(g),sites=len(sites),datasets=g.dataset_id.nunique()))
    return pd.DataFrame(rows)

def prepare(q,target):
    rosters,_=N.trait_rosters(q)
    p=[r for r in rosters if (r["mode"],r["trait_a"],r["trait_b"])==("raw_or_mean",*TRAITS)]
    r=[r for r in rosters if (r["mode"],r["trait_a"],r["trait_b"])==("raw_only",*TRAITS)]
    assert len(p)==len(r)==1 and p[0]["original_names"]==173 and r[0]["original_names"]==65
    t=target.loc[target.group.eq("plants")&target.tier.isin(["A","B"])].copy()
    t["name"]=N.norm(t.scientific_name)
    assert not t.name.duplicated().any()
    names=p[0]["strict"]&set(t.name)
    assert len(names)==59 and len(r[0]["strict"]&set(t.name))==23
    b,amb,ambi=P.frame(q)
    assert len(b)==75746 and amb==ambi==0
    b["name"]=N.norm(b.taxon_name)
    tax=b.loc[b.name.isin(names),["name","family","establishment_means"]].drop_duplicates()
    tax["family_norm"]=clean(tax.family)
    tax["status_norm"]=clean(tax.establishment_means)
    t["family_norm"]=clean(t.family)
    t=t.set_index("name",drop=False)
    native=set();family_ok=set()
    for name,g in tax.groupby("name",sort=True):
        if g.status_norm.notna().all() and g.status_norm.isin(["native","native and naturalised"]).all():
            native.add(name)
        f=t.at[name,"family_norm"]
        if pd.notna(f) and str(f)!="" and g.family_norm.notna().all() and set(g.family_norm)=={f}:
            family_ok.add(name)
    valid=names&native&family_ok
    # Use full matched population support of the original accepted-name cohort.
    z=taxon_moments(b,valid) if valid else pd.DataFrame(columns=["name"])
    assert set(z.name)==valid
    z=z.merge(t.reset_index(drop=True),on="name",how="left",validate="one_to_one")
    z["range_area"]=np.log1p(pd.to_numeric(z.land_km2,errors="coerce").where(pd.to_numeric(z.land_km2,errors="coerce")>0))
    z["abs_lat"]=pd.to_numeric(z.lat_mean,errors="coerce").abs()
    z["env_area95"]=pd.to_numeric(z.env_area95,errors="coerce")
    for k in ("bio1","bio12"):
        z[k+"_width"]=pd.to_numeric(z[k+"_p95"],errors="coerce")-pd.to_numeric(z[k+"_p05"],errors="coerce")
    z["bio12_ceiling_share"]=pd.to_numeric(z.bio12_ceiling_share,errors="coerce")
    support=dict(initial_matches=59,raw_only_matches=23,native_gate=len(native),
                 family_gate=len(family_ok),joint_gate=len(valid),
                 retained_populations=int(z.populations.sum()) if len(z) else 0,
                 retained_distinct_taxon_sites=int(z.sites.sum()) if len(z) else 0,
                 families=int(z.family_norm.nunique()),
                 tier_counts={str(k):int(v) for k,v in z.tier.value_counts().items()},
                 range_status_counts={str(k):int(v) for k,v in z.range_status.fillna("[missing]").value_counts().items()})
    return z,support

def standard_train(x,test):
    mu=x.mean(0);sd=x.std(0);good=sd>1e-12
    z=np.zeros_like(x,dtype=float);t=np.zeros_like(test,dtype=float)
    z[:,good]=(x[:,good]-mu[good])/sd[good]
    t[:,good]=(test[:,good]-mu[good])/sd[good]
    return z,t

def predict(x,y,g):
    n=len(y);groups=np.unique(g)
    preds=np.full((n,len(MODELS)),np.nan);truth=np.full(n,np.nan)
    sizes=[]
    for group in groups:
        a=g!=group;b=~a
        sizes.append((int(a.sum()),len(np.unique(g[a]))))
        if a.sum()<MIN_TRAIN or len(np.unique(g[a]))<MIN_TRAIN_GROUPS:
            return None,None,sizes,"INSUFFICIENT_TRAIN_FOLD"
        mu=y[a].mean();sd=y[a].std()
        if not np.isfinite(sd) or sd<=1e-12:return None,None,sizes,"ZERO_TARGET_TRAIN_SCALE"
        ya=(y[a]-mu)/sd
        truth[b]=(y[b]-mu)/sd
        for j,cols in enumerate(MODELS.values()):
            ix=[x.columns.get_loc(c) for c in cols]
            xx=x.to_numpy(float)[:,ix]
            train,test=standard_train(xx[a],xx[b])
            beta=np.linalg.solve(train.T@train/len(train)+LAMBDA*np.eye(train.shape[1]),train.T@ya/len(train))
            preds[b,j]=test@beta
    assert np.isfinite(preds).all() and np.isfinite(truth).all()
    return preds,truth,sizes,"COMPLETE"

def scores(pred,truth,g,target):
    groups,gi=np.unique(g,return_inverse=True)
    n=len(g);ng=len(groups);c=np.bincount(gi)
    rng=np.random.default_rng(2026121017)
    draws=rng.multinomial(ng,np.full(ng,1/ng),size=BOOT)
    bw=draws[:,gi].astype(float)
    ix={name:i for i,name in enumerate(MODELS)}
    out=[]
    for metric,e in (("mse",(pred-truth[:,None])**2),("mae",abs(pred-truth[:,None]))):
        for weighting,w in (("species_equal",np.ones(n)),("family_equal",1/c[gi])):
            w=w/w.sum()
            for simpler,complex_ in CONTRASTS:
                u,v=ix[simpler],ix[complex_]
                gain=e[:,u]-e[:,v]
                base=float(w@e[:,u]);change=float(w@gain)
                ww=bw*w[None,:];boot=(ww@gain)/ww.sum(1)
                lo,hi=np.quantile(boot,[.025,.975])
                out.append(dict(target=target,metric=metric,weight=weighting,simpler=simpler,
                    complex=complex_,taxa=n,families=ng,simpler_loss=base,
                    complex_loss=float(w@e[:,v]),gain=change,relative_gain=change/base if base>0 else None,
                    conditional_lo=float(lo),conditional_hi=float(hi)))
    return out

def endpoint(z,k):
    y=z[k].to_numpy(float)
    ok=np.isfinite(z[BASE+MEANS+VARS].to_numpy(float)).all(1)&np.isfinite(y)&(y>=0)
    if k=="env_area95":ok&=y>0
    if k=="bio12_width":ok&=z.bio12_ceiling_share.eq(0).to_numpy()
    d=z.loc[ok].copy()
    rec=dict(target=k,taxa=len(d),families=d.family_norm.nunique(),excluded=len(z)-len(d),status="INSUFFICIENT_SUPPORT")
    if len(d)<MIN_TAXA or rec["families"]<MIN_FAMILIES:return rec,[]
    pred,truth,sizes,status=predict(d[BASE+MEANS+VARS],np.log1p(d[k].to_numpy(float)),d.family_norm.to_numpy())
    rec.update(status=status,min_training_taxa=min(a for a,b in sizes),min_training_families=min(b for a,b in sizes))
    if status!="COMPLETE":return rec,[]
    return rec,scores(pred,truth,d.family_norm.to_numpy(),k)

def selftest():
    # Exact expected four-individual unbiased variance, and repeated-record refusal.
    v=np.array([0.,1.,2.,3.,5.,8.])
    assert np.isclose(np.mean([np.var(v[list(i)],ddof=1) for i in combinations(range(len(v)),4)]),np.var(v,ddof=1))
    rows=[]
    for i in range(4):
        rows.append(dict(dataset_id="d",taxon_name="s",population_id="p",location_id="l",lat_cell=1.,lon_cell=1.,
                         individual_id=str(i),value_type="raw",number=float(i+1)))
    f=pd.DataFrame(rows);dup=pd.concat([f,f.iloc[:1]],ignore_index=True)
    pd.testing.assert_frame_equal(population_stats(f),population_stats(dup))
    rng=np.random.default_rng(7)
    n=30;g=np.repeat(np.arange(6),5)
    x=pd.DataFrame(rng.normal(size=(n,len(BASE+MEANS+VARS))),columns=BASE+MEANS+VARS)
    y=2*x.itv_lma.to_numpy()+rng.normal(0,.01,n)
    a,t,_,status=predict(x,y,g);assert status=="COMPLETE"
    yy=y.copy();yy[g==0]+=100
    aa,_,_,_=predict(x,yy,g)
    np.testing.assert_allclose(a[g==0],aa[g==0],atol=0,rtol=0)
    assert np.mean((a[:,2]-t)**2)<np.mean((a[:,1]-t)**2)
    rr=scores(a,t,g,"synthetic")
    assert len(rr)==28 and all(np.isclose(r["gain"],r["simpler_loss"]-r["complex_loss"]) for r in rr)
    print("PASS exact rarefaction, repeated-row noninflation, family holdout and paired score identity",flush=True)

def execute(out):
    out.mkdir(parents=True,exist_ok=False)
    t,meta=N.load_target("native",out)
    assert meta["file_checksum"]=="md5:03be69c3abb36616594f26ceec6956a7" and meta["extracted_sha256"]=="67611339b1e5b8d5457f851efc54e12494af540509de121282b07a279545eac1"
    assert len(t)==46304
    path=out.parent/"austraits_native_benchmark_source.parquet"
    A.download(path)
    assert pq.ParquetFile(path).metadata.num_rows==2450777
    q=pq.read_table(path,columns=A.C+N.TRAIT_EXTRA,filters=[("trait_name","in",list(A.TRAITS))]).to_pandas()
    assert len(q)==602398
    z,coverage=prepare(q,t)
    recs=[];rows=[]
    for k in TARGETS:
        r,s=endpoint(z,k);recs.append(r);rows.extend(s)
    r=dict(status="COMPLETE_BENCHMARK" if any(x["status"]=="COMPLETE" for x in recs) else "SUPPORT_FAILURE",
           target_source_sha256=meta["extracted_sha256"],trait_source_md5=A.MD5,aggregate_only=True,
           **coverage,endpoints=recs,score_rows=len(rows),bootstrap=BOOT,penalty=LAMBDA,
           raw_only_status="INSUFFICIENT_MATCHED_TAXA",interval_type="conditional_family_resampling_no_refit",
           occurrence_only=False,availability_corrected=False)
    if rows:pd.DataFrame(rows).to_csv(out/"scores.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(r,indent=2)+"\n")
    print("ITV_NATIVE_BENCHMARK_RECEIPT",json.dumps(r),flush=True)
    for s in rows:
        if s["metric"]=="mse" and s["weight"]=="species_equal":
            print("ITV_NATIVE_BENCHMARK_SCORE",json.dumps(s),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:selftest()
    else:execute(a.out)
