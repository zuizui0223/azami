"""Targeted, post-result community-context sensitivity of Part I-C.

Only aggregated native, observed-taxonomic co-occurrence proxies.
Focal taxon excluded from richness and community trait dispersion.
Do not interpret photographic record counts as true effort or co-occurrence
at 1/5 degrees as local interaction. No identifiers leave the runner.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from analysis.v4.s1_climate_trait_hypervolume import (
    PHENOTYPE, SOURCE_N, load_source, geo_aggregate, standardise_cells,
)
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector
from analysis.v5.part1_bidirectional_distance import (
    EXTRA, DRAWS, RAREFY, BOOT, SEED, great_circle, taxon_weights,
)
from analysis.v5.part1_climate_axes_context import NBOOT, SEED as AXIS_SEED

KEY=["accepted_key","_latcell","_loncell"]
GRID=KEY[1:]
MIN_GROUPS=20
MIN_DRAWS=12
MIN_DYADS=3
UV=np.triu_indices(RAREFY,1)
MODELS=("distance","axis")
COMM=("richness_mid","richness_gap","other_records_mid","other_records_gap",
      "focal_records_mid","focal_records_gap")
DISP=("dispersion_mid","dispersion_gap")
EXPECTED={1:(63,7117),5:(31,814)}
REPLAY={(1,"distance"):.077955,(5,"distance"):.079784,
        (1,"axis"):.032,(5,"axis"):.13591882}

def grid_keys(d,deg):
    a=d.copy()
    a["_latcell"]=np.floor((a.latitude+90)/deg).astype(int)
    a["_loncell"]=np.floor((a.longitude+180)/deg).astype(int)
    return a

def community(raw,eligible,cells,meta,deg):
    """All observed native taxa for counts; all eligible taxa for dispersion.
    Focal exclusion via subtraction of own count, sums, and squared norm.
    """
    raw=grid_keys(raw,deg)
    n=raw.groupby(KEY,sort=True).size().rename("focal_n").reset_index()
    agg=n.groupby(GRID).agg(total_n=("focal_n","sum"),total_rich=("accepted_key","size")).reset_index()
    q=cells.merge(n,on=KEY,how="left",validate="one_to_one").merge(agg,on=GRID,validate="many_to_one")
    assert len(q)==len(cells) and q.focal_n.notna().all()
    q["other_n"]=q.total_n-q.focal_n
    q["other_rich"]=q.total_rich-1
    assert (q.other_n>=q.other_rich).all() and (q.other_rich>=0).all()
    assert (q.focal_n>=q.n_photos).all()

    t=grid_keys(eligible,deg).groupby(KEY,sort=True)[list(PHENOTYPE)].median().reset_index()
    cols=["t0","t1","t2"]
    for k,p in enumerate(PHENOTYPE):
        t[cols[k]]=(t[p]-meta["global_mean"][p])/meta["global_sd"][p]
    t["sq"]=(t[cols]**2).sum(axis=1)
    totals=t.groupby(GRID)[cols+["sq"]].sum().add_prefix("sum_")
    totals["n_complete"]=t.groupby(GRID).size()
    q=q.merge(t[KEY+cols+["sq"]],on=KEY,validate="one_to_one")
    q=q.merge(totals.reset_index(),on=GRID,validate="many_to_one")
    assert len(q)==len(cells)
    np.testing.assert_allclose(q[cols].to_numpy(),q[["_z3","_z4","_z5"]].to_numpy(),atol=1e-10)
    nn=q.n_complete.to_numpy(float)-1
    sums=q[["sum_"+x for x in cols]].to_numpy()-q[cols].to_numpy()
    ss=q.sum_sq.to_numpy()-q.sq.to_numpy()
    v=np.full(len(q),np.nan)
    ok=nn>=2
    # Sum of unbiased variances over nonfocal taxon medians.
    # Equals half the average squared distance of distinct nonfocal taxa.
    v[ok]=(ss[ok]-(sums[ok]**2).sum(1)/nn[ok])/(nn[ok]-1)
    assert (v[ok]>=-1e-8).all()
    q["other_dispersion"]=np.sqrt(np.maximum(v,0))
    q["other_complete"]=nn.astype(int)
    return q.sort_values(KEY).reset_index(drop=True)

def midpoint_gap(c):
    u,v=UV
    return np.stack([(c[u]+c[v])/2,abs(c[u]-c[v])],axis=-1).reshape(len(u),-1)

def dyads(x,y,geo,c):
    u,v=UV
    a=abs(x[u]-x[v])
    g=np.log1p(great_circle(geo[u],geo[v])/100)
    f=np.linalg.norm(y[u]-y[v],axis=1)
    base={"distance":np.column_stack([np.linalg.norm(a,axis=1)/np.sqrt(5),g]),
          "axis":np.column_stack([a,g])}
    adj=midpoint_gap(c[:,:3])
    dp=midpoint_gap(c[:,3:4])
    return base,f,adj,dp

def moments(x,y):
    z=x-x.mean(0); t=y-y.mean()
    return z.T@z/len(z),z.T@t/len(z),float(t@t/len(t))

def blank(n,p):
    return [np.zeros((n,p,p)),np.zeros((n,p)),np.zeros(n)]

def accumulate(taxa):
    n=len(taxa)
    configs={}
    for m,p in [("distance",2),("axis",6)]:
        for s,extra in [("full_base",0),("full_adjusted",6),
                        ("supported_base",0),("supported_richness",6),
                        ("supported_dispersion",8)]:
            configs[m,s]=blank(n,p+extra)
    valid=np.zeros(n,int); pairs=np.zeros(n,int)
    rng=np.random.default_rng(20261109)
    for _ in range(DRAWS):
        picks=[rng.choice(len(t["x"]),RAREFY,replace=False) for t in taxa]
        for i,(t,ix) in enumerate(zip(taxa,picks)):
            base,f,adj,dp=dyads(t["x"][ix],t["y"][ix],t["geo"][ix],t["c"][ix])
            ok=np.isfinite(dp).all(1)
            use=ok.sum()>=MIN_DYADS
            if use:
                valid[i]+=1; pairs[i]+=ok.sum()
            for m in MODELS:
                z=base[m]
                options=[("full_base",z,f),
                         ("full_adjusted",np.column_stack([z,adj]),f)]
                if use:
                    options.extend([("supported_base",z[ok],f[ok]),
                        ("supported_richness",np.column_stack([z[ok],adj[ok]]),f[ok]),
                        ("supported_dispersion",np.column_stack([z[ok],adj[ok],dp[ok]]),f[ok])])
                for name,a,b in options:
                    for target,value in zip(configs[m,name],moments(a,b)):
                        target[i]+=value
    for (m,s),mat in configs.items():
        count=valid if s.startswith("supported") else np.full(n,DRAWS)
        for j,a in enumerate(mat):
            shape=(n,)+(1,)*(a.ndim-1)
            den=count.reshape(shape)
            mat[j]=np.divide(a,den,out=np.zeros_like(a),where=den>0)
    return configs,valid,pairs

def fits(mats,weights):
    a,b,v=mats
    n,p=b.shape
    w=weights.astype(float)
    w=np.divide(w,w.sum(1,keepdims=True),out=np.zeros_like(w),where=w.sum(1,keepdims=True)>0)
    aa=(w@a.reshape(n,-1)).reshape(-1,p,p)
    bb=w@b
    yy=w@v
    sd=np.sqrt(np.maximum(np.diagonal(aa,axis1=1,axis2=2),0))
    out=np.full((len(w),p),np.nan)
    ok=(sd>1e-10).all(1)&(yy>1e-12)
    ii=np.flatnonzero(ok)
    cond=np.nan;vif=np.nan
    if len(ii):
        corr=aa[ii]/sd[ii,:,None]/sd[ii,None,:]
        eig=np.linalg.eigvalsh(corr)
        good=(eig[:,0]>1e-7)&(eig[:,-1]/np.maximum(eig[:,0],1e-20)<1e6)
        jj=ii[good]
        if len(jj):
            out[jj]=np.linalg.solve(aa[jj],bb[jj,:,None])[:,:,0]*sd[jj]/np.sqrt(yy[jj,None])
        if 0 in ii:
            k=np.flatnonzero(ii==0)[0]
            cond=float(np.linalg.cond(corr[k]))
            if good[k]:vif=float(np.diag(np.linalg.inv(corr[k])).max())
    return out,cond,vif

def interval(v,b):
    point=float(v[0]); samples=v[1:b+1];samples=samples[np.isfinite(samples)]
    n=len(samples)
    if not np.isfinite(point) or n<.9*b:
        return dict(estimate=point,lo=np.nan,hi=np.nan,p=np.nan,bootstrap_valid=n)
    lo,hi=np.quantile(samples,[.025,.975])
    p=(1+np.count_nonzero(abs(samples-point)>=abs(point)))/(n+1)
    return dict(estimate=point,lo=float(lo),hi=float(hi),p=float(p),bootstrap_valid=n)

def summarize(configs,valid,pairs,sector,deg):
    rows=[];diagnostics=[];changes=[]
    n=len(sector); eligible=valid>=MIN_DRAWS
    for model in MODELS:
        b,seed=(BOOT,SEED) if model=="distance" else (NBOOT,AXIS_SEED)
        node=taxon_weights(sector,b,np.random.default_rng(seed))
        omit=np.repeat(node[:1],len(np.unique(sector)),axis=0)
        for row,s in zip(omit,np.unique(sector)):row[sector==s]=0
        all_w=np.vstack([node,omit])
        focal=1 if model=="distance" else 4
        focal_name="geographic_distance" if model=="distance" else "precipitation_seasonality"
        orig_names=("climate_distance","geographic_distance") if model=="distance" else (
            "annual_rain","mean_temperature","radiation","temperature_seasonality",
            "precipitation_seasonality","geographic_distance")
        fitted={}
        for scope in ("full_base","full_adjusted","supported_base","supported_richness","supported_dispersion"):
            mask=eligible if scope.startswith("supported") else np.ones(n,bool)
            w=all_w*mask[None,:]
            samples,cond,vif=fits(configs[model,scope],w)
            if mask.sum()<MIN_GROUPS:samples[:]=np.nan
            # Omitted-sector estimates use the same minimum taxon gate.
            loo_ok=(w[b+1:]>0).sum(1)>=MIN_GROUPS
            samples[b+1:][~loo_ok]=np.nan
            fitted[scope]=samples
            diagnostics.append(dict(degrees=deg,model=model,scope=scope,taxa=int(mask.sum()),
                mean_supported_draws=float(valid[mask].mean()) if scope.startswith("supported") and mask.any() else DRAWS,
                mean_supported_dyads=float((pairs[mask]/valid[mask]).mean()) if scope.startswith("supported") and mask.any() else 28.,
                max_vif=vif,condition=cond))
            names=orig_names+(COMM if scope in ("full_adjusted","supported_richness","supported_dispersion") else ())
            if scope=="supported_dispersion":names+=DISP
            for k,name in enumerate(names):
                # All original, richness, effort and dispersion coefficients retained.
                z=samples[:,k];leave=z[b+1:];leave=leave[np.isfinite(leave)]
                rows.append(dict(degrees=deg,model=model,scope=scope,term=name,
                    focal=name==focal_name,taxa=int(mask.sum()),**interval(z,b),
                    leave_valid=len(leave),leave_min=float(leave.min()) if len(leave) else np.nan,
                    leave_max=float(leave.max()) if len(leave) else np.nan))
        actual=fitted["full_base"][0,focal]
        tol=.001 if (deg,model)==(1,"axis") else 2e-6
        np.testing.assert_allclose(actual,REPLAY[deg,model],atol=tol,rtol=0)
        for a,c in [("full_base","full_adjusted"),("supported_base","supported_richness"),
                    ("supported_base","supported_dispersion"),("supported_richness","supported_dispersion")]:
            u=fitted[a][:,focal];v=fitted[c][:,focal]
            delta=interval(v-u,b)
            changes.append(dict(degrees=deg,model=model,from_scope=a,to_scope=c,
                base=float(u[0]),adjusted=float(v[0]),change=delta["estimate"],
                change_lo=delta["lo"],change_hi=delta["hi"],valid=delta["bootstrap_valid"]))
    return rows,diagnostics,changes

def main():
    p=argparse.ArgumentParser()
    for key in ("source","receipt","out"):p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    raw=pd.read_csv(a.source,usecols=["obs_id","accepted_key","latitude","longitude"],
                    dtype={"obs_id":str},low_memory=False)
    assert len(raw)==SOURCE_N and raw.obs_id.is_unique and raw.obs_id.notna().all()
    raw=raw.loc[raw.accepted_key.notna()&raw.latitude.between(-90,90)&raw.longitude.between(-180,180)].copy()
    coverage=[];rows=[];diag=[];changes=[]
    for deg in (1,5):
        cells,_=geo_aggregate(d,deg,EXTRA)
        z,meta=standardise_cells(cells,EXTRA)
        q=community(raw,d,z,meta,deg)
        assert (q.accepted_key.nunique(),len(q))==EXPECTED[deg]
        taxa=[]
        for _,t in q.groupby("accepted_key",sort=True):
            sector=geographic_sector(t.longitude.to_numpy(float))
            c=np.column_stack([np.log1p(t.other_rich),np.log1p(t.other_n),
                              np.log1p(t.focal_n),t.other_dispersion])
            taxa.append(dict(sector=np.bincount(sector,minlength=3).argmax(),
                x=t[["_z0","_z1","_z2","_z6","_z7"]].to_numpy(float),
                y=t[["_z3","_z4","_z5"]].to_numpy(float),
                geo=t[["latitude","longitude"]].to_numpy(float),c=c))
        cfg,valid,pairs=accumulate(taxa)
        coverage.append(dict(degrees=deg,source_native_records=len(raw),
            source_native_taxa=raw.accepted_key.nunique(),trait_eligible_records=len(d),
            taxa=len(taxa),taxon_cells=len(q),unique_geographic_cells=q[GRID].drop_duplicates().shape[0],
            other_taxon_present=int((q.other_rich>0).sum()),
            other_two_trait_taxa=int((q.other_complete>=2).sum()),
            dispersion_supported_taxa=int((valid>=MIN_DRAWS).sum()),
            other_rich_median=float(q.other_rich.median()),
            other_rich_q90=float(q.other_rich.quantile(.9)),
            other_records_median=float(q.other_n.median()),
            focal_records_median=float(q.focal_n.median())))
        r,g,c=summarize(cfg,valid,pairs,np.array([t["sector"] for t in taxa]),deg)
        rows+=r;diag+=g;changes+=c
    t=pd.DataFrame(rows);t["holm"]=np.nan;t["family"]=""
    # Eight focal adjusted coefficients, four model/grain combinations on each
    # of full and dispersion-supported populations. Baselines are replay only.
    families={
        "focal_adjusted_8":t.focal&t.scope.isin(["full_adjusted","supported_dispersion"]),
        "richness_4":t.model.eq("axis")&t.scope.eq("full_adjusted")&t.term.isin(COMM[:2]),
        "dispersion_4":t.model.eq("axis")&t.scope.eq("supported_dispersion")&t.term.isin(DISP)}
    for name,mask in families.items():
        assert mask.sum()==int(name.rsplit("_",1)[-1])
        p=t.loc[mask,"p"]
        t.loc[mask,"holm"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
        t.loc[mask,"family"]=name
    a.out.mkdir(parents=True,exist_ok=True)
    tables={"coverage":pd.DataFrame(coverage),"coefficients":t,"diagnostics":pd.DataFrame(diag),
            "changes":pd.DataFrame(changes)}
    for name,v in tables.items():
        v.to_csv(a.out/(name+".csv"),index=False)
        # Complete aggregates in workflow log for auditable archival.
        print(name.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="exploratory_post_result_sensitivity",
        source=prov,draws=DRAWS,rarefy=RAREFY,bootstrap=[BOOT,NBOOT],
        observed_richness="native source accepted taxon keys other than focal; not true richness",
        effort="log1p focal and nonfocal native records; effort proxy only",
        dispersion="RMS unbiased within-cell variance trace of nonfocal complete-trait taxon medians on original scale",
        dyads="midpoint and absolute difference of each covariate; exact original unordered dyads",
        subset="both cells >=2 other complete taxa; >=3 dyads per draw, >=12 draws and >=20 taxa",
        families={k:int(v.sum()) for k,v in families.items()},no_raw_exports=True,
        no_causal_or_genetic_inference=True),indent=2)+"\n")
    print("PASS original Part I-C cohort and four original coefficient gates",flush=True)

if __name__=="__main__":
    main()
