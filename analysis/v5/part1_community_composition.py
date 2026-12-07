"""Fixed nonfocal assemblage turnover sensitivity, Part I-C."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5.part1_community_context import (
    KEY, GRID, MIN_GROUPS, MIN_DRAWS, MIN_DYADS, UV, MODELS, COMM,
    EXPECTED, DRAWS, RAREFY, BOOT, SEED, NBOOT, AXIS_SEED, SOURCE_N,
    EXTRA, load_source, geo_aggregate, standardise_cells, geographic_sector,
    grid_keys, community, dyads, blank, moments, fits, interval, taxon_weights,
)
COMP=("turnover_simpson","nestedness_sorensen")
SCOPES=("full_base","full_adjusted","supported_base","supported_richness","supported_composition")
REF=Path("analysis/v5/results/part1_community_context/coefficients_log_precision.csv")

def composition(a,b):
    if not a or not b:return np.full(3,np.nan)
    shared=len(a&b)
    l,r=len(a)-shared,len(b)-shared
    total=(l+r)/(2*shared+l+r)
    turn=min(l,r)/(shared+min(l,r))
    nest=total-turn
    assert -1e-12<=nest<=1+1e-12
    return np.array([turn,max(0.,nest),total])

def communities(raw,q,deg):
    sets=grid_keys(raw,deg).groupby(GRID,sort=True).accepted_key.agg(frozenset).to_dict()
    ans=[]
    for taxon,lat,lon in q[KEY].itertuples(index=False,name=None):
        a=sets[(lat,lon)]
        assert taxon in a
        ans.append(a-{taxon})
    np.testing.assert_array_equal([len(a) for a in ans],q.other_rich)
    return ans

def accumulate(taxa):
    n=len(taxa)
    cfg={(m,s):blank(n,p+e) for m,p in (("distance",2),("axis",6))
         for s,e in zip(SCOPES,(0,6,0,6,8))}
    valid=np.zeros(n,int);pairs=np.zeros(n,int);possible=np.zeros(n,int)
    comp_sum=np.zeros((n,3))
    rng=np.random.default_rng(20261109)
    u,v=UV
    for _ in range(DRAWS):
        picks=[rng.choice(len(t["x"]),RAREFY,replace=False) for t in taxa]
        for i,(t,ix) in enumerate(zip(taxa,picks)):
            base,f,adj,_=dyads(t["x"][ix],t["y"][ix],t["geo"][ix],t["c"][ix])
            z=[t["sets"][j] for j in ix]
            comp=np.stack([composition(z[a],z[b]) for a,b in zip(u,v)])
            ok=np.isfinite(comp).all(1)
            possible[i]+=ok.sum()
            use=ok.sum()>=MIN_DYADS
            if use:
                valid[i]+=1;pairs[i]+=ok.sum();comp_sum[i]+=comp[ok].mean(0)
            for m in MODELS:
                z=base[m]
                options=[("full_base",z,f),("full_adjusted",np.column_stack([z,adj]),f)]
                if use:
                    options.extend([("supported_base",z[ok],f[ok]),
                      ("supported_richness",np.column_stack([z[ok],adj[ok]]),f[ok]),
                      ("supported_composition",np.column_stack([z[ok],adj[ok],comp[ok,:2]]),f[ok])])
                for scope,x,y in options:
                    for target,value in zip(cfg[m,scope],moments(x,y)):target[i]+=value
    for (m,scope),mat in cfg.items():
        nvalid=valid if scope.startswith("supported") else np.full(n,DRAWS)
        for j,a in enumerate(mat):
            den=nvalid.reshape((n,)+(1,)*(a.ndim-1))
            mat[j]=np.divide(a,den,out=np.zeros_like(a),where=den>0)
    return cfg,valid,pairs,possible,comp_sum

def summarize(cfg,valid,pairs,sector,deg,ref):
    rows=[];diagnostics=[];changes=[]
    n=len(sector);eligible=valid>=MIN_DRAWS
    for m in MODELS:
        b,seed=(BOOT,SEED) if m=="distance" else (NBOOT,AXIS_SEED)
        node=taxon_weights(sector,b,np.random.default_rng(seed))
        omit=np.repeat(node[:1],len(np.unique(sector)),axis=0)
        for row,s in zip(omit,np.unique(sector)):row[sector==s]=0
        all_w=np.vstack([node,omit])
        focal=1 if m=="distance" else 4
        orig=("climate_distance","geographic_distance") if m=="distance" else (
          "annual_rain","mean_temperature","radiation","temperature_seasonality",
          "precipitation_seasonality","geographic_distance")
        saved={}
        for scope in SCOPES:
            mask=eligible if scope.startswith("supported") else np.ones(n,bool)
            w=all_w*mask[None,:]
            samples,cond,vif=fits(cfg[m,scope],w)
            if mask.sum()<MIN_GROUPS:samples[:]=np.nan
            samples[b+1:][(w[b+1:]>0).sum(1)<MIN_GROUPS]=np.nan
            saved[scope]=samples
            diagnostics.append(dict(degrees=deg,model=m,scope=scope,taxa=int(mask.sum()),
              mean_supported_draws=float(valid[mask].mean()) if scope.startswith("supported") and mask.any() else DRAWS,
              mean_supported_dyads=float((pairs[mask]/valid[mask]).mean()) if scope.startswith("supported") and mask.any() else 28.,
              max_vif=vif,condition=cond))
            names=orig+(COMM if scope in ("full_adjusted","supported_richness","supported_composition") else ())
            if scope=="supported_composition":names+=COMP
            for k,name in enumerate(names):
                v=samples[:,k];leave=v[b+1:];leave=leave[np.isfinite(leave)]
                rows.append(dict(degrees=deg,model=m,scope=scope,term=name,focal=k==focal,
                  taxa=int(mask.sum()),**interval(v,b),leave_valid=len(leave),
                  leave_min=float(leave.min()) if len(leave) else np.nan,
                  leave_max=float(leave.max()) if len(leave) else np.nan))
            if scope in ("full_base","full_adjusted"):
                r=ref[(ref.degrees==deg)&(ref.model==m)&(ref.scope==scope)].set_index("term")
                assert set(r.index)==set(names)
                np.testing.assert_allclose(samples[0],r.loc[list(names),"estimate"],atol=2e-8,rtol=0)
        for a,c in (("full_base","full_adjusted"),("supported_base","supported_richness"),
                    ("supported_richness","supported_composition"),("supported_base","supported_composition")):
            for k in ([focal,len(orig)+1] if a=="supported_richness" and c=="supported_composition" else [focal]):
                u=saved[a][:,k];v=saved[c][:,k];d=interval(v-u,b)
                changes.append(dict(degrees=deg,model=m,term=orig[focal] if k==focal else "richness_gap",
                  from_scope=a,to_scope=c,base=float(u[0]),adjusted=float(v[0]),
                  change=d["estimate"],change_lo=d["lo"],change_hi=d["hi"],valid=d["bootstrap_valid"]))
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
    assert len(raw)==313350 and raw.accepted_key.nunique()==306
    ref=pd.read_csv(REF)
    rows=[];diag=[];changes=[];coverage=[]
    for deg in (1,5):
        cells,_=geo_aggregate(d,deg,EXTRA)
        z,meta=standardise_cells(cells,EXTRA)
        q=community(raw,d,z,meta,deg)
        q["community_set"]=communities(raw,q,deg)
        assert (q.accepted_key.nunique(),len(q))==EXPECTED[deg]
        taxa=[]
        for _,t in q.groupby("accepted_key",sort=True):
            sector=geographic_sector(t.longitude.to_numpy(float))
            c=np.column_stack([np.log1p(t.other_rich),np.log1p(t.other_n),
              np.log1p(t.focal_n),t.other_dispersion])
            taxa.append(dict(sector=np.bincount(sector,minlength=3).argmax(),
              x=t[["_z0","_z1","_z2","_z6","_z7"]].to_numpy(float),
              y=t[["_z3","_z4","_z5"]].to_numpy(float),
              geo=t[["latitude","longitude"]].to_numpy(float),c=c,sets=t.community_set.tolist()))
        cfg,valid,pairs,possible,cs=accumulate(taxa)
        ok=valid>=MIN_DRAWS
        avg=(cs[ok]/valid[ok,None]).mean(0) if ok.any() else np.full(3,np.nan)
        np.testing.assert_allclose(avg[0]+avg[1],avg[2],atol=1e-12)
        coverage.append(dict(degrees=deg,source_records=len(raw),source_taxa=raw.accepted_key.nunique(),
          taxa=len(taxa),taxon_cells=len(q),unique_geographic_cells=q[GRID].drop_duplicates().shape[0],
          nonempty_nonfocal_cells=int((q.other_rich>0).sum()),supported_taxa=int(ok.sum()),
          total_draw_dyads=len(taxa)*DRAWS*len(UV[0]),
          nonempty_draw_dyads=int(possible.sum()),retained_draw_dyads=int(pairs[ok].sum()),
          mean_turnover=avg[0],mean_nestedness=avg[1],mean_sorensen=avg[2]))
        r,g,c=summarize(cfg,valid,pairs,np.array([t["sector"] for t in taxa]),deg,ref)
        rows+=r;diag+=g;changes+=c
    t=pd.DataFrame(rows);t["family"]="";t["holm"]=np.nan
    fam={"focal_4":t.focal&t.scope.eq("supported_composition"),
      "composition_and_richness_6":t.model.eq("axis")&t.scope.eq("supported_composition")&
          t.term.isin(COMP+("richness_gap",))}
    for name,mask in fam.items():
        assert mask.sum()==int(name.rsplit("_",1)[-1])
        p=t.loc[mask,"p"]
        t.loc[mask,"holm"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
        t.loc[mask,"family"]=name
    a.out.mkdir(parents=True,exist_ok=True)
    tables={"coverage":pd.DataFrame(coverage),"coefficients":t,"diagnostics":pd.DataFrame(diag),
      "changes":pd.DataFrame(changes)}
    for name,v in tables.items():
        v.to_csv(a.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+v.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="exploratory_post_result_sensitivity",
      source=prov,draws=DRAWS,rarefy=RAREFY,bootstrap=[BOOT,NBOOT],
      sets="all valid original native accepted taxon keys per grid, excluding focal",
      decomposition="Sorensen incidence dissimilarity = Simpson turnover + nestedness-resultant",
      empty_sets="either empty -> unsupported, never true absence",
      support=">=3 nonempty dyads per draw, >=12 of original 24 draws, >=20 taxa",
      comparison="same fixed dyads within support; original climate/geographic models + previous six controls + turnover/nestedness",
      families={k:int(v.sum()) for k,v in fam.items()},
      original_full_coefficients_replayed=True,no_raw_exports=True,
      no_causal_or_genetic_inference=True),indent=2)+"\n")
    print("PASS original cohort, prior full-cohort coefficients, nonfocal set and beta partition gates",flush=True)

if __name__=="__main__":main()
