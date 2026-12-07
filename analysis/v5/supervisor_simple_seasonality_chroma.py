"""One-predictor continuous photo C* versus precipitation seasonality.
No geographic pairs, phenotype classes, new thresholds, or dry-season rasters.
Use the frozen Part II three-trait cohorts and original CHELSA five-axis
classification. Equal weight per 1-degree cell. Positive slope means higher
mean C* per 20-unit increase in BIO15. Regional intercepts for inference;
unadjusted whole-range estimates for comparison. Six fixed tests, Holm6.
Post-result exploratory diagnostic, not independent replication or fitness.
"""
import json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
from analysis.v5 import supervisor_allcell_water_chroma as ac
from analysis.v5.phenotype_redistribution import cellkeys
w=ac.w
ROOT=ac.ROOT
OUT=ROOT/"supervisor_simple_seasonality_chroma"
GROUPS=ac.GROUPS
AXIS="chelsa_bio15"

def simple(x,y,g):
    f=(np.asarray(x,float)-np.median(x))/20.
    z=np.empty((len(f),0))
    row=ac.scalar(z,f,y,g)
    X=np.column_stack([np.ones(len(f)),f])
    pool=np.linalg.lstsq(X,y,rcond=None)[0][-1]
    row.update(raw_slope=float(pool),raw_spearman_rho=float(spearmanr(x,y).statistic) if np.ptp(x)>0 and np.ptp(y)>0 else np.nan)
    return row

def run_species(sp,sn,si,transform,edges,nat,out):
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    assert (len(n),len(full))==w.EXPECTED[sp][:2]
    nv,_,_=w.joint_records(fn,n,w.COLS,False)
    iv,_,_=w.joint_records(fi,full,w.COLS,False)
    assert (len(nv),len(iv))==ac.EXPECTED_RECORDS[sp]
    ci,_,_=ac.classify(si,transform,edges,nat)
    groups=[n,ci.loc[ci.novel==0].reset_index(drop=True),ci.loc[ci.novel==1].reset_index(drop=True)]
    assert tuple(map(len,groups))==ac.EXPECTED_N[sp]
    for group,c,f in zip(GROUPS,groups,[fn,fi,fi]):
        v,ix,_=w.joint_records(f,c,w.COLS,False)
        a=v[:,w.NAMES.index("chroma")]
        cnt=np.bincount(ix,minlength=len(c))
        assert np.all(cnt>0)
        y=np.bincount(ix,weights=a,minlength=len(c))/cnt
        x=f.groupby("cellkey")[AXIS].median().reindex(cellkeys(c)).to_numpy(float)
        g=c.block.to_numpy()
        assert np.isfinite(x).all() and np.isfinite(y).all()
        info=dict(species=sp,group=group,cells=len(c),records=int(cnt.sum()),regions=len(np.unique(g)),mean_Cstar=float(y.mean()))
        out["tests"].append(dict(**info,**simple(x,y,g)))
        # Fixed equal-frequency display groups, not used in regression.
        bounds=np.unique(np.quantile(x,np.linspace(0,1,6)))
        for i in range(len(bounds)-1):
            use=(x>=bounds[i])&((x<=bounds[i+1]) if i==len(bounds)-2 else (x<bounds[i+1]))
            if use.sum()<5:continue
            out["profiles"].append(dict(**info,bin=i,cells_in_bin=int(use.sum()),bio15_median=float(np.median(x[use])),Cstar_mean=float(y[use].mean()),Cstar_sd=float(y[use].std(ddof=1))))

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=w.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=w.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=w.background_mesh(auth)
    wild,land,_=w.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=w.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    out={"tests":[],"profiles":[]}
    for sp,group in wild.groupby("taxon_name"):
        env,_=w._background_species_audit(auth,land.dropna(subset=list(w.VARIABLES)),sp,land)
        complete=group.dropna(subset=list(w.VARIABLES))
        sn=complete.loc[complete.range_state=="native"];si=complete.loc[complete.range_state=="introduced"]
        transform,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
        assert abs(1-abs(nat-inv).sum()/2-frozen["species"][sp]["PCA_env_background_corrected_Schoener_D"])<1e-5
        run_species(sp,sn,si,transform,edges,nat,out)
    for name,rows in out.items():
        d=pd.DataFrame(rows)
        if name=="tests":
            assert len(d)==6 and not d.duplicated(["species","group"]).any()
            d["holm6"]=multipletests(d.p_score,method="holm")[1]
        d.to_csv(OUT/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",axis=AXIS,
        slope="Cstar per 20 units higher BIO15",response="cell arithmetic mean of continuous Cstar",
        primary="one-predictor within-20-degree-region slope; two-sided region score signs; Holm6",
        secondary="whole-range raw slope and Spearman descriptive; five bins for display only",
        no_pairs=True,no_other_climate_covariates=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS six frozen cohort continuous BIO15 slope tests",flush=True)
if __name__=="__main__":main()
