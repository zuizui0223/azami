"""One-predictor continuous C* response to dry-season rainfall.
Two focal species x two fixed CHELSA dry-season axes, no matching, no phenotype
bins or thresholds for the response. Equal weight per original 1-degree cell.
Original three-trait eligible sample and climate novelty labels held fixed.
Two-sided regional score tests with Holm4; descriptive unadjusted slope
and Spearman. Rainfall decline coefficient in original source units.
"""
import json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import rankdata,spearmanr
from statsmodels.stats.multitest import multipletests
from analysis.v5 import supervisor_allcell_water_chroma as ac
from analysis.v5.phenotype_redistribution import weighted_quantile
w,dry=ac.w,ac.dry
ROOT=ac.ROOT
OUT=ROOT/"supervisor_simple_dry_continuous"
AXES,GROUPS,EXPECTED_N,EXPECTED_RECORDS,HASH,Q=ac.AXES,ac.GROUPS,ac.EXPECTED_N,ac.EXPECTED_RECORDS,ac.HASH,ac.Q
classify,cell_summary=ac.classify,ac.cell_summary
FOCAL=("chelsa_bio14","chelsa_bio17")
OUTCOMES=("mean_chroma",)

def simple(x,y,g):
    # Both variables stay in their physical continuous measurement scales.
    # Positive beta means higher C* at the drier end (10 rainfall units less).
    dry=-(np.asarray(x,float)-np.median(x))/10.
    z=np.empty((len(x),0),float)
    row=ac.scalar(z,dry,y,g)
    rho=float(spearmanr(-x,y).statistic) if np.ptp(x)>0 and np.ptp(y)>0 else np.nan
    X=np.column_stack([np.ones(len(x)),dry])
    pool=float(np.linalg.lstsq(X,y,rcond=None)[0][-1])
    row.update(raw_spearman_dry_rho=rho,raw_dry_slope=pool)
    return row

def run_species(sp,sn,si,transform,edges,nat,inv,out):
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    assert (len(n),len(full))==w.EXPECTED[sp][:2]
    nv,ni,nw=w.joint_records(fn,n,w.COLS,False)
    assert len(nv)==EXPECTED_RECORDS[sp][0]
    iv,_,_=w.joint_records(fi,full,w.COLS,False)
    assert len(iv)==EXPECTED_RECORDS[sp][1]
    cuts,lo,hi=w.native_cuts(nv,nw)
    k=w.NAMES.index("chroma")
    grid=weighted_quantile(nv[:,k],nw,Q)
    assert np.all(np.diff(grid)>=0)
    ci,classified,ties=classify(si,transform,edges,nat)
    groups=[n,ci.loc[ci.novel==0].reset_index(drop=True),ci.loc[ci.novel==1].reset_index(drop=True)]
    assert tuple(map(len,groups))==EXPECTED_N[sp],(sp,tuple(map(len,groups)))
    data={group:cell_summary(frame,c,cuts,lo,hi,grid) for group,c,frame in zip(GROUPS,groups,[fn,fi,fi])}
    ref=data["native"]["x"];mu=ref.mean(0);sd=ref.std(0)
    assert np.all(sd>0)
    d=data["introduced_novel"]
    x,y,g=d["x"],d["y"],d["g"]
    info=dict(species=sp,cells=len(x),records=int(d["records"].sum()),regions=len(np.unique(g)))
    for axis in FOCAL:
        a=x[:,AXES.index(axis)]
        for k,name in enumerate(OUTCOMES):
            out["tests"].append(dict(**info,axis=axis,outcome=name,**simple(a,y[:,k],g)))
        # Fixed 5 equal-frequency climate bins, no phenotype-dependent cuts.
        edges=np.unique(np.quantile(a,np.linspace(0,1,6)))
        for i in range(len(edges)-1):
            use=(a>=edges[i])&((a<=edges[i+1]) if i==len(edges)-2 else (a<edges[i+1]))
            if use.sum()<10:continue
            out["profiles"].append(dict(**info,axis=axis,bin=i,cells_in_bin=int(use.sum()),
                rainfall_median=float(np.median(a[use])),mean_Cstar=float(y[use,0].mean()),
                cell_mean_Cstar_sd=float(y[use,0].std(ddof=1))))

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
    dry.OUT=OUT/"provenance"
    wild=dry.attach_precipitation(wild)
    receipt=json.loads((dry.OUT/"new_source_receipt.json").read_text())
    for name,h in HASH.items():assert receipt[name]["sha256"]==h and receipt[name]["n_missing"]==0
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    out={k:[] for k in ("tests","profiles")}
    for sp,group in wild.groupby("taxon_name"):
        env,_=w._background_species_audit(auth,land.dropna(subset=list(w.VARIABLES)),sp,land)
        complete=group.dropna(subset=list(w.VARIABLES))
        sn=complete.loc[complete.range_state=="native"];si=complete.loc[complete.range_state=="introduced"]
        transform,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
        assert abs(1-abs(nat-inv).sum()/2-frozen["species"][sp]["PCA_env_background_corrected_Schoener_D"])<1e-5
        run_species(sp,sn,si,transform,edges,nat,inv,out)
    for name,rows in out.items():
        d=pd.DataFrame(rows)
        if name=="tests":
            assert len(d)==4 and not d.duplicated(["species","axis","outcome"]).any()
            d["holm4"]=multipletests(d.p_score,method="holm")[1]
        d.to_csv(OUT/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",
        sample="all introduced novel eligible 1-degree cells, frozen 95% core labels",
        axes=list(FOCAL),outcomes=list(OUTCOMES),slope="Cstar per 10 original CHELSA rainfall units lower",
        primary="one predictor, 20-degree region intercepts, two-sided region score signs Holm4",
        raw="Spearman and physical-unit slope descriptive; five fixed climate bins for display only",
        no_pairs=True,no_other_climate_covariates=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS four fixed simple continuous Cstar tests on all novel cells",flush=True)
if __name__=="__main__":main()
