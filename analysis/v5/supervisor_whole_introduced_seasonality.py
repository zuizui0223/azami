"""Exploratory continuous BIO15 association in the entire introduced C. vulgare range.
No native-core classification, matching, phenotype categories or selection of climate axes.
Fixed original three-trait complete observer-balanced cohort, equal 1-degree cell weights.
Primary unadjusted OLS, regional cluster interval and two-sided regional score-sign P.
Within-region slope is a sensitivity estimate, not a new model search.
"""
import json
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import t
from analysis.v5 import supervisor_simple_seasonality_chroma as base
from analysis.v5.phenotype_redistribution import cellkeys
ac,w=base.ac,base.w
ROOT=ac.ROOT
OUT=ROOT/"supervisor_whole_introduced_seasonality"
SP="Cirsium vulgare"
AXIS="chelsa_bio15"

def fit(x,y,g):
    # No other climate covariates and no geographic fixed effects in primary fit.
    f=(np.asarray(x,float)-np.median(x))/20.
    X=np.column_stack([np.ones(len(f)),f])
    ids=np.unique(g)
    assert len(ids)>=8 and np.linalg.matrix_rank(X)==2
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    r=y-X@b
    bread=np.linalg.inv(X.T@X)
    s=np.stack([X[g==k].T@r[g==k] for k in ids])
    n=len(g);G=len(ids)
    cov=bread@(s.T@s)@bread*G/(G-1)*(n-1)/(n-2)
    se=float(np.sqrt(cov[-1,-1]))
    assert np.isfinite(se) and se>0
    crit=t.ppf(.975,G-1)
    # Null of zero slope; restricted intercept and residualized focal predictor.
    fc=f-f.mean();yc=y-y.mean()
    scores=np.array([fc[g==k]@yc[g==k] for k in ids])
    p,patterns,_=ac.score_test(scores[:,None])
    within=base.simple(x,y,g)
    row=dict(beta=float(b[-1]),lo=float(b[-1]-crit*se),hi=float(b[-1]+crit*se),
             p_score=p,p_cluster_t=float(2*t.sf(abs(b[-1]/se),G-1)),score_patterns=patterns,
             spearman_rho=within["raw_spearman_rho"])
    for k,v in within.items():
        if not k.startswith("raw_"):row["within_"+k]=v
    assert abs(row["beta"]-within["raw_slope"])<1e-9
    return row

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
    si=wild.loc[(wild.taxon_name==SP)&(wild.range_state=="introduced")].dropna(subset=list(w.VARIABLES))
    assert len(si)==49088
    fi=w.eligible(si);c=w.make_cells(si,True)
    assert len(c)==1139
    v,ix,_=w.joint_records(fi,c,w.COLS,False)
    assert len(v)==25532
    a=v[:,w.NAMES.index("chroma")]
    cnt=np.bincount(ix,minlength=len(c))
    assert np.all(cnt>0)
    y=np.bincount(ix,weights=a,minlength=len(c))/cnt
    x=fi.groupby("cellkey")[AXIS].median().reindex(cellkeys(c)).to_numpy(float)
    g=c.block.to_numpy()
    assert np.isfinite(x).all() and np.isfinite(y).all()
    meta=dict(species=SP,range="entire_introduced",cells=len(c),records=len(v),regions=len(np.unique(g)),mean_Cstar=float(y.mean()))
    tests=pd.DataFrame([dict(**meta,**fit(x,y,g))])
    # Display-only equal-frequency bins. Regression uses every cell, not bins.
    bins=np.unique(np.quantile(x,np.linspace(0,1,6)));profiles=[]
    for i in range(len(bins)-1):
        use=(x>=bins[i])&((x<=bins[i+1]) if i==len(bins)-2 else (x<bins[i+1]))
        assert use.sum()>=10
        profiles.append(dict(bin=i,cells=int(use.sum()),bio15_median=float(np.median(x[use])),
                             mean_Cstar=float(y[use].mean()),sd_Cstar=float(y[use].std(ddof=1))))
    assert sum(p["cells"] for p in profiles)==len(c)
    for name,d in (("tests",tests),("profiles",pd.DataFrame(profiles))):
        d.to_csv(OUT/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+d.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",sample="entire introduced range, no novelty labels",predictor="BIO15 per 20 units",response="cell mean continuous Cstar",primary="unadjusted OLS; regional cluster t interval and approximate two-sided regional score signs",sensitivity="within-region OLS",no_pairs=True,no_bins_for_inference=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS full introduced CV cohort, 1139 cells and 25532 observations; no climate novelty classification",flush=True)
if __name__=="__main__":main()
