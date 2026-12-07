"""Native-range climate-periphery comparison, fixed two species x three traits.

Climate-only assignment and within-region geographic pairing. Reuse the frozen
V14.3 native observation scaling and six-term profiled frequency model.
Only aggregate outputs; no selection/fitness/ancestry or temporal inference.
"""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from statsmodels.stats.multitest import multipletests
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5.part2_novelty_cloud import make_joint_cells
from analysis.v5.v143_core95_boundary_profile import load_ref, read, check
from analysis.v5.v143_shared_support_curve import fit, support
from analysis.v5.v143_result4_hierarchical import quadratic_score
from analysis.v5.phenotype_redistribution import weighted_quantile

ROOT=n.ROOT
OUT=ROOT/"native_peripheral"
REF=Path("work/continuous_reference.zip")
REF_SHA="4e82494de32ca775f24c5b443430cc3916f50cafdb73a3f622b062b032428bcd"
DEFS=("native_pca_core95","heldout_gaussian_low5")
MIN_PAIRS=25
MIN_REGIONS=8
SEED=20261204

def sign_maps(g):
    k=len(np.unique(g))
    if k<=15:
        bits=(np.arange(2**k,dtype=np.uint32)[:,None] >> np.arange(k,dtype=np.uint32))&1
        return 1.-2.*bits, "enumerated"
    rng=np.random.default_rng(SEED)
    return np.vstack([np.ones(k),rng.choice([-1.,1.],(16383,k))]), "monte_carlo"

def conditional_test(d, tested, flips):
    tested=np.asarray(tested,dtype=int)
    nuisance=np.setdiff1d(np.arange(6),tested)
    _,s,h=n.fit_raw(d,nuisance)
    np.testing.assert_allclose(s[:,nuisance].sum(0),0,atol=1e-6,rtol=0)
    q=s[:,tested]-s[:,nuisance]@np.linalg.solve(
        h[np.ix_(nuisance,nuisance)],h[np.ix_(nuisance,tested)])
    return quadratic_score(n.group_sums(q,d["blocks"]),flips)

def heldout_periphery(x,g):
    """Low density relative to leave-self-out training densities.
    Geographic block, not individual cell, is held out from training.
    Threshold is empirical lower 5% of training cell densities, not HDR mass.
    """
    x=np.asarray(x,float);g=np.asarray(g)
    out=np.full(len(x),np.nan)
    for block in np.unique(g):
        held=g==block; train=~held
        mu=x[train].mean(0); sd=x[train].std(0)
        check(train.sum()>25 and np.all(sd>0),"insufficient climate training support")
        a=(x[train]-mu)/sd; b=(x[held]-mu)/sd
        # Gaussian bandwidth 0.5 training SD per axis; constant cancels.
        train_log=-cdist(a,a,"sqeuclidean")/(2*.5**2)
        np.fill_diagonal(train_log,-np.inf)
        train_log=logsumexp(train_log,axis=1)-np.log(len(a)-1)
        test_log=logsumexp(-cdist(b,a,"sqeuclidean")/(2*.5**2),axis=1)-np.log(len(a))
        out[held]=np.searchsorted(np.sort(train_log),test_log,side="right")/len(a)
    check(np.isfinite(out).all(),"heldout classification incomplete")
    return out<.05

def pca_periphery(sn,tr,edges,nat):
    xy=tr(sn)
    uv=np.column_stack([np.searchsorted(e,xy[:,k],side="right")-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):uv[xy[:,k]==e[-1],k]=len(e)-2
    inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    lab=sn.loc[inside].copy()
    lab["novel"]=(~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    c=n.make_cells(lab)
    ties=int((c.novel==.5).sum())
    return c[c.novel!=.5].reset_index(drop=True),int((~inside).sum()),ties

def unavailable(meta,reason,out):
    for j,trait in enumerate(n.NAMES):
        out["tests"].append(dict(**meta,trait=trait,status=reason,p=1.))
        for term in ("directional","quadratic"):
            out["coefficients"].append(dict(**meta,trait=trait,term=term,status=reason,p=1.,
                coefficient=np.nan,lo=np.nan,hi=np.nan))

def analyze(sp,definition,sn,c,center,scale,qq,nv,nw,extra,out):
    iv,ii,_=n.joint_records(n.eligible(sn),c,n.COLS,False)
    kept=np.bincount(ii,minlength=len(c))
    check(np.all(kept>0),"empty matched-eligible cell")
    pairs=n.match_cells(c)
    left=np.concatenate([a for a,b in pairs]) if pairs else np.array([],int)
    right=np.concatenate([b for a,b in pairs]) if pairs else np.array([],int)
    g=c.iloc[left].block.to_numpy()
    np.testing.assert_array_equal(g,c.iloc[right].block)
    meta=dict(species=sp,definition=definition,pairs=len(left),regions=len(np.unique(g)))
    out["cohort"].append(dict(**meta,**extra,classified_cells=len(c),
        core_cells=int((c.novel==0).sum()),peripheral_cells=int((c.novel==1).sum()),
        core_matched_records=int(kept[left].sum()),peripheral_matched_records=int(kept[right].sum())))
    if not len(left):
        unavailable(meta,"no_pairs",out);return
    cuts,_,_=n.native_cuts(nv,nw)
    for j,trait in enumerate(n.NAMES):
        for group,indices in (("core",left),("peripheral",right)):
            sel=np.isin(ii,indices);v=iv[sel,j];w=1./kept[ii[sel]]
            q=weighted_quantile(v,w,[.1,.5,.9])
            out["distribution"].append(dict(**meta,trait=trait,group=group,
                mean=float(np.average(v,weights=w)),q10=float(q[0]),median=float(q[1]),q90=float(q[2]),
                width80=float(q[2]-q[0]),low20=float(np.average(v<cuts[j,0],weights=w)),
                high20=float(np.average(v>cuts[j,-1],weights=w))))
    # Preserve the descriptive distributions even if the inferential support gate fails.
    if len(left)<MIN_PAIRS or len(np.unique(g))<MIN_REGIONS:
        unavailable(meta,"insufficient_pairs_or_regions",out);return
    valid=np.ones(len(iv),bool)
    d=n.raw_pairs(iv,ii,valid,left,right,kept,center,scale,g)
    flips,method=sign_maps(g)
    try:
        beta,cov,crit=fit(d)
    except (ValueError,np.linalg.LinAlgError,AssertionError,RuntimeError):
        unavailable(meta,"fit_failed",out);return
    for j,trait in enumerate(n.NAMES):
        for tested,term in (([j],"directional"),([j+3],"quadratic"),([j,j+3],"joint")):
            try:
                a=conditional_test(d,tested,flips)
            except (ValueError,np.linalg.LinAlgError,AssertionError,RuntimeError):
                a=dict(status="test_failed",p=1.)
            row=dict(**meta,trait=trait,sign_method=method,
                     **{k:v for k,v in a.items() if k!="regions"})
            if term=="joint":out["tests"].append(row);continue
            k=tested[0];se=float(np.sqrt(max(0.,cov[k,k])))
            out["coefficients"].append(dict(**row,term=term,native_center=float(center[j]),
                native_sd=float(scale[j]),coefficient=float(beta[k]),se=se,
                lo=float(beta[k]-crit*se),hi=float(beta[k]+crit*se)))
        grid=n.curve_grid(qq,j);bw=n.BANDWIDTH*scale[j]
        ma=n.kde_mass(iv[:,j],ii,kept,left,grid,bw)
        mb=n.kde_mass(iv[:,j],ii,kept,right,grid,bw)
        ea,ga=support(ma,g);eb,gb=support(mb,g)
        for k,value in enumerate(grid):
            ans=n.relative_curve(value,j,center,scale,beta,cov,crit)
            out["curves"].append(dict(**meta,trait=trait,value=float(value),**ans,
                core_density=float(ma[:,k].mean()/(bw*np.sqrt(2*np.pi))),
                peripheral_density=float(mb[:,k].mean()/(bw*np.sqrt(2*np.pi))),
                core_effective_cells=float(ea[k]),peripheral_effective_cells=float(eb[k]),
                core_effective_regions=float(ga[k]),peripheral_effective_regions=float(gb[k]),
                support_status="descriptive" if min(ea[k],eb[k])>=20 and min(ga[k],gb[k])>=3 else "sparse"))
    print(sp,definition,"aggregate fit completed",flush=True)

def self_test():
    rng=np.random.default_rng(SEED)
    x=rng.normal(size=(100,5));g=np.repeat(np.arange(10),10)
    z=heldout_periphery(x,g)
    check(z.shape==(100,) and z.dtype==bool,"heldout shape")
    for k in (8,16):
        f,m=sign_maps(np.arange(k))
        np.testing.assert_array_equal(f[0],np.ones(k))
        check(len(f)==(2**k if k<=15 else 16384),"sign maps count")
        a=quadratic_score(rng.normal(size=(k,2)),f)
        check(a["status"]=="estimated" and 0<=a["p"]<=1,"score")
    print("Synthetic heldout classification and score sign-map tests passed",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with load_ref(REF,REF_SHA) as old:
        reference=read(old,"continuous_coefficients")
        auth=n.authority_source((ROOT/"private/authority350.zip").read_bytes())
        wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
        check(len(wild)==297622,"wild roster drift")
        wild["_cell"]=n.angular_cells(wild.latitude,wild.longitude)
        wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
        check(len(wild)==144178,"dedup drift")
        land=n.background_mesh(auth)
        wild,land,_=n.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
        measured=n.load_three_axis(ROOT/"private/original-measured.csv.gz")
        wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
        frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
        out={k:[] for k in ("cohort","coefficients","tests","distribution","curves")}
        for sp,f in wild.groupby("taxon_name"):
            env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
            f=f.dropna(subset=list(n.VARIABLES))
            sn=f[f.range_state=="native"];si=f[f.range_state=="introduced"]
            tr,edges,nat,inv=n._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
            check(abs(1-abs(nat-inv).sum()/2-frozen["species"][sp]["PCA_env_background_corrected_Schoener_D"])<1e-5,"climate overlap drift")
            native=make_joint_cells(sn)
            nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
            check(len(native)==n.EXPECTED[sp][0] and len(nv)==n.EXPECTED[sp][4],"native cohort drift")
            center,scale,qq=n.native_reference(nv,ni,nw,len(native))
            for j,trait in enumerate(n.NAMES):
                rr=reference[(reference.species==sp)&(reference.definition=="native_core95")&(reference.trait==trait)]
                check(len(rr)==2,"frozen scale missing")
                np.testing.assert_allclose(rr.native_center,center[j],rtol=1e-7,atol=1e-8)
                np.testing.assert_allclose(rr.native_sd,scale[j],rtol=1e-7,atol=1e-8)
            c,excluded,ties=pca_periphery(sn,tr,edges,nat)
            analyze(sp,DEFS[0],sn,c,center,scale,qq,nv,nw,
                    dict(native_cells=len(native),native_records=len(nv),out_of_grid_source_rows=excluded,tied_cells=ties),out)
            c=native.copy()
            c["novel"]=heldout_periphery(c[list(n.VARIABLES)].to_numpy(float),c.block).astype(int)
            analyze(sp,DEFS[1],sn,c,center,scale,qq,nv,nw,
                    dict(native_cells=len(native),native_records=len(nv),out_of_grid_source_rows=0,tied_cells=0),out)
        check(len(out["cohort"])==4 and len(out["coefficients"])==24 and len(out["tests"])==12,"family incomplete")
        for k,rows in out.items():
            table=pd.DataFrame(rows)
            if k in ("coefficients","tests"):
                table["holm_full_family"]=multipletests(table.p,method="holm")[1]
            table.to_csv(OUT/(k+".csv"),index=False)
        (OUT/"receipt.json").write_text(json.dumps(dict(status="NATIVE_PERIPHERAL_COMPARISON_COMPLETE",
            counts={k:len(v) for k,v in out.items()},reference_sha256=REF_SHA,
            primary=DEFS[0],sensitivity=DEFS[1],min_pairs=MIN_PAIRS,min_regions=MIN_REGIONS,
            scope="Present-day native-only spatial frequency association; no fitness, selection, ancestry or temporal inference; prior results unchanged."),indent=2)+"\n")
    print("Native peripheral aggregate comparison complete",flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
