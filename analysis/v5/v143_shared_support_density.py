"""Fixed Result 4 relative-frequency sensitivity, no new tests.

Full original six-term model replay gate; same matched pairs restricted to
both endpoints inside the native cell-median Gaussian HDR. Same observations,
native joint-bin support, weighting, native scales and profiled likelihood.
Export aggregate coefficients and curves, not cell or observation arrays.
"""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from analysis.v5 import part2_matched_continuous as r,phenotype_continuous_enrichment as n
from analysis.v5.v143_core95_boundary_profile import (
    ROOT,RZIP,R_SHA,GZIP,G_SHA,load_ref,read,aligned_core,classify,
    make_joint_cells,EXPECTED,VARIABLES,T,check)
from analysis.v5.phenotype_within_species_enrichment import group_sums

OUT=ROOT/"shared_support_density"
REF=Path("work/continuous_reference.zip")
REF_SHA="4e82494de32ca775f24c5b443430cc3916f50cafdb73a3f622b062b032428bcd"
EX={"Cirsium arvense":(30,27,9,813,167,809,158),
    "Cirsium vulgare":(146,130,14,2188,2071,2005,1945)}


def fit(d):
    beta,s,h=n.fit_raw(d,np.arange(6))
    g=d["blocks"];k=len(np.unique(g))
    check(k>=3,"insufficient regions")
    check(np.linalg.eigvalsh(h).min()>1e-9,"singular profiled information")
    inv=np.linalg.inv(h)
    scores=group_sums(s,g)
    cov=inv@(scores.T@scores)@inv*k/(k-1)
    check(np.linalg.eigvalsh(cov).min()>-1e-9,"indefinite regional covariance")
    return beta,cov,student_t.ppf(.975,k-1)


def support(m,blocks):
    s=m.sum(0)
    ess=np.divide(s*s,(m*m).sum(0),out=np.zeros_like(s),where=(m*m).sum(0)>0)
    q=group_sums(m,blocks)
    den=(q*q).sum(0)
    reg=np.divide(s*s,den,out=np.zeros_like(s),where=den>0)
    return ess,reg


def get_cutoffs(sp,rz,gz):
    rb=read(rz,"density_boundary")
    gb=read(gz,"thresholds")
    def one(d,sel,key):
        q=d.loc[sel,key]
        check(len(q)==1,"boundary missing")
        return float(q.iloc[0])
    return (one(rb,(rb.species==sp)&(rb.space=="native_trait"),"log_density_floor"),
            one(gb,(gb.species==sp)&(gb.scope=="full_native")&(gb.space=="trait"),"density_log_cutoff"))


def species(sp,sn,si,env,rz,gz,old,out):
    c=aligned_core(sn,si,env)
    native=make_joint_cells(sn)
    check(len(native)==EXPECTED[sp][0],"native cohort drift")
    check(int((c.novel==1).sum())==(30 if sp.endswith("arvense") else 190),"novel cohort drift")
    pairs=n.match_cells(c)
    l=np.concatenate([a for a,b in pairs]);h=np.concatenate([b for a,b in pairs])
    blocks=c.iloc[l].block.to_numpy()
    np.testing.assert_array_equal(blocks,c.iloc[h].block.to_numpy())
    ex=EX[sp]
    check(len(l)==len(h)==ex[0] and len(np.unique(blocks))==ex[2],"original match drift")
    nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
    iv,ii,_=n.joint_records(n.eligible(si),c,n.COLS,False)
    check(len(nv)==EXPECTED[sp][4],"native observation drift")
    cuts,lo,hi=n.native_cuts(nv,nw)
    nc,nvalid=n.rank_codes(nv,cuts,lo,hi)
    check(nvalid.all(),"invalid native reference")
    native_support=np.bincount(nc,minlength=n.K)>0
    check(native_support.sum()==125,"joint bin support drift")
    hist,tot,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,native_support)
    codes,valid=n.rank_codes(iv,cuts,lo,hi);valid &= native_support[codes]
    np.testing.assert_array_equal(np.bincount(ii[valid],minlength=len(c)),kept)
    check((kept[l].sum(),kept[h].sum())==ex[3:5],"full observation count drift")
    center,scale,qq=n.native_reference(nv,ni,nw,len(native))
    # Pinned boundaries from original R and independent Gaussian integration.
    y=native[list(T)].to_numpy(float);mu=y.mean(0);sd=y.std(0)
    ref=(y-mu)/sd;v=(c[list(T)].to_numpy(float)-mu)/sd
    cr,cg=get_cutoffs(sp,rz,gz)
    ar=classify(ref,v,cr);ag=classify(ref,v,cg)
    mask=ar[l]&ar[h]
    np.testing.assert_array_equal(mask,ag[l]&ag[h])
    check(mask.sum()==ex[1] and len(np.unique(blocks[mask]))==ex[2],"both-inside match drift")
    check((kept[l[mask]].sum(),kept[h[mask]].sum())==ex[5:7],"both-inside observation drift")
    refcoef=read(old,"continuous_coefficients")
    refcoef=refcoef[(refcoef.species==sp)&(refcoef.definition=="native_core95")]
    refcurves=read(old,"curves")
    refcurves=refcurves[(refcurves.species==sp)&(refcurves.definition=="native_core95")]
    check(len(refcoef)==6 and len(refcurves)==303,"reference archive drift")
    full_beta=None
    full_curves={}
    for subset,m in (("all_pairs",np.ones(len(l),bool)),("both_inside",mask)):
        left=l[m];right=h[m];g=blocks[m]
        meta=dict(species=sp,subset=subset,pairs=len(left),regions=len(np.unique(g)),
            analogous_records=int(kept[left].sum()),novel_records=int(kept[right].sum()))
        out["cohort"].append(meta)
        d=n.raw_pairs(iv,ii,valid,left,right,kept,center,scale,g)
        try:
            beta,cov,crit=fit(d)
        except (ValueError,np.linalg.LinAlgError,AssertionError) as e:
            if subset=="all_pairs":raise
            for j,trait in enumerate(n.NAMES):
                for term in ("directional","quadratic"):
                    out["coefficients"].append(dict(**meta,trait=trait,term=term,status="fit_failed",reason=str(e)))
            print(sp,subset,"fit failed",str(e),flush=True)
            continue
        if subset=="all_pairs":
            full_beta=beta.copy()
        for j,trait in enumerate(n.NAMES):
            for term,k in (("directional",j),("quadratic",j+3)):
                se=float(np.sqrt(max(cov[k,k],0)))
                row=dict(**meta,trait=trait,term=term,status="estimated",
                    native_center=float(center[j]),native_sd=float(scale[j]),coefficient=float(beta[k]),
                    se=se,lo=float(beta[k]-crit*se),hi=float(beta[k]+crit*se),
                    delta_from_full=float(beta[k]-full_beta[k]))
                if subset=="all_pairs":
                    oldrow=refcoef[(refcoef.trait==trait)&(refcoef.term==term)].iloc[0]
                    keys=["native_center","native_sd","coefficient","se","lo","hi"]
                    np.testing.assert_allclose([row[k] for k in keys],[float(oldrow[k]) for k in keys],rtol=1e-7,atol=1e-8)
                    row["original_p_score"]=float(oldrow.p_score)
                    row["original_holm24"]=float(oldrow.holm_all24)
                out["coefficients"].append(row)
            grid=n.curve_grid(qq,j)
            bw=n.BANDWIDTH*scale[j]
            ma=n.kde_mass(iv[valid,j],ii[valid],kept,left,grid,bw)
            mb=n.kde_mass(iv[valid,j],ii[valid],kept,right,grid,bw)
            ca=n.kde_mass(iv[valid,j],ii[valid],kept,left,np.array([center[j]]),bw).mean()
            cb=n.kde_mass(iv[valid,j],ii[valid],kept,right,np.array([center[j]]),bw).mean()
            ea,ga=support(ma,g);eb,gb=support(mb,g)
            curve=[]
            for k,value in enumerate(grid):
                ans=n.relative_curve(value,j,center,scale,beta,cov,crit)
                row=dict(**meta,trait=trait,value=float(value),native_z=float((value-center[j])/scale[j]),**ans,
                    analogous_effective_cells=float(ea[k]),novel_effective_cells=float(eb[k]),
                    analogous_effective_regions=float(ga[k]),novel_effective_regions=float(gb[k]),
                    support_status="descriptive" if min(ea[k],eb[k])>=20 and min(ga[k],gb[k])>=3 else "sparse",
                    density_analogous=float(ma[:,k].mean()/(np.sqrt(2*np.pi)*bw)),
                    density_novel=float(mb[:,k].mean()/(np.sqrt(2*np.pi)*bw)),
                    density_bandwidth=float(bw),
                    relative_marginal_density_ratio=float((mb[:,k].mean()/ma[:,k].mean())/(cb/ca))
                        if min(ma[:,k].sum(),mb[:,k].sum(),ca,cb)>1e-12 else np.nan)
                curve.append(row)
            df=pd.DataFrame(curve)
            keys=["value","native_z","relative_enrichment","lo","hi","log_relative_enrichment"]
            if subset=="all_pairs":
                oldcurve=refcurves[refcurves.trait==trait].sort_values("value")
                np.testing.assert_allclose(df[keys].to_numpy(float),oldcurve[keys].to_numpy(float),rtol=1e-7,atol=1e-8)
                full_curves[trait]=df.log_relative_enrichment.to_numpy()
            diff=df.log_relative_enrichment.to_numpy()-full_curves[trait]
            df["log_curve_difference_from_full"]=diff
            out["curves"].extend(df.to_dict("records"))
            valid_grid=df.support_status=="descriptive"
            out["shape"].append(dict(**meta,trait=trait,
                directional=float(beta[j]),quadratic=float(beta[j+3]),
                full_directional=float(full_beta[j]),full_quadratic=float(full_beta[j+3]),
                stationary_value=float(center[j]-scale[j]*beta[j]/(2*beta[j+3])) if abs(beta[j+3])>1e-12 else np.nan,
                grid_min=float(grid[0]),grid_max=float(grid[-1]),
                supported_grid_points=int(valid_grid.sum()),grid_points=len(grid),
                rms_log_curve_difference=float(np.sqrt(np.mean(diff*diff))),
                max_abs_log_curve_difference=float(abs(diff).max())))
        print(sp,subset,"all three curve fits complete",flush=True)


def self_test():
    # Exact centered ratio and unchanged curve when subsetting all pairs.
    rng=np.random.default_rng(731)
    z=rng.normal(size=(80,3))
    f=n.features(z)
    np.testing.assert_allclose(f[:,:3],z)
    np.testing.assert_allclose(f[:,3:],z*z)
    # Balanced labels and equal arm weight for each pair.
    d=dict(z=z,f=f,p=np.repeat(np.arange(10),8),
           y=np.tile(np.repeat([0.,1.],4),10),w=np.full(80,.25),
           blocks=np.repeat(np.arange(5),2))
    beta,cov,crit=fit(d)
    check(np.isfinite(beta).all() and np.isfinite(cov).all(),"synthetic fit failed")
    for j in range(3):
        q=n.relative_curve(0.,j,np.zeros(3),np.ones(3),beta,cov,crit)
        np.testing.assert_allclose([q["relative_enrichment"],q["lo"],q["hi"]],1.)
    print("Original profiled model synthetic fit and median reference checks passed",flush=True)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with load_ref(RZIP,R_SHA) as rz,load_ref(GZIP,G_SHA) as gz,load_ref(REF,REF_SHA) as old:
        auth=r.authority_source((ROOT/"private/authority350.zip").read_bytes())
        wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
        check(len(wild)==297622,"wild roster drift")
        wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
        wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
        check(len(wild)==144178,"dedup drift")
        land=r.background_mesh(auth)
        wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
        measured=r.load_three_axis(ROOT/"private/original-measured.csv.gz")
        wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
        out={k:[] for k in ("cohort","coefficients","curves","shape")}
        for sp,f in wild.groupby("taxon_name"):
            env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
            f=f.dropna(subset=list(r.AXES))
            species(sp,f[f.range_state=="native"],f[f.range_state=="introduced"],env,rz,gz,old,out)
        check(len(out["cohort"])==4 and len(out["coefficients"])==24,"output family incomplete")
        for k,v in out.items():pd.DataFrame(v).to_csv(OUT/(k+".csv"),index=False)
        (OUT/"receipt.json").write_text(json.dumps(dict(status="SHARED_SUPPORT_DENSITY_COMPLETE",
            original_full_curve_replay=True,reference_hashes=[R_SHA,G_SHA,REF_SHA],
            counts={k:len(v) for k,v in out.items()},
            scope="Same frozen pair cohorts, same kernel and curve grid; export aggregate absolute probability densities alongside replayed curves. No new p-values. Result 3 unchanged."),indent=2)+"\n")
    print("Shared-support curve sensitivity complete; original full coefficients and curves verified.",flush=True)


if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
