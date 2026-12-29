"""Full 2x2 measurement-method comparison using original complete-case R2.

A: original; B: chroma only; C: outline only; D: both.
The original statistical functions, all axes, both grains and all support
rules are unchanged. Angle and all non-measurement data are fixed.
No method is chosen based on significance.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from analysis.v4 import s1_climate_trait_hypervolume as H
from analysis.v5 import part1_v143_v18_regional_covariance as M
from final_bridge import read_final,S1,FIELDS

def prepare(source,receipt,new,out):
    original,_=M.load_source(source,receipt,M.EXTRA)
    assert (len(original),original.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,usecols=[*H._required_cols(),*M.EXTRA,"taxon_name"],
                    dtype={"obs_id":str},low_memory=False)
    assert len(raw)==H.SOURCE_N and raw.obs_id.is_unique and raw.obs_id.notna().all()
    pd.testing.assert_frame_equal(original,raw.loc[original.index,original.columns])
    values=read_final(new).set_index("obs_id").reindex(raw.obs_id.to_numpy()).set_index(raw.index)
    base=np.isfinite(raw[list(H.CLIMATE+M.EXTRA)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
    angle_ok=base&raw[S1[0]+"__eligible"].fillna(False).eq(True)&raw[S1[0]].between(0,180)
    both=angle_ok&values[FIELDS[0]].notna()
    np.testing.assert_allclose(raw.loc[both,S1[0]],values.loc[both,FIELDS[0]],atol=1e-10,rtol=0)
    arms={"original_full":(), "chroma_only":(1,), "outline_only":(2,), "final_full":(1,2)}
    panels={"original_full":original}
    detail=[]
    for arm,indices in arms.items():
        if not indices: continue
        changed=raw.copy()
        mutable=[]
        for k in indices:
            c,v=S1[k],FIELDS[k]
            changed[c]=values[v]
            changed[c+"__eligible"]=np.isfinite(values[v])
            mutable.extend([c,c+"__eligible"])
        pd.testing.assert_frame_equal(raw.drop(columns=mutable),changed.drop(columns=mutable))
        # Same original eligibility loader, no changes to model or geography.
        dst=source.parent/("derived-"+arm+".csv.gz")
        rec=source.parent/("derived-"+arm+".receipt.json")
        changed.to_csv(dst,index=False,compression="gzip",float_format="%.17g")
        r=json.loads(receipt.read_text())
        r["parent_decoded_sha256"]=r["prepared_table_sha256"]
        r["prepared_table_sha256"]=hashlib.sha256(dst.read_bytes()).hexdigest()
        r["derivation"]="replace_measurement_values_and_matching_eligibility_flags:"+arm
        rec.write_text(json.dumps(r))
        decoded,_=M.load_source(dst,rec,M.EXTRA)
        exact_mask=np.isfinite(changed[list(H.AXES+M.EXTRA)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
        for c in S1: exact_mask &= changed[c+"__eligible"].fillna(False).eq(True).to_numpy(bool)
        exact_mask &= changed[S1[0]].between(0,180).to_numpy(bool)
        np.testing.assert_array_equal(decoded.index.to_numpy(),changed.index[exact_mask].to_numpy())
        panels[arm]=changed.loc[decoded.index,original.columns].copy()
        dst.unlink();rec.unlink()
    common=original.index.intersection(panels["final_full"].index,sort=False)
    # Because the eligibility rule is the conjunction of all three traits,
    # the common old/new cohort must be valid under BOTH single replacements.
    assert all(common.isin(x.index).all() for x in panels.values())
    for arm,d in panels.items():
        both_old=original.index.intersection(d.index,sort=False)
        pd.testing.assert_frame_equal(original.loc[both_old].drop(columns=list(S1[1:])),d.loc[both_old].drop(columns=list(S1[1:])))
        detail.append(dict(cohort=arm,eligible_source_records=len(d),source_taxa=int(d.accepted_key.nunique()),
                           shared_with_original=len(both_old),old_only=len(original)-len(both_old),
                           new_only=len(d)-len(both_old),shared_with_all=len(common)))
    pd.DataFrame(detail).to_csv(out/"coverage.csv",index=False)
    # Measurement agreement on exactly the same set of observations. Agreement
    # is not a ground-truth validation or a reason to select a significant result.
    stats=[]
    a=original.loc[common];b=panels["final_full"].loc[common]
    for k in (0,1,2):
        col=S1[k]
        x=a[col].to_numpy(float);y=b[col].to_numpy(float);delta=y-x
        stats.append(dict(trait=M.TRAITS[k],grain="observation",n=len(x),
            mean_old=float(x.mean()),mean_new=float(y.mean()),median_old=float(np.median(x)),
            median_new=float(np.median(y)),median_delta=float(np.median(delta)),
            median_abs_delta=float(np.median(abs(delta))),p90_abs_delta=float(np.quantile(abs(delta),.9)),
            pearson=float(np.corrcoef(x,y)[0,1]),spearman=float(pd.Series(x).corr(pd.Series(y),method="spearman"))))
    for deg in (1,5):
        ac,_=M.geo_aggregate(a,deg,M.EXTRA);bc,_=M.geo_aggregate(b,deg,M.EXTRA)
        pd.testing.assert_frame_equal(ac.drop(columns=list(S1[1:])),bc.drop(columns=list(S1[1:])))
        for k,col in enumerate(S1):
            x=ac[col].to_numpy(float);y=bc[col].to_numpy(float);delta=y-x
            stats.append(dict(trait=M.TRAITS[k],grain=f"cell_{deg}deg",n=len(x),
                mean_old=float(x.mean()),mean_new=float(y.mean()),median_old=float(np.median(x)),
                median_new=float(np.median(y)),median_delta=float(np.median(delta)),
                median_abs_delta=float(np.median(abs(delta))),p90_abs_delta=float(np.quantile(abs(delta),.9)),
                pearson=float(np.corrcoef(x,y)[0,1]),spearman=float(pd.Series(x).corr(pd.Series(y),method="spearman"))))
    pd.DataFrame(stats).to_csv(out/"measurement_agreement.csv",index=False)
    assert (len(panels["final_full"]),len(common))==(158607,149022)
    return raw,panels

def run(source,receipt,new,out):
    out.mkdir(parents=True,exist_ok=False)
    M.selftest()
    raw,panels=prepare(source,receipt,new,out)
    mp0=pd.read_csv(M.S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    ref=pd.read_csv(M.REF).query('sample=="all_cells" and scale=="within_pair"')
    rows=[];diags=[];support=[]
    for deg in (1,5):
        for arm,d in panels.items():
            c,_=M.geo_aggregate(d,deg,M.EXTRA)
            z,scales=M.standardise_cells(c,M.EXTRA)
            taxa=M.h.eligible_taxa(z);keys=[]
            for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
                assert t["taxon"]==str(k);keys.append(k)
                t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
                t["geo"]=g[["latitude","longitude"]].to_numpy()
            beta,L,sup=M.projection(taxa);lab=M.resolve(raw,keys,mp)
            n=(len(taxa),len(z),int(c.n_photos.sum()))
            if arm=="original_full":
                assert n==M.EXPECTED[deg]
                for j,axis in enumerate(M.B.AXES):
                    for k,trait in enumerate(M.TRAITS):
                        q=ref[(ref.degrees==deg)&(ref.axis==axis)&(ref.trait==trait)]
                        assert len(q)==1
                        np.testing.assert_allclose(beta[j,k],float(q.beta.iloc[0]),atol=1e-10,rtol=1e-9)
            support.append(dict(cohort=arm,degrees=deg,eligible_source_records=len(d),
                taxa=n[0],cells=n[1],records=n[2],mapped=int((lab!="unmapped").sum()),**sup,
                **{"sd_"+trait:scales["global_sd"][col] for trait,col in zip(M.TRAITS,S1,strict=True)}))
            for k,trait in enumerate(M.TRAITS):
                seed=20261208+10000*k
                T=M.H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa],lab,seed,M.H.M)
                theta,det,diag,variances,scale=M.H.estimate(T,True)
                good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
                se=np.full(5,np.nan);parts=[np.full((5,5),np.nan)]*3
                if good:
                    cv,parts=M.projection_cov(T,L,theta,det["nugget"],seed)
                    se=np.sqrt(np.maximum(np.diag(cv),0))
                for j,axis in enumerate(M.B.AXES):
                    rows.append(dict(cohort=arm,degrees=deg,trait=trait,axis=axis,beta=beta[j,k],
                        lo=beta[j,k]-norm.ppf(.975)*se[j],hi=beta[j,k]+norm.ppf(.975)*se[j],
                        se=se[j],p_two_sided=2*norm.sf(abs(beta[j,k]/se[j])) if se[j]>0 else np.nan,
                        residual_spatial_variance=parts[0][j,j],taxon_slope_variance=parts[1][j,j],
                        section_slope_variance=parts[2][j,j],converged=good,taxa=n[0],cells=n[1],records=n[2]))
                diags.append(dict(cohort=arm,degrees=deg,trait=trait,scale=scale,nugget=det["nugget"],
                    taxon_intercept_variance=variances[0],taxon_slope_variance=variances[1],
                    section_intercept_variance=variances[2],section_slope_variance=variances[3],
                    spatial_gp_nominal_variance=variances[4],**diag))
                table=pd.DataFrame(rows);table["holm15_p"]=np.nan
                for _,g in table.groupby(["cohort","degrees"]):
                    if len(g)==15 and g.p_two_sided.notna().all():
                        table.loc[g.index,"holm15_p"]=multipletests(g.p_two_sided,method="holm")[1]
                table.to_csv(out/"r2_measurement_factorial.csv",index=False)
                pd.DataFrame(diags).to_csv(out/"diagnostics.csv",index=False)
                pd.DataFrame(support).to_csv(out/"support.csv",index=False)
                print("R2",deg,arm,trait,good,flush=True)
    assert len(rows)==120
    t=pd.DataFrame(rows)
    prior=pd.read_csv(Path(__file__).parent/"original_complete_results/r2_original_complete.csv")
    keys=["cohort","degrees","trait","axis"]
    for arm in ("original_full","final_full"):
        a=t[t.cohort.eq(arm)].set_index(keys).sort_index()
        b=prior[prior.cohort.eq(arm)].set_index(keys).sort_index()
        pd.testing.assert_index_equal(a.index,b.index)
        np.testing.assert_allclose(a[["taxa","cells","records","beta","lo","hi","se"]],
                                   b[["taxa","cells","records","beta","lo","hi","se"]],atol=1e-8,rtol=1e-7)
    print("PASS 2x2 comparison, both previous full arms reproduced exactly; all combinations retained",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();run(a.source,a.receipt,a.new,a.out)
