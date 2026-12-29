"""R2 with the historical all-three-traits eligibility and original native pool.

Only chroma/outline values and their measurement eligibility are replaced.
The original loader runs on both sources; the statistical implementation is
imported byte-for-byte from the pinned historical commit. All historical
1- and 5-degree fits, all five climate axes, all three traits are retained.
Matched old/new support is a diagnostic and never substitutes for the primary
full support comparison. All non-measurement fields and angles stay unchanged.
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
    old,_=M.load_source(source,receipt,M.EXTRA)
    assert (len(old),old.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,usecols=[*H._required_cols(),*M.EXTRA,"taxon_name"],
                    dtype={"obs_id":str},low_memory=False)
    assert len(raw)==H.SOURCE_N and raw.obs_id.is_unique and raw.obs_id.notna().all()
    pd.testing.assert_frame_equal(old,raw.loc[old.index,old.columns])
    values=read_final(new).set_index("obs_id").reindex(raw.obs_id.to_numpy()).set_index(raw.index)
    base=np.isfinite(raw[list(H.CLIMATE+M.EXTRA)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
    angle_ok=base&raw[S1[0]+"__eligible"].fillna(False).eq(True)&raw[S1[0]].between(0,180)
    both=angle_ok&values[FIELDS[0]].notna()
    # This is a check, not an eligibility change: retain legacy angle + flag in both analyses.
    np.testing.assert_allclose(raw.loc[both,S1[0]],values.loc[both,FIELDS[0]],atol=1e-10,rtol=0)
    changed=raw.copy()
    for oldcol,newcol in zip(S1[1:],FIELDS[1:],strict=True):
        changed[oldcol]=values[newcol]
        changed[oldcol+"__eligible"]=np.isfinite(values[newcol])
    mutable=[*S1[1:],*[x+"__eligible" for x in S1[1:]]]
    pd.testing.assert_frame_equal(raw.drop(columns=mutable),changed.drop(columns=mutable))
    # Use the unchanged historical eligibility function on a local derived input.
    private=source.parent
    dst=private/"derived-r2-final.csv.gz"
    rec=private/"derived-r2-final.receipt.json"
    changed.to_csv(dst,index=False,compression="gzip",float_format="%.17g")
    r=json.loads(receipt.read_text())
    r["parent_decoded_sha256"]=r["prepared_table_sha256"]
    r["prepared_table_sha256"]=hashlib.sha256(dst.read_bytes()).hexdigest()
    r["derivation"]="replace_only_chroma_outline_and_corresponding_eligibility"
    rec.write_text(json.dumps(r))
    decoded,_=M.load_source(dst,rec,M.EXTRA)
    # Retain the original parsed precision of untouched measurements and climate.
    final=changed.loc[decoded.index,old.columns].copy()
    exact_mask=np.isfinite(changed[list(H.AXES+M.EXTRA)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
    for c in S1: exact_mask &= changed[c+"__eligible"].fillna(False).eq(True).to_numpy(bool)
    exact_mask &= changed[S1[0]].between(0,180).to_numpy(bool)
    np.testing.assert_array_equal(decoded.index.to_numpy(),changed.index[exact_mask].to_numpy())
    common=old.index.intersection(final.index,sort=False)
    a=old.loc[common].copy(); b=final.loc[common].copy()
    pd.testing.assert_frame_equal(a.drop(columns=list(S1[1:])),b.drop(columns=list(S1[1:])))
    (out/"coverage.json").write_text(json.dumps(dict(
        source_native=len(raw),old_complete=len(old),new_complete=len(final),
        old_taxa=int(old.accepted_key.nunique()),new_taxa=int(final.accepted_key.nunique()),
        common_complete=len(common),old_only=len(old)-len(common),new_only=len(final)-len(common),
        common_taxa=int(a.accepted_key.nunique()),angle_values_checked=int(both.sum()),
        max_abs_angle_difference_on_common=float((a[S1[0]]-b[S1[0]]).abs().max()),
        angle_value_and_flag_retained=True,eligibility_loader_unchanged=True,
        median_abs_shift_on_common={c:float((a[c]-b[c]).abs().median()) for c in S1[1:]}
    ),indent=2))
    dst.unlink();rec.unlink()
    return raw,{"original_full":old,"final_full":final,"original_common":a,"final_common":b}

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
                table.to_csv(out/"r2_original_complete.csv",index=False)
                pd.DataFrame(diags).to_csv(out/"diagnostics.csv",index=False)
                pd.DataFrame(support).to_csv(out/"support.csv",index=False)
                print("R2",deg,arm,trait,good,flush=True)
    assert len(rows)==120
    t=pd.DataFrame(rows)
    for deg in (1,5):
        a=t.query('cohort=="original_common" and trait=="angle" and degrees==@deg')
        b=t.query('cohort=="final_common" and trait=="angle" and degrees==@deg')
        np.testing.assert_allclose(a[["beta","lo","hi","se"]],b[["beta","lo","hi","se"]],atol=1e-10,rtol=1e-9)
    print("PASS historical complete-case pipeline, both grains, all coefficients; matched angle invariant",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();run(a.source,a.receipt,a.new,a.out)
