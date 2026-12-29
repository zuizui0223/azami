"""Compare three outline measurement protocols with old chroma/orientation fixed.
All measurements are previously generated, authenticated archives. No ecological
coefficients or p-values are used to choose a measurement method. Same native
1° aggregation and quality gates; same-observation agreement is not accuracy.
"""
import argparse,gzip,io,json,os
from pathlib import Path
import numpy as np
import pandas as pd
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from analysis.v4 import s1_climate_trait_hypervolume as H
from analysis.v5 import part1_v143_v18_regional_covariance as M
from final_bridge import read_final,S1,FIELDS

def main(source,receipt,new,axis,out):
    out.mkdir(parents=True,exist_ok=False)
    old,_=M.load_source(source,receipt,M.EXTRA)
    raw=pd.read_csv(source,usecols=[*H._required_cols(),*M.EXTRA],dtype={"obs_id":str},low_memory=False)
    assert len(raw)==H.SOURCE_N and raw.obs_id.is_unique and raw.obs_id.notna().all()
    pd.testing.assert_frame_equal(old,raw.loc[old.index,old.columns])
    v=read_final(new).set_index("obs_id").reindex(raw.obs_id.to_numpy()).set_index(raw.index)
    b=axis.read_bytes()
    clear=AESGCM(bytes.fromhex(os.environ["AZAMI_METADATA_KEY"])).decrypt(b[:12],b[12:],b"azami-outline-observation-v1")
    a=pd.read_csv(io.BytesIO(gzip.decompress(clear)),dtype={"obs_id":str})
    assert len(a)==406582 and a.obs_id.is_unique and a.obs_id.notna().all()
    acol="projected_axis_extent_ratio_median"
    assert a[acol].notna().sum()==404567 and a.n_shape_measured.gt(0).sum()==404567
    assert a[acol].dropna().gt(0).all()
    assert a.n_heads.sum()==1255791
    axisval=a.set_index("obs_id")[acol].reindex(raw.obs_id.to_numpy()).set_axis(raw.index)
    # Baseline colour and angle eligibility retained; only outline protocol varies.
    base=np.isfinite(raw[list(H.CLIMATE+M.EXTRA)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
    base &= raw[S1[0]+"__eligible"].fillna(False).eq(True).to_numpy(bool)
    base &= raw[S1[1]+"__eligible"].fillna(False).eq(True).to_numpy(bool)
    base &= raw[S1[0]].between(0,180).to_numpy(bool)
    base &= np.isfinite(raw[S1[1]]).to_numpy(bool)
    oldok=np.isfinite(raw[S1[2]])&raw[S1[2]+"__eligible"].fillna(False).eq(True)
    axok=np.isfinite(axisval)&axisval.gt(0)
    gcok=np.isfinite(v[FIELDS[2]])&v[FIELDS[2]].gt(0)
    vals={"legacy":raw[S1[2]],"axis_only":axisval,"grabcut":v[FIELDS[2]]}
    masks={"legacy":base&oldok,"axis_only":base&axok,"grabcut":base&gcok}
    assert int(masks["legacy"].sum())==157822 and int(masks["grabcut"].sum())==154821
    np.testing.assert_array_equal(raw.index[masks["legacy"]],old.index)
    common=masks["legacy"]&masks["axis_only"]&masks["grabcut"]
    cov=[];panels={}
    for name,m in masks.items():
        d=raw.loc[m,old.columns].copy();d[S1[2]]=vals[name].loc[m].to_numpy()
        c,_=M.geo_aggregate(d,1,M.EXTRA);z,sc=M.standardise_cells(c,M.EXTRA)
        dd=raw.loc[common,old.columns].copy();dd[S1[2]]=vals[name].loc[common].to_numpy()
        cc,_=M.geo_aggregate(dd,1,M.EXTRA)
        panels[name]=(d,c,dd,cc)
        cov.append(dict(method=name,native_outline_finite=int(vals[name].notna().sum()),
            complete_records=len(d),complete_taxa=int(d.accepted_key.nunique()),
            shared_with_legacy=int((m&masks["legacy"]).sum()),
            legacy_only=int((masks["legacy"]&~m).sum()),
            new_only=int((m&~masks["legacy"]).sum()),
            common_all_methods=int(common.sum()),qualified_cells=len(c),
            qualified_taxa=int(c.accepted_key.nunique()),qualified_records=int(c.n_photos.sum()),
            equal_taxon_sd=float(sc["global_sd"][S1[2]])))
    pd.DataFrame(cov).to_csv(out/"coverage.csv",index=False)
    # Pairwise agreement on exactly the same all-three-methods observations/cells.
    summary=[]
    for grain in ("observation","cell_1deg"):
        at=2 if grain=="observation" else 3
        for i,j in (("legacy","axis_only"),("legacy","grabcut"),("axis_only","grabcut")):
            f,g=panels[i][at],panels[j][at]
            pd.testing.assert_frame_equal(f.drop(columns=[S1[2]]),g.drop(columns=[S1[2]]))
            x=f[S1[2]].to_numpy(float);y=g[S1[2]].to_numpy(float)
            summary.append(dict(grain=grain,reference=i,candidate=j,n=len(x),
                median_reference=float(np.median(x)),median_candidate=float(np.median(y)),
                pearson=float(np.corrcoef(x,y)[0,1]),spearman=float(pd.Series(x).corr(pd.Series(y),method="spearman")),
                median_abs_change=float(np.median(abs(y-x))),
                p90_abs_change=float(np.quantile(abs(y-x),.9)),median_signed_change=float(np.median(y-x))))
    pd.DataFrame(summary).to_csv(out/"same_support_agreement.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(
        native_roster=len(raw),archive_roster=len(a),axis_only_global_valid=int(a[acol].notna().sum()),
        same_native_climate_roster=True,old_chroma_and_angle_retained=True,
        no_ecological_model_fit=True,no_result_driven_selection=True,
        limitations="Axis-only replay uses original mask algorithm and direct PCA extents, new downloaded original-view crops; not exact numerical repair of frozen reflected/context historical values. Availability and agreement are not ground-truth accuracy."
    ),indent=2))
    print("PASS aggregate measurement agreement on identical observation and one-degree cell panels",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","axis","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.new,a.axis,a.out)
