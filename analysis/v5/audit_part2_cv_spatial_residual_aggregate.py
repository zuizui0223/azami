"""Aggregate-only PR312 audit. No refit, raw geography or observer IDs.

python -m analysis.v5.audit_part2_cv_spatial_residual_aggregate --self-test
python -m analysis.v5.audit_part2_cv_spatial_residual_aggregate ZIP EXPECTED_SHA256 OUT
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

KEY=["species","comparison","scale","region","continent","background","weight","adjustment","degree","context","outcome"]
SKEY=KEY+["panel_a","panel_b"]
CATS=("low","middle","high")
BINS=("same_block","other_lt500km","other_500_1000km","other_1000_2000km","other_ge2000km")
TOL=1e-9

def self_test():
    rng=np.random.default_rng(782091);err=0.;checks=0
    for _ in range(300):
        n=36;g=np.repeat(np.arange(9),4);w=rng.uniform(.01,1.,n);w/=w.sum()
        a,b,p=[rng.dirichlet([2,3,2],size=n) for _ in range(3)]
        p=np.repeat(p[::4],4,axis=0)
        def center(q):
            v=np.zeros_like(q)
            for j in np.unique(g):
                m=g==j;v[m]=q[m]-(w[m]@q[m])/w[m].sum()
            return v
        ac,bc=center(a),center(b)
        cov=w@(ac*bc);va=w@(ac*ac)
        pc=.5*p+.5*(a-ac);pl=.5*p+.5*a
        direct=w@((b-pc)**2-(b-pl)**2)
        cross=np.zeros(3)
        for j in np.unique(g):
            m=g==j;u=w[m];v=np.outer(u,u)/u.sum()
            cross+=np.einsum("ij,ik,jk->k",v,ac[m],bc[m])
        x=np.r_[direct-cov+.25*va,cross]
        err=max(err,float(np.max(abs(x))));checks+=len(x)
        assert np.max(abs(x))<TOL
    print(json.dumps(dict(synthetic_cases=300,numeric_checks=checks,max_error=err,status="pass")))

def run(path,sha,out):
    self_test()
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        files={Path(x).name:x for x in z.namelist() if not x.endswith("/")}
        assert len(files)==len([x for x in z.namelist() if not x.endswith("/")])
        rec=json.loads(z.read(files["receipt.json"]))
        assert rec["status"]=="COMPLETE_CV_SPATIAL_RESIDUAL_REPLICATION"
        assert rec["source"]==161089 and rec["aggregate_only"] and rec["geographic_observer_disjoint_baseline"] and not rec["geographic_cells_exported"]
        assert set(files)=={"receipt.json"}|{k+".csv" for k in rec["rows"]}
        tabs={k:pd.read_csv(z.open(files[k+".csv"]),float_precision="round_trip") for k in rec["rows"]}
        for k,t in tabs.items():
            assert len(t)==rec["rows"][k]
            assert not set(t)&{"obs_id","user_id","latitude","longitude","observed_on","block","context_cell"}
    s,t,d=tabs["scores"],tabs["training"],tabs["distance"]
    assert (len(s),len(t),len(d))==(648,864,3240)
    assert not s.duplicated(SKEY).any() and not t.duplicated(KEY+["fold"]).any() and not d.duplicated(SKEY+["distance_bin"]).any()
    assert set(d.distance_bin)==set(BINS)
    assert t.groupby(KEY,dropna=False).size().eq(4).all()
    assert s.groupby(KEY,dropna=False).size().eq(3).all()
    assert d.groupby(SKEY,dropna=False).size().eq(5).all()
    assert len(tabs["joint_replay"])==128 and len(tabs["replay"])==16 and len(tabs["D1_replay"])==8
    assert tabs["joint_replay"].max_error.abs().max()<TOL and tabs["replay"].max_abs_error.abs().max()<TOL
    tr=t[t.status=="descriptive"];assert tr.coarse_cells.ge(3).all()
    for k in ("low_ratio","high_ratio"):assert tr[k].between(.1-TOL,10+TOL).all()
    n=0;maxerr=0.
    def chk(a,b):
        nonlocal n,maxerr
        a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float))
        assert np.array_equal(np.isfinite(a),np.isfinite(b))
        x=np.abs(a[np.isfinite(a)]-b[np.isfinite(b)]);n+=x.size
        if x.size:
            maxerr=max(maxerr,float(x.max()));assert x.max()<TOL
    ds=d.set_index(SKEY).sort_index();rows=[]
    for _,r in s.iterrows():
        k=tuple(r[x] for x in SKEY);dd=ds.loc[k].set_index("distance_bin").loc[list(BINS)]
        row={x:r[x] for x in SKEY+["status","matched_cells","matched_blocks"]}
        if r.status=="no_matched_support":
            chk(r.matched_cells,0);chk(dd.pair_weight,0);chk(dd.pairs,0)
        else:
            assert 0<r.shared_mass<=min(r.panel_a_retained,r.panel_b_retained)+TOL<=1+2*TOL
            row.update(shared_mass=r.shared_mass,retained_a=r.panel_a_retained,retained_b=r.panel_b_retained,
                tilt_brier_gain=r.base_brier-r.tilt_brier,high_gap_a=r.high_a_gap,high_gap_b=r.high_b_gap)
            chk(sum(r[c+"_a_gap"] for c in CATS),0.);chk(sum(r[c+"_b_gap"] for c in CATS),0.)
        if r.status=="descriptive":
            assert 0<r.repeated_mass<=r.shared_mass+TOL and r.repeated_cells<=r.matched_cells
            assert r.repeated_blocks>=2 and 2*r.repeated_context_fold_groups<=r.repeated_cells
            row.update(repeated_mass=r.repeated_mass,repeated_cells=r.repeated_cells,repeated_blocks=r.repeated_blocks,
                       context_fold_groups=r.repeated_context_fold_groups)
            chk(dd.pair_weight.sum(),r.repeated_mass);chk(dd.loc["same_block","pairs"],r.repeated_cells)
            chk(r.context_correction_brier-r.local_correction_brier,r.local_over_context_brier_gain)
            terms=[]
            for c in CATS:
                cov=r[c+"_centered_covariance"];va=r[c+"_centered_variance_a"];vb=r[c+"_centered_variance_b"]
                assert va>=-TOL and vb>=-TOL and cov**2<=va*vb+TOL
                if va*vb>1e-24:chk(r[c+"_centered_correlation"],cov/np.sqrt(va*vb))
                g=cov-.25*va;chk(g,r[c+"_local_over_context_brier_gain"]);terms.append(g)
                z=dd.pair_weight.to_numpy();v=dd[c+"_centered_cross_product"].fillna(0).to_numpy()
                chk(z@v,0.)
                off=z[1:].sum();other=float(z[1:]@v[1:]/off) if off>0 else np.nan
                row.update({c+"_covariance":cov,c+"_correlation":r[c+"_centered_correlation"],c+"_local_gain":g,
                    c+"_repeatability_signal":cov,c+"_estimation_penalty":.25*va,c+"_same_block_cross_product":v[0],c+"_other_block_cross_product":other})
                if va>1e-12:row[c+"_covariance_to_variance_ratio"]=cov/va
                for j,b in enumerate(BINS[1:],1):row[c+"_"+b]=v[j] if z[j]>0 else np.nan
            chk(sum(terms),r.local_over_context_brier_gain)
            row["local_over_context_gain"]=r.local_over_context_brier_gain
        elif r.status=="matched_only":
            chk(dd.pair_weight,0);chk(dd.pairs,0);chk(r.repeated_cells,0);chk(r.repeated_mass,0)
        else:assert r.status=="no_matched_support"
        rows.append(row)
    a=pd.DataFrame(rows);out.mkdir(parents=True,exist_ok=False)
    a.to_csv(out/"verified_scores.csv",index=False)
    primary=a[(a.outcome=="chroma")&(a.degree==5)&(a.context=="soil_habitat_3x3")&(a.adjustment=="common_availability")]
    primary.to_csv(out/"primary_summary.csv",index=False)
    a.groupby(["degree","context","outcome","adjustment","panel_a","panel_b","status"],dropna=False).size().rename("n").reset_index().to_csv(out/"support_summary.csv",index=False)
    receipt=dict(status="verified",source_sha256=sha,rows=len(a),descriptive=int(a.status.eq("descriptive").sum()),numeric_checks=n,max_abs_error=maxerr,raw_refit=False,
        centered_pair_sum_zero_by_construction=True,local_gain_identity="covariance - .25 * panel_A_variance")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2));print(primary.to_string(index=False))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true");p.add_argument("zip",nargs="?",type=Path);p.add_argument("sha",nargs="?");p.add_argument("out",nargs="?",type=Path)
    a=p.parse_args()
    if a.self_test:self_test()
    else:run(a.zip,a.sha,a.out)
