"""Aggregate-only verifier for the locked PR228 continuous phenotype-niche analysis.

Usage: python verify_part2_continuous_phenotype_niche_partition.py ZIP SHA256
Does not re-fit the model, access protected data, or certify causal inference.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd

COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}
DOMAINS=("native","introduced")
SCOPES=("same_block","between_blocks","all_pairs")
H=(.5,1.)
METRICS=("climate_distance_random","climate_distance_trait_weighted",
         "distance_reduction","distance_reduction_fraction",
         "climate_kernel_random","climate_kernel_trait_weighted","kernel_gain",
         "mean_trait_pair_kernel","min_pair_ess")
TABLES=("effects","record_support","pair_support","decomposition","anchor_support","hypervolume","geometry_summary")
GEOM=("conditional_volume_ratio","jaccard","density_overlap","comparison_mass_outside_reference","reference_mass_outside_comparison")

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-10,equal_nan=True)

def unique(df,cols):
    if len(df):
        assert not df.duplicated(cols).any(),cols

def check(path,digest):
    raw=Path(path).read_bytes()
    sha=hashlib.sha256(raw).hexdigest()
    assert sha==digest.lower().removeprefix("sha256:")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        files={Path(k).name:k for k in z.namelist() if not k.endswith("/")}
        assert len(files)==sum(not k.endswith("/") for k in z.namelist())
        assert set(files)=={k+".csv" for k in TABLES}|{"summary.json"}
        data={k:pd.read_csv(io.BytesIO(z.read(files[k+".csv"]))) for k in TABLES}
        j=json.loads(z.read(files["summary.json"]))
    sp=j["species"];n,i=COUNTS[sp]
    assert j["source_marks"]==n+i
    assert j["rows"]=={k:len(v) for k,v in data.items()}
    for v in data.values():
        assert set(v.species)==({sp} if len(v) else set())
    e,r,p,d,a,h,g=[data[k] for k in TABLES]
    for v,cols in ((e,["range","scope","trait_bandwidth","metric"]),(r,["range","half"]),(p,["range","scope"]),
                   (d,["range","half"]),(a,["range","half","anchor"]),(h,["range","half","rep","anchor"]),
                   (g,["range","half","rep"])):
        unique(v,cols)
    assert len(r)==4 and len(p)==6
    assert set(r["range"])==set(DOMAINS) and set(r.half)=={0,1}
    assert set(p["range"])==set(DOMAINS) and set(p.scope)==set(SCOPES)
    for col in ("records","observers","cells","blocks"):
        assert ((r["supported_"+col]>=0)&(r["supported_"+col]<=r[col])).all()
    if len(e):
        assert np.isfinite(e[["estimate","mc_rep0","mc_rep1","mc_absolute_difference"]]).all().all()
        close(e.mc_absolute_difference,abs(e.mc_rep0-e.mc_rep1))
    summaries=[]
    for rg,total in zip(DOMAINS,(n,i)):
        rr=r[r["range"]==rg];pp=p[p["range"]==rg].set_index("scope")
        ee=e[e["range"]==rg] if len(e) else e
        assert rr.records.sum()==total and rr.supported_blocks.nunique()==1
        nb=int(rr.supported_blocks.iloc[0])
        assert list(pp.loc[list(SCOPES),"candidate_pairs"])==[nb,nb*(nb-1),nb**2]
        assert (pp.candidate_pairs==pp.supported_pairs+pp.excluded_pairs).all()
        assert ((pp.supported_blocks>=0)&(pp.supported_blocks<=nb)).all()
        assert pp.loc["all_pairs","supported_pairs"]==pp.loc["same_block","supported_pairs"]+pp.loc["between_blocks","supported_pairs"]
        assert pp.loc["same_block","off_diagonal_pairs"]==0
        assert pp.loc["between_blocks","off_diagonal_pairs"]==pp.loc["between_blocks","supported_pairs"]
        assert pp.loc["all_pairs","off_diagonal_pairs"]==pp.loc["between_blocks","supported_pairs"]
        assert (pp.loc[pp.supported_pairs>0,"min_pair_ess"]>=128-1e-8).all()
        estimates={}
        for scope in SCOPES:
            row=pp.loc[scope];ns=int(row.supported_pairs)
            q=ee[ee.scope==scope] if len(ee) else ee
            assert len(q)==(18 if ns else 0)
            if not ns:continue
            assert set(q.trait_bandwidth)==set(H) and set(q.metric)==set(METRICS)
            assert q.blocks.eq(row.supported_blocks).all() and q.pairs.eq(ns).all()
            gate=row.supported_blocks>=8 and (scope=="same_block" or row.off_diagonal_pairs>=8)
            assert q.valid_bootstrap.eq(399 if gate else 0).all()
            assert q.interval_status.eq("conditional_block_multiplier" if gate else "descriptive_only").all()
            if gate:
                assert np.isfinite(q[["lo","hi"]]).all().all() and (q.lo<=q.hi).all()
            else:
                assert q[["lo","hi"]].isna().all().all()
            assert (q.loo_valid<=q.loo_total).all()
            for col in ("estimate","mc_rep0","mc_rep1"):
                v=q.pivot(index="trait_bandwidth",columns="metric",values=col)
                close(v.distance_reduction,v.climate_distance_random-v.climate_distance_trait_weighted)
                close(v.distance_reduction_fraction,v.distance_reduction/v.climate_distance_random)
                close(v.kernel_gain,v.climate_kernel_trait_weighted-v.climate_kernel_random)
                for m in ("climate_kernel_random","climate_kernel_trait_weighted","mean_trait_pair_kernel"):
                    assert v[m].between(0,1+1e-10).all()
                assert (v.min_pair_ess>=128-1e-8).all()
            estimates[scope]=q.pivot(index="trait_bandwidth",columns="metric",values="estimate")
        if len(estimates)==3:
            na,nb2=[pp.loc[k,"supported_pairs"] for k in SCOPES[:2]]
            for m in ("climate_distance_random","climate_distance_trait_weighted","climate_kernel_random",
                      "climate_kernel_trait_weighted","mean_trait_pair_kernel"):
                close(estimates["all_pairs"][m],(na*estimates["same_block"][m]+nb2*estimates["between_blocks"][m])/(na+nb2))
        dd=d[d["range"]==rg] if len(d) else d
        aa=a[a["range"]==rg] if len(a) else a
        hh=h[h["range"]==rg] if len(h) else h
        gg=g[g["range"]==rg] if len(g) else g
        if len(dd):
            assert len(dd)==2 and set(dd.half)=={0,1}
            assert len(aa)==16 and set(aa.anchor)==set(range(8))
            for prefix in ("observed","block_null"):
                close(dd[prefix+"_total_trace"],dd[prefix+"_within_trace"]+dd[prefix+"_between_trace"])
                close(dd[prefix+"_between_fraction"],dd[prefix+"_between_trace"]/dd[prefix+"_total_trace"])
                close(dd[prefix+"_within_fraction"]+dd[prefix+"_between_fraction"],1)
            close(dd.observed_total_trace,dd.block_null_total_trace)
            close(dd.between_fraction_excess,dd.observed_between_fraction-dd.block_null_between_fraction)
            close(aa.groupby("half").mass.sum().to_numpy(),1)
            good=aa.assign(passes=(aa.record_ess>=100)&(aa.observer_ess>=20)&(aa.block_ess>=3)).groupby("anchor").passes.all()
            assert np.array_equal(aa.eligible.to_numpy(),aa.anchor.map(good).to_numpy())
            eligible=set(good[good].index)
            assert len(hh)==4*len(eligible)
            if len(hh):
                assert set(hh.anchor)==eligible
                assert len(gg)==4
                for (half,rep),z in hh.groupby(["half","rep"]):
                    row=gg[(gg.half==half)&(gg.rep==rep)].iloc[0]
                    m=aa[aa.half==half].set_index("anchor").mass
                    close(z.anchor_mass,z.anchor.map(m))
                    close(row.supported_anchor_mass,z.anchor_mass.sum())
                    assert row.supported_anchors==len(z)==len(eligible)
                    assert row.stable_anchors==z.mc_status.eq("pilot_mc_stable").sum()
                    for k in GEOM:
                        close(row[k],np.average(z[k],weights=z.anchor_mass))
            else:assert not len(gg)
        else:assert not len(aa) and not len(hh) and not len(gg)
        summaries.append(dict(range=rg,records=int(rr.records.sum()),supported_records=int(rr.supported_records.sum()),blocks=nb,
            effects=ee[ee.metric.isin(["distance_reduction_fraction","kernel_gain"])].to_dict("records") if len(ee) else [],
            decomposition=dd.to_dict("records"),geometry=gg.to_dict("records")))
    if len(h):
        va,vb,vi=[h[k] for k in ("reference_volume","comparison_volume","intersection_volume")]
        assert (va>0).all() and (vb>0).all() and (vi>=0).all() and (vi<=np.minimum(va,vb)+1e-9).all()
        close(h.conditional_volume_ratio,vb/va);close(h.jaccard,vi/(va+vb-vi))
        for k in ("jaccard","density_overlap","comparison_mass_outside_reference","reference_mass_outside_comparison","reference_hdr_mass","comparison_hdr_mass"):
            assert h[k].between(-1e-9,1+1e-9).all()
        keys=["range","half","anchor"]
        assert h.groupby(keys).size().eq(2).all()
        for k in ("reference_volume","comparison_volume","intersection_volume","jaccard","density_overlap","conditional_volume_ratio"):
            z=h.groupby(keys)[k]
            close(h[k+"_rep_relative_difference"],(z.transform("max")-z.transform("min"))/np.maximum(z.transform("mean"),1e-12))
        stable=(h.reference_volume_ess>=100)&(h.comparison_volume_ess>=100)&(h.union_ess>=100)&(h.reference_volume_rep_relative_difference<=.2)&(h.comparison_volume_rep_relative_difference<=.2)&(h.jaccard_rep_relative_difference<=.2)&(h.density_overlap_rep_relative_difference<=.2)&(abs(h.reference_hdr_mass-.95)<=.03)&(abs(h.comparison_hdr_mass-.95)<=.03)
        assert np.array_equal(stable,h.mc_status.eq("pilot_mc_stable"))
    return dict(species=sp,sha256=sha,rows=j["rows"],stable_hdr_rows=int(h.mc_status.eq("pilot_mc_stable").sum()) if len(h) else 0,domains=summaries)

def main():
    p=argparse.ArgumentParser();p.add_argument("zip");p.add_argument("sha256");a=p.parse_args()
    print(json.dumps(check(a.zip,a.sha256),indent=2))

if __name__=="__main__":main()
