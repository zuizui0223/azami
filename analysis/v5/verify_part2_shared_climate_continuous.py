"""Independent aggregate-only audit for the frozen shared-climate run.
Usage: python analysis/v5/verify_part2_shared_climate_continuous.py ZIP SHA256
No private observations needed; exact stratum mass equality is checked in the
runner, not independently identifiable from these deliberately aggregate tables.
"""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

COUNTS={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}
GRIDS=("primary","shifted")
GROUPS=("native_h0","native_h1","introduced_h0","introduced_h1")
MARG=("angle","chroma","outline")
SCOPES=("unmatched_full","common_unstandardized","common_standardized_pooled","common_standardized_local")
SPACES=("climate","trait","joint")
def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-10,equal_nan=True)
def check(path,digest):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==digest.lower().removeprefix("sha256:")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        files={Path(k).name:k for k in z.namelist() if not k.endswith("/")}
        assert len(files)==sum(not k.endswith("/") for k in z.namelist())
        assert set(files)=={"effects.csv","support.csv","hypervolume.csv","diagnostics.csv","summary.json"}
        e,s,h,d=[pd.read_csv(io.BytesIO(z.read(files[k+".csv"]))) for k in ("effects","support","hypervolume","diagnostics")]
        j=json.loads(z.read(files["summary.json"]))
    sp=j["species"];n,i=COUNTS[sp]
    for df in (e,s,h,d):
        assert set(df.species)=={sp} and set(df.grid)==set(GRIDS)
    assert j["source_marks"]==n+i and j["effect_rows"]==len(e) and j["support_rows"]==len(s)==8 and j["hypervolume_rows"]==len(h)
    for df,keys in ((e,["grid","scope","metric"]),(s,["grid","group"]),(h,["grid","scope","comparison","space","rep"]),(d,["grid"])):
        assert not df.duplicated(keys).any()
    assert len(d)==2
    assert np.isfinite(e.estimate).all()
    for a,b in (("supported_records","records"),("supported_observers","observers"),("supported_cells","cells"),("supported_blocks","blocks")):
        assert ((s[a]>=0)&(s[a]<=s[b])).all()
    assert s.supported_base_mass.between(0,1+1e-10).all()
    assert (s.common_strata<=s.four_group_gate_strata).all() and (s.four_group_gate_strata<=s.all_strata).all()
    assert (s.common_strata_ess<=s.common_strata+1e-9).all()
    for a in ("reference_volume","comparison_volume","intersection_volume"):
        assert np.isfinite(h[a]).all() and (h[a]>=0).all()
    va,vb,vi=[h[a] for a in ("reference_volume","comparison_volume","intersection_volume")]
    assert (vi<=np.minimum(va,vb)+1e-9).all()
    close(h.jaccard,vi/(va+vb-vi))
    for col in ("jaccard","density_overlap","comparison_mass_outside_reference","reference_mass_outside_comparison","reference_hdr_mass","comparison_hdr_mass"):
        assert h[col].between(-1e-9,1+1e-9).all()
    key=["grid","scope","comparison","space"]
    for col in ("reference_volume","comparison_volume","intersection_volume","jaccard","density_overlap"):
        q=h.groupby(key)[col]
        close(h[col+"_rep_relative_difference"],(q.transform("max")-q.transform("min"))/np.maximum(q.transform("mean"),1e-12))
    stable=(h.reference_volume_ess>=100)&(h.comparison_volume_ess>=100)&(h.union_ess>=100)&(h.reference_volume_rep_relative_difference<=.2)&(h.comparison_volume_rep_relative_difference<=.2)&(h.jaccard_rep_relative_difference<=.2)&(h.density_overlap_rep_relative_difference<=.2)&(abs(h.reference_hdr_mass-.95)<=.03)&(abs(h.comparison_hdr_mass-.95)<=.03)
    assert np.array_equal(stable,h.mc_status.eq("pilot_mc_stable"))
    out=[]
    for grid in GRIDS:
        ss=s[s.grid==grid].set_index("group").loc[list(GROUPS)]
        dd=d[d.grid==grid].iloc[0];ee=e[e.grid==grid]
        hh=h[h.grid==grid]
        assert ss.records.iloc[:2].sum()==n and ss.records.iloc[2:].sum()==i
        assert ss.common_strata.nunique()==1
        k=int(dd.common_strata);assert ss.common_strata.iloc[0]==k
        if k==0:
            assert (ss.supported_records==0).all() and (ss.supported_base_mass==0).all()
        else:
            assert (ss.supported_records>=20*k).all() and (ss.supported_observers>=8).all()
        gate=k>=3 and min(dd.native_blocks,dd.introduced_blocks)>=8
        balance=bool(k and dd.pooled_max_axis_difference<=.1 and dd.within_stratum_rms<=.25)
        assert bool(dd.interval_gate)==gate and bool(dd.climate_balance_pass)==balance
        assert len(ee)==(132 if k else 32) and len(hh)==(36 if k else 12)
        assert ee.common_strata.eq(k).all()
        assert ee.native_supported_blocks.eq(dd.native_blocks).all() and ee.introduced_supported_blocks.eq(dd.introduced_blocks).all()
        if gate:
            assert ee.valid_bootstrap.eq(399).all() and np.isfinite(ee[["lo","hi"]]).all().all() and (ee.lo<=ee.hi).all()
        else:
            assert ee.valid_bootstrap.eq(0).all() and ee[["lo","hi"]].isna().all().all()
        assert set(hh.space)==set(SPACES) and set(hh.rep)=={0,1}
        assert hh.groupby(key).size().eq(2).all()
        assert set(ee.scope)==(set(SCOPES)|{"local_minus_pooled"} if k else {"unmatched_full"})
        p=ee.pivot(index="scope",columns="metric",values="estimate")
        for scope in (SCOPES if k else SCOPES[:1]):
            q=p.loc[scope]
            for t in MARG:
                close(q["mean_shift_"+t],(q["mean_shift_h0_"+t]+q["mean_shift_h1_"+t])/2)
            close(q["variance_trace_shift"],sum(q["variance_shift_"+t] for t in MARG))
        if k:
            for t in ("joint",*MARG):
                key0="signed_mmd2_"+t
                close(p.loc["local_minus_pooled",key0],p.loc["common_standardized_local",key0]-p.loc["common_standardized_pooled",key0])
            close(dd.pooled_max_axis_difference,max(p.loc["common_standardized_pooled","climate_mean_max_h"+str(a)] for a in (0,1)))
            close(dd.within_stratum_rms,max(p.loc["common_standardized_local","climate_mean_rms_h"+str(a)] for a in (0,1)))
        assert dd.loo_candidate_blocks==dd.loo_valid+dd.loo_unavailable
        summary={a:float(dd[a]) if pd.notna(dd[a]) else None for a in ("pooled_max_axis_difference","within_stratum_rms")}
        summary.update(grid=grid,common_strata=k,native_blocks=int(dd.native_blocks),introduced_blocks=int(dd.introduced_blocks),
          supported_native=int(ss.supported_records.iloc[:2].sum()),supported_introduced=int(ss.supported_records.iloc[2:].sum()),
          support_mass=[float(v) for v in ss.supported_base_mass],balance_pass=balance,interval_gate=gate,
          stable_geometry_rows=int(hh.mc_status.eq("pilot_mc_stable").sum()),geometry_rows=len(hh))
        summary["joint_mmd"]=ee.loc[ee.metric.eq("signed_mmd2_joint"),["scope","estimate","lo","hi","loo_valid","loo_min","loo_max"]].to_dict("records")
        out.append(summary)
    return {"species":sp,"sha256":hashlib.sha256(raw).hexdigest(),"rows":{"effects":len(e),"support":len(s),"hypervolume":len(h),"diagnostics":len(d)},"grids":out}
def main():
    p=argparse.ArgumentParser();p.add_argument("zip");p.add_argument("sha256");a=p.parse_args()
    print(json.dumps(check(a.zip,a.sha256),indent=2))
if __name__=="__main__":main()
