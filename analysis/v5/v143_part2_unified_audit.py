"""Read-only audit for the aggregate unified Part II output; no source access."""
import argparse,hashlib,io,json,zipfile
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

EXPECTED={"unified_tests.csv":144,"unified_summary.csv":96,"unified_cdf.csv":19296,
          "unified_legacy.csv":4,"unified_median_audit.csv":18}


def check(ok,reason):
    if not ok:raise ValueError(reason)


def audit(path,sha):
    raw=path.read_bytes()
    check(hashlib.sha256(raw).hexdigest()==sha.removeprefix("sha256:"),"archive hash mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        check(z.testzip() is None,"archive CRC failed")
        check(set(z.namelist())==set(EXPECTED)|{"receipt.json"},"unexpected archive members")
        data={name:pd.read_csv(io.BytesIO(z.read(name))) for name in EXPECTED}
        receipt=json.loads(z.read("receipt.json"))
    check(receipt["status"]=="UNIFIED_PART2_DISTRIBUTIONS_COMPLETE","receipt status")
    for name,n in EXPECTED.items():check(len(data[name])==n,f"{name}: row count")
    t=data["unified_tests.csv"];s=data["unified_summary.csv"];c=data["unified_cdf.csv"]
    keys=["species","mode","trait","design","metric"]
    check(not t.duplicated(keys).any(),"test key duplicated")
    check(t.groupby(["mode","design"]).size().eq(36).all(),"Holm family size")
    check(t.groupby("mode").size().eq(72).all(),"representation family size")
    check(t.p.between(0,1).all(),"invalid raw p")
    for group,col in ((["mode","design"],"holm36_design_mode"),(["mode"],"holm72_mode")):
        expected=t.groupby(group).p.transform(lambda p:multipletests(p,method="holm")[1])
        np.testing.assert_allclose(t[col],expected,atol=1e-12,rtol=0)
    np.testing.assert_allclose(t.holm144_all,multipletests(t.p,method="holm")[1],atol=1e-12,rtol=0)
    k=["species","mode","trait","group"]
    check(not s.duplicated(k).any(),"summary key duplicated")
    check(not c.duplicated(k+["native_z"]).any(),"CDF key duplicated")
    check(c.groupby(k).size().eq(201).all(),"CDF grid size")
    for _,g in c.groupby(k):
        g=g.sort_values("native_z")
        check(g.cdf.between(-1e-12,1+1e-12).all() and np.diff(g.cdf).min()>=-1e-10,"CDF invalid")
        np.testing.assert_allclose(g.native_z,np.linspace(-5,5,201),atol=1e-12)
        np.testing.assert_allclose(g.trait_value,g.native_median+g.native_z*g.native_sd,rtol=1e-10,atol=1e-10)
    np.testing.assert_allclose(s.central80_width,s.q90-s.q10,atol=1e-10)
    np.testing.assert_allclose(s.outer_native_quintiles,s.low_native_q20+s.high_native_q80,atol=1e-10)
    scalar=t[t.metric!="cdf_sup"]
    np.testing.assert_allclose(scalar.estimate,scalar.comparison-scalar.reference,atol=1e-10)
    check(t.loc[t.metric=="cdf_sup","estimate"].between(0,1+1e-12).all(),"CDF distance")
    # Both data representations must contain the same frozen cell sets.
    obs=s[s["mode"]=="equal_cell_observations"]
    med=s[s["mode"]=="cell_median"]
    u=obs.merge(med,on=["species","trait","group"],suffixes=("_obs","_med"),validate="one_to_one")
    np.testing.assert_array_equal(u.cells_obs,u.cells_med)
    np.testing.assert_array_equal(u.values_med,u.cells_med)
    check((u.values_obs>=u.cells_obs).all(),"observation support")
    # Check matched-summary endpoints against test reference/comparison.
    # A discrete quantile exactly on a weight boundary can differ by one knot
    # because the original weighted_quantile uses no tolerance. Flag, do not hide.
    differences=[]
    for row in scalar.itertuples():
        groups=("matched_native","matched_introduced") if row.design=="range_climate_matched" else ("matched_analogous","matched_novel")
        for side,label in zip(("reference","comparison"),groups):
            g=s[(s.species==row.species)&(s["mode"]==row.mode)&(s.trait==row.trait)&(s.group==label)]
            check(len(g)==1,"matched summary missing")
            x=float(g.iloc[0][row.metric]);y=float(getattr(row,side))
            if not np.isclose(x,y,rtol=1e-8,atol=1e-10):
                differences.append(dict(species=row.species,mode=row.mode,trait=row.trait,design=row.design,
                                        metric=row.metric,side=side,summary=x,test=y))
    check(all(d["metric"]=="central80_width" for d in differences),"non-quantile inconsistency")
    result={"status":"AGGREGATE_AUDIT_COMPLETE","archive_sha256":sha.removeprefix("sha256:"),
            "rows":EXPECTED,"quantile_boundary_discrepancies":differences,
            "holm72_supported":t[t.holm72_mode<.05].to_dict("records"),
            "holm144_supported":t[t.holm144_all<.05].to_dict("records"),
            "scope":"Aggregate identities and adjustment only; does not refit protected data."}
    return result


if __name__=="__main__":
    from pathlib import Path
    p=argparse.ArgumentParser()
    p.add_argument("zip",type=Path);p.add_argument("--sha256",required=True)
    a=p.parse_args()
    print(json.dumps(audit(a.zip,a.sha256),indent=2,default=str))
