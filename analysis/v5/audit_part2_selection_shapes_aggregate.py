"""Aggregate-only selection-shape audit. No raw observations or model refits.

Recompute fixed +/-1 native SD conditional relative odds, marginal tail
contrasts, and the already archived record-weighted pointwise intervals.
No new p-values, resampling or fitness inference.
"""
import argparse
import hashlib
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

ARTIFACTS={
    16119334326:"d42a0c0514801c20abd62a326e221dcc66a0cd60cefb4b56696a6fe6e41b43cd",
    16122387381:"a2c48531d2a0f978e7302995933b28311b10228e4fbb5e383976a02d5c44bffc",
    16076654347:"6d5418c2c3d178f41b018b6251fbe401c8173a7cfb632120ccab35e6f6eb9ba4",
}
KEYS=["species","definition","trait"]
WEIGHTS={"records","shared_stratum_record","shared_stratum_cell"}

def read_all(root):
    data={}
    for key,sha in ARTIFACTS.items():
        path=root/f"github-actions-artifact-{key}.zip"
        assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            names=("local.csv",) if key!=16076654347 else ("curve_coefficients.csv","curves.csv","local_profiles.csv","trait_tests.csv")
            data[key]={k:pd.read_csv(z.open(k)) for k in names}
    return data

def shapes(data):
    a=pd.concat([data[k]["local.csv"] for k in (16119334326,16122387381)],ignore_index=True)
    assert len(a)==72 and not a.duplicated(KEYS+["weight"]).any()
    assert set(a.weight)==WEIGHTS and a[["linear","quadratic"]].notna().all().all()
    assert (a.records==a.analogous+a.novel).all()
    a["odds_minus1"]=np.exp(-a.linear+a.quadratic)
    a["odds_plus1"]=np.exp(a.linear+a.quadratic)
    a["low_diff_pp"]=100*(a.novel_low-a.analogous_low)
    a["high_diff_pp"]=100*(a.novel_high-a.analogous_high)
    a["middle_diff_pp"]=-a.low_diff_pp-a.high_diff_pp
    a["both_anchors_below"]=(a.odds_minus1<1)&(a.odds_plus1<1)
    a["both_anchors_above"]=(a.odds_minus1>1)&(a.odds_plus1>1)
    a["both_tails_down"]=(a.low_diff_pp<0)&(a.high_diff_pp<0)
    a["both_tails_up"]=(a.low_diff_pp>0)&(a.high_diff_pp>0)
    a["vertex_z"]=np.where(abs(a.quadratic)>1e-12,-a.linear/(2*a.quadratic),np.nan)
    g=data[16076654347]["curves.csv"].groupby(["species","trait"]).native_z.agg(native_z05="min",native_z95="max").reset_index()
    a=a.merge(g,on=["species","trait"],validate="many_to_one")
    assert (a.native_z05<=-1).all() and (a.native_z95>=1).all()
    a["vertex_inside_q05_q95"]=a.vertex_z.between(a.native_z05,a.native_z95)
    # A convex curve can still be monotone across the observed central range.
    dl=a.linear+2*a.quadratic*a.native_z05;dh=a.linear+2*a.quadratic*a.native_z95
    a["monotone_increasing_q05_q95"]=(dl>0)&(dh>0)
    a["monotone_decreasing_q05_q95"]=(dl<0)&(dh<0)
    cols=["both_anchors_below","both_anchors_above","both_tails_down","both_tails_up"]
    b=a.groupby(["species","trait","weight"],as_index=False)[cols].sum()
    assert len(b)==18
    return a,b

def anchors(data):
    a=data[16076654347]["curve_coefficients.csv"]
    c=data[16076654347]["curves.csv"]
    a=a[(a.weight=="records")&(a.subset=="all_local")]
    c=c[(c.weight=="records")&(c.subset=="all_local")]
    rows=[]
    for key,g in a.groupby(KEYS):
        g=g.set_index("term")
        assert set(g.index)=={"linear","quadratic"}
        if g.se.isna().any():continue
        x=c
        for k,v in zip(KEYS,key):x=x[x[k]==v]
        assert len(x)==101
        z=x.native_z.to_numpy()
        b,q=g.loc["linear","beta"],g.loc["quadratic","beta"]
        v1,v2=g.loc["linear","se"]**2,g.loc["quadratic","se"]**2
        crit=t.ppf(.975,g.loc["linear","df"])
        s=((x.log_hi-x.log_lo).to_numpy()/(2*crit))**2
        h=2*z**3
        cov=float(h@(s-v1*z*z-v2*z**4)/(h@h))
        np.testing.assert_allclose(s,v1*z*z+2*cov*z**3+v2*z**4,atol=1e-10,rtol=1e-8)
        np.testing.assert_allclose(x.log_relative_odds,b*z+q*z*z,atol=1e-10,rtol=1e-8)
        V=np.array([[v1,cov],[cov,v2]])
        assert np.linalg.eigvalsh(V).min()>-1e-12
        for at in (-1,1):
            u=np.array([at,1.]);m=float(u@np.array([b,q]));se=np.sqrt(u@V@u)
            lo,hi=np.exp(m+np.array([-1,1])*crit*se)
            rows.append(dict(zip(KEYS,key),anchor=at,odds=np.exp(m),lo=lo,hi=hi))
    d=pd.DataFrame(rows)
    assert len(d)==18
    return d

def regions(data):
    a=data[16076654347]["local_profiles.csv"]
    a=a[(a.group_type=="destination")&(a.subset=="all_local")]
    rows=[]
    for key,g in a.groupby(["species","definition","weight","group"]):
        assert set(g.novel)=={0,1}
        if g.records.min()<20:continue
        x=g.set_index("novel")
        lo=100*(x.loc[1,"chroma_low"]-x.loc[0,"chroma_low"])
        hi=100*(x.loc[1,"chroma_high"]-x.loc[0,"chroma_high"])
        rows.append(dict(zip(["species","definition","weight","group"],key),
                         analogous_records=x.loc[0,"records"],novel_records=x.loc[1,"records"],
                         analogous_blocks=x.loc[0,"blocks"],novel_blocks=x.loc[1,"blocks"],
                         low_diff_pp=lo,middle_diff_pp=-lo-hi,high_diff_pp=hi,
                         spatially_sparse=g.blocks.min()<3))
    return pd.DataFrame(rows)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("artifact_dir",type=Path);p.add_argument("output_dir",type=Path)
    args=p.parse_args();data=read_all(args.artifact_dir)
    a,b=shapes(data);c=anchors(data);d=regions(data)
    args.output_dir.mkdir(parents=True,exist_ok=True)
    for k,v in (("shapes",a),("shape_counts",b),("existing_record_anchor_intervals",c),("regional_chroma_profiles",d)):
        v.to_csv(args.output_dir/(k+".csv"),index=False)
    print("Aggregate-only checks passed; shapes 72, shape groups 18, archived pointwise anchors 18; no new tests.")
