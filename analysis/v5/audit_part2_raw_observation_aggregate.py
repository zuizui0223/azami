"""Offline aggregate audit for observation-level Part II. No raw input or refits."""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests

EXPECTED_FILES={"cohort.csv","native_reference.csv","regional.csv","distance.csv","local_support.csv","local.csv","receipt.json"}
SIZES={"cohort":4,"native_reference":6,"regional":198,"distance":96,"local_support":22,"local":132}
TRAITS=("chroma","angle","outline")
WEIGHTS={"records","observer_balanced","local_density_balanced"}
def check(path,digest=None):
    actual=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest is not None:assert actual==digest.removeprefix("sha256:")
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None and set(z.namelist())==EXPECTED_FILES
        receipt=json.loads(z.read("receipt.json"))
        a={k:pd.read_csv(z.open(k+".csv")) for k in SIZES}
    assert receipt["status"]=="COMPLETE" and receipt["aggregate_only"]
    assert receipt["original_climate_reference_replayed"]
    for k,m in SIZES.items():
        assert len(a[k])==m,(k,len(a[k]),m)
    c=a["cohort"]
    assert c.source_records.sum()==297622
    assert c.complete_raw_records.between(1,c.source_records).all()
    assert c.observers.between(1,c.complete_raw_records).all()
    s=a["regional"]
    assert set(s.weight)==WEIGHTS and set(s.novel)=={-1,0,1}
    for _,g in s.groupby(["species","group_type","group","novel"]):
        assert len(g)==3 and g.records.nunique()==g.observers.nunique()==g.blocks.nunique()==1
    s0=s[s.weight=="records"]
    for sp,g in s0.groupby("species"):
        total=c[(c.species==sp)&(c["range"]=="introduced")].complete_raw_records.item()
        for kind in ("pooled","destination","hemisphere"):
            assert g[g.group_type==kind].records.sum()==total
        for k in (-1,0,1):
            gg=g[g.novel==k]
            assert gg[gg.group_type=="pooled"].records.sum()==gg[gg.group_type=="destination"].records.sum()==gg[gg.group_type=="hemisphere"].records.sum()
    for tr in TRAITS:
        p=s[[tr+"_low",tr+"_middle",tr+"_high"]]
        ok=p.notna().all(axis=1)
        assert (ok==(s.records>=5)).all()
        assert np.all((p.loc[ok]>=-1e-12)&(p.loc[ok]<=1+1e-12))
        np.testing.assert_allclose(p.loc[ok].sum(axis=1),1,atol=1e-10)
    q=a["native_reference"]
    for sp,g in q.groupby("species"):
        row=c[(c.species==sp)&(c["range"]=="native")].iloc[0]
        assert (g.records==row.complete_raw_records).all() and (g.observers==row.observers).all()
    ls=a["local_support"]
    for sp,g in ls.groupby("species"):
        for col in ("analogous","novel"):
            assert g[g.group_type=="pooled"][col].sum()==g[g.group_type=="destination"][col].sum()==g[g.group_type=="hemisphere"][col].sum()
    summaries={}
    for key,size in (("distance",32),("local",12)):
        d=a[key]
        family=d.weight.eq("records")
        if key=="local":family &= d.scope.isin(["all","north","south"])
        assert family.sum()==size
        assert d.loc[~family,"p"].isna().all()
        h=multipletests(d.loc[family,"p"].fillna(1),method="holm")[1]
        ok=d.loc[family,"p"].notna().to_numpy()
        np.testing.assert_allclose(d.loc[family,"holm"].to_numpy()[ok],h[ok],atol=1e-10)
        assert d.loc[d.p.isna(),"holm"].isna().all()
        v=d[d.p.notna()]
        if len(v):
            df=np.minimum(v.blocks,v.observers)-1
            assert (df>=9).all()
            np.testing.assert_allclose(2*t.sf(abs(v.beta/v.se),df),v.p,atol=1e-10)
            crit=t.ppf(.975,df)
            np.testing.assert_allclose(v.beta-crit*v.se,v.lo,atol=1e-10)
            np.testing.assert_allclose(v.beta+crit*v.se,v.hi,atol=1e-10)
        for _,g in d.groupby(["species","scope","endpoint","term"]):
            assert len(g)==3 and set(g.weight)==WEIGHTS
            assert g.records.nunique()==g.blocks.nunique()==g.observers.nunique()==g.groups.nunique()==1
        summaries[key]={"planned":size,"estimated":int(ok.sum()),"holm_supported":int((h[ok]<.05).sum())}
    return actual,a,summaries
def main():
    p=argparse.ArgumentParser()
    p.add_argument("zip",type=Path);p.add_argument("--digest")
    opt=p.parse_args()
    digest,a,summary=check(opt.zip,opt.digest)
    print(json.dumps({"sha256":digest,"status":"aggregate_checks_passed","families":summary},indent=2))
    print(a["cohort"].to_string(index=False))
    for key in ("distance","local"):
        d=a[key]
        x=d[(d.endpoint=="joint_rms") if key=="distance" else d.scope.isin(["all","north","south"])]
        print(key,x.to_string(index=False))
if __name__=="__main__":main()
