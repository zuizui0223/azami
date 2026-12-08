"""Offline consistency checks for geographic-standardized Part II aggregate ZIP."""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

SPECIES={"Cirsium arvense":(45875,40577,30390,10182,5,339),
         "Cirsium vulgare":(30560,44077,30540,13536,1,2399)}
KEYS=["species","definition","grain","group_type","group"]
SPACES=["climate5","climate3","trait3"]
FILES=("pca","geometry","halves","bootstrap","bootstrap_support","contrasts","intervals","local")
SCENARIOS={("raw_core95","degree1"),("raw_core95","area100km"),("geographic_core95","degree1")}

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-10)

def subset(d,key,vals):
    return d.loc[np.logical_and.reduce([d[k]==v for k,v in zip(key,vals)])]

def audit(path,digest=None):
    sha=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest:assert sha==digest.removeprefix("sha256:")
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        assert set(z.namelist())=={k+".csv" for k in FILES}|{"receipt.json"}
        d={k:pd.read_csv(z.open(k+".csv")) for k in FILES}
        r=json.loads(z.read("receipt.json"))
    assert r["status"]=="COMPLETE" and r["aggregate_only"] and r["new_p_values"]==0
    assert r["h"]==.5 and r["q"]==.95 and r["paired_draws"]==199
    p=d["pca"];g=d["geometry"];c=d["contrasts"];h=d["halves"]
    assert len(p)==4 and len(g)==90 and len(c)==30
    assert not g.duplicated(KEYS+["space"]).any()
    assert not c.duplicated(KEYS).any()
    assert set(zip(g.definition,g.grain))==SCENARIOS
    assert p.schoener_d.between(0,1).all() and p.novel_density_mass.between(0,1).all()
    for sp,(N,I,analog,novel,outside,south) in SPECIES.items():
        pp=p[p.species==sp]
        assert len(pp)==2
        assert (pp.analogous_records+pp.novel_records+pp.outside_records==I).all()
        rr=pp[pp.definition=="raw_core95"].iloc[0]
        assert tuple(rr[k] for k in ("analogous_records","novel_records","outside_records"))==(analog,novel,outside)
        gg=g[g.species==sp]
        assert (gg.native_records==N).all()
        for (definition,grain),q in gg.groupby(["definition","grain"]):
            base=pp[pp.definition==definition].novel_records.item()
            pooled=q[(q.group_type=="pooled")&(q.group=="all")]
            assert len(pooled)==3 and (pooled.comparison_records==base).all()
            ss=q[(q.group_type=="hemisphere")&(q.group=="south")]
            assert len(ss)==3
            if definition=="raw_core95":
                assert (ss.comparison_records==south).all()
            if (definition,grain)==("raw_core95","degree1"):
                for space in SPACES:
                    x=q[q.space==space]
                    assert x[x.group_type=="destination"].comparison_records.sum()==base
                    assert x[x.group_type=="hemisphere"].comparison_records.sum()==base
                    assert len(x)==11
    ok=g.status.isin(["descriptive","sparse_spatial","low_mc_ess"])
    assert (ok==(g.comparison_records>=20)).all()
    x=g[ok]
    close(x.union,x.native_volume+x.comparison_volume-x.intersection)
    close(x.native_unique,x.native_volume-x.intersection)
    close(x.comparison_unique,x.comparison_volume-x.intersection)
    close(x.shared_fraction,x.intersection/x.comparison_volume)
    close(x.novel_only_fraction,1-x.shared_fraction)
    close(x.jaccard,x.intersection/x.union)
    close(x.sorensen,2*x.intersection/(x.native_volume+x.comparison_volume))
    close(x.volume_ratio,x.comparison_volume/x.native_volume)
    assert x.shared_fraction.between(0,1).all()
    for _,a in x.groupby(["species","definition","grain","space"]):
        for k in ("native_cutoff","native_volume","native_mass","native_records","native_cells"):
            close(a[k],np.full(len(a),a[k].iloc[0]))
    for key,a in g.groupby(KEYS):
        assert set(a.space)==set(SPACES)
        z=a.set_index("space");rr=subset(c,KEYS,key).iloc[0]
        assert a.comparison_records.nunique()==1 and a.comparison_blocks.nunique()==1
        assert rr.records==a.comparison_records.iloc[0] and rr.blocks==a.comparison_blocks.iloc[0]
        for space in SPACES:assert rr[space+"_status"]==z.loc[space,"status"]
        if set(z.status).issubset({"descriptive","sparse_spatial"}):
            for space in SPACES:close(rr[space+"_share"],z.loc[space,"shared_fraction"])
            for space in SPACES[:2]:close(rr["trait_minus_"+space],rr.trait3_share-rr[space+"_share"])
    assert len(h)==2*len(x) and not h.duplicated(KEYS+["space","half"]).any()
    bb=d["bootstrap"];ii=d["intervals"];ss=d["bootstrap_support"]
    assert len(ii)==len(ss)==12
    assert not bb.duplicated(KEYS+["space","draw"]).any()
    assert set(bb.space)==set(SPACES)
    for _,rr in ii.iterrows():
        key=tuple(rr[k] for k in KEYS)
        a=subset(bb,KEYS,key);support=subset(ss,KEYS,key).iloc[0]
        if support.status!="attempted":
            assert a.empty and rr.status=="descriptive_only"
            continue
        assert rr.planned==199 and a.draw.between(1,199).all()
        q=a.pivot(index="draw",columns="space",values="shared_fraction").dropna()
        assert len(q)==rr.valid
        if rr.status=="conditional_interval":
            assert len(q)>=190
            for s in SPACES:
                close([rr[s+"_lo"],rr[s+"_hi"]],np.quantile(q[s],[.0125,.9875]))
            for s in SPACES[:2]:
                close([rr["trait_minus_"+s+"_lo"],rr["trait_minus_"+s+"_hi"]],np.quantile(q.trait3-q[s],[.0125,.9875]))
    loc=d["local"]
    assert set(loc.definition)=={"geographic_core95"}
    for _,a in loc.groupby("species"):
        assert len(a)==9 and a.records.nunique()==1
        assert (a.records==a.analogous+a.novel).all()
        for k in ("analogous","novel"):
            assert a[k+"_low"].between(0,1).all() and a[k+"_high"].between(0,1).all()
            assert (a[k+"_low"]+a[k+"_high"]<=1+1e-10).all()
    hh=h.pivot(index=KEYS+["space"],columns="half",values="shared_fraction")
    diag=dict(min_volume_ess=float(min(x.native_volume_ess.min(),x.comparison_volume_ess.min())),
        max_importance_mass_error=float(max(abs(x.native_mass-1).max(),abs(x.comparison_mass-1).max())),
        max_half_share_difference=float(abs(hh[1]-hh[2]).max()))
    print(json.dumps(dict(status="aggregate_audit_passed",sha256=sha,
        rows={k:len(v) for k,v in d.items()},diagnostics=diag),indent=2))
    print(p.to_string(index=False))
    print(c[c.group.isin(["all","south"])].to_string(index=False))
    print(ii.to_string(index=False))
    print(loc[loc.trait=="chroma"].to_string(index=False))
    return d

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("zip",type=Path);p.add_argument("--digest")
    a=p.parse_args();audit(a.zip,a.digest)
