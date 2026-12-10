"""Outcome-first audit using existing verified aggregate ZIPs only.
Usage: python analysis/v5/audit_part2_frequency_first.py ATLAS.zip MODULES.zip CA.zip CV.zip OUTPUT_DIR
No protected source records, refit of prior models, or significance search.
"""
import argparse
import hashlib
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import rankdata

SHA=("009e226a9260a428c5bc839fcc6faf87b166f65c3c39a2026a277fbbf75fde87",
     "05d389c302824dcdbf4866fd61184f743edbce20f0b7ccbd01b3394c67d09a6d",
     "435bce0b50c3435b1e5e98cea69d4228b39f79d867d8f95986e1921a537d269d",
     "99c1d27e4392e0bd55a66f297b8b7f00d5e33ac018f42f48d93f813b2ca36d88")
TRAITS=("chroma","angle","outline")
TAILS=("low","middle","high")
DIST=("annual_W1","flowering_W1","nearest_native_km","introduced_isolation_5th_km","biome_TV")

def read(path,sha,member):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(member))

def audit(atlas,modules,profiles):
    key=["species","support","weight","scale","region","parent_TDWG1"]
    counts=["records","observers","cells","blocks","native_records","all_region_records","bee_known_records"]
    v=modules[modules.module=="joint"]
    r=atlas.merge(v[key+counts+["introduced_isolation_5th_km"]],on=key,validate="one_to_one",suffixes=("","_v"))
    assert len(r)==len(atlas)==421
    for c in counts:assert (r[c]==r[c+"_v"]).all()
    for t in TRAITS:r["delta_middle_"+t]=-r["delta_low_"+t]-r["delta_high_"+t]
    p=profiles[(profiles.scope=="whole_introduced_minus_native")&(profiles.eligible_blocks>=2)&profiles.endpoint.str.startswith("trait_")].copy()
    p["region"]=p.destination_code.astype(int).astype(str)
    p["trait"]=p.endpoint.str.split("_").str[1].map({"1":"angle","2":"chroma","3":"outline"})
    p["tail"]=p.endpoint.str.split("_").str[2]
    k=["species","region","trait","tail"]
    p=p.pivot(index=k,columns="observer_half",values="delta").reset_index()
    q=r[(r.scale=="TDWG1")&(r.support=="all")]
    rows=[]
    for _,a in q.iterrows():
        for t in TRAITS:
            for tail in TAILS:rows.append(dict(species=a.species,region=str(a.region),trait=t,tail=tail,weight=a.weight,delta=a["delta_"+tail+"_"+t]))
    q=pd.DataFrame(rows).pivot(index=k,columns="weight",values="delta").reset_index()
    m=p.merge(q,on=k,validate="one_to_one")
    assert len(m)==54
    modes=["0","1","cell_observer","record"]
    assert np.isfinite(m[modes].to_numpy()).all()
    m["negative_all"]=(m[modes]<0).all(axis=1)
    m["positive_all"]=(m[modes]>0).all(axis=1)
    sign=m.groupby(["trait","tail"])[["negative_all","positive_all"]].sum().reset_index()
    # Separate descriptive cross-regional partial-rank diagnostic; no causal
    # interpretation, spatially independent test or joint driver model.
    ends=["delta_"+tail+"_"+t for t in TRAITS for tail in TAILS]
    out=[]
    for (sp,w),a in r[(r.scale=="TDWG3")&(r.support=="all")].groupby(["species","weight"]):
        q=a.dropna(subset=list(DIST)+ends+["observers","cells","parent_TDWG1"])
        ctrl=np.column_stack([np.ones(len(q)),rankdata(q[["observers","cells"]].to_numpy(),axis=0),
            pd.get_dummies(q.parent_TDWG1.astype(str),drop_first=True).to_numpy(dtype=float)])
        val=rankdata(q[ends+list(DIST)].to_numpy(),axis=0)
        res=val-ctrl@np.linalg.lstsq(ctrl,val,rcond=None)[0]
        cor=np.corrcoef(res.T)[:len(ends),len(ends):]
        for i,e in enumerate(ends):
            for j,d in enumerate(DIST):
                out.append(dict(species=sp,weight=w,endpoint=e,metric=d,regions=len(q),partial_rank=cor[i,j]))
    z=pd.DataFrame(out)
    assert len(z)==180
    return m,sign,z

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    for a in ("atlas","modules","ca","cv","output"):ap.add_argument(a)
    a=ap.parse_args()
    r=read(a.atlas,SHA[0],"regional.csv")
    v=read(a.modules,SHA[1],"variance_isolation.csv")
    p=pd.concat([read(a.ca,SHA[2],"signed_profiles.csv"),read(a.cv,SHA[3],"signed_profiles.csv")])
    m,s,c=audit(r,v,p)
    o=Path(a.output);o.mkdir(parents=True,exist_ok=True)
    for name,d in (("cross_specification_sign",m),("sign_summary",s),("frequency_distance_diagnostic",c)):d.to_csv(o/(name+".csv"),index=False)
    print(s.to_string(index=False))
