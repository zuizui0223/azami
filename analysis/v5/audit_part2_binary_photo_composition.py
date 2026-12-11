"""Sharp bounds for binary source-photo composition; no fitted model."""
import argparse, hashlib, zipfile
from pathlib import Path
import pandas as pd
READY="743ddf4d7280e1643efcae1dbc702a97c217b671a385b6f9555af959c4c8bb9d"
TRANSPORT="a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"
def read(path,sha,member):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(member))
def interval(qn,qi,p):
    assert 0<qn<1 and 0<=qi<=1 and 0<=p<=1
    lo=max(0,(p-(1-qn))/qn);hi=min(1,p/qn)
    v=[(1-qi)*(p-qn*x)/(1-qn)+qi*x for x in [lo,hi]]
    return min(v),max(v)
def main(ready,transport):
    a=read(ready,READY,"readiness_counts.csv")
    a=a[a.cohort=="all_joint"].set_index(["species","range_state"])
    d=read(transport,TRANSPORT,"effects.csv")
    s=d[(d["scale"]=="all")&(d.comparison=="introduced_vs_native")&(d.weight=="record")&
        (d.domain=="annual3")&(d.floor=="represented")&(d.functional=="full")&
        d.endpoint.isin(["low_angle","high_angle"])]
    assert len(s)==4 and not s.duplicated(["species","endpoint"]).any()
    rows=[]
    for sp,g in s.groupby("species"):
        n,i=(a.loc[(sp,r)] for r in ["native","introduced"])
        qn=n.multiple_source_photo_observations/n.observations
        qi=i.multiple_source_photo_observations/i.observations
        p=g.set_index("endpoint")[["reference_full","target_full"]].copy()
        p.loc["middle_angle"]=1-p.sum()
        for e,(r,t) in p.iterrows():
            l,u=interval(qn,qi,r)
            rows.append(dict(species=sp,endpoint=e,q_native=qn,q_introduced=qi,native=r,
                introduced=t,lower=l,upper=u,residual_lower=t-u,residual_upper=t-l))
    print(pd.DataFrame(rows).to_csv(index=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("readiness",type=Path);p.add_argument("transport",type=Path)
    a=p.parse_args();main(a.readiness,a.transport)
