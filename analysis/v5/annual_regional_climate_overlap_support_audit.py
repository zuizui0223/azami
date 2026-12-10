"""Audit the exact regional annual climate overlap using two immutable aggregates."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

KEY=["species","comparison","scale","region","continent"]
A_SHA="02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2"
B_SHA="a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"
def load(path,sha,member,field):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"));assert r["status"]=="COMPLETE" and r[field]==161089
        return pd.read_csv(z.open(member+".csv"),dtype={"region":str,"continent":str})
def main(regional,transport,out):
    a=load(regional,A_SHA,"regional","cohort")
    b=load(transport,B_SHA,"effects","source")
    assert len(a)==7839 and len(b)==61920
    a=a[a.weight.eq("record")&a.endpoint.isin(["mean_chroma","mean_angle","mean_outline"])]
    b=b[b.weight.eq("record")&b.scale.eq("TDWG3")&b.domain.eq("annual3")&b.endpoint.eq("high_chroma")&b.floor.eq("represented")&b.functional.eq("full")]
    assert len(a)==603 and len(b)==201 and not a.duplicated(KEY+["endpoint"]).any() and not b.duplicated(KEY).any()
    j=a.merge(b[KEY+["alpha","supported_shared_mass","supported_full_mass"]],on=KEY,validate="many_to_one")
    assert len(j)==603
    err=float(np.max(abs(j.annual_TV+j.alpha-1)))
    assert err<1e-8
    j=j[j.endpoint.eq("mean_chroma")].copy();assert len(j)==201
    assert (j.alpha>0).all() and (j.supported_shared_mass<=j.alpha+1e-8).all()
    rows=[]
    for sp,d in j.groupby("species",sort=True):
        n=d[d.comparison.eq("native_leave_region_out")];i=d[d.comparison.eq("introduced_vs_native")]
        for scope,g in (("all_introduced",i),("north_america",i[i.continent.eq("7")]),("outside_north_america",i[~i.continent.eq("7")]),("native_LOO",n)):
            rows.append(dict(species=sp,scope=scope,regions=len(g),records=int(g.target_records.sum()),alpha_mean=float(g.alpha.mean()),alpha_median=float(g.alpha.median()),alpha_min=float(g.alpha.min()),alpha_max=float(g.alpha.max()),record_weighted_alpha=float(np.average(g.alpha,weights=g.target_records)),represented_fraction_mean=float((g.supported_shared_mass/g.alpha).mean()),represented_fraction_min=float((g.supported_shared_mass/g.alpha).min()),record_weighted_shared_mass=float(np.average(g.supported_shared_mass,weights=g.target_records))))
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(rows).to_csv(out/"regional_climate_overlap_support.csv",index=False)
    print(json.dumps(dict(status="COMPLETE",source=161089,regions=len(j),benchmark_rows=603,overlap_replay_max_error=err,no_new_fit=True,record_only=True,annual_only=True)))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--regional",type=Path,required=True);p.add_argument("--transport",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();main(a.regional,a.transport,a.out)
