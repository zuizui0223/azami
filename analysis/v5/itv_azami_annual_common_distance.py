"""Simple annual scalar climate-distance matching of archived regional contrasts.
Not causal matching, independent replication, or a new fit.
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr

SHA="20e7446658e9f0c3be7a52b6732579fb092c717f3b76b3e5f5a0adebc9b85c4c"
CALIPER=.05
TOL=1e-10

def match(x,y,nx,ny,count=False):
    x,y,nx,ny=map(np.asarray,(x,y,nx,ny))
    d=abs(x[:,None]-y[None,:])
    r=abs(np.log2(nx[:,None]/ny[None,:]))
    ok=d<=CALIPER+TOL
    if count:ok&=r<=1+TOL
    cost=d/CALIPER+(r if count else 0)
    # Max cardinality first; dummy cost exceeds maximum total real cost.
    dummy=10*(len(x)+len(y)+1)
    real=np.where(ok,cost,dummy*10)
    i,j=linear_sum_assignment(np.column_stack([real,np.full((len(x),len(x)),float(dummy))]))
    use=j<len(y);i,j=i[use],j[use]
    assert ok[i,j].all() and len(set(i))==len(set(j))==len(i)
    return i,j

def rho(x,y):
    if len(x)<3 or len(np.unique(x))<2 or len(np.unique(y))<2:return None
    return float(spearmanr(x,y).statistic)

def describe(g):
    if not len(g):return dict(n=0)
    return dict(n=len(g),rho=rho(g.climate_TV,g.trait_TV),
        climate_mean=float(g.climate_TV.mean()),climate_min=float(g.climate_TV.min()),climate_max=float(g.climate_TV.max()),
        trait_mean=float(g.trait_TV.mean()),trait_median=float(g.trait_TV.median()),
        record_median=float(g.target_records.median()))

def selftest():
    # Greedy nearest can lose a feasible pair; global assignment retains both.
    i,j=match([.50,.56],[.52,.46],[20,20],[20,20])
    assert len(i)==2 and set(j)=={0,1}
    i,j=match([.50,.56],[.52,.46],[20,20],[20,200],True)
    assert len(i)==1 and j[0]==0
    i,j=match([.20],[.90],[20],[20])
    assert len(i)==0
    i,j=match([.5,.5],[.5,.5],[20,100],[100,20],True)
    assert list(j)==[1,0]
    print("PASS maximum cardinality, no reuse, count caliper, no-match and deterministic assignment",flush=True)

def main(archive,out):
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==SHA
    with ZipFile(archive) as z:
        assert z.testzip() is None
        rec=json.loads(z.read("receipt.json"))
        assert rec["status"]=="COMPLETE" and rec["source_cohort"]==161089 and rec["regional_pairs"]==211
        d=pd.read_csv(z.open("regional_groups.csv"),dtype={"region":str,"continent":str})
    assert len(d)==211 and d.scale.eq("TDWG3").all()
    assert not d.duplicated(["species","comparison","scale","region","continent"]).any()
    assert np.isfinite(d[["climate_TV","trait_TV","target_records"]]).all().all()
    assert (d.target_records>=20).all()
    np.testing.assert_allclose(d.climate_TV,1-d.annual3,atol=TOL,rtol=0)
    np.testing.assert_allclose(d.trait_TV,1-d.trait3,atol=TOL,rtol=0)
    r=[];pairs=[];unmatched=[]
    for sp,g in d.groupby("species",sort=True):
        a=g.loc[g.comparison.eq("introduced_vs_native")].sort_values("region").reset_index(drop=True)
        b=g.loc[g.comparison.eq("native_leave_region_out")].sort_values("region").reset_index(drop=True)
        assert (len(a),len(b))==((51,45) if sp.endswith("arvense") else (76,39))
        lo=max(a.climate_TV.min(),b.climate_TV.min());hi=min(a.climate_TV.max(),b.climate_TV.max())
        for label,u,v in [("all",a,b),("common_interval",a.loc[a.climate_TV.between(lo,hi)],b.loc[b.climate_TV.between(lo,hi)])]:
            r.append(dict(species=sp,method=label,common_low=lo,common_high=hi,
                 **{"intro_"+k:v0 for k,v0 in describe(u).items()},**{"native_"+k:v0 for k,v0 in describe(v).items()}))
        for label,count in (("climate_only",False),("climate_and_count",True)):
            i,j=match(a.climate_TV,b.climate_TV,a.target_records,b.target_records,count)
            u=a.iloc[i].reset_index(drop=True);v=b.iloc[j].reset_index(drop=True)
            cd=u.climate_TV-v.climate_TV;td=u.trait_TV-v.trait_TV
            rd=np.log2(u.target_records/v.target_records)
            assert (abs(cd)<=CALIPER+TOL).all() and (not count or (abs(rd)<=1+TOL).all())
            for k in range(len(u)):
                pairs.append(dict(species=sp,method=label,intro_region=u.region[k],native_region=v.region[k],
                    intro_climate_TV=u.climate_TV[k],native_climate_TV=v.climate_TV[k],
                    intro_trait_TV=u.trait_TV[k],native_trait_TV=v.trait_TV[k],
                    intro_records=int(u.target_records[k]),native_records=int(v.target_records[k]),
                    climate_delta=cd[k],trait_delta=td[k],log2_record_ratio=rd[k]))
            for name,group,ix in [("intro",a,i),("native",b,j)]:
                for k in np.setdiff1d(np.arange(len(group)),ix):
                    row=group.iloc[k]
                    unmatched.append(dict(species=sp,method=label,range=name,region=row.region,
                        climate_TV=row.climate_TV,trait_TV=row.trait_TV,target_records=int(row.target_records)))
            rr=dict(species=sp,method=label,common_low=lo,common_high=hi,
                    eligible_intro=len(a),eligible_native=len(b),matched=len(i),
                    **{"intro_"+k:v0 for k,v0 in describe(u).items()},**{"native_"+k:v0 for k,v0 in describe(v).items()})
            if len(i):
                rr.update(mean_climate_delta=float(cd.mean()),mean_abs_climate_delta=float(abs(cd).mean()),
                    max_abs_climate_delta=float(abs(cd).max()),mean_abs_log2_count_delta=float(abs(rd).mean()),
                    max_abs_log2_count_delta=float(abs(rd).max()),
                    mean_trait_delta=float(td.mean()),median_trait_delta=float(td.median()),
                    positive=int((td>TOL).sum()),negative=int((td< -TOL).sum()),ties=int((abs(td)<=TOL).sum()))
            r.append(rr)
    out.mkdir(parents=True,exist_ok=False)
    for name,data in (("summary",r),("pairs",pairs),("unmatched",unmatched)):
        pd.DataFrame(data).to_csv(out/(name+".csv"),index=False)
    result=dict(status="COMPLETE",source_sha256=SHA,source_regions=211,source_observations=161089,
         annual_only=True,record_only=True,observer_free_source_eligibility=False,
         no_new_fit=True,no_pvalues=True,climate_caliper=CALIPER,count_ratio_limit=2,
         pair_rows=len(pairs),unmatched_rows=len(unmatched))
    (out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print("MATCH_RECEIPT",json.dumps(result),flush=True)
    for row in r:print("MATCH_SUMMARY",json.dumps(row,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--archive",type=Path);p.add_argument("--out",type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:main(a.archive,a.out)
