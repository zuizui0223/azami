"""Date coverage and repeat-sampling support; no new trait outcomes."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_continuous_marked_sdm_hypervolume as P

OUT=P.ROOT/"part2_temporal_support_audit"
R=P.B.R
EARLY=(2018,2021)
LATE=(2022,2025)
MIN_N=20
MIN_U=8
RADIUS=100.

def date_fields(f):
    raw=f.observed_on.astype("string")
    d=pd.to_datetime(raw,errors="coerce",format="mixed",utc=True)
    year=d.dt.year.to_numpy(dtype=float,na_value=np.nan)
    month=d.dt.month.to_numpy(dtype=float,na_value=np.nan)
    strict=raw.str.fullmatch(r"\d{4}-\d{2}-\d{2}",na=False).to_numpy(dtype=bool)&np.isfinite(year)
    period=np.full(len(f),-1,int)
    period[strict&(year>=EARLY[0])&(year<=EARLY[1])]=0
    period[strict&(year>=LATE[0])&(year<=LATE[1])]=1
    return year,month,strict,period

def gate(ix,u):
    return len(ix)>=MIN_N and len(np.unique(u[ix]))>=MIN_U

def symmetric(a,b,v):
    if not len(a) or not len(b):return a[:0],b[:0]
    aa=cKDTree(v[b]).query(v[a])[0]<=R.chord(RADIUS)+1e-12
    bb=cKDTree(v[a]).query(v[b])[0]<=R.chord(RADIUS)+1e-12
    return a[aa],b[bb]

def analyze(f):
    f=f.reset_index(drop=True)
    y,m,strict,p=date_fields(f);u=f.user_id.astype(str).to_numpy()
    r=f.tdwg_level3_code.astype("string")
    valid=(r.notna()&r.str.strip().ne("")).to_numpy(dtype=bool,na_value=False)
    reg=r.fillna("").astype(str).to_numpy()
    v=R.unit(f.latitude,f.longitude);bl=R.block(f);h=P.B.E.obs_fold(u)
    yy=y[np.isfinite(y)]
    summary=dict(records=len(f),parsed_years=len(yy),missing_or_unparsed=len(f)-len(yy),
                 strict_day_strings=int(strict.sum()),parsed_non_day_string=int((np.isfinite(y)&~strict).sum()),
                 min_year=int(yy.min()) if len(yy) else None,max_year=int(yy.max()) if len(yy) else None,
                 unique_years=len(np.unique(yy)),year_p05=float(np.quantile(yy,.05,method="nearest")) if len(yy) else None,
                 median_year=float(np.quantile(yy,.5,method="nearest")) if len(yy) else None,
                 year_p95=float(np.quantile(yy,.95,method="nearest")) if len(yy) else None)
    years=[]
    masks={"before_2018":y<2018,**{str(j):y==j for j in range(2018,2027)},
           "after_2026":y>2026,"missing_unparsed":~np.isfinite(y)}
    for k,z in masks.items():
        years.append(dict(year_bin=k,records=int(z.sum()),observers=len(np.unique(u[z])),
                          regions=len(np.unique(reg[z&valid])),strict_days=int((z&strict).sum())))
    assert sum(z["records"] for z in years)==len(f)
    stages={"two_window_all":p>=0,"region_known":(p>=0)&valid}
    both=np.intersect1d(np.unique(reg[(p==0)&valid]),np.unique(reg[(p==1)&valid]))
    stages["both_periods_region"]=stages["region_known"]&np.isin(reg,both)
    month_matched=np.zeros(len(f),bool);local=month_matched.copy();local_gate=local.copy();split_gate=local.copy()
    strata_count={"region_month":0,"proximity":0,"minimum_support":0,"disjoint_halves":0}
    for region in both:
        for month in range(1,13):
            q=valid&(reg==region)&(m==month)
            a,b=[np.flatnonzero(q&(p==j)) for j in (0,1)]
            if not len(a) or not len(b):continue
            month_matched[np.r_[a,b]]=True;strata_count["region_month"]+=1
            a,b=symmetric(a,b,v)
            if not len(a) or not len(b):continue
            local[np.r_[a,b]]=True;strata_count["proximity"]+=1
            if not gate(a,u) or not gate(b,u):continue
            local_gate[np.r_[a,b]]=True;strata_count["minimum_support"]+=1
            x0,y1=symmetric(a[h[a]==0],b[h[b]==1],v)
            x1,y0=symmetric(a[h[a]==1],b[h[b]==0],v)
            if all(gate(z,u) for z in (x0,x1,y0,y1)):
                assert not set(u[x0])&set(u[y1]) and not set(u[x1])&set(u[y0])
                split_gate[np.r_[x0,x1,y0,y1]]=True;strata_count["disjoint_halves"]+=1
    stages.update(region_month=month_matched,proximity=local,minimum_support=local_gate,disjoint_halves=split_gate)
    out=[];prev=np.ones(len(f),bool)
    for stage,mask in stages.items():
        assert not (mask&~prev).any()
        prev=mask
        a,b=[mask&(p==j) for j in (0,1)]
        out.append(dict(stage=stage,early_records=int(a.sum()),late_records=int(b.sum()),
            early_observers=len(np.unique(u[a])),late_observers=len(np.unique(u[b])),
            repeat_observers=len(set(u[a])&set(u[b])),
            early_regions=len(np.unique(reg[a&valid])),late_regions=len(np.unique(reg[b&valid])),
            shared_regions=len(np.intersect1d(np.unique(reg[a&valid]),np.unique(reg[b&valid]))),
            early_blocks=len(np.unique(bl[a])),late_blocks=len(np.unique(bl[b])),
            shared_blocks=len(np.intersect1d(np.unique(bl[a]),np.unique(bl[b]))),
            supported_region_month_strata=strata_count.get(stage,None)))
    return summary,years,out

def self_test():
    # Same-month, same region, geographically close; both halves available.
    users=[str(k) for k in range(10000)]
    h=P.B.E.obs_fold(np.array(users))
    uu=[np.array(users)[h==j][:40] for j in (0,1)]
    d=[]
    for year in (2018,2022):
        for j in (0,1):
            for k,u in enumerate(uu[j]):
                d.append(dict(user_id=u,latitude=10+k*.0001,longitude=20,tdwg_level3_code="A",observed_on=f"{year}-07-10"))
    f=pd.DataFrame(d);s,y,a=analyze(f)
    assert s["strict_day_strings"]==160 and a[-1]["early_records"]==80 and a[-1]["late_records"]==80
    q=f.copy();q.loc[q.observed_on.str.startswith("2022"),"longitude"]=30.
    assert analyze(q)[2][-1]["early_records"]==0
    q=f.copy();q.loc[q.observed_on.str.startswith("2022"),"observed_on"]="2022-08-10"
    assert analyze(q)[2][-1]["late_records"]==0
    q=f.copy();q.loc[q.observed_on.str.startswith("2022"),"observed_on"]="2022"
    assert analyze(q)[0]["parsed_non_day_string"]==80 and analyze(q)[2][0]["late_records"]==0
    print("PASS date precision, same calendar month, raw proximity, disjoint observer support and nesting")

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--species",choices=["arvense","vulgare"]);a=p.parse_args()
    if a.self_test:self_test();return
    if not a.species:p.error("--species required")
    sp="Cirsium "+a.species;_,f,_=P.load(sp)
    summaries=[];years=[];support=[]
    for rg in P.DOMAINS:
        g=f[f.range_state==rg];s,y,o=analyze(g);meta=dict(species=sp,range=rg)
        summaries.append(dict(**meta,**s));years.extend(dict(**meta,**v) for v in y);support.extend(dict(**meta,**v) for v in o)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in (("date_summary",summaries),("year_counts",years),("temporal_support",support)):
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"),index=False)
    j=dict(status="SUPPORT_ONLY",species=sp,records=len(f),early=list(EARLY),late=list(LATE),
           source_date_metadata_not_authenticated=True,phenotype_analysis=False,
           historical_age_linkage=False,aggregate_only=True,rows=dict(date_summary=len(summaries),year_counts=len(years),temporal_support=len(support)))
    (OUT/"receipt.json").write_text(json.dumps(j,indent=2)+"\n")
    print(json.dumps(j,indent=2))
if __name__=="__main__":main()
