"""Join completed aggregate-only regional atlas and module/isolation companion.
Usage: python -m analysis.v5.join_regional_modules_isolation ATLAS_DIR MODULE_DIR OUT
No private source, no fitting. Requires exact common support before interpretation.
"""
import itertools,math,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
KEY=["species","support","weight","scale","region","parent_TDWG1"]
COUNTS=["records","observers","cells","blocks","native_records","all_region_records","bee_known_records"]
TRAITS=("chroma","angle","outline")
SUBSETS=tuple(itertools.chain.from_iterable(itertools.combinations(TRAITS,k) for k in (1,2,3)))
LABELS=["+".join(x) for x in SUBSETS]
DISTANCES=("annual_W1","flowering_W1","nearest_native_km","biome_TV",
           "bee_taxonomic_simpson","bee_phylogenetic_simpson",
           "introduced_isolation_5th_km","introduced_isolation_1st_km")
def shapley(v):
    t=frozenset(TRAITS)
    value={frozenset():0.,**v}
    a={}
    for i in TRAITS:
        ans=0.
        for s in value:
            if i in s:continue
            k=len(s)
            ans+=math.factorial(k)*math.factorial(2-k)/6*(value[s|{i}]-value[s])
        a[i]=ans
    np.testing.assert_allclose(sum(a.values()),value[t],atol=1e-12)
    return a

def rho(x,y):
    if len(x)<3 or x.nunique()<2 or y.nunique()<2:return np.nan
    return float(spearmanr(x,y).statistic)

def main(a,b,out):
    out.mkdir(parents=True,exist_ok=True)
    sa=pd.read_csv(a/"support.csv",dtype={"region":str,"parent_TDWG1":str})
    sb=pd.read_csv(b/"support.csv",dtype={"region":str,"parent_TDWG1":str})
    cols=KEY+COUNTS+["status"]
    pd.testing.assert_frame_equal(sa[cols].sort_values(KEY).reset_index(drop=True),
                                  sb[cols].sort_values(KEY).reset_index(drop=True),check_dtype=False)
    aa=pd.read_csv(a/"regional.csv",dtype={"region":str,"parent_TDWG1":str})
    bb=pd.read_csv(b/"subsets.csv",dtype={"region":str,"parent_TDWG1":str})
    vv=pd.read_csv(b/"variance_isolation.csv",dtype={"region":str,"parent_TDWG1":str})
    assert aa[KEY].duplicated().sum()==0
    assert bb[KEY+["subset"]].duplicated().sum()==0
    assert vv[KEY+["module"]].duplicated().sum()==0
    assert len(bb)==6*len(aa) and len(vv)==4*len(aa)
    check=bb.merge(aa[KEY+COUNTS],on=KEY,validate="many_to_one",suffixes=("","_atlas"))
    assert len(check)==len(bb)
    for k in COUNTS:np.testing.assert_array_equal(check[k],check[k+"_atlas"])
    xx=vv.merge(aa[KEY+COUNTS],on=KEY,validate="many_to_one",suffixes=("","_atlas"))
    assert len(xx)==len(vv)
    for k in COUNTS:np.testing.assert_array_equal(xx[k],xx[k+"_atlas"])
    jc=aa.copy();jc["subset"]="+".join(TRAITS);jc["dimensions"]=3
    metrics=["TPD_overlap","TPD_TV","TPD_TV_half1","TPD_TV_half2",
             "mass_native","mass_introduced","min_integration_ESS"]
    c=pd.concat([bb[KEY+COUNTS+["subset","dimensions"]+metrics],jc[KEY+COUNTS+["subset","dimensions"]+metrics]],ignore_index=True)
    assert len(c)==7*len(aa)
    np.testing.assert_allclose(c.TPD_TV+c.TPD_overlap,1,atol=1e-10)
    np.testing.assert_allclose(c.TPD_TV,(c.TPD_TV_half1+c.TPD_TV_half2)/2,atol=1e-10)
    rows=[]
    for k,g in c.groupby(KEY,sort=True):
        assert set(g.subset)==set(LABELS)
        values=[]
        violations=0;max_violation=0.
        for m in ("TPD_TV","TPD_TV_half1","TPD_TV_half2"):
            val={frozenset(t.split("+")):v for t,v in zip(g.subset,g[m])}
            values.append(shapley(val))
            if m=="TPD_TV":
                for u,v in val.items():
                    for x,y in val.items():
                        if u<x and v>y:
                            violations+=1;max_violation=max(max_violation,v-y)
        for t in TRAITS:
            rows.append(dict(zip(KEY,k),module=t,TV_allocation=values[0][t],
                TV_allocation_half1=values[1][t],TV_allocation_half2=values[2][t],
                monotonicity_violations_MC=violations,max_monotonicity_violation_MC=max_violation))
    sh=pd.DataFrame(rows)
    c.to_csv(out/"all_seven_subset_overlaps.csv",index=False)
    sh.to_csv(out/"TV_module_allocation.csv",index=False)
    vj=vv[vv.module=="joint"][KEY+["introduced_isolation_5th_km","introduced_isolation_1st_km"]]
    z=c.merge(aa[KEY+[m for m in DISTANCES if m in aa]],on=KEY,validate="many_to_one").merge(vj,on=KEY,validate="many_to_one")
    rr=[]
    q=z[z.scale=="TDWG3"]
    for k,g in q.groupby(["species","support","weight","subset"],sort=True):
        for metric in DISTANCES:
            d=g.dropna(subset=[metric,"TPD_TV"])
            if not len(d):continue
            c0=d.parent_TDWG1.unique()
            loo=[]
            for p in c0:
                e=d[d.parent_TDWG1!=p]
                if len(e)>=8 and e.parent_TDWG1.nunique()>=3:
                    r=rho(e[metric],e.TPD_TV)
                    if np.isfinite(r):loo.append(r)
            rr.append(dict(species=k[0],support=k[1],weight=k[2],subset=k[3],metric=metric,
                regions=len(d),continents=len(c0),spearman_rho=rho(d[metric],d.TPD_TV),
                leave_continent_min=min(loo) if loo else np.nan,
                leave_continent_max=max(loo) if loo else np.nan,
                leave_continent_valid=len(loo),status="descriptive_not_causal"))
    pd.DataFrame(rr).to_csv(out/"module_ecological_correspondence.csv",index=False)
    z.to_csv(out/"regional_module_context.csv",index=False)
    print("PASS exact regional support and counts; 7 subsets and additive TV allocation",flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:
        v={frozenset(x):.1*len(x) for x in SUBSETS}
        np.testing.assert_allclose(list(shapley(v).values()),[.1,.1,.1])
        print("PASS three-module Shapley identity")
    else:main(*(Path(s) for s in sys.argv[1:]))
