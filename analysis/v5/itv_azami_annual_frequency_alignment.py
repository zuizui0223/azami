"""Annual record-only: do categories increasing in frequency preferentially occur in climatic excess?
Retrospective descriptive arithmetic, no new model or threshold search.
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SHA="0124fc7c0a35a1ebbff28bc30c60d1e9ddf70597a293cba52f1dbf4538fb4538"
KEY=["species","comparison","scale","region","continent","trait"]
TOL=1e-9
CATS={"low","middle","high"}
def sign(x):
    return np.where(x>TOL,1,np.where(x< -TOL,-1,0))
def rho(x,y):
    return float(spearmanr(x,y).statistic) if len(x)>=3 and len(set(x))>1 and len(set(y))>1 else None
def one(g):
    # The 'increased categories' set is descriptive, selected by observed
    # frequency differences; no independence or causal direction is claimed.
    n=g.native_frequency.to_numpy(float);i=g.introduced_frequency.to_numpy(float)
    s=g.introduced_frequency_given_shared.to_numpy(float)
    x=g.introduced_frequency_given_excess.to_numpy(float)
    alpha=float(g.shared_climate_mass.iloc[0])
    np.testing.assert_allclose(i,alpha*s+(1-alpha)*x,rtol=0,atol=TOL)
    d=i-n;z=x-s
    up=d>TOL
    # Signed probability contrast for categories that gained marginal frequency.
    gain=float(z[up].sum())
    p_i=float(i[up].sum())
    p_x=float(x[up].sum());p_s=float(s[up].sum())
    rev=(1-alpha)*p_x/p_i if p_i>TOL else np.nan
    # Difference of composition distributions vs difference within the target.
    overall=float(.5*abs(d).sum())
    excess_tv=float(.5*abs(z).sum())
    assert abs(gain)<=excess_tv+TOL
    if p_i>TOL:
        np.testing.assert_allclose(rev-(1-alpha),alpha*(1-alpha)*gain/p_i,rtol=0,atol=TOL)
    return dict(increasing_categories=int(up.sum()),frequency_TV=overall,excess_shared_TV=excess_tv,
                increased_set_target_frequency=p_i,increased_set_prob_given_excess=p_x,
                increased_set_prob_given_shared=p_s,increased_set_excess_minus_shared=gain,
                increased_set_excess_given_trait=rev,baseline_excess=1-alpha)

def selftest():
    # Trait rises across ranges while less frequent in the target's excess component.
    n=np.array([.2,.6,.2]);s=np.array([.1,.6,.3]);x=np.array([.2,.6,.2]);a=.4
    i=a*s+(1-a)*x
    g=pd.DataFrame(dict(native_frequency=n,introduced_frequency=i,
        introduced_frequency_given_shared=s,introduced_frequency_given_excess=x,shared_climate_mass=a))
    r=one(g)
    assert r["increasing_categories"]==1 and r["increased_set_excess_minus_shared"]<0
    assert r["increased_set_excess_given_trait"]<1-a
    assert abs(r["frequency_TV"]-.04)<TOL
    print("PASS signed set contrast, total probability and Bayes identity",flush=True)

def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE" and r["source_records"]==161089 and r["rows"]==1935
        d=pd.read_csv(z.open("probabilities.csv"),dtype={"region":str,"continent":str})
    assert len(d)==1935 and not d.duplicated(KEY+["category"]).any()
    q=d.loc[d.scale.eq("TDWG3")].copy()
    assert len(q)==201*9
    # Complete target conditional composition on both components required.
    rows=[];fail=[]
    for k,g in q.groupby(KEY,sort=True):
        assert set(g.category)==CATS
        if not np.isfinite(g[["native_frequency","introduced_frequency","introduced_frequency_given_shared","introduced_frequency_given_excess"]].to_numpy(float)).all():
            fail.append(dict(zip(KEY,k),status="undefined_conditional"));continue
        rows.append(dict(zip(KEY,k),**one(g)))
    w=pd.DataFrame(rows); assert len(w)+len(fail)==201*3
    sums=[]
    for k,g in w.groupby(["species","comparison","trait"],sort=True):
        a=g.increased_set_excess_minus_shared
        sums.append(dict(zip(["species","comparison","trait"],k),regions=len(g),
            increased_set_more_in_excess=int((a>TOL).sum()),less_in_excess=int((a< -TOL).sum()),ties=int((abs(a)<=TOL).sum()),
            mean_increased_set_excess_minus_shared=float(a.mean()),median_increased_set_excess_minus_shared=float(a.median()),
            mean_frequency_TV=float(g.frequency_TV.mean()),mean_excess_shared_TV=float(g.excess_shared_TV.mean()),
            rho_frequency_TV_vs_excess_shared_TV=rho(g.frequency_TV,g.excess_shared_TV),
            rho_frequency_TV_vs_alignment=rho(g.frequency_TV,a)))
    c=[]
    for k,g in q.groupby(["species","comparison","trait","category"],sort=True):
        a=g.frequency_delta.to_numpy(float);b=g.introduced_excess_minus_shared.to_numpy(float)
        ok=np.isfinite(a)&np.isfinite(b);a=a[ok];b=b[ok];u=sign(a);v=sign(b)
        z=dict(zip(["species","comparison","trait","category"],k),regions=len(g),valid=int(ok.sum()),
               rho_frequency_delta_vs_excess_enrichment=rho(a,b),
               mean_frequency_delta=float(a.mean()),mean_excess_minus_shared=float(b.mean()))
        for aa,name in ((-1,"decrease"),(0,"tie"),(1,"increase")):
            for bb,lab in ((-1,"depleted"),(0,"neutral"),(1,"enriched")):
                z[name+"_"+lab]=int(((u==aa)&(v==bb)).sum())
        assert sum(z[a+"_"+b] for a in ("decrease","tie","increase") for b in ("depleted","neutral","enriched"))==len(u)
        c.append(z)
    out.mkdir(parents=True,exist_ok=False)
    for name,obj in (("group_alignment",w),("undefined_groups",pd.DataFrame(fail,columns=KEY+["status"])),("trait_summary",pd.DataFrame(sums)),("category_summary",pd.DataFrame(c))):
        obj.to_csv(out/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source_SHA256=SHA,source_records=161089,regional_groups=201,
        trait_groups=len(w),undefined_trait_groups=len(fail),category_rows=len(c),trait_summary_rows=len(sums),
        annual_only=True,record_only=True,no_new_fit=True,no_pvalues=True,aggregate_only=True,
        historical_eligibility_inherited=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("ALIGN_RECEIPT",json.dumps(rec),flush=True)
    for row in sums:print("ALIGN_TRAIT",json.dumps(row,allow_nan=False),flush=True)
    for row in c:print("ALIGN_CATEGORY",json.dumps(row,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--archive",type=Path);p.add_argument("--out",type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:main(a.archive,a.out)
