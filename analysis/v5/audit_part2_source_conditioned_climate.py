"""Aggregate audit of PR245; no raw observations or refitting."""
from pathlib import Path
import argparse,hashlib,zipfile,json
import numpy as np
import pandas as pd
SHA=("2d62813143d73e7cba393134593ea991f3ba90768899b677fab57bca747a42b7",
     "a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3",
     "02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2")
TOL=1e-8
def read(path,sha,*names):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        return [pd.read_csv(z.open(n+".csv"),dtype={"region":str,"continent":str}) for n in names]
def main(paths,out):
    d,s,p=read(paths[0],SHA[0],"regional","summary","source_priors")
    old,=read(paths[1],SHA[1],"effects")
    r,=read(paths[2],SHA[2],"regional")
    k=["species","comparison","scale","region","continent","weight","domain","endpoint","floor","functional"]
    sk=["scenario","weight","domain","endpoint","floor","functional"]
    assert len(d)==114816 and len(s)==2496 and len(p)==156
    assert not d.duplicated(k+["scenario"]).any() and not s.duplicated(sk).any()
    assert d.region.nunique()==46 and d.scenario.nunique()==13
    assert np.isfinite(d.select_dtypes(include=np.number)).all().all()
    cols=["alpha","reference_full","reference_shared_mass","target_full","target_shared_mass","target_excess_mass","actual","supported_full_mass","supported_shared_mass","supported_excess_mass","predicted_lower","predicted_upper","residual_lower","residual_upper","width"]
    z=d.groupby(sk,sort=True)
    assert z.size().eq(46).all()
    ss=s.set_index(sk).sort_index()
    np.testing.assert_allclose(z[cols].mean(),ss[cols],atol=1e-12,rtol=0)
    np.testing.assert_array_equal(z.residual_upper.apply(lambda a:(a<-TOL).sum()),ss.negative)
    np.testing.assert_array_equal(z.residual_lower.apply(lambda a:(a>TOL).sum()),ss.positive)
    for c in ("alpha","actual","target_full","target_shared_mass","target_excess_mass"):
        assert (d.groupby(k)[c].max()-d.groupby(k)[c].min()).abs().max()==0
    assert (d.predicted_lower<=d.predicted_upper+TOL).all()
    for lhs,rhs in ((d.width,d.predicted_upper-d.predicted_lower),(d.residual_lower,d.actual-d.predicted_upper),(d.residual_upper,d.actual-d.predicted_lower),(d.target_full,d.target_shared_mass+d.target_excess_mass)):
        np.testing.assert_allclose(lhs,rhs,atol=1e-12,rtol=0)
    b=d[d.scenario=="all_native_pooled"].merge(old,on=k,suffixes=("","_old"),validate="one_to_one")
    assert len(b)==8832
    e243=max(float(abs(b[c]-b[c+"_old"]).max()) for c in cols)
    assert e243<TOL
    k2=["species","comparison","scale","region","continent","weight","endpoint"]
    a=b[(b.domain=="annual3")&(b.floor=="represented")&(b.functional=="full")].merge(r[k2+["target"]],on=k2,validate="one_to_one")
    assert len(a)==552
    e234=float(abs(a.target_full-a.target).max());assert e234<TOL
    a=d[["scenario","weight","endpoint","reference_full"]].drop_duplicates().merge(p,on=["scenario","weight","endpoint"],validate="one_to_one")
    assert len(a)==156 and abs(a.reference_full-a.source_probability).max()<TOL
    # All three middle categories, same missing mass (cannot count it twice).
    key=["scenario","weight","domain","floor","functional","region"]
    x=d[d.functional=="full"]
    middles=[]
    for t in ("chroma","angle","outline"):
        a=x[x.endpoint=="low_"+t].merge(x[x.endpoint=="high_"+t],on=key,suffixes=("_l","_h"),validate="one_to_one")
        assert len(a)==4784
        np.testing.assert_allclose(a.supported_full_mass_l,a.supported_full_mass_h,atol=TOL)
        m=a[key].copy();m["endpoint"]="middle_"+t
        m["actual"]=1-a.actual_l-a.actual_h
        m["predicted_lower"]=a.supported_full_mass_l-a.predicted_lower_l-a.predicted_lower_h
        m["predicted_upper"]=1-a.predicted_lower_l-a.predicted_lower_h
        m["residual_lower"]=m.actual-m.predicted_upper;m["residual_upper"]=m.actual-m.predicted_lower
        assert (m.predicted_lower>=-TOL).all() and (m.predicted_upper<=1+TOL).all()
        assert (m.predicted_lower<=m.predicted_upper+TOL).all()
        np.testing.assert_allclose(m.residual_lower,-a.residual_upper_l-a.residual_upper_h,atol=TOL)
        middles.append(m)
    middle=pd.concat(middles,ignore_index=True)
    r=pd.concat([x[middle.columns],middle],ignore_index=True)
    keys=key[:-1]+["endpoint"]
    g=r.groupby(keys,sort=True)
    assert g.size().eq(46).all()
    values=["actual","predicted_lower","predicted_upper","residual_lower","residual_upper"]
    mean=g[values].mean().reset_index()
    loo=r.merge(g[["residual_lower","residual_upper"]].sum().reset_index(),on=keys,suffixes=("","_sum"),validate="many_to_one")
    loo["loo_lower"]=(loo.residual_lower_sum-loo.residual_lower)/45
    loo["loo_upper"]=(loo.residual_upper_sum-loo.residual_upper)/45
    z=loo.groupby(keys).agg(loo_min_lower=("loo_lower","min"),loo_max_upper=("loo_upper","max")).reset_index()
    mean=mean.merge(z,on=keys,validate="one_to_one")
    c=mean.groupby(["domain","floor","endpoint","scenario"]).agg(lo=("residual_lower","min"),hi=("residual_upper","max"),loo_lo=("loo_min_lower","min"),loo_hi=("loo_max_upper","max")).reset_index()
    c=c.assign(negative=c.hi<-TOL,positive=c.lo>TOL,loo_negative=c.loo_hi<-TOL,loo_positive=c.loo_lo>TOL)
    counts=c.groupby(["domain","floor","endpoint"])[["negative","positive","loo_negative","loo_positive"]].sum().reset_index()
    out.mkdir(parents=True,exist_ok=True)
    for name,a in (("middle_regional",middle),("all_full_frequency_summary",mean),("scenario_sign_counts",counts)):
        a.to_csv(out/(name+".csv"),index=False)
    print(json.dumps(dict(status="PASS",PR243_replay=e243,PR234_replay=e234,middle_rows=len(middle),summary_rows=len(mean))))
    print(counts[counts.floor=="represented"].to_string(index=False))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("pr245");p.add_argument("pr243");p.add_argument("pr234")
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    main((a.pr245,a.pr243,a.pr234),a.out)
