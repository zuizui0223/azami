"""One-degree historical R2 inference on fixed old and exactly matched cohorts.
No change to measurement of orientation/chroma, original draw schedule, model,
or pointwise CI rule. No new taxa admitted; no outcome-dependent choices.
"""
import gc,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from axis_r2 import calculate,P
from axis_join import pair,read_axis

def main():
    root=Path("work/bio18_geo/private")
    source=root/"decoded/observations.csv.gz"
    d,_=P.load_source(source,source.parent/"measurement_receipt.json",P.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,dtype={"obs_id":str},usecols=["obs_id","accepted_key","taxon_name"],low_memory=False)
    old,new,coverage=pair(d,raw.loc[d.index,"obs_id"],read_axis(root/"axis"))
    assert (len(old),len(new))==(157493,157493)
    m=pd.read_csv(P.S.MAP)
    assert len(m)==174 and m.species.is_unique
    mp=dict(zip(m.species,m.scheme+":"+m.section))
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    panels={}
    for mode,data in [("historical_full",d),("legacy_matched",old),("axis_only_matched",new)]:
        panels[mode]=calculate(data,raw,mp,1,mode)
    a,La,ta,lab,ca=panels["legacy_matched"]
    b,Lb,tb,lb,cb=panels["axis_only_matched"]
    assert ca.equals(cb) and np.array_equal(lab,lb)
    assert (len(lab),len(ca),int(ca.n_photos.sum()))==(63,7112,153527)
    np.testing.assert_allclose(a[:,:2],b[:,:2],atol=1e-10,rtol=1e-9)
    for x,y in zip(ta,tb,strict=True):
        np.testing.assert_array_equal(x["x"],y["x"])
        np.testing.assert_array_equal(x["geo"],y["geo"])
        np.testing.assert_array_equal(x["y"][:,:2],y["y"][:,:2])
    for x,y in zip(La,Lb,strict=True):np.testing.assert_array_equal(x,y)
    rows=[]
    for mode,(beta,L,taxa,sections,cells) in panels.items():
        for k,trait in enumerate(P.TRAITS):
            if mode=="axis_only_matched" and trait!="outline":
                prior=[r for r in rows if r["cohort"]=="legacy_matched" and r["trait"]==trait]
                assert len(prior)==5
                rows.extend([dict(r,cohort=mode) for r in prior])
                continue
            seed=20261208+10000*k
            T=P.H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa],sections,seed,P.H.M)
            theta,det,diag,variances,scale=P.H.estimate(T,True)
            good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
            assert good,(mode,trait,diag)
            cv,_=P.projection_cov(T,L,theta,det["nugget"],seed)
            se=np.sqrt(np.maximum(np.diag(cv),0))
            for j,axis in enumerate(P.B.AXES):
                bb=float(beta[j,k]);ss=float(se[j]);delta=norm.ppf(.975)*ss
                rows.append(dict(cohort=mode,trait=trait,axis=axis,beta=bb,se=ss,lo=bb-delta,hi=bb+delta,
                  p=2*norm.sf(abs(bb/ss)) if ss>0 else np.nan,pointwise_excludes_zero=bool(abs(bb)>delta),
                  taxa=len(taxa),cells=len(cells),records=int(cells.n_photos.sum())))
            del T
            gc.collect()
    tab=pd.DataFrame(rows)
    assert len(tab)==45
    tab.to_csv(out/"r2_axis_only_pointwise_1deg.csv",index=False)
    (out/"coverage.json").write_text(json.dumps(coverage)+"\n")
    print("R2_POINTWISE_1DEG",tab.to_csv(index=False),flush=True)
    print("PASS fixed cohort and shared trait values, projection and covariance",flush=True)
if __name__=="__main__":main()
