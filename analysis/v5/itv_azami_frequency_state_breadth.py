"""Annual record-only frequency and hard-state climate breadth: aggregate audit."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SHA="678661afa97d0eae362dcc216ca4bb5e3afe7644c999cf33e0eb31c79cf42e94"
KEY=["species","comparison","scale","region","continent","background","weight","adjustment","subset"]
TOL=1e-9
JOINT="chroma+angle+outline"
SUBS={"chroma":3,"angle":3,"outline":3,"chroma+angle":9,
      "chroma+outline":9,"angle+outline":9,JOINT:27}
DIR=("decrease","unchanged","increase")

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=TOL)
def direction(a):
    return np.where(a>TOL,"increase",np.where(a< -TOL,"decrease","unchanged"))
def rho(a,b):
    if len(a)<3 or len(np.unique(a))<2 or len(np.unique(b))<2:return None
    return float(spearmanr(a,b).statistic)
def describe(g):
    row=dict(states=len(g),frequency_increase=int((g.frequency_direction=="increase").sum()),
        frequency_decrease=int((g.frequency_direction=="decrease").sum()),
        breadth_increase=int((g.breadth_direction=="increase").sum()),
        breadth_decrease=int((g.breadth_direction=="decrease").sum()),
        rho_frequency_delta_breadth_delta=rho(g.frequency_delta,g.breadth_delta),
        rho_frequency_delta_breadth_ratio=rho(g.frequency_delta,g.breadth_ratio),
        rho_frequency_delta_conditional_TV=rho(g.frequency_delta,g.conditional_TV),
        frequency_TV=float(.5*abs(g.frequency_delta).sum()),
        min_breadth_ratio=float(g.breadth_ratio.min()),max_breadth_ratio=float(g.breadth_ratio.max()),
        reference_mass_broadening=float(g.loc[g.breadth_direction=="increase","reference_mass"].sum()),
        target_mass_broadening=float(g.loc[g.breadth_direction=="increase","target_mass"].sum()),
        common_mass_broadening=float(g.loc[g.breadth_direction=="increase","common_weight"].sum()),
        common_weighted_breadth_delta=float(g.common_weight@g.breadth_delta))
    for s in DIR:
        h=g.loc[g.frequency_direction==s];w=float(h.common_weight.sum())
        row.update({s+"_n":len(h),s+"_breadth_increase":int((h.breadth_direction=="increase").sum()),
            s+"_reference_mass":float(h.reference_mass.sum()),s+"_target_mass":float(h.target_mass.sum()),
            s+"_median_breadth_ratio":float(h.breadth_ratio.median()) if len(h) else None,
            s+"_min_breadth_ratio":float(h.breadth_ratio.min()) if len(h) else None,
            s+"_max_breadth_ratio":float(h.breadth_ratio.max()) if len(h) else None,
            s+"_common_mean_delta":float(h.common_weight@h.breadth_delta/w) if w>TOL else None})
    return row

def selftest():
    d=pd.DataFrame({"reference_mass":[.2,.6,.2],"target_mass":[.1,.6,.3],
      "reference_climate_breadth":[1.,2.,3.],"target_climate_breadth":[2.,3.,4.],
      "conditional_TV":[.1,.2,.3]})
    d["frequency_delta"]=d.target_mass-d.reference_mass
    d["breadth_delta"]=d.target_climate_breadth-d.reference_climate_breadth
    d["breadth_ratio"]=d.target_climate_breadth/d.reference_climate_breadth
    d["frequency_direction"]=direction(d.frequency_delta);d["breadth_direction"]=direction(d.breadth_delta)
    m=np.minimum(d.reference_mass,d.target_mass);d["common_weight"]=m/m.sum()
    r=describe(d)
    assert r["breadth_increase"]==3 and r["decrease_breadth_increase"]==1 and r["increase_breadth_increase"]==1
    close([r["frequency_TV"],r["common_weighted_breadth_delta"]],[.1,1])
    print("PASS frequency-declining and increasing states can both broaden",flush=True)

def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None and len(z.namelist())==4
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE" and r["source"]==161089 and r["state_rows"]==2016 and r["metric_rows"]==224
        d=pd.read_csv(z.open("states.csv"),dtype={"region":str,"continent":str})
        m=pd.read_csv(z.open("metrics.csv"),dtype={"region":str,"continent":str})
    assert len(d)==2016 and len(m)==224
    assert not d.duplicated(KEY+["state"]).any() and not m.duplicated(KEY).any()
    a=d.loc[d.comparison.eq("introduced_vs_native")&d.scale.eq("all")&d.weight.eq("record")].copy()
    assert len(a)==504 and set(a.subset)==set(SUBS) and a.both_ESS8.all()
    assert np.isfinite(a[["reference_mass","target_mass","common_weight","reference_climate_breadth",
        "target_climate_breadth","conditional_TV","conditional_breadth_delta"]]).all().all()
    assert (a.reference_climate_breadth>0).all() and (a.target_climate_breadth>0).all()
    a["frequency_delta"]=a.target_mass-a.reference_mass
    a["breadth_delta"]=a.target_climate_breadth-a.reference_climate_breadth
    a["breadth_ratio"]=a.target_climate_breadth/a.reference_climate_breadth
    a["frequency_direction"]=direction(a.frequency_delta);a["breadth_direction"]=direction(a.breadth_delta)
    close(a.breadth_delta,a.conditional_breadth_delta)
    lookup=m.set_index(KEY)
    rows=[];cross=[]
    for k,g in a.groupby(KEY,sort=True):
        meta=dict(zip(KEY,k));assert len(g)==SUBS[meta["subset"]]
        close(g.reference_mass.sum(),1);close(g.target_mass.sum(),1)
        close(g.frequency_delta.sum(),0)
        common=np.minimum(g.reference_mass,g.target_mass)
        close(g.common_weight,common/common.sum())
        row=describe(g);old=lookup.loc[k]
        close(row["frequency_TV"],old.trait_TV)
        close(row["common_weighted_breadth_delta"],old.common_mean_conditional_breadth_delta)
        # Positive state mass exact, except negligible numerical-zero tolerance.
        close(row["common_mass_broadening"],old.common_weight_positive)
        rows.append(dict(**meta,**row))
        for f in DIR:
            for b in DIR:
                h=g.loc[g.frequency_direction.eq(f)&g.breadth_direction.eq(b)]
                cross.append(dict(**meta,frequency_direction=f,breadth_direction=b,states=len(h),
                    reference_mass=float(h.reference_mass.sum()),target_mass=float(h.target_mass.sum()),
                    common_weight=float(h.common_weight.sum())))
    s=pd.DataFrame(rows);c=pd.DataFrame(cross)
    assert len(s)==56 and len(c)==504
    for _,g in c.groupby(KEY):
        close(g.reference_mass.sum(),1);close(g.target_mass.sum(),1);close(g.common_weight.sum(),1)
    out.mkdir(parents=True,exist_ok=False)
    for name,v in (("states",a),("summary",s),("cross_table",c)):
        v.to_csv(out/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source_sha256=SHA,source_records=161089,
             states=len(a),summary_rows=len(s),cross_rows=len(c),annual_only=True,record_only=True,
             no_new_fit=True,no_pvalues=True,aggregate_only=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("STATE_BREADTH_RECEIPT",json.dumps(rec),flush=True)
    for r in rows:
        if r["subset"]==JOINT:print("STATE_BREADTH_JOINT",json.dumps(r,allow_nan=False),flush=True)
    cols=["species","background","adjustment","subset","state","reference_mass","target_mass",
          "frequency_delta","reference_climate_breadth","target_climate_breadth","breadth_delta",
          "breadth_ratio","conditional_TV"]
    for _,v in a.loc[a.subset.isin(["chroma","angle","outline"]),cols].iterrows():
        print("STATE_BREADTH_SINGLE",v.to_json(),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--archive",type=Path);p.add_argument("--out",type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:main(a.archive,a.out)
