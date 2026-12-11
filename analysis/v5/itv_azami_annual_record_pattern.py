"""Annual, full-record, exploratory focal-thistle pattern audit.
Use archived aggregates only. No new source eligibility or statistical inference.
"""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

KEY=["species","comparison","scale","region","continent"]
SHA={"A":"ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f",
     "J":"ae5525166c3ffd2b64200ba7ba9014a644d5f1ad3cfbdc1b598a215e07597b86",
     "T":"a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"}
TOL=1e-9

def load(path,kind,files):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA[kind]
    with ZipFile(path) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE"
        data=[pd.read_csv(z.open(f),dtype={"region":str,"continent":str}) for f in files]
    for d in data:
        assert not set(d)&{"obs_id","user_id","latitude","longitude","siteid"}
    return r,data

def analyze(a,s,j,t):
    assert len(s)==297 and not s.duplicated(KEY).any()
    assert len(a)==2013 and not a.duplicated(KEY+["weight","space"]).any()
    assert len(j)==5160 and not j.duplicated(KEY+["weight","replicate","domain","bandwidth"]).any()
    assert len(t)==61920 and not t.duplicated(KEY+["weight","domain","endpoint","floor","functional"]).any()
    # All available full-record annual/trait pairs, not only depth16 eligible groups.
    x=a.loc[a.weight.eq("record")&a.space.isin(["annual3","trait3"])&a.status.eq("descriptive")]
    np.testing.assert_allclose(x.TV+x.overlap,1.,atol=TOL)
    w=x.pivot(index=KEY,columns="space",values="overlap").dropna().reset_index()
    w=w.merge(s[KEY+["reference_records","target_records","depth16_eligible"]],on=KEY,validate="one_to_one")
    w["trait_minus_climate"]=w.trait3-w.annual3
    w["trait_gt_climate"]=w.trait_minus_climate>0
    assert len(w)>215
    # Gate accounting explicitly distinguishes original observer support from current weight.
    eligible=s[KEY+["reference_records","target_records","eligible","depth16_eligible"]].copy()
    eligible["records20_only"]=(eligible.reference_records>=20)&(eligible.target_records>=20)
    eligible["available_annual_trait_pair"]=pd.MultiIndex.from_frame(eligible[KEY]).isin(pd.MultiIndex.from_frame(w[KEY]))
    cov=[];ag=[]
    for k,g in eligible.groupby(["species","comparison","scale"],sort=True):
        cov.append(dict(zip(["species","comparison","scale"],k),all_groups=len(g),
            records20_only=int(g.records20_only.sum()),archived_eligible=int(g.eligible.sum()),
            archived_depth16=int(g.depth16_eligible.sum()),available_pairs=int(g.available_annual_trait_pair.sum()),
            records20_missing_pairs=int((g.records20_only&~g.available_annual_trait_pair).sum())))
    for k,g in w.groupby(["species","comparison","scale"],sort=True):
        ag.append(dict(zip(["species","comparison","scale"],k),groups=len(g),
            groups_without_depth16=int((~g.depth16_eligible).sum()),
            climate_overlap=float(g.annual3.mean()),trait_overlap=float(g.trait3.mean()),
            overlap_gap=float(g.trait_minus_climate.mean()),positive=int(g.trait_gt_climate.sum()),
            min_gap=float(g.trait_minus_climate.min()),max_gap=float(g.trait_minus_climate.max())))
    # Fixed primary JTNM representation, annual only, full records.
    v=j.loc[j.weight.eq("record")&j.domain.eq("annual3")&j.bandwidth.eq(.6)].copy()
    assert len(v)==215 and v.replicate.eq(-1).all()
    np.testing.assert_allclose(v.joint_JS_bits,v.climate_JS_bits+v.trait_given_climate_JS_bits,atol=TOL)
    np.testing.assert_allclose(v.joint_JS_bits,v.trait_JS_bits+v.climate_given_trait_JS_bits,atol=TOL)
    assert v.IPF_status.ne("nonconverged").all()
    v["conditional_asymmetry"]=v.trait_matched_mean_conditional_climate_TV-v.climate_matched_mean_conditional_trait_TV
    v["climate_JS_share"]=v.climate_JS_bits/v.joint_JS_bits
    js=[]
    for k,g in v.groupby(["species","comparison","scale"],sort=True):
        row=dict(zip(["species","comparison","scale"],k),groups=len(g),positive_asymmetry=int((g.conditional_asymmetry>0).sum()),
                 extreme=int(g.IPF_status.eq("extreme_reweight").sum()))
        for c in ["reference_ITV_trace","target_ITV_trace","reference_climate_trace","target_climate_trace",
                  "trait_matched_mean_conditional_climate_TV","climate_matched_mean_conditional_trait_TV",
                  "conditional_asymmetry","balanced_joint_TV","reference_MI_bits","target_MI_bits","climate_JS_share"]:
            row[c]=float(g[c].mean())
        js.append(row)
    # Keep all six predeclared tail events; compare full, shared, excess. No dates or observer weights.
    u=t.loc[t.weight.eq("record")&t.domain.eq("annual3")&t.floor.eq("represented")&
            t.functional.isin(["full","shared_mass","excess_mass"])].copy()
    assert len(u)==215*6*3 and not u.duplicated(KEY+["endpoint","functional"]).any()
    c=u.pivot(index=KEY+["endpoint"],columns="functional",values=["actual","predicted_lower","predicted_upper","residual_lower","residual_upper","alpha","reference_full"]).reset_index()
    q=c[KEY+["endpoint"]].copy()
    q.columns=KEY+["endpoint"]
    # Components normalized only when positive. Retain invalid groups in full summary.
    alpha=c["alpha","full"].to_numpy(float)
    np.testing.assert_allclose(c["actual","full"],c["actual","shared_mass"]+c["actual","excess_mass"],atol=TOL)
    q["native_frequency"]=c["reference_full","full"].to_numpy(float)
    q["target_frequency"]=c["actual","full"].to_numpy(float)
    q["frequency_diff"]=q.target_frequency-q.native_frequency
    for f,den in [("full",np.ones(len(c))),("shared_mass",alpha),("excess_mass",1-alpha)]:
        for name in ["actual","predicted_lower","predicted_upper","residual_lower","residual_upper"]:
            val=c[name,f].to_numpy(float)
            q[f+"_"+name]=np.divide(val,den,out=np.full(len(c),np.nan),where=den>TOL)
    q["opposing"]=(q.shared_mass_residual_lower>TOL)&(q.excess_mass_residual_upper< -TOL)
    q["opposing_reverse"]=(q.shared_mass_residual_upper< -TOL)&(q.excess_mass_residual_lower>TOL)
    ts=[]
    for k,g in q.groupby(["species","comparison","scale","endpoint"],sort=True):
        row=dict(zip(["species","comparison","scale","endpoint"],k),groups=len(g),
                 positive_freq=int((g.frequency_diff>0).sum()),negative_freq=int((g.frequency_diff<0).sum()),
                 opposing=int(g.opposing.sum()),opposing_reverse=int(g.opposing_reverse.sum()))
        for col in ["native_frequency","target_frequency","frequency_diff","full_residual_lower","full_residual_upper",
                    "shared_mass_actual","shared_mass_predicted_lower","shared_mass_predicted_upper",
                    "excess_mass_actual","excess_mass_predicted_lower","excess_mass_predicted_upper"]:
            row[col]=float(g[col].mean())
        ts.append(row)
    return {"support":pd.DataFrame(cov),"overlap_groups":w,"overlap_summary":pd.DataFrame(ag),
            "joint_summary":pd.DataFrame(js),"tail_summary":pd.DataFrame(ts)}

def main(root,out):
    ar,(a,s)=load(root/"A.zip","A",["comparison.csv","support.csv"])
    jr,(j,)=load(root/"J.zip","J",["metrics.csv"])
    tr,(t,)=load(root/"T.zip","T",["effects.csv"])
    assert ar["cohort"]==jr["source"]==tr["source"]==161089
    res=analyze(a,s,j,t)
    out.mkdir(parents=True,exist_ok=False)
    for name,d in res.items():d.to_csv(out/(name+".csv"),index=False)
    receipt=dict(status="COMPLETE",source_records=161089,annual_only=True,record_only=True,
      actual_observer_free_eligibility=False,source_cohort_unchanged=True,source_sha256=SHA,
      overlap_groups=len(res["overlap_groups"]),rows={k:len(v) for k,v in res.items()},
      no_new_fit=True,aggregate_only=True)
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("ANNUAL_RECORD_RECEIPT",json.dumps(receipt),flush=True)
    for name in ("support","overlap_summary","joint_summary","tail_summary"):
        d=res[name];d=d.loc[d.scale.isin(["all","TDWG3"])]
        for _,r in d.iterrows():print("ANNUAL_"+name.upper(),r.to_json(),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.root,a.out)
