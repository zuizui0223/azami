"""Reconstruct all model scores from aggregate cell masses, without raw observations.
Run: python -m analysis.v5.audit_part2_soil_habitat_aggregate FOREST.zip JOINT.zip OUTPUT
Only aggregate artifacts are accepted. No network access.
"""
import argparse,hashlib,io,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

KEY=["species","comparison","scale","region","continent","background","weight","adjustment","panel","outcome","parent"]
TOL=1e-9

def load(path,kind):
    with ZipFile(path) as z:
        assert z.testzip() is None
        assert len(z.namelist())==len(set(z.namelist()))
        files={Path(n).name:n for n in z.namelist() if not n.endswith("/")}
        assert len(files)==len([n for n in z.namelist() if not n.endswith("/")])
        rec=json.loads(z.read(files["receipt.json"]))
        assert rec["aggregate_only"] and rec["source"]==161089
        assert rec["status"]==("COMPLETE_FOREST_EDGE_CONTEXT" if kind=="forest" else "COMPLETE_JOINT_SOIL_HABITAT")
        assert not rec["area_opportunity_tested"] and not rec["competition_measured"]
        tabs={}
        for k,n in rec["rows"].items():
            t=pd.read_csv(io.BytesIO(z.read(files[k+".csv"])),dtype={"region":str,"continent":str},float_precision="round_trip")
            assert len(t)==n and not set(t)&{"obs_id","user_id","latitude","longitude","observed_on"}
            tabs[k]=t
        assert rec["rows"]["replay"]==16 and rec["rows"]["D1_replay"]==8
        assert rec["rows"]["contrast" if kind=="forest" else "scores"]==(768 if kind=="forest" else 512)
    return tabs,{"sha256":hashlib.sha256(Path(path).read_bytes()).hexdigest(),"rows":rec["rows"]}

def chk(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=0)

def tv(a,b):return .5*np.abs(a-b).sum(axis=-1)

def fine_arrays(c,kind):
    if kind=="forest":
        p=c.reference_mass.to_numpy();q=c.target_mass.to_numpy()
        a=c[["native_"+v for v in ("low","middle","high")]].to_numpy()
        b=c[["target_"+v for v in ("low","middle","high")]].to_numpy()
        nu=c.reference_observers.to_numpy();iu=c.target_observers.to_numpy()
        status=c.status.eq("supported").to_numpy()
    else:
        p=c.native_mass.to_numpy();q=c.target_mass.to_numpy()
        a=c[[f"native_joint_{i}" for i in range(3)]].to_numpy()
        b=c[[f"target_joint_{i}" for i in range(3)]].to_numpy()
        nu=c.native_observers.to_numpy();iu=c.target_observers.to_numpy()
        assert c.supported.isin([True,False]).all()
        status=c.supported.to_numpy(bool)
    assert (a>=0).all() and (b>=0).all()
    chk([p.sum(),q.sum()],[1,1]);chk(a.sum(1),p);chk(b.sum(1),q)
    ok=(nu>=10)&(iu>=10)&~c.cell.str.contains("UNKNOWN").to_numpy()
    np.testing.assert_array_equal(status,ok)
    sh=np.minimum(p,q)*ok
    chk(sh,c.shared_mass)
    return p,q,a,b,ok,sh

def model_preds(c,p,a,kind):
    if kind=="forest":
        parent=c.str.rsplit(":",n=1).str[0]
        keys={"M0":parent,"MH":c}
    else:
        part=c.str.split("|",regex=False,expand=True);assert part.shape[1]==3
        keys={"M0":part[0],"MS":part[0]+"|"+part[1],"MH":part[0]+"|"+part[2],"MSH":c}
    pred={}
    for name,key in keys.items():
        k=key.to_numpy()
        x=np.zeros_like(a)
        for v in np.unique(k):
            g=k==v;x[g]=a[g].sum(0)/p[g].sum()
        chk(x.sum(1),np.ones(len(x)));pred[name]=x
    return pred

def audit(c,s,kind):
    p,q,a,b,ok,sh=fine_arrays(c,kind)
    alpha=sh.sum();ret=q[ok].sum()
    chk(alpha,s.shared_mass);chk(ret,s.supported_target_mass if kind=="forest" else s.target_retained)
    if kind=="joint":
        chk(p[ok].sum(),s.native_retained);assert ok.sum()==s.eligible_cells and len(ok)==s.total_cells
    if alpha<=1e-12:
        assert s.status=="no_common_support";return []
    assert s.status=="descriptive"
    pp,qq,aa,bb=p[ok],q[ok],a[ok],b[ok]
    actual=bb/qq[:,None];preds=model_preds(c.loc[ok,"cell"],pp,aa,kind)
    chk(preds["MH" if kind=="forest" else "MSH"],aa/pp[:,None])
    rows=[]
    for weight,w in (("shared",sh[ok]/alpha),("target",qq/ret)):
        target=w@actual
        vals={}
        for name,pr in preds.items():
            diff=target-w@pr
            marg=tv(target,w@pr);cond=w@tv(actual,pr)
            assert marg<=cond+TOL
            vals[name]=(marg,cond)
            if kind=="forest":
                if weight=="shared":
                    pre="parent" if name=="M0" else "child"
                    chk(marg,s[pre+"_marginal_TV"]);chk(cond,s[pre+"_conditional_TV"])
                    chk(diff,[s[pre+"_residual_"+v] for v in ("low","middle","high")])
            else:
                pre=weight+"_"+name
                chk(marg,s[pre+"_marginal_TV"]);chk(cond,s[pre+"_conditional_TV"])
                chk(diff,[s[pre+f"_residual_{i}"] for i in range(3)])
                if weight=="target":
                    known=qq@pr;truth=b.sum(0);miss=1-ret
                    lo=np.maximum(known-truth,0).sum();hi=max(tv(known+miss*v,truth) for v in np.eye(3))
                    chk([lo,hi,ret*cond,min(1.,ret*cond+miss)],
                        [s[name+"_full_marginal_lo"],s[name+"_full_marginal_hi"],s[name+"_full_conditional_lo"],s[name+"_full_conditional_hi"]])
        final="MH" if kind=="forest" else "MSH"
        for i,metric in enumerate(("marginal","conditional")):
            baseline=vals["M0"][i];end=vals[final][i]
            gain=baseline-end
            row=dict(weighting=weight,metric=metric,shared_mass=alpha,target_retained=ret,baseline_TV=baseline,final_TV=end,gain=gain,
                     relative_gain=gain/baseline if baseline>1e-12 else np.nan)
            if kind=="forest":
                if weight=="shared":chk(gain,s[metric+"_TV_gain"])
            else:
                pre=weight+"_"+metric
                soil=vals["MS"][i];hab=vals["MH"][i]
                sg=.5*((baseline-soil)+(hab-end));hg=.5*((baseline-hab)+(soil-end))
                chk([gain,baseline-soil,baseline-hab,hab-end,soil-end,sg,hg,baseline-soil-hab+end],
                    [s[pre+"_"+v] for v in ("joint_gain","soil_single","habitat_single","soil_after_habitat","habitat_after_soil","soil_shapley","habitat_shapley","redundancy")])
                row.update(soil_gain=sg,habitat_gain=hg,soil_after_habitat=hab-end,habitat_after_soil=soil-end)
                row["full_gain_lower"]=s["full_"+metric+"_joint_lo"];row["full_gain_upper"]=s["full_"+metric+"_joint_hi"]
            rows.append(row)
    return rows

def run(path,kind):
    tabs,rec=load(path,kind);cells=tabs["cell"];scores=tabs["contrast" if kind=="forest" else "scores"]
    assert set(KEY)<=set(cells) and set(KEY)<=set(scores)
    assert not scores.duplicated(KEY).any() and not cells.duplicated(KEY+["cell"]).any()
    si=scores.set_index(KEY)
    results=[];seen=set()
    for key,g in cells.groupby(KEY,sort=True,dropna=False):
        s=si.loc[key];seen.add(key)
        for row in audit(g,s,kind):results.append(dict(kind=kind,**dict(zip(KEY,key)),**row))
    assert len(seen)==len(scores)
    if kind=="forest":
        tr=tabs["transport"].set_index(KEY+["level"]);assert tr.index.is_unique
        for key,g in cells.groupby(KEY,sort=True,dropna=False):
            p,q,a,b,ok,sh=fine_arrays(g,kind);ret=q[ok].sum()
            known=q[ok]@(a[ok]/p[ok,None])
            for j,lev in enumerate(("low","middle","high")):
                s=tr.loc[key+(lev,)]
                chk([ret,known[j],known[j]+1-ret,b[:,j].sum()-known[j]-(1-ret),b[:,j].sum()-known[j]],
                    [s.supported_target_mass,s.predicted_lower,s.predicted_upper,s.residual_lower,s.residual_upper])
    return pd.DataFrame(results),rec

def main():
    p=argparse.ArgumentParser();p.add_argument("forest");p.add_argument("joint");p.add_argument("out");a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=False)
    f,fr=run(a.forest,"forest");j,jr=run(a.joint,"joint")
    d=pd.concat([f,j],ignore_index=True);d.to_csv(out/"verified_scores.csv",index=False)
    main=d[(d.panel=="all_years")&(d.scale=="habitat_3x3")&(d.adjustment=="common_availability")&
           (d.parent.isin(["biome","biome_BIO4"]))]
    records=[]
    for key,g in main.groupby(["kind","species","outcome","weighting","metric"],sort=True):
        r=dict(zip(["kind","species","outcome","weighting","metric"],key))
        r.update(n=len(g),improved=int((g.gain>1e-12).sum()),retained_min=g.target_retained.min(),retained_max=g.target_retained.max(),
                 gain_min=g.gain.min(),gain_max=g.gain.max(),relative_gain_min=g.relative_gain.min(),relative_gain_max=g.relative_gain.max())
        records.append(r)
    pd.DataFrame(records).to_csv(out/"primary_summary.csv",index=False)
    (out/"receipt.json").write_text(json.dumps(dict(status="aggregate_replay_pass",forest=fr,joint=jr,verified_rows=len(d),
         primary_rows=len(main),tolerance=TOL,raw_records_reestimated=False),indent=2)+"\n")

if __name__=="__main__":main()
