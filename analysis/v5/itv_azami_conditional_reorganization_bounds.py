"""Post-hoc algebra on authenticated PR243 aggregate only, not a new fit."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

SHA="a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3"
KEY=["species","comparison","scale","region","continent"]
DRAW=KEY+["weight","replicate","domain","floor"]
TRAITS=("chroma","angle","outline")
ENDS=tuple(f"{s}_{t}" for s in ("low","high") for t in TRAITS)
FUN=("full","shared_mass","excess_mass","covariance")
TOL=1e-9

def dist0(lo,hi):
    return np.maximum(0.,np.maximum(lo,-hi))

def tail_bounds(ls,us,lx,ux):
    p=np.maximum(ls,0.)+np.maximum(lx,0.)
    n=np.maximum(-us,0.)+np.maximum(-ux,0.)
    return p,n,p+n,2*np.minimum(p,n)

def three_bound(ll,ul,lh,uh):
    # Middle-category signed residual is minus the sum of the two tails.
    return np.maximum.reduce([dist0(ll,ul),dist0(lh,uh),dist0(-ul-uh,-ll-lh)])

def same(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=0)

def selftest():
    p,n,absolute,cancel=tail_bounds(.02,.03,-.03,-.02)
    same([p,n,absolute,cancel],[.02,.02,.04,.04])
    states=np.indices((3,3,3)).reshape(3,-1).T
    rng=np.random.default_rng(2026121019)
    for _ in range(100):
        q=rng.dirichlet(np.ones(9))
        p0=rng.dirichlet(np.ones(9))
        m=np.minimum(q,p0);x=q-m
        a=rng.dirichlet(np.ones(27),size=9)
        b=rng.dirichlet(np.ones(27),size=9)
        ok=rng.random(9)>.3
        true=float(q@(.5*np.abs(b-a).sum(1)))
        bb=[]
        for w in (m,x,q):
            cb=[]
            for j in range(3):
                rr=[]
                for k in (0,2):
                    h=a[:,states[:,j]==k].sum(1)
                    v=b[:,states[:,j]==k].sum(1)
                    low=float(w@v-w[ok]@h[ok]-w[~ok].sum())
                    high=float(w@v-w[ok]@h[ok])
                    rr.append((low,high))
                cb.append(float(three_bound(*rr[0],*rr[1])))
            bb.append(max(cb))
        assert bb[0]+bb[1]<=true+TOL and bb[2]<=bb[0]+bb[1]+TOL
        h=a[:,states[:,0]==0].sum(1);v=b[:,states[:,0]==0].sum(1)
        delta=v-h
        r=[]
        for w in (m,x):
            r.extend([w@v-w[ok]@h[ok]-w[~ok].sum(),w@v-w[ok]@h[ok]])
        pos,neg,ab,ca=tail_bounds(*r)
        assert pos<=q@np.maximum(delta,0)+TOL
        assert neg<=q@np.maximum(-delta,0)+TOL
        assert ab<=q@abs(delta)+TOL and ca<=q@abs(delta)-abs(q@delta)+TOL
    print("PASS cancellation example and 100 finite joint-distribution lower-bound checks",flush=True)

def read(archive):
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==SHA
    with ZipFile(archive) as z:
        assert z.testzip() is None and len(z.namelist())==6
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE" and r["aggregate_only"] and r["source"]==161089
        assert r["groups"]==215 and r["draw_rows"]==123840
        d=pd.read_csv(z.open("draws.csv"),dtype={"region":str,"continent":str})
    assert len(d)==123840 and not d.duplicated(DRAW+["endpoint","functional"]).any()
    assert len(d[KEY].drop_duplicates())==215
    assert set(d.endpoint)==set(ENDS) and set(d.functional)==set(FUN)
    assert set(d.weight)=={"observer","record","depth16"}
    assert set(d.floor)=={"represented","positive"} and set(d.domain)=={"annual3","flowering3"}
    assert np.isfinite(d.select_dtypes(include=np.number)).all().all()
    assert d.residual_lower.le(d.residual_upper+TOL).all()
    same(d.residual_lower,d.actual-d.predicted_upper);same(d.residual_upper,d.actual-d.predicted_lower)
    assert not set(d)&{"obs_id","user_id","latitude","longitude","siteid"}
    return d,r

def analyze(d):
    cols=["actual","residual_lower","residual_upper","predicted_lower","predicted_upper","alpha",
          "supported_full_mass","supported_shared_mass","supported_excess_mass"]
    z=d.pivot(index=DRAW+["endpoint"],columns="functional",values=cols).sort_index()
    assert len(z)==30960 and not z.isna().any().any()
    for k in ("actual","residual_lower","residual_upper","predicted_lower","predicted_upper"):
        same(z[k,"full"],z[k,"shared_mass"]+z[k,"excess_mass"])
    alpha=z["alpha","full"]
    for k in ("alpha","supported_full_mass","supported_shared_mass","supported_excess_mass"):
        for f in FUN:same(z[k,"full"],z[k,f])
    same(z["actual","covariance"],alpha*z["actual","full"]-z["actual","shared_mass"])
    same(z["supported_full_mass","full"],z["supported_shared_mass","full"]+z["supported_excess_mass","full"])
    assert alpha.between(-TOL,1+TOL).all()
    assert z["supported_shared_mass","full"].le(alpha+TOL).all()
    assert z["supported_excess_mass","full"].le(1-alpha+TOL).all()
    ls,us=z["residual_lower","shared_mass"],z["residual_upper","shared_mass"]
    lx,ux=z["residual_lower","excess_mass"],z["residual_upper","excess_mass"]
    p,n,ab,ca=tail_bounds(ls,us,lx,ux)
    direct=dist0(z["residual_lower","full"],z["residual_upper","full"])
    assert np.all(ab>=direct-TOL) and np.all(ab<=1+TOL)
    tail=pd.DataFrame(dict(positive_lower=p,negative_lower=n,absolute_lower=ab,
        cancellation_lower=ca,direct_net_absolute_lower=direct,
        component_bound_minus_net_bound=np.maximum(0,ab-direct),
        opposing_draw=(ca>TOL).astype(float),alpha=alpha,
        full_actual=z["actual","full"],full_residual_lower=z["residual_lower","full"],
        full_residual_upper=z["residual_upper","full"])).reset_index()
    # One rigorous bound per trait projection; max per component across traits,
    # not a sum over correlated traits. Include the direct full-mass comparator.
    s=z[["residual_lower","residual_upper"]].unstack("endpoint").sort_index()
    assert len(s)==5160 and not s.isna().any().any()
    bound={}
    for f in ("full","shared_mass","excess_mass"):
        for t in TRAITS:
            bound[f,t]=three_bound(s["residual_lower",f,"low_"+t],
                                  s["residual_upper",f,"low_"+t],
                                  s["residual_lower",f,"high_"+t],
                                  s["residual_upper",f,"high_"+t])
    direct_joint=np.maximum.reduce([bound["full",t] for t in TRAITS])
    sb=np.maximum.reduce([bound["shared_mass",t] for t in TRAITS])
    xb=np.maximum.reduce([bound["excess_mass",t] for t in TRAITS])
    a0=alpha.groupby(level=DRAW).first().reindex(s.index)
    assert np.all(sb<=a0+TOL) and np.all(xb<=1-a0+TOL)
    assert np.all(sb+xb>=direct_joint-TOL) and np.all(sb+xb<=1+TOL)
    j=pd.DataFrame(dict(alpha=a0,joint_conditional_TV_lower=sb+xb,
        direct_joint_TV_lower=direct_joint,shared_joint_TV_lower=sb,excess_joint_TV_lower=xb,
        component_bound_minus_direct=np.maximum(0,sb+xb-direct_joint)),index=s.index)
    for t in TRAITS:
        j["conditional_"+t+"_TV_lower"]=bound["shared_mass",t]+bound["excess_mass",t]
        j["direct_"+t+"_TV_lower"]=bound["full",t]
        assert np.all(j["conditional_"+t+"_TV_lower"]>=j["direct_"+t+"_TV_lower"]-TOL)
    j=j.reset_index()
    # Average per-draw bounds, not bounds on a pooled average distribution.
    def consolidate(v,endpoint):
        k=[x for x in DRAW if x!="replicate"]+(["endpoint"] if endpoint else [])
        counts=v.groupby(k,sort=True).size()
        assert np.all(counts.to_numpy()==np.where(counts.index.get_level_values("weight")=="depth16",4,1))
        w=v.drop(columns="replicate").groupby(k,sort=True).mean(numeric_only=True).reset_index()
        assert len(w)==215*3*2*2*(6 if endpoint else 1)
        return w
    t=consolidate(tail,True);j=consolidate(j,False)
    def summary(v,is_tail):
        k=["species","comparison","scale","weight","domain","floor"]+(["endpoint"] if is_tail else [])
        numeric=list(v.select_dtypes(include=np.number))
        rows=[]
        for key,g in v.groupby(k,sort=True):
            row=dict(zip(k,key),groups=len(g))
            row.update({c:float(g[c].mean()) for c in numeric})
            if is_tail:row.update(groups_any_opposing_draw=int((g.opposing_draw>0).sum()),groups_all_opposing_draws=int((g.opposing_draw>=1-TOL).sum()))
            rows.append(row)
        return pd.DataFrame(rows)
    return t,j,summary(t,True),summary(j,False)

def main(archive,out):
    d,r=read(archive)
    t,j,ts,js=analyze(d)
    out.mkdir(parents=True,exist_ok=False)
    for name,v in (("tail_group_bounds",t),("joint_group_bounds",j),("tail_summary",ts),("joint_summary",js)):
        assert not set(v)&{"obs_id","user_id","latitude","longitude","siteid"}
        v.to_csv(out/(name+".csv"),index=False)
    rec=dict(status="COMPLETE",source_SHA256=SHA,source_records=r["source"],source_draw_rows=len(d),
             groups=215,tail_group_rows=len(t),joint_group_rows=len(j),
             tail_summary_rows=len(ts),joint_summary_rows=len(js),
             aggregate_only=True,conditional_missing_mass_bounds=True,
             no_sampling_intervals=True,no_raw_fit=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("REORGANIZATION_RECEIPT",json.dumps(rec),flush=True)
    for _,v in ts[(ts.endpoint=="low_chroma")&(ts.floor=="represented")&(ts.domain=="flowering3")&
                  ts.scale.isin(["all","TDWG3"])].iterrows():
        print("REORGANIZATION_LOW_CHROMA",v.to_json(),flush=True)
    for _,v in js[(js.floor=="represented")&js.scale.isin(["all","TDWG3"])].iterrows():
        print("REORGANIZATION_JOINT",v.to_json(),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--archive",type=Path);p.add_argument("--out",type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:main(a.archive,a.out)
