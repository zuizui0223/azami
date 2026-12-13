"""Expanded literature-anchored sensitivity using unchanged PR309 transfer evaluator."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_historical_spatiotemporal_transfer as H
from analysis.v5.part2_historical_spatiotemporal_transfer import F,A,geographic,history_audit,cells,periods,evaluate_panel,xyz,EARTH

OUT=Path("work/submission/part2_expanded_published_anchor_transfer")

def roster():
    old_path=Path("analysis/v5/public_site_anchors_2013.csv")
    new_path=Path("analysis/v5/public_site_anchors_2020.csv")
    old=pd.read_csv(old_path);new=pd.read_csv(new_path)
    assert len(old)==10 and len(new)==42
    assert old.site.is_unique and new.site.is_unique
    assert (old.year==2008).all() and (new.year==2008).all()
    assert new.range_state.value_counts().to_dict()=={"native":22,"introduced":20}
    assert int((new.coordinate_precision=="approximate").sum())==3
    assert int((new.locality_check=="locality_conflict").sum())==2
    good=new[(new.coordinate_precision=="reported")&(new.locality_check=="pass")].copy()
    assert len(good)==37
    keys=["range_state","latitude","longitude"]
    assert not old.duplicated(keys).any() and not new.duplicated(keys).any()
    overlap=old.merge(good,on=keys,validate="one_to_one")
    assert len(overlap)==9
    all_=pd.concat([old,good],ignore_index=True).drop_duplicates(keys,keep="first")
    assert len(all_)==38 and all_.site.is_unique
    assert all_.range_state.value_counts().to_dict()=={"native":20,"introduced":18}
    assert set(old.site)<=set(all_.site)
    assert np.isfinite(all_[["latitude","longitude"]].to_numpy(float)).all()
    rec=dict(old=10,published_2020=42,excluded_approximate=3,excluded_locality_conflict=2,
             exact_coordinate_overlaps=9,union=38,old_csv_sha256=hashlib.sha256(old_path.read_bytes()).hexdigest(),
             new_csv_sha256=hashlib.sha256(new_path.read_bytes()).hexdigest())
    return all_,rec

def anchor_labels(f,native,radius,sites):
    out=np.full(len(f),"",dtype=object)
    for side,name in ((native,"native"),(~native,"introduced")):
        q=sites[sites.range_state==name]
        d,j=cKDTree(xyz(q.latitude.to_numpy(),q.longitude.to_numpy())).query(xyz(f.latitude.to_numpy()[side],f.longitude.to_numpy()[side]))
        km=2*EARTH*np.arcsin(np.clip(d/2,0,1));ix=np.flatnonzero(side)
        out[ix[km<=radius]]=q.site.to_numpy()[j[km<=radius]]
    return np.asarray(out,str)

def run(species,scheme,depth):
    from analysis.v5 import part2_native_repertoire_breadth as B
    from analysis.v5 import part2_seasonal_climate_clock as clock
    sn,si=B.load("Cirsium "+species)
    assert (len(sn),len(si))==F.COUNTS[species]
    f=pd.concat([sn,si],ignore_index=True);assert f.obs_id.is_unique
    native=f.range_state.to_numpy()=="native";u=f.user_id.astype(str).to_numpy()
    component,component_rows=geographic(f,species,native,u)
    assert species=="arvense"
    sites,rec=roster()
    radius=int(scheme.split("_")[1])
    assert radius in (100,250)
    labels=anchor_labels(f,native,radius,sites)
    old=H.anchor_labels(f,native,radius)
    assert np.all((old=="")|(labels!=""))
    annual=f[B.CLIMATE].to_numpy(float)
    xx,m,complete,_=clock.build_climate(f);assert complete.all()
    phase=(m+6*(f.latitude.to_numpy()<0))*2*np.pi/12
    x=A.features(annual,np.column_stack([np.sin(phase),np.cos(phase)]),xx[np.arange(len(xx)),m])[A.FULL]
    assert x.shape==(len(f),10) and np.isfinite(x).all()
    y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
    e=A.tails(y,*np.quantile(y[native],[.2,.8],axis=0))
    cell,gf,block=cells(f);per=periods(f)
    history,first=history_audit(species,component_rows)
    OUT.mkdir(parents=True,exist_ok=True)
    results=[[] for _ in range(5)]
    for panel in ("all","recent"):
        for k,rows in enumerate(evaluate_panel(species,scheme,panel,depth,labels,per,native,x,y,e,u,cell,gf,block)):
            results[k].extend(rows)
        print(species,scheme,depth,panel,"completed",flush=True)
    names=("coverage","folds","pair_support","scores","matched_category")
    for name,rows in zip(names,results):
        pd.DataFrame(rows if rows else [{"status":"no_rows"}]).to_csv(OUT/(name+".csv"),index=False)
    history.to_csv(OUT/"historical_context.csv",index=False);first.to_csv(OUT/"first_documentation.csv",index=False)
    pd.DataFrame(component_rows).to_csv(OUT/"component_replay.csv",index=False)
    time=[]
    for side,name in ((native,"native"),(~native,"introduced")):
        for k in ("early","late","outside"):
            ii=side&(per==k);time.append(dict(range_state=name,period=k,records=int(ii.sum()),
                            in_geographic_scope=int((ii&(labels!="")).sum())))
    pd.DataFrame(time).to_csv(OUT/"time_coverage.csv",index=False)
    old_scope=[]
    for side,name in ((native,"native"),(~native,"introduced")):
        for period,mask in (("all",side),("early",side&(per=="early")),("late",side&(per=="late")),("outside",side&(per=="outside"))):
            old_scope.append(dict(range_state=name,period=period,records=int(mask.sum()),old_scope=int((mask&(old!="")).sum()),expanded_scope=int((mask&(labels!="")).sum()),new_scope=int((mask&(old=="")&(labels!="")).sum())))
    pd.DataFrame(old_scope).to_csv(OUT/"anchor_scope_replay.csv",index=False)
    summary=dict(species=species,scheme=scheme,depth=depth,original_records=len(f),
                 native_records=int(native.sum()),introduced_records=int((~native).sum()),
                 rows={n:len(r) for n,r in zip(names,results)},context_rows=len(history),
                 source_site_anchors=len(sites),source_roster=rec,
                 scope="exploratory observational transfer; no ancestry, introduction age or fitness inference")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)


def self_test():
    H.self_test()
    s,_=roster()
    q=s[["latitude","longitude","range_state","site"]].reset_index(drop=True)
    n=q.range_state.to_numpy()=="native"
    np.testing.assert_array_equal(anchor_labels(q,n,100,s),q.site.to_numpy())
    np.testing.assert_array_equal(anchor_labels(q,n,250,s),q.site.to_numpy())
    assert set(s.site).isdisjoint({"A2","EIR","RUS","ND3","ON1"})
    print("PASS 38 published-site union, overlap, exclusions and nearest-site assignment",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--species",choices=("arvense",))
    p.add_argument("--scheme",choices=("anchor_100","anchor_250"))
    p.add_argument("--depth",type=int,choices=(32,64))
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.species and a.scheme and a.depth:run(a.species,a.scheme,a.depth)
    else:p.error("--species, --scheme and --depth required")
