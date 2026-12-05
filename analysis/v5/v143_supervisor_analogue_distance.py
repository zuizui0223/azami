"""Final targeted exploratory analogue-indicator model, continuous geography.
Uses the same entire pair population as the previous continuous model.
No new thresholds, calipers, source exports, or inference-family search.
"""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5.v143_supervisor_continuous_distance import (
    recover_native, EXPECTED, EXTRA, geo_aggregate, standardise_cells,
    h, distances, moments, fit, B, DRAWS, THRESH, selftest as original_selftest
)

OUT=Path("work/submission/supervisor_analogue_distance")
REF=Path("work/continuous_distance_reference.zip")
REF_SHA="e56774e146dc93654e9720999a98104eab5a7983440da1b6cda37ae04c88f51f"

def binary_moments(c,g,y):
    a=(np.asarray(c)>THRESH).astype(float)
    return moments(a,g,y), float(a.mean()), bool(a.min()!=a.max())

def selftest():
    original_selftest()
    rng=np.random.default_rng(920)
    g=rng.uniform(0,3000,1600)
    l=np.log1p(g/100)
    c=.4*l+rng.uniform(0,2,len(l))
    a=(c>THRESH).astype(float)
    y=.8*a+.7*l-.08*l*l+2.5+.001*rng.standard_normal(len(l))
    m,f,ok=binary_moments(c,g,y)
    assert ok and 0<f<1
    z=fit(m)
    np.testing.assert_allclose([z["adjusted_beta"],z["geo_linear"],z["geo_quadratic"]],[.8,.7,-.08],atol=.001)
    np.testing.assert_allclose(fit(np.stack([m,m]))[:,1],z["adjusted_beta"])
    assert binary_moments(np.array([0.,THRESH,THRESH+.1]),np.array([1.,2.,3.]),np.arange(3.))[1]==1/3
    print("Original and binary coefficient recovery checks passed.",flush=True)

def reference():
    assert hashlib.sha256(REF.read_bytes()).hexdigest()==REF_SHA
    with zipfile.ZipFile(REF) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open("continuous_distance.csv"))
    assert len(d)==4 and not d.duplicated(["grain","scope"]).any()
    return d

def interval(mat,w):
    base=fit(mat.mean(0))
    valid=w.sum(1)>0
    bootmom=(w[valid]@mat.reshape(len(mat),16)/w[valid].sum(1)[:,None]).reshape(-1,4,4)
    boot=fit(bootmom)
    boot=boot[np.isfinite(boot).all(1)]
    n=len(boot)
    assert n>=.95*B
    lo,hi,blo,bhi=np.quantile(boot[:,1],[.025,.975,.05/(2*4),1-.05/(2*4)])
    ulo,uhi=np.quantile(boot[:,0],[.025,.975])
    difflo,diffhi=np.quantile(boot[:,1]-boot[:,0],[.025,.975])
    return dict(bootstrap_success=n,**base,
        unadjusted_pointwise_lo=ulo,unadjusted_pointwise_hi=uhi,
        adjusted_pointwise_lo=lo,adjusted_pointwise_hi=hi,
        adjusted_bonf4_lo=blo,adjusted_bonf4_hi=bhi,
        positive_bonf4=bool(blo>0),beta_change=base["adjusted_beta"]-base["unadjusted_beta"],
        beta_change_pointwise_lo=difflo,beta_change_pointwise_hi=diffhi)

def calculate(frame,grain,ref):
    cells,_=geo_aggregate(frame,grain,EXTRA)
    z,_=standardise_cells(cells,EXTRA)
    taxa=h.eligible_taxa(z)
    assert (len(taxa),len(cells),int(cells.n_photos.sum()))==EXPECTED[grain]
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
    k=len(taxa)
    sector=np.array([t["sector"] for t in taxa])
    i,j=np.triu_indices(k,1)
    mask=sector[i]!=sector[j]
    i,j=i[mask],j[mask]
    scopes={"within_taxon":(np.arange(k),np.arange(k),28),"cross_taxon":(i,j,64)}
    old={s:np.zeros((len(a),4,4)) for s,(a,b,p) in scopes.items()}
    new={s:np.zeros_like(v) for s,v in old.items()}
    support={s:np.zeros((len(a),2)) for s,(a,b,p) in scopes.items()}
    u,v=np.triu_indices(8,1)
    orig=[]
    rng=np.random.default_rng(20261109)
    def add(s,q,c,g,y):
        old[s][q]+=moments(c,g,y)
        m,f,ok=binary_moments(c,g,y)
        new[s][q]+=m
        support[s][q]+=[1-f,int(ok)]
    for rep in range(DRAWS):
        ids=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,ids)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,ids)])
        geo=np.stack([t["geo"][a] for t,a in zip(taxa,ids)])
        p,s=h.matched_pairs(x,y,sector,THRESH)
        assert s["status"]=="qualified"
        dx=np.linalg.norm(x[:,u]-x[:,v],axis=2)
        dy=np.linalg.norm(y[:,u]-y[:,v],axis=2)
        near=dx<=THRESH
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u))
        orig.append(np.mean(dy[ok].mean(1)-(dy[ok]*near[ok]).sum(1)/near[ok].sum(1)))
        for q in range(k):
            add("within_taxon",q,dx[q],distances(geo[q],geo[q])[u,v],dy[q])
        for q,(a,b) in enumerate(zip(i,j,strict=True)):
            add("cross_taxon",q,cdist(x[a],x[b]),distances(geo[a],geo[b]),cdist(y[a],y[b]))
    original=float(np.mean(orig))
    gate=pd.read_csv("analysis/v5/results/native_seasonality/v5_within_analogue_seasonal.csv")
    np.testing.assert_allclose(original,gate.loc[gate.degrees==grain,"observed"].iloc[0],rtol=1e-8,atol=1e-10)
    mult=np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=B)
    rows=[]
    for scope,(a,b,per) in scopes.items():
        nt=len(set(a)|set(b))
        w=mult[:,a].astype(float)
        if scope=="cross_taxon":w*=mult[:,b]
        meta=dict(grain=grain,scope=scope,taxa=nt,groups=len(a),pairs_per_group_per_draw=per,
                  pair_draws=len(a)*DRAWS*per,draws=DRAWS,original_within_observed=original)
        replay={**meta,**interval(old[scope]/DRAWS,w)}
        expected=ref[(ref.grain==grain)&(ref.scope==scope)].iloc[0]
        for name,value in replay.items():
            if isinstance(value,(str,bool,np.bool_)):
                assert value==expected[name],(name,value,expected[name])
            else:
                np.testing.assert_allclose(value,expected[name],rtol=1e-8,atol=1e-10,err_msg=name)
        sp=support[scope]
        informative=sp[:,1]>0
        it=len(set(a[informative])|set(b[informative]))
        assert informative.sum()>=10 and it>=10
        out=interval(new[scope]/DRAWS,w)
        assert out["condition_index"]<1e6
        rows.append({**meta,**out,
            "analogue_fraction":float(sp[:,0].sum()/(len(a)*DRAWS)),
            "informative_groups":int(informative.sum()),"informative_taxa":it,
            "informative_group_draws":int(sp[:,1].sum()),
            "informative_group_draw_fraction":float(sp[:,1].sum()/(len(a)*DRAWS)),
            "residual_indicator_variance":out["centered_climate_sd"]**2*out["residual_climate_variance_fraction"],
            "continuous_replay_passed":True})
        print(grain,scope,"continuous replay verified; binary estimate completed.",flush=True)
    return rows

def main():
    selftest()
    ref=reference()
    OUT.mkdir(parents=True,exist_ok=True)
    f=recover_native()
    rows=[]
    for grain in (1,5):rows.extend(calculate(f,grain,ref))
    assert len(rows)==4
    pd.DataFrame(rows).to_csv(OUT/"analogue_distance.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="ANALOGUE_DISTANCE_COMPLETE",
        source_records=len(f),source_taxa=f.accepted_key.nunique(),draws=DRAWS,bootstrap=B,
        threshold=THRESH,indicator="1 if five-axis climate distance > threshold; 0 otherwise",
        geography="great-circle km; log1p(km/100) and its square",
        support="same all-pair cohort as continuous distance model; no geography cutoff/caliper; groups without category contrast contribute nuisance moments",
        reference_artifact=15912999207,reference_sha256=REF_SHA,continuous_replay_rows=4,
        correction="four adjusted indicator coefficients; two-sided approximate Bonferroni 98.75% bootstrap intervals",
        limitation="post-result exploratory; scalar geographic adjustment, not a genetic, spatial, or causal test; no further specification search"),indent=2)+"\n")
    print("Analogue indicator geography adjustment complete; aggregate outputs only.",flush=True)

if __name__=="__main__":main()
