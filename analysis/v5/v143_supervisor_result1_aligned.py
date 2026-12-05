"""Exact original analogue contrast and aligned partial regression.
No new threshold or cohort selection. Restore original 499 permutations.
Only aggregate results leave the authorized runner.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v5.v143_supervisor_continuous_distance import (
    recover_native, EXPECTED, EXTRA, geo_aggregate, standardise_cells,
    h, distances, moments, fit, B, DRAWS, THRESH,
)
OUT=Path("work/submission/supervisor_result1_aligned")
R=499

def group_statistics(analog,geo,y):
    """Centered moments with inverse analogue fraction and original contrasts."""
    a=np.asarray(analog).ravel().astype(bool)
    d=np.asarray(y).ravel()
    l=np.log1p(np.asarray(geo).ravel()/100.)
    p=float(a.mean())
    assert p>0 and len(a)==len(d)==len(l)
    q=1-p
    cov=moments((~a).astype(float),geo,d)/p
    features=np.column_stack([d,l,l*l])
    t=features.mean(0)-features[a].mean(0)
    np.testing.assert_allclose(cov[0,[3,1,2]],t,atol=1e-10,rtol=1e-9)
    np.testing.assert_allclose(cov[0,0],q,atol=1e-12)
    return np.r_[cov.ravel(),q,1/p,t]

def solve(v):
    # v: [16 weighted moments, original mean nonanalogue fraction,
    # mean inverse analogue fraction, three original contrasts].
    m=v[..., :16].reshape(*v.shape[:-1],4,4)/v[...,17,None,None]
    return fit(m)

def base_result(v):
    b=solve(v)
    q=v[16]
    t0=v[18]
    ta=q*b["adjusted_beta"]
    np.testing.assert_allclose(q*b["unadjusted_beta"],t0,atol=1e-10,rtol=1e-8)
    np.testing.assert_allclose(ta,t0-b["geo_linear"]*v[19]-b["geo_quadratic"]*v[20],atol=1e-10,rtol=1e-8)
    return dict(original_observed=t0,adjusted_original_scale=ta,
                original_scale_change=ta-t0,mean_nonanalogue_fraction=q,
                mean_inverse_analogue_fraction=v[17],
                geography_contrast_linear=v[19],geography_contrast_quadratic=v[20],**b)

def selftest():
    rng=np.random.default_rng(20261205)
    vals=[]
    for n,na in ((28,3),(28,19),(64,64),(64,12)):
        g=rng.uniform(10,2000,n)
        a=np.arange(n)<na
        l=np.log1p(g/100)
        y=2+.8*(~a)+.7*l-.08*l*l+.001*rng.normal(size=n)
        z=group_statistics(a,g,y)
        order=rng.permutation(n)
        np.testing.assert_allclose(z,group_statistics(a[order],g[order],y[order]),atol=1e-10,rtol=1e-9)
        vals.append(z)
    base=base_result(np.mean(vals,axis=0))
    np.testing.assert_allclose([base["adjusted_beta"],base["geo_linear"],base["geo_quadratic"]],[.8,.7,-.08],atol=.004)
    assert vals[2][16]==0 and abs(vals[2][18])<1e-12
    np.testing.assert_allclose(distances([[0,0]],[[0,90]]),[[6371.0088*np.pi/2]])
    print("Exact original-scale algebra, known coefficients and ordering verified.",flush=True)

def original_null_within(taxa,picks,near,ok,maps):
    u,v=np.triu_indices(8,1)
    null=np.zeros(R)
    for k in np.flatnonzero(ok):
        shuffled=taxa[k]["y"][maps[k][:,picks[k]]]
        dist=np.linalg.norm(shuffled[:,u]-shuffled[:,v],axis=2)
        null+=dist.mean(1)-dist[:,near[k]].mean(1)
    return null/ok.sum()

def summarize(scope,grain,draws,mult,k,per):
    # Normalize the bootstrap within each draw exactly as the original
    # equal-group estimand, then average the 24 draws equally.
    out=np.zeros((B,21))
    good=np.ones(B,bool)
    base=[]
    informed=set()
    groups=set()
    pmin=1.
    pmax=0.
    count=0
    for i,j,v in draws:
        base.append(v.mean(0))
        w=mult[:,i].astype(float)
        if scope=="cross_taxon":
            w*=mult[:,j]
        d=w.sum(1)
        good&=d>0
        out+=(w@v)/np.where(d>0,d,1)[:,None]/DRAWS
        for a,b,row in zip(i,j,v,strict=True):
            groups.add((int(a),int(b)))
            if row[16]>0:
                informed.add((int(a),int(b)))
            p=1/row[17]
            pmin=min(pmin,p)
            pmax=max(pmax,p)
        count+=len(i)
    it=len(set(x for a in informed for x in a))
    assert len(informed)>=10 and it>=10
    base=np.mean(base,axis=0)
    result=base_result(base)
    assert result["condition_index"]<1e6
    data=out[good]
    boot=solve(data)
    ok=np.isfinite(boot).all(1)
    boot=boot[ok]
    data=data[ok]
    assert len(boot)>=.95*B
    t0=data[:,18]
    ta=data[:,16]*boot[:,1]
    np.testing.assert_allclose(data[:,16]*boot[:,0],t0,atol=1e-10,rtol=1e-8)
    lo,hi=np.quantile(t0,[.025,.975])
    alo,ahi,blo,bhi=np.quantile(ta,[.025,.975,.05/8,1-.05/8])
    dlo,dhi=np.quantile(ta-t0,[.025,.975])
    return dict(grain=grain,scope=scope,taxa_in_original_roster=k,
        distinct_groups=len(groups),informative_groups=len(informed),
        informative_taxa=it,group_draws=count,mean_groups_per_draw=count/DRAWS,
        pair_draws=per*count,draws=DRAWS,bootstrap_success=len(boot),
        min_analogue_fraction=pmin,max_analogue_fraction=pmax,
        max_inverse_analogue_fraction=1/pmin,**result,
        unadjusted_pointwise_lo=lo,unadjusted_pointwise_hi=hi,
        adjusted_pointwise_lo=alo,adjusted_pointwise_hi=ahi,
        adjusted_bonf4_lo=blo,adjusted_bonf4_hi=bhi,
        positive_bonf4=bool(blo>0),
        change_pointwise_lo=dlo,change_pointwise_hi=dhi)

def calculate(frame,grain):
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
    rng=np.random.default_rng(20261109)
    stream=np.random.default_rng(20261110)
    perm_rng=np.random.default_rng(20261111)
    maps=[np.array([perm_rng.permutation(len(t["y"])) for _ in range(R)]) for t in taxa]
    draws={s:[] for s in ("within_taxon","cross_taxon")}
    nulls={s:[] for s in draws}
    observed={s:[] for s in draws}
    u,v=np.triu_indices(8,1)
    for rep in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,picks)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,picks)])
        geo=np.stack([t["geo"][a] for t,a in zip(taxa,picks)])
        p,s=h.matched_pairs(x,y,sector,THRESH)
        assert s["status"]=="qualified"
        seed=int(stream.integers(2**31))
        score,null=h.observed_and_permutations(p,k,np.random.default_rng(seed),R)
        i,j=p["i"],p["j"]
        rows=np.stack([group_statistics(a,distances(geo[c],geo[d]),b)
                       for c,d,a,b in zip(i,j,p["mask"],p["d"],strict=True)])
        np.testing.assert_allclose(rows[:,18].mean(),score,atol=1e-10,rtol=1e-8)
        draws["cross_taxon"].append((i,j,rows))
        observed["cross_taxon"].append(score)
        nulls["cross_taxon"].append(null)
        dx=np.linalg.norm(x[:,u]-x[:,v],axis=2)
        dy=np.linalg.norm(y[:,u]-y[:,v],axis=2)
        near=dx<=THRESH
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u))
        i=np.flatnonzero(ok)
        assert len(i)>0
        obs=np.mean(dy[ok].mean(1)-(dy[ok]*near[ok]).sum(1)/near[ok].sum(1))
        rows=np.stack([group_statistics(near[c],distances(geo[c],geo[c])[u,v],dy[c]) for c in i])
        np.testing.assert_allclose(rows[:,18].mean(),obs,atol=1e-10,rtol=1e-8)
        draws["within_taxon"].append((i,i,rows))
        observed["within_taxon"].append(obs)
        nulls["within_taxon"].append(original_null_within(taxa,picks,near,ok,maps))
    mult=np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=B)
    result=[];replay=[]
    for scope in ("within_taxon","cross_taxon"):
        assert len(draws[scope])==DRAWS
        obs=float(np.mean(observed[scope]))
        null=np.mean(nulls[scope],axis=0)
        center=float(null.mean())
        excess=obs-center
        # Preserve the original scopes' distinct numerical tie tolerances.
        tol=1e-12 if scope=="cross_taxon" else 0
        p=(1+np.sum(abs(null-center)>=abs(excess)-tol))/(R+1)
        row=summarize(scope,grain,draws[scope],mult,k,28 if scope=="within_taxon" else 64)
        np.testing.assert_allclose(row["original_observed"],obs,atol=1e-10,rtol=1e-8)
        refname="within" if scope=="within_taxon" else "cross"
        ref=pd.read_csv(f"analysis/v5/results/native_seasonality/v5_{refname}_analogue_seasonal.csv")
        old=ref.loc[ref.degrees==grain].iloc[0]
        np.testing.assert_allclose([excess,p],[old.excess,old.p],atol=1e-10,rtol=1e-8)
        if scope=="within_taxon":
            np.testing.assert_allclose([obs,center,row["mean_groups_per_draw"]],
                [old.observed,old.null_mean,old.mean_supported_taxa],atol=1e-10,rtol=1e-8)
        result.append(row)
        replay.append(dict(grain=grain,scope=scope,observed=obs,null_mean=center,excess=excess,
                           p=p,original_holm=float(old.holm),draws=DRAWS,permutations=R))
        print(grain,scope,"original statistic and permutation P replay passed; aligned coefficient estimated.",flush=True)
    return result,replay

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    f=recover_native()
    result=[];replay=[]
    for grain in (1,5):
        a,b=calculate(f,grain)
        result.extend(a);replay.extend(b)
    d=pd.DataFrame(result)
    r=pd.DataFrame(replay)
    assert len(d)==len(r)==4
    r["replayed_holm"]=r.groupby("scope").p.transform(lambda p:multipletests(p,method="holm")[1])
    np.testing.assert_allclose(r.replayed_holm,r.original_holm,atol=1e-12,rtol=0)
    d=d.merge(r[["grain","scope","null_mean","excess","p","original_holm"]],on=["grain","scope"],validate="one_to_one")
    d.to_csv(OUT/"aligned_result1.csv",index=False)
    r.to_csv(OUT/"original_permutation_replay.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="RESULT1_ESTIMAND_ALIGNMENT_COMPLETE",
        source_records=len(f),source_taxa=f.accepted_key.nunique(),draws=DRAWS,
        permutations=R,bootstrap=B,threshold=THRESH,original_permutation_rows=4,
        original_permutation_holm_replayed=True,identity="T0=Q*b0; Tadj=Q*b=T0-gamma'geo_contrast",
        regression_weights="1/(analogue count) per group-draw; original equal group within draw and equal draw weights",
        correction="historical Holm2 per scope; aligned adjusted effects four Bonferroni 98.75% percentile intervals",
        limitations="Same-data post-result estimand alignment, not independent confirmation. Scalar geographic distance adjustment does not fully control spatial autocorrelation or genetic distance. No raw observations, coordinates or taxon-level data exported."),indent=2)+"\n")
    print("All four original permutations and aligned geographic contrasts verified.",flush=True)

if __name__=="__main__":main()
