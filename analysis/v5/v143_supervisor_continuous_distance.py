"""Direct continuous geography adjustment on the frozen Part I source.
Aggregate-only; no climate caliper, no distance cutoff, no model search.
Each centered group-draw has one vote; resampling whole taxa preserves
dyadic reuse and all 24 draws. Not a causal or fully spatial model.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from analysis.v5.v143_supervisor_monthly_rain import recover_native, EXPECTED, EXTRA
from analysis.v4.s1_climate_trait_hypervolume import geo_aggregate, standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.v143_supervisor_geographic_analogue import distances

OUT=Path("work/submission/supervisor_continuous_distance")
B=3999
DRAWS=24
THRESH=h.CLIMATE_ANALOG_Z*np.sqrt(5/3)

def moments(climate,geo,trait):
    # Unit: climate distance in pooled standardized 5D coordinates;
    # trait distance in pooled standardized 3D coordinates.
    l=np.log1p(np.asarray(geo).ravel()/100.)
    m=np.column_stack([np.asarray(climate).ravel(),l,l*l,np.asarray(trait).ravel()])
    assert np.isfinite(m).all()
    m-=m.mean(axis=0)
    return m.T@m/len(m)

def fit(m):
    """Fit from centered second moments; every input has shape (...,4,4)."""
    a=m[...,:3,:3]
    b=m[...,:3,3]
    vy=m[...,3,3]
    d=np.sqrt(np.maximum(np.diagonal(a,axis1=-2,axis2=-1),0))
    good=(d>1e-12).all(axis=-1)&(vy>1e-12)
    safe=np.where(d>1e-12,d,1)
    cor=a/safe[...,None,:]/safe[...,:,None]
    eig=np.linalg.eigvalsh(cor)
    good&=(eig[...,0]>0)&(eig[...,0]*1e12>eig[...,-1])
    if m.ndim==2:
        if not good:
            raise ValueError("Original fit insufficient rank/support")
        coef=np.linalg.solve(cor,b/safe)/safe
        reduced=np.linalg.solve(cor[1:,1:],(b/safe)[1:])/safe[1:]
        sse_geo=vy-b[1:]@reduced
        sse_full=vy-b@coef
        resid_climate=1- cor[0,1:]@np.linalg.solve(cor[1:,1:],cor[1:,0])
        assert sse_geo>0 and sse_full>=-1e-10 and resid_climate>0
        return dict(unadjusted_beta=b[0]/a[0,0],adjusted_beta=coef[0],
            geo_linear=coef[1],geo_quadratic=coef[2],
            partial_r2_climate=max(0.,(sse_geo-sse_full)/sse_geo),
            residual_climate_variance_fraction=resid_climate,
            climate_vif=1/resid_climate,condition_index=np.sqrt(eig[-1]/eig[0]),
            centered_climate_sd=d[0],centered_trait_sd=np.sqrt(vy))
    ans=np.full((len(m),2),np.nan)
    if good.any():
        c=np.linalg.solve(cor[good],(b[good]/safe[good])[...,None])[...,0]/safe[good]
        ans[good,0]=b[good,0]/a[good,0,0]
        ans[good,1]=c[:,0]
    return ans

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
    i,j=np.triu_indices(k,1)
    mask=sector[i]!=sector[j]
    i,j=i[mask],j[mask]
    assert len(i)>0
    acc={"within_taxon":np.zeros((k,4,4)),
         "cross_taxon":np.zeros((len(i),4,4))}
    u,v=np.triu_indices(8,1)
    orig=[]
    rng=np.random.default_rng(20261109)
    for rep in range(DRAWS):
        ids=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][a] for t,a in zip(taxa,ids)])
        y=np.stack([t["y"][a] for t,a in zip(taxa,ids)])
        geo=np.stack([t["geo"][a] for t,a in zip(taxa,ids)])
        # Replay the prior threshold-based estimand without using its support
        # restrictions in the new continuous regression.
        p,s=h.matched_pairs(x,y,sector,THRESH)
        assert s["status"]=="qualified"
        dx=np.linalg.norm(x[:,u]-x[:,v],axis=2)
        dy=np.linalg.norm(y[:,u]-y[:,v],axis=2)
        near=dx<=THRESH
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u))
        orig.append(np.mean(dy[ok].mean(1)-(dy[ok]*near[ok]).sum(1)/near[ok].sum(1)))
        for q in range(k):
            dg=distances(geo[q],geo[q])[u,v]
            acc["within_taxon"][q]+=moments(dx[q],dg,dy[q])
        for q,(a,b) in enumerate(zip(i,j,strict=True)):
            acc["cross_taxon"][q]+=moments(cdist(x[a],x[b]),
                distances(geo[a],geo[b]),cdist(y[a],y[b]))
    ref=pd.read_csv("analysis/v5/results/native_seasonality/v5_within_analogue_seasonal.csv")
    original=float(np.mean(orig))
    np.testing.assert_allclose(original,ref.loc[ref.degrees==grain,"observed"].iloc[0],rtol=1e-8,atol=1e-10)
    mult=np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=B)
    rows=[]
    for scope,mat in acc.items():
        mat/=DRAWS
        if scope=="within_taxon":
            w=mult.astype(float)
            nt=k;per=28
        else:
            w=mult[:,i].astype(float)*mult[:,j]
            nt=len(set(i)|set(j));per=64
        assert len(mat)>=10 and nt>=10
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
        rows.append(dict(grain=grain,scope=scope,taxa=nt,groups=len(mat),
            pairs_per_group_per_draw=per,pair_draws=len(mat)*DRAWS*per,draws=DRAWS,
            original_within_observed=original,bootstrap_success=n,**base,
            unadjusted_pointwise_lo=ulo,unadjusted_pointwise_hi=uhi,
            adjusted_pointwise_lo=lo,adjusted_pointwise_hi=hi,
            adjusted_bonf4_lo=blo,adjusted_bonf4_hi=bhi,
            positive_bonf4=bool(blo>0),beta_change=base["adjusted_beta"]-base["unadjusted_beta"],
            beta_change_pointwise_lo=difflo,beta_change_pointwise_hi=diffhi))
    return rows

def selftest():
    rng=np.random.default_rng(920)
    geo=rng.uniform(0,3000,1200)
    l=np.log1p(geo/100)
    c=.4*l+rng.uniform(0,2,len(l))
    y=1.2*c+.7*l-.08*l*l+2.5
    m=moments(c,geo,y)
    # Include tiny residual noise to avoid a numerically zero full SSE.
    y=y+.001*rng.standard_normal(len(y))
    m=moments(c,geo,y)
    out=fit(m)
    np.testing.assert_allclose([out["adjusted_beta"],out["geo_linear"],out["geo_quadratic"]],[1.2,.7,-.08],atol=.001)
    np.testing.assert_allclose(fit(np.stack([m,m]))[:,1],out["adjusted_beta"])
    np.testing.assert_allclose(distances([[0.,0.]],[[0.,90.]]),[[6371.0088*np.pi/2]])
    assert out["partial_r2_climate"]>.999
    print("Synthetic coefficient and geographic-distance checks passed.",flush=True)

def main():
    selftest()
    OUT.mkdir(parents=True,exist_ok=True)
    f=recover_native()
    rows=[]
    for grain in (1,5):
        rows.extend(calculate(f,grain))
    assert len(rows)==4
    pd.DataFrame(rows).to_csv(OUT/"continuous_distance.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="CONTINUOUS_DISTANCE_COMPLETE",
        source_records=len(f),source_taxa=f.accepted_key.nunique(),draws=DRAWS,
        bootstrap=B,models=["within_taxon","cross_taxon"],grains=[1,5],
        geography="great-circle km; log1p(km/100) and its square",
        support="all 28 within-taxon pairs or all 64 pairs for taxa with distinct dominant sectors; no matching or cutoff",
        estimator="centered within group-draw; equal group and draw weights; whole-taxon bootstrap; cross-taxon shared endpoint weights",
        correction="four adjusted climate coefficients; approximate Bonferroni 98.75% individual bootstrap intervals",
        limitations="Exploratory association conditional on scalar distance; not complete spatial, genetic or phylogenetic adjustment. Unadjusted comparison is on the identical pair population."),indent=2)+"\n")
    print("Continuous geographic distance adjustment completed; aggregate outputs only.",flush=True)

if __name__=="__main__":main()
