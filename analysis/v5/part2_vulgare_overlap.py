"""Exploratory European vs North American C. vulgare chroma decomposition.
Run only in the inherited protected-source job. Export summary statistics only.
"""
import os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import part2_climatic_prediction_test as P
from . import part2_coordinate_trait_inventory as inv
from analysis.v4 import native_introduced_opportunity as source
from . import part2_unconditioned_niche_phenotype as U

def restore(args):
    metadata_key = os.environ.get("AZAMI_METADATA_KEY", "")
    measurement_key = os.environ.get("AZAMI_MEASUREMENTS_KEY", "")
    if len(metadata_key) != 64 or len(measurement_key) != 64:
        raise ValueError("Required authenticated original-source keys unavailable")
    clear = source.decrypt_checked(args.original.read_bytes(), metadata_key, source.ORIGINAL_SEALED_SHA, source.ORIGINAL_SHA, source.ORIGINAL_AAD)
    photos, inconsistencies = inv.checked_photos(clear, source)
    del clear, metadata_key
    authority = source.authority_source(args.authority.read_bytes())
    roster = source.source_roster(photos, authority)
    del photos, authority
    focal = roster.loc[roster.taxon_name.isin(P.SPECIES)].copy()
    del roster
    clear = source.decrypt_checked(args.measurements.read_bytes(), measurement_key, source.MEASUREMENT_SEALED_SHA, source.MEASUREMENT_SHA, source.MEASUREMENT_AAD)
    measured = inv.checked_measurements(clear)
    del clear, measurement_key
    focal = focal.merge(measured, on="obs_id", how="left", validate="one_to_one", indicator=True, sort=False)
    del measured
    focal["has_measurement"] = focal.pop("_merge").eq("both")
    focal = inv.add_validity(focal)
    wild = focal.loc[focal.eligibility_reason.isin(["include", "range_introduced"])].copy()
    del focal
    if len(wild) != 297622 or "user_id" in wild or not wild.obs_id.is_unique:
        raise ValueError("Original observer-free wild cohort changed")
    wild["range_state"] = np.where(wild.native_primary, "native", "introduced")
    wild["continent_name"] = wild.tdwg1.map(source.CONTINENTS).fillna("unassigned")

    f=wild.loc[wild.taxon_name.eq('Cirsium vulgare') & wild.chroma_valid].copy()
    for c in ['latitude','longitude']:
        f[c]=pd.to_numeric(f[c],errors='raise')
    assert len(f)==89810 and f.joint_valid.sum()==74637
    authority=source.authority_source(args.authority.read_bytes())
    land=U.A.background_mesh(authority)
    f,_,_=U.A.apply_original_five_CHELSA(f,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=args.original.parent/'rasters')
    assert len(f)==89810
    return f

def symmetric(f):
    from sklearn.preprocessing import SplineTransformer
    from sklearn.linear_model import LogisticRegression
    x=f[list(U.A.AXES)].to_numpy(float)
    d=f.range_state.eq('introduced').to_numpy(int)
    y=f.corolla_lab_chroma_median.to_numpy(float)
    b=P.physical_blocks(f)
    z=(x-x.mean(0))/x.std(0)
    vals=[]
    for arm in (0,1):
        u,ix=np.unique(z[d==arm],axis=0,return_inverse=True)
        means=np.bincount(ix,weights=y[d==arm])/np.bincount(ix)
        vals.append((u,means))
    a,c=vals[0]; h,j=vals[1]
    dist,idx=cKDTree(h).query(a,k=2)
    rev,back=cKDTree(a).query(h,k=2)
    ref=idx[:,0]
    ok=(back[ref,0]==np.arange(len(a))) & (dist[:,1]-dist[:,0]>1e-10) & (rev[ref,1]-rev[ref,0]>1e-10)
    rows=[]
    for radius in (.25,.5,1.,np.inf):
        take=ok & (dist[:,0]<=radius)
        delta=j[ref[take]]-c[take]
        rows.append(dict(kind='mutual',limit=str(radius),n=len(delta),estimate=delta.mean() if len(delta)>=30 else np.nan,median=np.median(delta) if len(delta)>=30 else np.nan))
    # Original overlap feature map held fixed. Re-estimate coefficients per spatial draw.
    prior=.5/np.bincount(d)[d]
    def scale(a):
        v=a-prior@a
        sd=np.sqrt(prior@(v**2))
        return v[:,sd>1e-10]/sd[sd>1e-10]
    x=scale(x)
    spline=SplineTransformer(n_knots=5,degree=3,knots='quantile',include_bias=False,extrapolation='linear')
    phi=np.column_stack([x,spline.fit_transform(x)]+[x[:,i]*x[:,j] for i in range(5) for j in range(i+1,5)])
    design=np.ascontiguousarray(scale(phi))
    _,idx=np.unique(b,return_inverse=True)
    model=LogisticRegression(C=1e6,solver='newton-cholesky',max_iter=200,tol=1e-8,warm_start=True)
    import warnings
    from sklearn.exceptions import ConvergenceWarning
    def fit(mult):
        w=mult/np.bincount(d,weights=mult)[d]
        with warnings.catch_warnings():
            warnings.simplefilter('error',ConvergenceWarning)
            model.fit(design,d,sample_weight=w*(len(d)/2))
        p=model.predict_proba(design)[:,1].clip(1e-8,1-1e-8)
        q=w*np.where(d==0,p,1-p)
        q/=np.bincount(d,weights=q)[d]
        assert np.max(abs((q*(2*d-1))@design))<.001
        return (q*(2*d-1))@y
    estimate=fit(np.ones(len(d)))
    assert abs(estimate-2.3011)<.002
    rng=np.random.default_rng(202612152)
    draws=[]
    for i in range(199):
        try:
            draws.append(fit(rng.exponential(size=idx.max()+1)[idx]))
        except (ConvergenceWarning,AssertionError,ValueError):
            model.warm_start=False
        if i%50==0:
            print('Completed spatial refits',i+1,len(draws),flush=True)
    assert len(draws)>=190
    lo,med,hi=np.quantile(draws,[.025,.5,.975])
    rows.append(dict(kind='refit',limit='all',n=len(draws),estimate=estimate,median=med,lo=lo,hi=hi))
    print(rows,flush=True)
    pd.DataFrame(rows).to_csv('vulgare_summary.csv',index=False)

def main():
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    g=f.loc[(f.native_primary & f.tdwg1.eq(1)) | (f.range_state.eq('introduced') & f.tdwg1.eq(7))]
    assert len(g)==78180 and g.native_primary.sum()==35258 and g.joint_valid.sum()==64938
    symmetric(g)

if __name__=='__main__':
    main()
