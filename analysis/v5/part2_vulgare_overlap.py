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

def panel(f,label):
    y=f.corolla_lab_chroma_median.to_numpy(float)
    x=f[list(U.A.AXES)].to_numpy(float)
    d=f.range_state.eq('introduced').to_numpy(int)
    assert np.isfinite(y).all() and np.isfinite(x).all()
    b=P.physical_blocks(f)
    q,_,support=P.overlap_weights(x,d,b)
    row=dict(panel=label)
    rng=np.random.default_rng(20261215)
    delta=np.zeros(3000)
    for arm,prefix in enumerate(['native','intro']):
        m=d==arm
        w=q[m]/q[m].sum()
        vals=y[m]
        _,ix=np.unique(b[m],return_inverse=True)
        mass=np.bincount(ix,weights=w)
        sums=np.bincount(ix,weights=w*vals)
        r=rng.exponential(size=(len(delta),len(mass)))
        delta+=(2*arm-1)*(r@sums)/(r@mass)
        row.update({prefix+'_'+key:value for key,value in dict(n=int(m.sum()),raw=vals.mean(),adjusted=w@vals,ess=1/(w@w),block_ess=1/(mass@mass),max_block=mass.max(),smd=support[arm]['max_weighted_feature_SMD']).items()})
    row['raw']=row['intro_raw']-row['native_raw']
    row['within']=row['intro_adjusted']-row['native_adjusted']
    row['intro_shift']=row['intro_raw']-row['intro_adjusted']
    row['native_shift']=row['native_adjusted']-row['native_raw']
    assert abs(row['raw']-row['within']-row['intro_shift']-row['native_shift'])<1e-8
    row['fixed_lo'],row['fixed_hi']=np.quantile(delta,[.025,.975])
    z=(x-x.mean(0))/x.std(0)
    for arm,prefix in enumerate(['eu','na']):
        m=d==arm
        dist,idx=cKDTree(z[~m]).query(z[m])
        for cut in [.25,.5,1.]:
            keep=dist<=cut
            key=prefix+str(int(100*cut))
            row[key+'_n']=int(keep.sum())
            row[key+'_donors']=len(np.unique(idx[keep]))
            row[key+'_diff']=(2*arm-1)*(y[m][keep]-y[~m][idx[keep]]).mean() if keep.sum()>=30 else np.nan
    print(label,row['raw'],row['within'],row['fixed_lo'],row['fixed_hi'],flush=True)
    return row

def main():
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    g=f.loc[(f.native_primary & f.tdwg1.eq(1)) | (f.range_state.eq('introduced') & f.tdwg1.eq(7))]
    assert len(g)==78180 and g.native_primary.sum()==35258 and g.joint_valid.sum()==64938
    rows=[panel(g,'regional'),panel(g.loc[g.joint_valid],'regional_joint'),panel(f,'all_ranges'),panel(f.loc[f.joint_valid],'all_joint')]
    assert abs(rows[0]['raw']-2.414)<.001 and abs(rows[2]['raw']-2.113)<.001
    result=pd.DataFrame(rows)
    assert result.shape[0]==4 and set(result.select_dtypes(exclude='number'))=={'panel'}
    result.to_csv('vulgare_summary.csv',index=False)

if __name__=='__main__':
    main()
