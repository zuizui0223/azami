"""Authenticated full-cohort restoration for the paired climate analysis."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from .analyze import SP,AX
def load_frame():
    from analysis.v4 import native_introduced_opportunity as src
    from analysis.v5 import part2_coordinate_trait_inventory as inv
    from analysis.v5.native_pca_env import background_mesh
    from analysis.v5.native_pca_env_fullcoverage import apply_original_five_CHELSA
    root=Path('work/submission/private')
    photos=src.source_photos(src.decrypt_checked((root/'original.zip.enc').read_bytes(),
        os.environ['AZAMI_METADATA_KEY'],src.ORIGINAL_SEALED_SHA,src.ORIGINAL_SHA,src.ORIGINAL_AAD))
    assert photos[['obs_id','observed_on']].drop_duplicates().obs_id.is_unique
    authority=src.authority_source((root/'authority.zip').read_bytes())
    roster=src.source_roster(photos,authority)
    del photos
    assert len(roster)==665115 and roster.native_primary.sum()==313350
    focal=roster.taxon_name.isin(SP)
    cols=['obs_id','taxon_name','user_id','observed_on','accepted_key','latitude','longitude','native_primary','tdwg1']
    f=roster.loc[roster.native_primary | (focal & roster.eligibility_reason.eq('range_introduced')),cols].copy()
    del roster
    m=inv.checked_measurements(src.decrypt_checked((root/'measurements.zip.enc').read_bytes(),
        os.environ['AZAMI_MEASUREMENTS_KEY'],src.MEASUREMENT_SEALED_SHA,src.MEASUREMENT_SHA,src.MEASUREMENT_AAD))
    assert len(m)==406582
    f=inv.add_validity(f.merge(m,on='obs_id',how='left',validate='one_to_one'))
    del m
    f=f[f.chroma_valid].copy()
    for c in ['latitude','longitude']:
        f[c]=pd.to_numeric(f[c],errors='raise')
    f,_,_=apply_original_five_CHELSA(f,background_mesh(authority),
         source_meta=Path('analysis/v4/environment_source_metadata.json'),work=root/'rasters')
    f=f.loc[np.isfinite(f[AX].to_numpy(float)).all(1)].copy()
    f['chroma']=f['corolla_lab_chroma_median']
    f['date']=pd.to_datetime(f.observed_on,errors='coerce',format='mixed')
    assert f.obs_id.is_unique
    f['range_state']=np.where(f.native_primary,'native','introduced')
    a=f[f.joint_valid & f.native_primary]
    b=f[f.joint_valid & f.taxon_name.isin(SP)]
    assert (len(a),a.accepted_key.nunique(),len(b))==(157822,242,161089)
    assert b.groupby(['taxon_name','range_state']).size().to_dict()=={
        (SP[0],'native'):45875,(SP[0],'introduced'):40577,(SP[1],'native'):30560,(SP[1],'introduced'):44077}
    assert f.user_id.notna().all()
    assert f.loc[f.native_primary,'accepted_key'].notna().all()
    receipt=dict(original=665115, native=313350, part1_source=len(a),
                 part1_taxa=a.accepted_key.nunique(), part2_source=len(b),
                 shared=int(b.native_primary.sum()),union=int(f.joint_valid.sum()),
                 part1_date_missing=int(a.date.isna().sum()),part2_date_missing=int(b.date.isna().sum()),
                 invalid_dates_all_chroma=int(f.date.isna().sum()),
                 part1_dated=int(a.date.notna().sum()),part2_dated=int(b.date.notna().sum()),
                 dated_union=int((f.joint_valid&f.date.notna()).sum()),
                 native_color=int(f.native_primary.sum()), focal_color=int(f.taxon_name.isin(SP).sum()),
                 metadata_sha256=src.ORIGINAL_SHA, measurements_sha256=src.MEASUREMENT_SHA,
                 axes=AX, observer_exclusion=True,aggregate_only=True)
    assert receipt['union']==242476 and receipt['shared']==76435

    f=f[f.date.notna()].copy()
    return f, receipt
