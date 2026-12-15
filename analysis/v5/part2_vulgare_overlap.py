"""Exploratory Global and transatlantic two-species chroma decomposition.
Run only in the inherited protected-source job. Export summary statistics only.
"""
import os
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd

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

    f=wild.loc[wild.chroma_valid].copy()
    for c in ['latitude','longitude']:
        f[c]=pd.to_numeric(f[c],errors='raise')
    assert len(f)==89810+46365+53155
    authority=source.authority_source(args.authority.read_bytes())
    land=U.A.background_mesh(authority)
    f,_,_=U.A.apply_original_five_CHELSA(f,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=args.original.parent/'rasters')
    assert f.tdwg_level3_code.notna().all()
    return f

def main():
    from .seasonality import panel
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    axes=sorted(U.A.AXES,key=lambda a: a not in ('chelsa_bio04','chelsa_bio4'))
    assert axes[0] in ('chelsa_bio04','chelsa_bio4')
    out=[]
    for sp in ('Cirsium vulgare','Cirsium arvense'):
        a=f.loc[f.taxon_name.eq(sp)]
        g=a.loc[(a.native_primary & a.tdwg1.eq(1)) | (a.range_state.eq('introduced') & a.tdwg1.eq(7))]
        assert (len(g),g.native_primary.sum())==((78180,35258) if sp.endswith('vulgare') else (93423,48271))
        for label,t in [('EU_NA',g),('global',a)]:
            out.append(panel(t[axes].to_numpy(float),t.corolla_lab_chroma_median.to_numpy(float),
                             t.range_state.eq('introduced').to_numpy(int),t.tdwg_level3_code.to_numpy(),
                             P.physical_blocks(t),sp,label))
            pd.concat(out).to_csv('slopes.csv',index=False)
if __name__=='__main__':
    main()
