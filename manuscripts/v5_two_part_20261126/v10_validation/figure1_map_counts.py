"""Regenerate the two pooled 5-degree display grids from authenticated observation inputs.

--focal-wild is the canonical private climate cohort (pickle/CSV), previously
deduplicated in original observation-ID order, one record per observer, range,
species and approximately equal-area cell. The archive sample IDs never leave
this process. Map output contains only pooled counts and 5-degree bin indices.
"""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd

def sha(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()

def native_rows(photo_zip,authority_zip,measurements,climate_dir,metadata):
    from analysis.v4.native_introduced_opportunity import ORIGINAL_SHA,MEASUREMENT_SHA, source_photos,source_roster,authority_source
    from analysis.v4.s1_climate_trait_hypervolume import PHENOTYPE,AXES
    from analysis.v5.native_pca_env_fullcoverage import sample_original_pixels
    assert sha(photo_zip)==ORIGINAL_SHA and sha(measurements)==MEASUREMENT_SHA
    authority=authority_source(authority_zip.read_bytes())
    roster=source_roster(source_photos(photo_zip.read_bytes()),authority)
    native=roster.loc[roster.native_primary,['obs_id','accepted_key','latitude','longitude']].copy()
    assert len(native)==313350 and native.obs_id.is_unique
    raw_traits=['orientation_angle_degrees_median','corolla_lab_chroma_median','shape_aspect_ratio_median']
    counts=[t.removesuffix('_median')+'_n_usable_heads' for t in raw_traits]
    raw=pd.read_csv(measurements,usecols=['obs_id',*raw_traits,*counts],dtype={'obs_id':str})
    eligible=native.merge(raw,on='obs_id',validate='one_to_one')
    for canonical,raw_trait,count in zip(PHENOTYPE,raw_traits,counts,strict=True):
        eligible[canonical]=eligible[raw_trait].where(eligible[count]>0)
    eligible=eligible.loc[np.isfinite(eligible[list(PHENOTYPE)]).all(axis=1)
                          &eligible[PHENOTYPE[0]].between(0,180)].copy()
    contract=json.loads(metadata.read_text())
    for name in AXES[:3]:
        source=climate_dir/('private_'+name.removeprefix('chelsa_')+'_original.tif')
        assert sha(source)==contract[name]['source_sha256']
        # Only presence of source values matters for this cohort. Convert to native units.
        eligible[name]=sample_original_pixels(source,eligible)*contract[name]['scale']+contract[name]['offset']
    eligible=eligible.loc[np.isfinite(eligible[list(AXES)]).all(axis=1)].copy()
    return eligible

def bin_counts(frame):
    lat,lon=frame[['latitude','longitude']].to_numpy().T
    assert np.isfinite(lat).all() and np.isfinite(lon).all() and np.max(abs(lat))<=90 and np.max(abs(lon))<=180
    return pd.DataFrame({'lat_bin':np.minimum(np.floor((lat+90)/5),35).astype(int),
                         'lon_bin':np.minimum(np.floor((lon+180)/5),71).astype(int)}).value_counts().sort_index().rename('records').reset_index()

def export(eligible,wild,reference,out):
    from analysis.v4.s1_climate_trait_hypervolume import geo_aggregate
    assert (len(eligible),eligible.accepted_key.nunique())==(157822,242)
    cells,notes=geo_aggregate(eligible,1)
    assert (len(cells),cells.accepted_key.nunique())==(7117,63)
    frame=eligible.loc[eligible.accepted_key.isin(cells.accepted_key)]
    assert len(frame)==153843
    assert len(wild)==144178 and wild.obs_id.is_unique
    assert not wild.duplicated(['taxon_name','range_state','_cell','user_id']).any()
    assert set(wild.taxon_name)=={'Cirsium arvense','Cirsium vulgare'} and set(wild.range_state)=={'native','introduced'}
    native=bin_counts(frame);focal=bin_counts(wild)
    ref=json.loads(reference.read_bytes())
    frozen=next(x for x in ref['panels'] if x['panel']=='h3c_primary')
    check=pd.DataFrame(frozen['cells'])[['lat_bin','lon_bin','records']].sort_values(['lat_bin','lon_bin']).reset_index(drop=True)
    pd.testing.assert_frame_equal(native.query('records>=5').reset_index(drop=True),check)
    assert (len(native),int(native.records.sum()),int(native.query('records<5').records.sum()))==(295,153843,105)
    both=pd.concat([native.assign(panel='a'),focal.assign(panel='b')],ignore_index=True)
    out.mkdir(parents=True,exist_ok=True)
    shown=both.loc[both.records>=5,['panel','lat_bin','lon_bin','records']].copy()
    assert list(shown.groupby('panel').records.agg(['size','sum']).itertuples(index=False,name=None))==[(237,153738),(267,144002)]
    shown.to_csv(out/'figure1_cells_5deg.csv',index=False)
    summary={g:dict(total=int(v.records.sum()),cells=int(len(v)),shown_cells=int((v.records>=5).sum()),shown_records=int(v[v.records>=5].records.sum()),suppressed_cells=int((v.records<5).sum()),suppressed_records=int(v[v.records<5].records.sum()),largest_cell=int(v.records.max())) for g,v in both.groupby('panel')}
    (out/'figure1_map_receipt.json').write_text(json.dumps(dict(grid_degrees=5,minimum_records=5,native_validation_rows=237,cohorts=summary),indent=2)+'\n')
    print(summary,flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('photo-zip','authority-zip','measurements','climate-dir','climate-metadata','focal-wild','reference-coverage','output'):
        p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    eligible=native_rows(a.photo_zip,a.authority_zip,a.measurements,a.climate_dir,a.climate_metadata)
    wild=pd.read_pickle(a.focal_wild) if a.focal_wild.suffix=='.pkl' else pd.read_csv(a.focal_wild,dtype={'obs_id':str,'user_id':str})
    export(eligible,wild,a.reference_coverage,a.output)

if __name__=='__main__':
    main()
