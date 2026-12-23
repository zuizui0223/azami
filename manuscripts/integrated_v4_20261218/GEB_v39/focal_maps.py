"""Recover 5-degree maps for the exact observation-level R3 analysis cohorts; aggregate export only."""
from pathlib import Path
import numpy as np
import pandas as pd
def main():
    from analysis.v5 import part2_availability_standardized_niche as D
    from analysis.v5 import part2_conditional_climate_hypervolume as K
    A,N,T,F,R,S=D.A,D.N,D.T,D.F,D.R,D.S
    root=A.ROOT;private=root/'private'
    dest=root/'part2_viz';dest.mkdir(exist_ok=True)
    auth=A.authority_source((private/'authority350.zip').read_bytes())
    wild=pd.read_csv(private/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id']).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    import analysis.v5.native_pca_env_fullcoverage as full
    from analysis.v4.native_climate_source_archive import choose_url_paths
    def official_urls(key):
        if key=='rsds_mean':
            return [choose_url_paths(key)[0]]*2
        file=f'CHELSA_{key}_1981-2010_V.2.1.tif'
        return [f'https://zhc-c.s3.cloud.switch.ch/chelsa02/chelsa/global/bioclim/{key}/1981-2010/{file}']*2
    full.choose_url_paths=official_urls

    wild,land,receipt=full.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=private/'rasters')
    for k,v in receipt.items():print("VERIFIED",k,v["source_SHA256"])
    measured=A.load_three_axis(private/'original-measured.csv.gz')
    wild=wild.drop(columns=[k for k in measured if k!='obs_id'],errors='ignore').merge(measured,on='obs_id',how='left',validate='one_to_one')
    rows=[]; totals=[]
    expected={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        assert (len(sn),len(si))==expected[sp],(sp,len(sn),len(si))
        for state,df in [('native',sn),('introduced',si)]:
            assert df[['latitude','longitude']].notna().all().all()
            lat=np.floor((df.latitude+90)/5).clip(0,35).astype(int)
            lon=np.floor((df.longitude+180)/5).clip(0,71).astype(int)
            counts=pd.DataFrame({'lat_bin':lat,'lon_bin':lon}).groupby(['lat_bin','lon_bin']).size().rename('records').reset_index()
            assert counts.records.sum()==len(df)
            kept=counts[counts.records>=5].copy()
            kept.insert(0,'range_state',state);kept.insert(0,'species',sp)
            rows.append(kept)
            totals.append(dict(species=sp,range_state=state,observations=len(df),mapped_observations=int(kept.records.sum()),mapped_cells=len(kept)))
    assert sum(x['observations'] for x in totals)==161089
    pd.concat(rows,ignore_index=True).to_csv(dest/'focal_range_cells_5deg.csv',index=False)
    pd.DataFrame(totals).to_csv(dest/'focal_range_totals.csv',index=False)
    print(pd.DataFrame(totals).to_string(index=False),flush=True)
if __name__=='__main__':main()
