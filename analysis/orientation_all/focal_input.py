"""Restore focal wild source and original climate reference before seeing C outputs.
Private row-level inputs sealed; only pooled coverage and provenance exported.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
for p in (D.parent/'orientation_production',D.parent/'axis_reanalysis'):sys.path.insert(0,str(p))
from production import seal,read_axis

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    from analysis.v5 import part2_availability_standardized_niche as M
    from analysis.v5 import v143_part2_raw_full_sequence as core
    from analysis.v5 import v143_part2_raw_observations as raw
    from analysis.v5 import part2_probability_pilot as CP
    from analysis.v5 import native_pca_env_fullcoverage as full
    from analysis.v4.native_climate_source_archive import choose_url_paths
    A,N,T,F,R=M.A,M.N,M.T,M.F,M.R
    private=A.ROOT/'private';auth=A.authority_source((private/'authority350.zip').read_bytes())
    wild=pd.read_csv(private/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id']).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    def official_urls(key):
        if key=='rsds_mean':return [choose_url_paths(key)[0]]*2
        file=f'CHELSA_{key}_1981-2010_V.2.1.tif'
        return [f'https://zhc-c.s3.cloud.switch.ch/chelsa02/chelsa/global/bioclim/{key}/1981-2010/{file}']*2
    full.choose_url_paths=official_urls
    wild,land,receipt=full.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=private/'rasters')
    for k,v in receipt.items():print('VERIFIED',k,v['source_SHA256'],flush=True)
    measured=A.load_three_axis(private/'original-measured.csv.gz')
    wild=wild.drop(columns=[k for k in measured if k!='obs_id'],errors='ignore').merge(measured,on='obs_id',how='left',validate='one_to_one')
    axis=read_axis(private/'axis');cols=R.cols()
    assert cols==['scan_corolla_lab_chroma','scan_orientation_image_vertical_angle','scan_capitulum_outline_aspect_ratio'],cols
    rows=[];coverage=[]
    for sp,g0 in wild.groupby('taxon_name',sort=True):
        g=g0.sort_values('obs_id',kind='stable').copy()
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn0,si0,_,_,_=T.cohort(sp,g,env,ref_ids)
        n0,m0=len(sn0),len(si0)
        assert (n0,m0)==core.COUNTS[sp]
        cf=g.dropna(subset=list(A.AXES))
        en,ei=[env[env._range==k] for k in A.RANGES]
        rn,ri=[cf[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
        alln,alli=[cf[cf.range_state==k] for k in A.RANGES]
        tr,edges,oldnat,oldinv=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
        np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,core.OLD_D[sp],atol=1e-5)
        nat,_=core.raw_pca(tr,edges,en,ei,alln,alli)['records']
        labels=raw.classify(si0,tr,edges,nat)
        assert tuple(int((labels==k).sum()) for k in (0,1,-1))==CP.EXPECTED[sp]
        # Freeze climate novelty on the climate-only all-wild reference, not on C success.
        g['climate_label']=-2
        label_ids=alli.obs_id
        g.loc[g.obs_id.isin(label_ids),'climate_label']=g.loc[g.obs_id.isin(label_ids),'obs_id'].map(pd.Series(raw.classify(alli,tr,edges,nat),index=label_ids)).to_numpy()
        assert np.array_equal(si0.obs_id.map(g.set_index('obs_id').climate_label).to_numpy(),labels)
        g['adopted_outline']=g.obs_id.map(axis)
        prior=g.obs_id.isin(pd.concat([sn0.obs_id,si0.obs_id]))&np.isfinite(g.adopted_outline)&g.adopted_outline.gt(0)
        g['prior_v51']=prior
        g[cols[2]]=g.adopted_outline
        base=np.isfinite(g[list(A.AXES)+[cols[0],cols[2],'latitude','longitude']].to_numpy(float)).all(1)&g[cols[2]].gt(0)
        assert (prior&~base).sum()==0
        for state,count0 in zip(A.RANGES,[(45800,40479),(30494,43989)][0 if sp=='Cirsium arvense' else 1],strict=True):
            q=g.range_state==state;assert int((q&prior).sum())==count0
            coverage.append(dict(species=sp,range_state=state,source=int(q.sum()),colour_outline_climate_eligible=int((q&base).sum()),prior_v51=int((q&prior).sum())))
        g['base_eligible']=base
        keep=['obs_id','user_id','taxon_name','range_state','latitude','longitude',*A.AXES,*cols,'prior_v51','base_eligible','climate_label']
        rows.append(g[keep].copy())
    q=pd.concat(rows,ignore_index=True);assert len(q)==297622 and q.obs_id.is_unique and int(q.prior_v51.sum())==160762
    a.out.mkdir(parents=True,exist_ok=True)
    seal(q,a.out/'focal-source.aesgcm','orientation-all-focal-source-v1')
    (a.out/'focal_source_receipt.json').write_text(json.dumps({'source':len(q),'climate_reference':len(ref_ids),'prior_v51':int(q.prior_v51.sum()),'coverage':coverage},indent=2))
    print(json.dumps(coverage),flush=True)
if __name__=='__main__':main()
