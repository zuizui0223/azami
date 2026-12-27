"""Paired whole-range R3 using original frozen cohort and original 3D KDE."""
from pathlib import Path
import numpy as np,pandas as pd
from cohort_bridge import read_grabcut,pair_frames
import json,argparse
def main(new_path,out):
    from analysis.v5 import part2_availability_standardized_niche as D
    from analysis.v5 import part2_conditional_climate_hypervolume as K
    A,N,T,F,R,S=D.A,D.N,D.T,D.F,D.R,D.S
    root=A.ROOT;private=root/'private'
    dest=out;dest.mkdir(parents=True,exist_ok=False)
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

    new=read_grabcut(new_path)
    rows=[];coverage=[]
    def cut(a):
        s=np.sort(a.ravel())[::-1]
        return s[np.searchsorted(np.cumsum(s),.95*s.sum())]
    def fit(sn,si):
        n,m=len(sn),len(si)
        y=np.vstack(F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float)))
        ext=K.J.extent(y)
        p=K.J.smooth(y[:n],np.ones(n)/n,ext)[0]
        q=K.J.smooth(y[n:],np.ones(m)/m,ext)[0]
        a,b=p>=cut(p),q>=cut(q)
        shared=(a&b).sum()
        return dict(native=n,introduced=m,floral_overlap=float(np.minimum(p,q).sum()),introduced_mass_in_native_HDR=float(q[a].sum()),native_mass_in_introduced_HDR=float(p[b].sum()),introduced_shared_HDR_volume=float(shared/b.sum()),native_shared_HDR_volume=float(shared/a.sum()))
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        n,m=len(sn),len(si)
        assert (n,m)=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        si=si.assign(_exterior=lab==1)
        base=fit(sn,si)
        assert abs(base["floral_overlap"]-{'Cirsium arvense':.955,'Cirsium vulgare':.938}[sp])<.002
        rows.append(dict(species=sp,cohort="original_full",scope="whole_range",**base))
        rows.append(dict(species=sp,cohort="original_full",scope="native_climate_core_exterior",**fit(sn,si[si._exterior])))
        on,nn,_,cn=pair_frames(sn,new,R.cols()[2],["taxon_name"])
        oi,ni,_,ci=pair_frames(si,new,R.cols()[2],["taxon_name"])
        coverage.extend([dict(species=sp,range="native",**cn),dict(species=sp,range="introduced",**ci)])
        for label,a,b in [("original_matched",on,oi),("grabcut_matched",nn,ni)]:
            rows.append(dict(species=sp,cohort=label,scope="whole_range",**fit(a,b)))
            rows.append(dict(species=sp,cohort=label,scope="native_climate_core_exterior",**fit(a,b[b._exterior])))
        pd.DataFrame(rows).to_csv(dest/"r3_paired_exterior.csv",index=False)
        pd.DataFrame(coverage).to_csv(dest/"coverage.csv",index=False)
        print("R3",sp,"paired overlap complete",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--new",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.new,a.out)
