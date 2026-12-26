"""Full observation 5D KDE, aggregate exports only. No geographic aggregation."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from axis_join import pair, read_axis
H=.5
def density(z,x,w):
    ans=[]
    for lo in range(0,len(z),max(8,min(512,6000000//len(x)))):
        q=z[lo:lo+max(8,min(512,6000000//len(x)))]
        a=cdist(q,x,'sqeuclidean')
        a*=-.5/H**2
        np.exp(a,out=a)
        ans.append(a@w)
    return np.concatenate(ans)/(np.sqrt(2*np.pi)*H)**x.shape[1]

def hdr(f,proposal):
    # Self-normalized importance weights set the mass cutoff, not the volume.
    w=f/proposal[:,None]
    mass=w.sum(0)
    assert np.all(mass>0)
    k=np.argsort(-f,axis=0)
    acc=np.take_along_axis(w,k,axis=0).cumsum(0)
    pos=(acc>=.95*mass).argmax(0)
    level=f[k[pos,np.arange(len(pos))],np.arange(len(pos))]
    vol=((f>=level)/proposal[:,None]).mean(0)
    return vol,mass**2/(w*w).sum(0),mass/len(w)

def test():
    from scipy.stats import chi2
    from scipy.special import gamma
    z=np.random.default_rng(19).normal(size=(50000,5))*H
    f=density(z,np.zeros((1,5)),np.ones((1,1)))
    v,e,m=hdr(f,f[:,0])
    np.testing.assert_allclose(v,np.pi**2.5/gamma(3.5)*(H*np.sqrt(chi2.ppf(.95,5)))**5,rtol=.05)
    np.testing.assert_allclose(m,1.)
    print("Gaussian volume and mass pass")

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
    ref=wild[wild.obs_id.isin(ref_ids)].copy()
    ref['lat_bin']=np.floor((ref.latitude+90)/5).clip(0,35).astype(int)
    ref['lon_bin']=np.floor((ref.longitude+180)/5).clip(0,71).astype(int)
    counts=ref.groupby(['range_state','lat_bin','lon_bin']).size().rename('records').reset_index()
    assert set(counts.range_state)=={'native','introduced'} and counts.records.sum()==144178
    summary=counts.groupby('range_state').records.sum().rename('reference_records').reset_index()
    summary.to_csv(dest/'map_reference_totals.csv',index=False)
    counts[counts.records>=5].to_csv(dest/'map_range_cells.csv',index=False)
    del ref,counts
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
    # The frozen observation model reads head-count-gated scan columns, not raw medians.
    outline_field='scan_capitulum_outline_aspect_ratio'
    assert outline_field in R.cols() and outline_field in measured.columns
    axis=read_axis(private/'axis'); total=0;out=[]
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        f=pd.concat((sn,si),ignore_index=True)
        y=np.vstack(F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float)))
        e,env=D.scale_annual(sn,si,env,x,t)
        j=0 if sp=='Cirsium arvense' else 1
        ext=K.J.extent(y)
        p=K.J.smooth(y[:n],np.ones(n)/n,ext)[0]
        q=K.J.smooth(y[n:],np.ones(m)/m,ext)[0]
        ov=float(np.minimum(p,q).sum())
        def cut(a,f):
            v=np.sort(a.ravel())[::-1];return v[np.searchsorted(np.cumsum(v),f*v.sum())]
        shared=(p>=cut(p,.95))&(q>=cut(q,.95))
        diff=np.abs(p-q)
        fraction=float(diff[shared].sum()/diff.sum())
        print('FLORAL_REPLAY',sp,ov,fraction,flush=True)
        assert abs(ov-[.955,.938][j])<.002
        rows=[]
        for fr, part in (("native",sn),("introduced",si)):
            old,new,cov=pair(part,part.obs_id,axis,field=outline_field)
            assert len(old)>=100
            rows.append((old,new,cov))
        ln,lm=map(lambda v:len(v[0]),rows)
        for k,method in ((0,"legacy_matched"),(1,"axis_only_matched")):
            a,b=rows[0][k],rows[1][k]
            old=F.zscale(a[R.cols()].to_numpy(float),b[R.cols()].to_numpy(float))
            zz=np.vstack(old); ext2=K.J.extent(zz)
            kde=lambda x: K.J.smooth(x,np.ones(len(x))/len(x),ext2)[0]
            p,q=kde(zz[:ln]),kde(zz[ln:])
            shared=(p>=cut(p,.95))&(q>=cut(q,.95))
            out.append(dict(species=sp,method=method,n_reference=ln,n_comparison=lm,
                overlap=float(np.minimum(p,q).sum()),historical_overlap=ov,
                shared_native_mass=float(p[shared].sum()),shared_introduced_mass=float(q[shared].sum()),
                native_missing=n-ln,introduced_missing=m-lm))
        print("R3_PAIRED",out[-2:],flush=True)
    assert total==161089
    pd.DataFrame(out).to_csv(dest/'overlap_reference.csv',index=False)
if __name__=='__main__':main()
