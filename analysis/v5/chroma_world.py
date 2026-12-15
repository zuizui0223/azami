import os
from pathlib import Path
from types import SimpleNamespace
import pandas as pd,numpy as np
from analysis.v5 import part2_availability_standardized_niche as D, part2_coordinate_trait_inventory as inv
from analysis.v4 import native_introduced_opportunity as src
A,N=D.A,D.N

def restored_joint(args, inv, source):
    """Reuse the authenticated observer-free coordinate/trait inventory loaders."""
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
    focal = roster.loc[roster.taxon_name.isin(SPECIES)].copy()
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
    return wild

if __name__=='__main__':
    base=Path('work/submission/private')
    args=SimpleNamespace(original=base/'original.zip.enc',measurements=base/'measurements.zip.enc',authority=base/'authority.zip')
    auth=src.authority_source(args.authority.read_bytes())
    SPECIES=['Cirsium arvense','Cirsium vulgare']
    wild=restored_joint(args,inv,src)
    land=A.background_mesh(auth)
    import rasterio,hashlib,requests,zipfile
    HASHES={'tavg':'5e567dcfe94379b94229492849ce91078b1c6e5210aaf435fba449fae6b95405','prec':'1090f578f6402672a2b6438e252156f6cf867a25002a8ad6ffcbfa19e516ddc6','srad':'c72ee7f4f9a0eb4b5f6cd7a003eddc05bda22a2e5666d968ed4e817fd36b9026'}
    frames=[]
    for axis in ['tavg','prec','srad']:
        raw=requests.get('https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_'+axis+'.zip',timeout=240).content
        assert hashlib.sha256(raw).hexdigest()==HASHES[axis]
        from io import BytesIO
        with zipfile.ZipFile(BytesIO(raw)) as ar:
            ims=[]
            for path in sorted(k for k in ar.namelist() if k.endswith('.tif')):
                with rasterio.MemoryFile(ar.read(path)) as mem,mem.open() as ds:
                    assert ds.shape==(1080,2160)
                    ims.append(ds.read(1,masked=True).astype(float).filled(np.nan))
            assert len(ims)==12
            data=np.array(ims)
            frames.append(data.mean(0))
            if axis=='tavg':frames.append(data.std(0))
            if axis=='prec':frames.append(data.std(0)/(data.mean(0)+1))
    grid=np.stack(frames,axis=-1)
    valid=np.isfinite(grid).all(2)
    code=np.full(valid.shape,-1,int);code[valid]=np.arange(valid.sum())
    def lookup(df):
        return code[np.floor((90-df.latitude.to_numpy(float))*6).astype(int),np.floor((df.longitude.to_numpy(float)+180)*6).astype(int)]
    def assign(df):
        j=lookup(df);df=df.loc[j>=0].copy()
        df[list(A.AXES)]=grid[valid][j[j>=0]]
        return df
    # A.AXES are internal column slots only. All PCA axes are standardized.
    land=assign(land)
    weights={}
    np.save('valid.npy',valid)
    rows=[]
    for sp,g in wild.groupby('taxon_name'):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        n,i=[g[g.joint_valid & g.range_state.eq(k)].sort_values('obs_id') for k in ['native','introduced']]
        assert [len(n),len(i)]=={'Cirsium arvense':[45875,40577],'Cirsium vulgare':[30560,44077]}[sp]
        cut=n.corolla_lab_chroma_median.quantile(.8)
        n,i=assign(n),assign(i)
        x=n[list(A.AXES)].to_numpy(float);t=i[list(A.AXES)].to_numpy(float)
        mu=x.mean(0);sd=x.std(0)
        e,env=D.scale_annual(n,i,env,(x-mu)/sd,(t-mu)/sd)
        _,_,V=np.linalg.svd((x-mu)/sd,full_matrices=False)
        pp=((grid[valid]-mu)/sd)@V[:3].T/(((x-mu)/sd)@V[:3].T).std(0)
        from scipy.ndimage import gaussian_filter,map_coordinates
        for bg in D.BACKGROUNDS:
            p=[]
            for arm in ['native','introduced']:
                h=env[env._range.eq(arm)]
                if bg=='buffer200km':h=D.buffer(h,g[g.range_state.eq(arm)])
                p.append(h)
            coords=[h[['pc0','pc1','pc2']].to_numpy(float) for h in p]
            extent=D.bounds(np.vstack([e]+coords))
            B=[D.Lattice(v,h._area_weight.to_numpy(float),extent).p for v,h in zip(coords,p)]
            factors=D.analog(*B)[2:]
            L=[D.Lattice(v,np.ones(len(v)),extent) for v in (e[:len(n)],e[len(n):])]
            mass=[l.p*z/(l.p*z).sum() for l,z in zip(L,factors)]
            shared=np.minimum(*mass)
            a=np.sort(L[0].p.ravel())[::-1];c=a.cumsum()
            lo,hi=[a[np.searchsorted(c,q)] for q in (.5,.95)]
            bands=np.where(L[0].p>=lo,0,np.where(L[0].p>=hi,1,2))
            for arm,frame,l,z,m in zip(['native','introduced'],[n,i],L,factors,mass):
                high=(frame.corolla_lab_chroma_median.to_numpy()>cut)
                pix=lookup(frame)
                # Evaluate public climate response only on global grid, with no sample counts.
                pos=(pp/D.G.STEP-l.lo).T
                for k in range(3):
                    ratio=z*np.divide(shared,m,out=np.zeros_like(m),where=m>0)*(bands==k)
                    w=l.w*D.C.adjoint(l,ratio);w/=w.sum()
                    surface=gaussian_filter(ratio,sigma=D.G.H/D.G.STEP,mode='constant',truncate=4.)
                    v=map_coordinates(surface,pos,order=1,mode='constant')
                    np.testing.assert_allclose(v[pix]/v[pix].sum(),w,atol=1e-10)
                    weights['_'.join([sp.split()[-1],bg,arm,str(k)])]=v.astype('float32')
                    rows.append([sp,bg,arm,k,cut,w@high,1/(w@w)])
    np.savez_compressed('surfaces.npz',**weights)
    pd.DataFrame(rows,columns='species background arm zone cut high ess'.split()).to_csv('baseline.csv',index=False)

