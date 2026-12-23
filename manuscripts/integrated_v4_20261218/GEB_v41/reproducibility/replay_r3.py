"""Full observation 5D KDE, aggregate exports only. No geographic aggregation."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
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
    dest=root/'v41_replay';dest.mkdir(exist_ok=True)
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
    total=0;out=[];checks=[]
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        y=np.vstack(F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float)))
        ext=K.J.extent(y)
        p=K.J.smooth(y[:n],np.ones(n)/n,ext)[0]
        q=K.J.smooth(y[n:],np.ones(m)/m,ext)[0]
        floral=float(np.minimum(p,q).sum())
        rng=np.random.default_rng(20261219+n)
        M=16384
        Z=np.vstack([a[rng.integers(len(a),size=3*M)]+H*rng.standard_normal((3*M,5)) for a in (x,t)])
        runs=np.arange(len(Z))//M%3
        fs0,fs1=[density(Z,a,np.ones((len(a),1))/len(a))[:,0] for a in (x,t)]
        prop=(fs0+fs1)/2
        assert np.all(prop>0)
        for rep in [-1,0,1,2]:
            keep=np.ones(len(Z),bool) if rep<0 else runs==rep
            mix=prop[keep]
            a,b=fs0[keep],fs1[keep]
            m0,m1=np.mean(a/mix),np.mean(b/mix)
            overlap=float(np.mean(np.minimum(a/m0,b/m1)/mix))
            out.append(dict(species=sp,rep=rep,floral_overlap=floral,climate_overlap=overlap,native=n,introduced=m))
        # Non-geographic integration inputs only; no locations, individual rows, or identifiers.
        np.savez_compressed(dest/('integration_'+('CA' if n==45875 else 'CV')+'.npz'),
                            floral_native=p,floral_introduced=q,density_native=fs0,density_introduced=fs1,batches=runs)
    assert total==161089 and len(out)==8
    out=pd.DataFrame(out)
    reference=Path(sys.argv[1])
    annual=pd.read_csv(reference/'annual5_v19.csv').query('bg=="raw"')
    flower=pd.read_csv(reference/'GEB_v29/inputs/report.csv')
    matched=out.merge(annual,on=['species','rep'],validate='one_to_one').merge(flower[['species','floral_overlap']],on='species',suffixes=('','_ref'),validate='many_to_one')
    assert len(matched)==8
    np.testing.assert_allclose(matched.climate_overlap,matched.overlap,atol=1e-7,rtol=0)
    np.testing.assert_allclose(matched.floral_overlap,matched.floral_overlap_ref,atol=1e-7,rtol=0)
    out.to_csv(dest/'replay.csv',index=False)
    print('PASS all eight annual raw overlaps and both floral overlaps',flush=True)
if __name__=='__main__':
    test()
    if '--self-test' not in sys.argv:main()

