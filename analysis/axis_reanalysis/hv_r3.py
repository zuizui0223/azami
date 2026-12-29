"""Same Gaussian densities as adopt_r3. Only paired volume summaries are exported."""
import sys
from axis_join import pair,read_axis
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


def compare(a,b,q,proposal=None):
    def region(f):
        v=f.ravel()
        k=np.argsort(-v)
        w=v[k] if proposal is None else v[k]/proposal[k]
        level=v[k[np.searchsorted(w.cumsum(),q*w.sum())]]
        return f>=level
    def volume(m):
        return m.sum()*.25**3 if proposal is None else (m/proposal).mean()
    A,B=region(a),region(b)
    s,t,u=volume(A),volume(B),volume(A&B)
    assert 0<=u<=min(s,t) and min(s,t)>0
    return dict(jaccard=u/(s+t-u),introduced_in_native=u/t,native_in_introduced=u/s,volume_ratio=t/s,native_volume=s,introduced_volume=t,intersection=u)

def lattice(a,b):
    np.testing.assert_allclose([a.sum(),b.sum()],1,atol=1e-6)
    return dict(kde=np.minimum(a,b).sum(),**compare(a,b,.95))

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
    axis=read_axis(private/'axis')
    from analysis.v5 import v143_part2_raw_full_sequence as core
    from analysis.v5 import v143_part2_raw_observations as raw
    from scipy.ndimage import gaussian_filter
    from scipy.spatial.distance import cdist
    from analysis.v5 import part2_probability_pilot as CP
    totals=[]; rows=[]; maps=[]; refrows=[]
    results=[]; checks=[]
    def save():
        pd.DataFrame(results).to_csv(dest/'volume_summary.csv',index=False)
        pd.DataFrame(checks).to_csv(dest/'benchmarks.csv',index=False)
    def climate_mc(x,t,seed,M=16384,reps=3):
        rng=np.random.default_rng(seed)
        Z=np.vstack([a[rng.integers(len(a),size=reps*M)]+H*rng.standard_normal((reps*M,5)) for a in (x,t)])
        run=np.arange(len(Z))//M%reps
        f=density(Z,x,np.ones(len(x))/len(x));g=density(Z,t,np.ones(len(t))/len(t))
        prop=(f+g)/2
        assert np.all(prop>0)
        for rep in range(reps):
            keep=run==rep;a=f[keep];b=g[keep];p=prop[keep]
            ov=float(np.mean(np.minimum(a/np.mean(a/p),b/np.mean(b/p))/p))
            for q in [.90,.95,.99]:
                results.append(dict(species=sp,space='climate5',q=q,rep=rep,kde=ov,**compare(a,b,q,p)))
        np.testing.assert_allclose(np.mean([v['kde'] for v in results if v['space']=='climate5' and v['species']==sp and v['q']==.95]),[.08478301672049741,.1104115679692746][j],atol=1e-7)
    for sp,g0 in wild.groupby('taxon_name',sort=True):
        g=g0.sort_values('obs_id',kind='stable')
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn0,si0,_,x0,t0=T.cohort(sp,g,env,ref_ids)
        n0,m0=len(sn0),len(si0)
        assert (n0,m0)=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        j=0 if sp=='Cirsium arvense' else 1
        # Frozen geographic climate-reference construction, independent of outline eligibility.
        cf=g.dropna(subset=list(A.AXES))
        en,ei=[env[env._range==k] for k in A.RANGES]
        rn,ri=[cf[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
        alln,alli=[cf[cf.range_state==k] for k in A.RANGES]
        tr,edges,oldnat,oldinv=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
        np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,core.OLD_D[sp],atol=1e-5)
        nat,inv=core.raw_pca(tr,edges,en,ei,alln,alli)["records"]
        labels=raw.classify(si0,tr,edges,nat)
        assert tuple(int((labels==k).sum()) for k in (0,1,-1))==CP.EXPECTED[sp]
        labs=pd.Series(labels,index=si0.obs_id)
        original_y=np.vstack(F.zscale(sn0[R.cols()].to_numpy(float),si0[R.cols()].to_numpy(float)))
        oldext=K.J.extent(original_y)
        old_p=K.J.smooth(original_y[:n0],np.ones(n0)/n0,oldext)[0]
        old_q=K.J.smooth(original_y[n0:],np.ones(m0)/m0,oldext)[0]
        original_overlap=float(np.minimum(old_p,old_q).sum())
        np.testing.assert_allclose(original_overlap,[.9547719922829536,.9376072353980882][j],atol=1e-9)
        cols=R.cols();field='scan_capitulum_outline_aspect_ratio'
        a,sn,cn=pair(sn0,sn0.obs_id,axis,field=field)
        b,si,ci=pair(si0,si0.obs_id,axis,field=field)
        n,m=len(sn),len(si)
        assert (n,m)==[(45800,40479),(30494,43989)][j]
        label=si.obs_id.map(labs).to_numpy()
        assert np.isfinite(label).all()
        y=np.vstack(F.zscale(sn[cols].to_numpy(float),si[cols].to_numpy(float)))
        ext=K.J.extent(y)
        def kde(z):return K.J.smooth(z,np.ones(len(z))/len(z),ext)[0]
        p,q=kde(y[:n]),kde(y[n:])
        ov=float(np.minimum(p,q).sum())
        np.testing.assert_allclose(ov,[.956195705871272,.938343510933641][j],atol=1e-9)
        x,t=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))

        e,_=D.scale_annual(sn,si,env,x,t)
        ce=K.J.extent(e);cp=K.J.smooth(e[:n],np.ones(n)/n,ce)[0];cq=K.J.smooth(e[n:],np.ones(m)/m,ce)[0]
        np.testing.assert_allclose(np.minimum(cp,cq).sum(),[.24762173792467587,.38015393881179843][j],atol=1e-7)
        for space,left,right in [('floral3',p,q),('climate3',cp,cq),('floral_exterior',p,kde(y[n:][label==1]))]:
            for mass in [.90,.95,.99]:
                results.append(dict(species=sp,space=space,q=mass,rep=0,kde=np.minimum(left,right).sum(),**compare(left,right,mass)))
            print('R3',sp,space,results[-2],flush=True)
        save()
        rng=np.random.default_rng(20261222+j);depth=min(n//2,m)
        for k in range(24):
            order=rng.permutation(n);aa=order[:depth];bb=order[depth:2*depth];ii=rng.choice(m,depth,replace=False)
            ka,kb,ki=kde(y[aa]),kde(y[bb]),kde(y[n+ii])

            for kind,right in [('random_native',kb),('random_introduced',ki)]:
                checks.append(dict(species=sp,kind=kind,rep=k,**lattice(ka,right)))
        regions=(np.floor((sn.latitude.to_numpy()+90)/20).astype(int)*100+np.floor((sn.longitude.to_numpy()+180)/20).astype(int))
        for k,reg in enumerate(np.unique(regions)):
            aa=regions==reg;bb=~aa
            if aa.sum()<20 or bb.sum()<20 or sn.loc[aa,'user_id'].nunique()<10:continue

            checks.append(dict(species=sp,kind='geographic_holdout',rep=k,**lattice(kde(y[:n][bb]),kde(y[:n][aa]))))
        save()
        climate_mc(x,t,20261219+n0)
        save()
    assert len(results)==36
    print('PASS R3 all 160762 observations',flush=True)
if __name__=='__main__':main()
