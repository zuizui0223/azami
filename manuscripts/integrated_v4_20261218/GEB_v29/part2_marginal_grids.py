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
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.ndimage import gaussian_filter
    fig,axs=plt.subplots(2,2,figsize=(7.5,7))
    fig.subplots_adjust(left=.12,right=.97,top=.87,bottom=.12,wspace=.28,hspace=.36)
    total=0;out=[];checks=[]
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
        def draw(ax,grids,axes):
            for a,color in zip(grids,['#237A76','#B66A3C']):
                ax.contour(*axes,a.T,levels=[cut(a,.95),cut(a,.50)],colors=[color],linewidths=[1,2])
            ax.spines[['top','right']].set_visible(False)
        ax=axs[0,j]
        draw(ax,[p.sum(axis=2),q.sum(axis=2)],[np.arange(ext[0][k],ext[1][k])*K.STEP for k in range(2)])
        ax.set(xlabel='Image angle (standardized)',ylabel='Corolla chroma (standardized)',title=sp+'\n3D floral overlap = '+format(ov,'.3f'))
        _,V=np.linalg.eigh(np.cov(x.T,ddof=0))
        Z=np.vstack((x,t))@V[:,-2:][:,::-1]
        bins=[np.arange(np.floor(Z[:,i].min())-2,np.ceil(Z[:,i].max())+2.25,.25) for i in range(2)]
        grids=[]
        for z in (Z[:n],Z[n:]):
            hist=np.histogram2d(z[:,0],z[:,1],bins=bins)[0];g=gaussian_filter(hist,2);grids.append(g/g.sum())
        np.savez_compressed(dest/f'marginal_grids_{j}.npz',
            floral_native=p.sum(axis=2),floral_introduced=q.sum(axis=2),
            floral_x=np.arange(ext[0][0],ext[1][0])*K.STEP,
            floral_y=np.arange(ext[0][1],ext[1][1])*K.STEP,
            climate_native=grids[0],climate_introduced=grids[1],
            climate_x=(bins[0][:-1]+bins[0][1:])/2,climate_y=(bins[1][:-1]+bins[1][1:])/2)
        ax=axs[1,j]
        draw(ax,grids,[(b[:-1]+b[1:])/2 for b in bins])
        ax.set(xlabel='Native climate PC1',ylabel='Native climate PC2',title='5D annual overlap = '+str([.084,.109][j]))
        out.append(dict(species=sp,native=n,introduced=m,floral_overlap=ov,shared_absolute_difference_fraction=fraction))
    assert total==161089
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([0],[0],color='#237A76',label='Native'),Line2D([0],[0],color='#B66A3C',label='Introduced')],ncol=2,loc='upper center',frameon=False)
    fig.text(.5,.04,'Marginal 50% and 95% density contours; overlap values refer to the full spaces.',ha='center',fontsize=8)
    fig.savefig(dest/'part2_density.png',dpi=300)
    fig.savefig(dest/'part2_density.pdf')
    pd.DataFrame(out).to_csv(dest/'report.csv',index=False)
if __name__=='__main__':main()
