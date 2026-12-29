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

from analysis.v5.part2_hypervolume import native_splits,flip_patterns,VARIABLES,T as HIST
from analysis.v5.part2_novelty_cloud import make_joint_cells
from scipy.stats import rankdata
from scipy.special import logsumexp
from statsmodels.stats.multitest import multipletests
cloud=[];fits=[];means=[]
def rank_test(sp,scope,a,b,g):
    a=rankdata(a)/len(a);b=rankdata(b)/len(b)
    ss=[];sx=[];sy=[];ids=[]
    for k in np.unique(g):
        m=g==k
        if m.sum()<3:continue
        u=a[m]-a[m].mean();v=b[m]-b[m].mean()
        if u@u<=0 or v@v<=0:continue
        ss.append(float(u@v));sx.append(float(u@u));sy.append(float(v@v));ids.append(k)
    den=np.sqrt(sum(sx)*sum(sy))
    if len(ss)<8 or den<=0:
        return dict(species=sp,scope=scope,status="insufficient_support",blocks=len(ss),p=np.nan)
    s=np.array(ss);obs=s.sum()/den
    if scope=='main_split':
        xy=np.vstack([np.column_stack([z[g==k]-z[g==k].mean() for z in (a,b)]) for k in ids])
        x,y=xy.T
        np.testing.assert_allclose(np.corrcoef(x,y)[0,1],obs,atol=1e-12)
        grid=np.linspace(-1,1,51)
        h=np.histogram2d(x,y,bins=(grid,grid))[0]
        assert h.sum()==len(x)
        for i,j in zip(*np.nonzero(h)):
            cloud.append(dict(species=sp,i=i,j=j,count=int(h[i,j])))
        for k,ix in enumerate(np.array_split(np.argsort(x),10)):
            means.append(dict(species=sp,group=k,n=len(ix),x=x[ix].mean(),y=y[ix].mean()))
        weights=np.random.default_rng(20261230).multinomial(len(ids),np.ones(len(ids))/len(ids),size=9999)
        lo,hi=np.quantile((weights@s)/(weights@np.array(sx)),[.025,.975])
        fits.append(dict(species=sp,n=len(x),blocks=len(ids),rho=obs,slope=s.sum()/sum(sx),lo=lo,hi=hi,xmin=x.min(),xmax=x.max()))
    flips,exact=flip_patterns(len(s))
    null=(1-2*flips)@s/den
    p=float(np.mean(abs(null)>=abs(obs)-1e-12))
    loo=[(s.sum()-s[i])/np.sqrt((sum(sx)-sx[i])*(sum(sy)-sy[i])) for i in range(len(s))]
    return dict(species=sp,scope=scope,status="estimated",blocks=len(ss),
        cells=int(np.isin(g,ids).sum()),rho_within_region=obs,p=p,exact=exact,permutations=len(flips),
        loo_min=min(loo),loo_max=max(loo))



def rarity(ref,points):
    step=max(32,min(1024,3500000//len(ref)))
    return np.concatenate([-logsumexp(-2*cdist(q,ref,'sqeuclidean'),axis=1) for q in np.array_split(points,1+len(points)//step)])
def tests(sp,sn,si,traits,axes,tag,rows):
    def cells(d):
        a=d.copy()
        a[HIST]=d[list(traits)].to_numpy()
        a[list(VARIABLES)]=d[list(axes)].to_numpy()
        c=make_joint_cells(a)
        assert c.photos.sum()==len(a.dropna(subset=HIST).loc[lambda v:v[HIST[0]].between(0,180)])
        return c
    n,i=cells(sn),cells(si)
    g=i.block.to_numpy()
    splits=native_splits(n.block.to_numpy())
    assert len(splits)==32
    def scores(train):
        values=[]
        for cols in [list(VARIABLES),HIST]:
            a=n[cols].to_numpy(float)[train];b=i[cols].to_numpy(float)
            values.append(rarity(a/a.std(0),b/a.std(0)))
        return values
    for mode,v in [('split',np.mean([scores(t) for t,_ in splits],axis=0)),('full',scores(np.arange(len(n))))]:
        r=rank_test(sp,tag+'_'+mode,*v,g)
        r.update(native_cells=len(n),introduced_cells=len(i))
        rows.append(r)
        print('ASSOC',r,flush=True)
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
    rows=[];binary=[]
    assert set(R.cols())=={'scan_orientation_image_vertical_angle','scan_corolla_lab_chroma','scan_capitulum_outline_aspect_ratio'},R.cols()
    for sp,g0 in wild.groupby('taxon_name',sort=True):
        g=g0.sort_values('obs_id',kind='stable')
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn0,si0,_,_,_=T.cohort(sp,g,env,ref_ids)
        j=int(sp.endswith('vulgare'))
        orig=g[g.obs_id.isin(ref_ids)].dropna(subset=list(VARIABLES))
        tests(sp,orig[orig.range_state=='native'],orig[orig.range_state=='introduced'],HIST,VARIABLES,'historical',rows)
        field='scan_capitulum_outline_aspect_ratio'
        _,sn,_=pair(sn0,sn0.obs_id,axis,field=field)
        _,si,_=pair(si0,si0.obs_id,axis,field=field)
        assert (len(sn),len(si))==[(45800,40479),(30494,43989)][j]
        traits=['scan_orientation_image_vertical_angle','scan_corolla_lab_chroma',field]
        tests(sp,sn,si,traits,A.AXES,'main',rows)
        pd.DataFrame(rows).to_csv(dest/'assoc.csv',index=False)
    d=pd.DataFrame(rows)
    for k,a in d.groupby('scope'):
        assert len(a)==2
        d.loc[a.index,'holm2']=multipletests(a.p,method='holm')[1]
    d.to_csv(dest/'assoc.csv',index=False)
    for name,table in [('cloud',cloud),('fits',fits),('means',means)]:
        pd.DataFrame(table).to_csv(dest/(name+'.csv'),index=False)
    print(d.to_string(index=False),flush=True)
if __name__=='__main__':main()
