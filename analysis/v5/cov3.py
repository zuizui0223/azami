"""Aggregate-only range contrasts. Native SD units; resample clusters jointly."""
from pathlib import Path
import numpy as np,pandas as pd,json
from scipy.stats import rankdata
rows=[]
L=[0,0,1];R2=[1,2,2]
def matrix(a):
    z=a[...,1:]/a[...,:1]
    mu=z[...,:3]
    var=z[...,3:6]-mu**2
    cov=z[...,6:9]-mu[...,L]*mu[...,R2]
    return np.concatenate([var,cov,cov/np.sqrt(var[...,L]*var[...,R2])],-1)
def stats(x):
    return np.column_stack([np.ones(len(x)),x,x*x,x[:,L]*x[:,R2]])
def compare(sp,mode,arm,x,cluster,label,w):
    mask=w>0
    arm=arm[mask];x=x[mask];w=w[mask]
    ids,idx=np.unique(cluster[mask],return_inverse=True)
    c=np.zeros((len(ids),2,10))
    np.add.at(c,(idx.ravel(),arm),stats(x)*w[:,None])
    obs=matrix(c.sum(0));delta=obs[1]-obs[0]
    rng=np.random.default_rng(20261217)
    k=len(ids);draw=[]
    for j in range(0,3999,64):
        m=min(64,3999-j)
        counts=rng.multinomial(k,np.ones(k)/k,size=m)
        trial=matrix((counts@c.reshape(k,20)).reshape(m,2,10))
        draw.append(trial[:,1]-trial[:,0])
    boot=np.vstack(draw)
    assert np.isfinite(boot).all()
    centered=boot-delta
    def pval(test,sim):return (1+np.sum(sim>=test,axis=0))/4000
    omnibus=[]
    for ind in [slice(0,6),slice(0,3),slice(3,6),slice(6,9)]:
        u=centered[:,ind];v=delta[ind]
        S=np.cov(u.T)
        assert np.linalg.matrix_rank(S)==len(v)
        inv=np.linalg.inv(S)
        omnibus.append(float(pval(v@inv@v,np.sum((u@inv)*u,axis=1))))
    row=dict(sp=sp,mode=mode,cluster=label,n=np.bincount(arm).tolist(),blocks=(c[:,:,0]>0).sum(0).tolist(),
        eff=[float(w[arm==g].sum()**2/(w[arm==g]**2).sum()) for g in range(2)],
        values=obs.tolist(),delta=delta.tolist(),ci=np.quantile(boot,[.025,.975],axis=0).tolist(),
        p=pval(abs(delta),abs(centered)).tolist(),global_p=omnibus)
    rows.append(row)
    print('COV3',json.dumps(row),flush=True)
def analyse(sp,sn,si,lab,cols,axes):
    f=pd.concat([sn,si],ignore_index=True)
    n=len(sn)
    arm=(np.arange(len(f))>=n).astype(int)
    raw=f[cols].to_numpy(float)
    x=(raw-raw[:n].mean(0))/raw[:n].std(0)
    def geo(g):return (np.floor((f.latitude.to_numpy()+90)/g)*1000+np.floor((f.longitude.to_numpy()+180)/g)).astype(int)
    user=f.user_id.to_numpy()
    def equal(k):
        j=pd.DataFrame(dict(a=arm,k=k))
        return 1/j.groupby(['a','k']).a.transform('size').to_numpy()
    for label,b in [('5deg',geo(5)),('10deg',geo(10)),('observer',user)]:
        compare(sp,'primary',arm,x,b,label,np.ones(len(f)))
    for mode,b in [('equal_user',user),('equal_1deg',geo(1))]:
        compare(sp,mode,arm,x,geo(5),'5deg',equal(b))
    # Group-specific ranks for sensitivity to scale and outliers
    ranks=np.vstack([rankdata(t,axis=0)/len(t) for t in [x[:n],x[n:]]])
    compare(sp,'rank',arm,ranks,geo(5),'5deg',np.ones(len(f)))
    # Geographic centering removes differences between cell means.
    tmp=pd.DataFrame(x)
    by=tmp.groupby([arm,geo(1)])
    centered=(tmp-by.transform('mean')).to_numpy()
    compare(sp,'within_1deg',arm,centered,geo(5),'5deg',(by[0].transform('size').to_numpy()>=5).astype(float))
    for q in (3,4):
        env=f[axes].to_numpy(float)
        assert np.isfinite(env).all()
        codes=sum(np.searchsorted(np.quantile(t[:n],np.arange(1,q)/q),t)*q**j for j,t in enumerate(env.T))
        counts=np.bincount(2*codes+arm,minlength=2*q**5).reshape(-1,2)
        w=counts[codes,1-arm]/counts[codes].sum(1)
        compare(sp,'climate'+str(q),arm,x,geo(5),'5deg',w)
    for g in (5,10):
        compare(sp,'exterior',np.asarray(lab,dtype=int),x[n:],geo(g)[n:],str(g)+'deg',(lab>=0).astype(float))
def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    import analysis.v5.native_pca_env_fullcoverage as full
    from analysis.v4.native_climate_source_archive import choose_url_paths
    def official_urls(key):
        if key=='rsds_mean':
            return [choose_url_paths(key)[0]]*2
        file=f'CHELSA_{key}_1981-2010_V.2.1.tif'
        return [f'https://zhc-c.s3.cloud.switch.ch/chelsa02/chelsa/global/bioclim/{key}/1981-2010/{file}']*2
    full.choose_url_paths=official_urls
    auth=A.authority_source((A.ROOT/'private/authority350.zip').read_bytes())
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    ids=wild.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id']).obs_id
    assert len(ids)==144178
    land=A.background_mesh(auth)
    wild,land,receipt=full.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=A.ROOT/'private/rasters')
    for key,info in receipt.items():
        print('VERIFIED',key,info['source_SHA256'],info['wild_pixels_finite'],info['background_pixels_finite'],flush=True)
    assert len(receipt)==5
    items=[];sites=set()
    cols=list(R.cols())
    for sp,f in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ids)
        print('ROSTER',sp,len(sn),len(si),int((lab==1).sum()),flush=True)
        analyse(sp,sn,si,np.asarray(lab),cols,list(A.AXES))
    assert len(rows)==22
    Path('cov3.json').write_text(json.dumps(rows))
if __name__=='__main__':
    from analysis.v5.part2_biotic_distribution_response import T,A,N,R,OUT
    main()
