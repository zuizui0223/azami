"""CV dispersion: common-support standardization before pooling. Aggregate only."""
from pathlib import Path
import numpy as np,pandas as pd,json
def trace(v):
    return v[...,4]/v[...,0]-((v[...,1:4]/v[...,0,None])**2).sum(-1)
def pooled(x,w,arm):
    vec=np.column_stack([np.ones(len(x)),x,(x*x).sum(1)])*w[:,None]
    return np.hstack([vec*(arm==i)[:,None] for i in [0,1]])
def intervals(z,k):
    u,ind=np.unique(k,return_inverse=True)
    a=np.zeros((len(u),z.shape[1]))
    np.add.at(a,ind.ravel(),z)
    rng=np.random.default_rng(629)
    def diff(t):
        if t.shape[-1]==10:return trace(t[...,5:])-trace(t[...,:5])
        return (t[...,2]-t[...,1])/t[...,0]
    with np.errstate(invalid='ignore',divide='ignore'):
        draws=np.concatenate([diff(rng.multinomial(len(u),np.full(len(u),1/len(u)),size=m)@a) for m in [100]*19+[99]])
        loo=diff(a.sum(0)-a)
    assert np.isfinite(draws).sum()>=1950
    return [len(u),*np.nanquantile(draws,[.025,.975]),np.nanmin(loo),np.nanmax(loo)]
def check(f,lab,x,eco,bee):
    keep=lab>=0
    d=pd.DataFrame(dict(arm=lab,user=f.user_id.to_numpy(),eco=eco,bee=bee))
    for g in (1,2,5,10):
        d['g'+str(g)]=(np.floor((f.latitude.to_numpy()+90)/g)*1000+np.floor((f.longitude.to_numpy()+180)/g)).astype(int)
    known=(eco!=ECO.MISSING)&(bee!='')&keep
    assert d.user.notna().all() and np.isfinite(x).all()
    rows=[]
    def run(name,keys,mask,minimum=1,equal=False):
        df=d.loc[mask].copy()
        df['id']=df.groupby(keys,sort=False).ngroup() if keys else 0
        n=df.groupby(['id','arm']).size().unstack(fill_value=0)
        n=n[n.min(axis=1)>=minimum]
        if len(n)==0:return
        sub=df[df.id.isin(n.index)]
        ix=sub.index.to_numpy()
        X=x[ix]; arm=lab[ix]
        mass=1/(1/n[0]+1/n[1])
        if equal:mass[:]=1
        mass/=mass.sum()
        w=sub.id.map(mass).to_numpy()/sub.groupby(['id','arm']).arm.transform('size').to_numpy()
        z=pooled(X,w,arm)
        assert np.allclose(z.sum(0)[[0,5]],1)
        a,b=trace(z.sum(0).reshape(2,5))
        if name=='raw':assert abs(b-a+.35961998946)<1e-7
        if minimum>1:
            V=pd.DataFrame(X).groupby([sub.id.to_numpy(),arm]).var().sum(axis=1).unstack().loc[n.index]
            a,b=mass.to_numpy()@V.to_numpy()
            z=np.column_stack([mass,V.to_numpy()*mass.to_numpy()[:,None]])
            sub=sub.drop_duplicates('id').set_index('id').loc[n.index]
        row=dict(name=name,strata=len(n),inside=int(n[0].sum()),outside=int(n[1].sum()),
                 users=int(d.loc[ix].user.nunique()),eco=int(d.loc[ix].eco.nunique()),bee=int(d.loc[ix].bee.nunique()),
                 ess0=float(1/(w[arm==0]**2).sum()),ess1=float(1/(w[arm==1]**2).sum()),
                 V0=a,V1=b,delta=b-a,pct=100*(b/a-1))
        for k in ['g5','g10','user']:
            if minimum>1 and k=='user' and 'user' not in keys:continue
            for h,v in zip(['n','lo','hi','omit_min','omit_max'],intervals(z,sub[k].to_numpy())):
                row[k+'_'+h]=v
        rows.append(row)
        print('CVROW',json.dumps(row),flush=True)
    run('raw',[],keep)
    run('geo_all',['g5'],keep)
    run('observer_all',['user'],keep)
    run('complete',[],known)
    for k in ['g5','user','eco','bee']:
        run(k,[k],known)
    base=['g5','eco','bee']
    run('geo_eco',base[:2],known)
    run('context',base,known)
    run('geo_user',['g5','user'],known)
    run('joint',base+['user'],known)
    run('joint_equal',base+['user'],known,equal=True)
    for g in ['g1','g2','g10']:
        run('joint_'+g,[g,'eco','bee','user'],known)
    run('within_context',base,known,2)
    run('within_joint',base+['user'],known,2)
    pd.DataFrame(rows).to_csv('CV_dispersion.csv',index=False)
    print('DONE',len(rows))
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
        if sp!="Cirsium vulgare":continue
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ids)
        print('ROSTER',sp,len(sn),len(si),int((lab==1).sum()),flush=True)
        grid,pr,tree,shared=T.source()
        assert len(grid)==2647 and len(shared)==3369
        bee=T.assign(grid,si)
        eco,rc=ECO.assign(si,C.ECO_ROOT)
        assert rc['status']=='SOURCE_GATE_PASSED'
        a=sn[cols].to_numpy(float)
        x=(si[cols].to_numpy(float)-a.mean(0))/a.std(0)
        check(si,np.asarray(lab),x,eco[:,0],bee)
if __name__=='__main__':
    from analysis.v5.part2_biotic_distribution_response import T,A,N,R,OUT,ECO,C
    main()
