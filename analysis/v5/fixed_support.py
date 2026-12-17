"""Continuous CV and CA trait dispersion on matched fine-scale support."""
import numpy as np,pandas as pd,json
from pathlib import Path
rows=[]
def analyse(sp,f,lab,x):
    valid=lab>=0
    x=x[valid];arm=lab[valid]
    lat=np.floor(f.latitude.to_numpy()[valid]+90).astype(int).clip(0,179)
    lon=np.floor((f.longitude.to_numpy()[valid]+180)%360).astype(int)
    fine=lat*1000+lon
    def aggregate(ids,a,y):
        u,idx=np.unique(ids,return_inverse=True);idx=idx.ravel()
        def sums(z):
            return np.bincount(idx*2+a,weights=z,minlength=len(u)*2).reshape(-1,2)
        n=sums(np.ones(len(y)))
        m=np.stack([sums(t)/np.maximum(1,n) for t in y.T],axis=2)
        v=sums(((y-m[idx,a])**2).sum(1))/np.maximum(n-1,1)
        return u,n,m,v
    u,n,m,v=aggregate(fine,arm,x)
    def coarse(id,g):return (id//1000//g)*1000+(id%1000//g)
    def harmonic(nn):return nn[:,0]*nn[:,1]/nn.sum(1)
    for threshold in [2,5,10]:
        z=n.min(1)>=threshold
        if z.sum()<3:continue
        sel=np.isin(fine,u[z])
        h=harmonic(n[z])
        for block in (10,20):
            ids=np.unique(coarse(fine,block))
            rng=np.random.default_rng(812+block)
            B=np.vstack([np.ones(len(ids)),rng.multinomial(len(ids),np.ones(len(ids))/len(ids),3999)])
            def estimate(id,w,val):
                mat=np.zeros((len(ids),3))
                np.add.at(mat,np.searchsorted(ids,coarse(id,block)),np.column_stack([w,w[:,None]*val]))
                a=B@mat
                with np.errstate(invalid='ignore',divide='ignore'):
                    ans=a[:,1:]/a[:,0,None]
                return ans[:,1]-ans[:,0],ans[0]
            base,baseval=estimate(u[z],h,v[z])
            for g in [1,2,5,10]:
                r=dict(sp=sp,minimum=threshold,block=block,grain=g,common=int(z.sum()),inside=int(n[z,0].sum()),outside=int(n[z,1].sum()),clusters=len(np.unique(coarse(u[z],block))))
                def add(k,t):
                    r[k]=t[0];r[k+'_lo'],r[k+'_hi']=np.nanquantile(t[1:],[.025,.975])
                def effect(mask,key):
                    a,b,c,d=aggregate(coarse(fine[mask],g),arm[mask],x[mask])
                    ok=b.min(1)>=threshold
                    e,means=estimate(a[ok]*g,harmonic(b[ok]),d[ok])
                    r[key+'_regions']=int(ok.sum())
                    r[key+'_n']=int(b[ok].sum())
                    r[key+'_V0'],r[key+'_V1']=means
                    add(key,e)
                    return e
                varying=effect(np.ones(len(x),bool),'varying')
                fixed=effect(sel,'fixed')
                # Hold the weight of each eligible 1 degree cell constant.
                big,idx=np.unique(coarse(u[z],g),return_inverse=True);idx=idx.ravel()
                H=np.bincount(idx,weights=h)
                w=h/H[idx]
                cm=np.zeros((len(big),2,3))
                np.add.at(cm,idx,m[z]*w[:,None,None])
                raw=((m[z]-cm[idx])**2).sum(2)
                # Subtract the expected variance of estimated fine-cell means under independent sampling.
                corr=raw-(1-w[:,None])*v[z]/n[z]
                extra,_=estimate(u[z],h,corr)
                naive,_=estimate(u[z],h,raw)
                add('base',base);add('locked',base+extra);add('locked_naive',base+naive)
                add('aggregation',extra);add('reweight',fixed-base-extra);add('support',varying-fixed)
                add('change',varying-base);add('fixed_change',fixed-base)
                if g==1:np.testing.assert_allclose([varying[0],fixed[0],extra[0]],[base[0],base[0],0],atol=1e-9)
                assert r['fixed_n']==sel.sum()
                rows.append(r)
                print('FIXSUP',json.dumps(r),flush=True)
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
        a=sn[cols].to_numpy(float)
        x=(si[cols].to_numpy(float)-a.mean(0))/a.std(0)
        analyse(sp,si,np.asarray(lab,dtype=int),x)
    pd.DataFrame(rows).to_csv('fixed.csv',index=False)
if __name__=='__main__':
    from analysis.v5.part2_biotic_distribution_response import T,A,N,R,OUT
    main()
