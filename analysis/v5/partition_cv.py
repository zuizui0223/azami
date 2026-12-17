"""Exact decomposition of introduced CV trace; aggregate outputs only."""
import json, numpy as np, pandas as pd
from pathlib import Path
def check(f,lab,x,eco,bee):
    d=pd.DataFrame(dict(arm=lab,eco=eco,bee=bee,user=f.user_id.to_numpy()))
    for g in (1,2,5,10):
        d['g'+str(g)]=(np.floor((f.latitude.to_numpy()+90)/g)*1000+np.floor((f.longitude.to_numpy()+180)/g)).astype(int)
    keep=lab>=0
    known=keep&(eco!=ECO.MISSING)&(bee!='')
    rows=[]
    def run(name,keys,mask,g,axis=None):
        df=d.loc[mask].copy()
        df['id']=df.groupby(keys).ngroup()
        X=x[mask] if axis is None else x[mask,axis:axis+1]
        a=df.arm.to_numpy()
        ids=df.id.to_numpy()
        k=ids.max()+1
        i=2*ids+a
        def sumby(v):
            return np.bincount(i,weights=v,minlength=2*k).reshape(k,2)
        n=sumby(np.ones(len(i)))
        means=np.stack([sumby(c)/np.maximum(n,1) for c in X.T],2)
        v=sumby(((X-means[ids,a])**2).sum(1))/np.maximum(n,1)
        sq=(means**2).sum(2)
        shared=n.min(1)>0
        blocks=df.groupby('id')['g'+str(g)].first().to_numpy()
        assert df.groupby('id')['g'+str(g)].nunique().max()==1
        nb,idx=np.unique(blocks,return_inverse=True)
        rng=np.random.default_rng(493+g)
        B=np.vstack([np.ones(len(nb)),rng.multinomial(len(nb),np.ones(len(nb))/len(nb),1999)])
        def boot(z):
            y=np.zeros((len(nb),z.shape[1]))
            np.add.at(y,idx.ravel(),z)
            return B@y
        out={}
        def rec(tag,z):
            out[tag]=z[0]
            out[tag+'_lo'],out[tag+'_hi']=np.nanquantile(z[1:],[.025,.975])
        def diff(z):return z[:,1]-z[:,0]
        def terms(w,label):
            tot=boot(w)
            within=boot(w*v)/tot
            between=boot(w*sq)/tot-sum((boot(w*t)/tot)**2 for t in means.transpose(2,0,1))
            for desc,val in [('W',within),('B',between),('T',within+between)]:
                rec(label+desc,diff(val))
                for j in (0,1):out[label+desc+str(j)]=val[0,j]
            return within
        w=terms(n,'')
        wc=terms(n*shared[:,None],'common_')
        rec('support',diff(w)-diff(wc))
        ns=n*shared[:,None]
        local=(boot(ns*(v[:,1]-v[:,0])[:,None])/boot(ns)).mean(1)
        rec('local',local)
        rec('composition',diff(wc)-local)
        mass=ns.min(1)*ns.max(1)/np.maximum(1,ns.sum(1))
        terms(np.column_stack([mass,mass]),'balanced_')
        for m in [2,5,10]:
            ok=n.min(1)>=m
            out['pairs'+str(m)]=int(ok.sum())
            if ok.sum()<4:continue
            un=v*n/np.maximum(n-1,1)
            h=(mass*ok)[:,None]
            with np.errstate(invalid='ignore'):
                val=boot(h*(un[:,1]-un[:,0])[:,None])/boot(h)
            rec('unbiased'+str(m),val[:,0])
            out['neg'+str(m)]=int(((un[:,1]<un[:,0])&ok).sum())
        assert abs(out['T']-sum(out[t] for t in ['B','support','composition','local']))<1e-8
        if name=='geo5':assert abs(out['T']+.35961998946)<1e-7
        row=dict(name=name,block=g,regions=int(k),shared=int(shared.sum()),blocks=len(nb),n0=int(n[:,0].sum()),n1=int(n[:,1].sum()),shared0=int(ns[:,0].sum()),shared1=int(ns[:,1].sum()),**out)
        print('PARTCV',json.dumps(row),flush=True)
        rows.append(row)
    for g in [5,10]:
        for r in ([1,5] if g==5 else [1,2,5,10]):
            run('geo'+str(r),['g'+str(r)],keep,g)
        for j,t in enumerate(['chroma','angle','outline']):
            run(t,['g5'],keep,g,j)
        pd.DataFrame(rows).to_csv('cv_parts.csv',index=False)
        if known.sum():
            for label,keys in [('geocomplete',['g5']),('eco',['g5','eco']),('bee',['g5','bee']),('context',['g5','eco','bee']),('observer',['g5','eco','bee','user'])]:
                run(label,keys,known,g)
    pd.DataFrame(rows).to_csv('cv_parts.csv',index=False)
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
