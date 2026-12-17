"""Continuous traits. Aggregate moments and smoothed density fields only."""
import numpy as np, pandas as pd, json,zlib,base64
from pathlib import Path
from analysis.v5.part2_biotic_distribution_response import T,A,N,R,OUT
from scipy.special import ndtr
from itertools import combinations
rows=[]; fields={}
def report(tag,*args):
    row=[tag,*args]
    rows.append(row)
    print('MORPH',json.dumps(row),flush=True)

def moments(a):
    mu=a[...,:3]/a[...,9:10]
    var=a[...,3:6]/a[...,9:10]-mu**2
    cov=a[...,6:9]/a[...,9:10]-mu[...,[0,0,1]]*mu[...,[1,2,2]]
    cor=cov/np.sqrt(var[...,[0,0,1]]*var[...,[1,2,2]])
    return np.concatenate([mu,var,var.sum(-1,keepdims=True),cov,cor],axis=-1)

def analyse(sp,sn,si,lab,cols):
    key='CA' if sp.endswith('arvense') else 'CV'
    data=[sn,si.loc[lab==0],si.loc[lab==1]]
    raw=sn[cols].to_numpy(float)
    mu=raw.mean(0);sd=raw.std(0)
    report('axes',key,cols,mu.tolist(),sd.tolist())
    axis=np.linspace(-5,5,51)
    dv=.2**3
    allm=[];dens=[];masks=[];boots={5:[],10:[]}
    for j,f in enumerate(data):
        x=(f[cols].to_numpy(float)-mu)/sd
        v=np.column_stack([x,x*x,x[:,[0,0,1]]*x[:,[1,2,2]],np.ones(len(x))])
        m=moments(v.sum(0));allm.append(m)
        report('moments',key,j,len(f),m.tolist())
        for g in boots:
            b=np.floor((f.latitude+90)/g)*1000+np.floor((f.longitude+180)/g)
            arr=pd.DataFrame(v).groupby(b.to_numpy()).sum()
            boots[g].append(arr)
        D=np.zeros((51,51,51))
        for p in range(0,len(x),1500):
            a,b,c=[np.exp(-2*(col[:,None]-axis)**2)/(.5*np.sqrt(2*np.pi)) for col in x[p:p+1500].T]
            D+=(a.T@(b[:,:,None]*c[:,None,:]).reshape(len(a),-1)).reshape(D.shape)
        D/=len(x)
        mass=D.sum()*dv
        assert mass>.95
        d=np.sort(D.ravel())[::-1]
        cuts=d[np.searchsorted(np.cumsum(d)*dv,[.5,.95])]
        edge=max(np.take(D,[0,-1],axis=k).max() for k in range(3))
        report('density',key,j,float(mass),float(edge),cuts.tolist(),float(D.max()))
        masks.append([D>=c for c in cuts]);dens.append(D)
        # Display-only 8-bit square-root coding
        buf=np.rint(np.sqrt(D/D.max())*255).astype('uint8')
        fields[key+str(j)]=buf
        val=base64.b64encode(zlib.compress(buf.tobytes(),9)).decode()
        for i in range(0,len(val),3000):print('FIELD',key+str(j),i,val[i:i+3000],flush=True)
    for a,b in combinations(range(3),2):
        for j,level in enumerate([50,95]):
            u,w=masks[a][j],masks[b][j]
            report('overlap',key,a,b,level,float(u.sum()*dv),float(w.sum()*dv),float((u&w).sum()/w.sum()),float((u&w).sum()/(u|w).sum()),float(np.minimum(dens[a],dens[b]).sum()*dv))
    for g,groups in boots.items():
        rng=np.random.default_rng(712+g)
        union=groups[1].index.union(groups[2].index)
        draws=[]
        for j,arr in enumerate(groups):
            if j==0 or j==1:
                k=len(arr) if j==0 else len(union)
                mult=rng.multinomial(k,np.ones(k)/k,size=1999)
            if j:arr=arr.reindex(union,fill_value=0)
            draws.append(moments(mult@arr.to_numpy()))
        for a,b in combinations(range(3),2):
            delta=draws[b]-draws[a]
            assert np.isfinite(delta).all()
            report('block',key,g,a,b,np.quantile(delta,[.025,.975],axis=0).tolist())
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
        analyse(sp,sn,si,np.asarray(lab),cols)
    Path('moments.json').write_text(json.dumps(rows))
    np.savez_compressed('fields.npz',**fields)
if __name__=='__main__':main()
