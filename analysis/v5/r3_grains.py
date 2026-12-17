"""Continuous 95% Gaussian KDE hypervolumes, aggregate output only."""
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from pathlib import Path

def density(q,x):
    out=[]
    for i in range(0,len(q),96):
        d=cdist(q[i:i+96],x,'sqeuclidean')
        d *= -2.
        out.append(np.exp(d,out=d).mean(1))
    return np.concatenate(out)/(np.sqrt(2*np.pi)*.5)**x.shape[1]

def hv(a,b,seed,m=16384):
    # 50/50 mixture importance integration. Independent calibration and evaluation.
    rng=np.random.default_rng(seed)
    def sample(x,n):
        return x[rng.integers(len(x),size=n)]+rng.normal(0,.5,(n,x.shape[1]))
    ca,cb=[np.quantile(density(sample(x,m),x),.05) for x in [a,b]]
    q=np.vstack([sample(x,m) for x in [a,b]])
    da,db=density(q,a),density(q,b)
    w=2/(da+db)
    u,v=da>=ca,db>=cb
    va,vb,shared=[(w*mask).mean() for mask in [u,v,u&v]]
    assert min(va,vb)>0 and shared<=min(va,vb)
    return dict(Vn=va,Vi=vb,ratio=vb/va,share=shared/vb,intersection=shared)

def grid(f,g):
    return [np.minimum(180*g-1,np.floor((f.latitude+90)*g)).to_numpy(),
            np.floor(((f.longitude+180)%360)*g).to_numpy()]

def analyse(sp,mode,sn,si,lab,cols):
    climate=list(A.AXES)
    keys=cols+climate
    n=sn[keys].astype(float)
    i=si[keys].astype(float)
    assert np.isfinite(n).all().all() and np.isfinite(i).all().all()
    mu=n.mean();sd=n.std(ddof=0)
    def fit(g,kind,x,y):
        axes=climate if kind=='climate' else cols
        a=((x[axes]-mu[axes])/sd[axes]).to_numpy()
        b=((y[axes]-mu[axes])/sd[axes]).to_numpy()
        for r in range(3):
            row=dict(species=sp,mode=mode,degree=g,kind=kind,n=len(a),m=len(b),rep=r)
            row.update(hv(a,b,9231+r))
            print('HV',row,flush=True)
            results.append(row)
    lab=np.asarray(lab)
    for k in [1,2,4,10]:
        sel=lab>=0
        d=i.loc[sel].copy()
        d['outside']=lab[sel]
        groups=d.groupby(grid(si.loc[sel],k))
        f=groups.outside.agg(['sum','size'])
        pos=f['sum']>0
        majority=2*f['sum']>f['size']
        tie=2*f['sum']==f['size']
        row=dict(species=sp,mode=mode,degree=1/k,all_cells=len(i.groupby(grid(si,k))),valid=len(f),
                 any_out=int(pos.sum()),tie=int(tie.sum()),majority=int(majority.sum()),
                 total_out=int(f['sum'].sum()),kept=int(f['sum'][majority].sum()),
                 inside_mixed=int((f['size']-f['sum'])[majority].sum()),unknown=int((~sel).sum()))
        print('GRID',row,flush=True)
        support.append(row)
        if mode=='legacy' and k==1:
            assert majority.sum()==(30 if sp=='Cirsium arvense' else 190)
        gn=n.groupby(grid(sn,k)).median()
        fit(1/k,'majority',gn,groups.median().loc[majority])
        if mode=='full':
            fit(1/k,'exterior_only',gn,i.loc[lab==1].groupby(grid(si.loc[lab==1],k)).median())
            fit(1/k,'climate',gn,i.groupby(grid(si,k)).median())
    if mode=='full':
        fit(0,'exterior_only',n,i.loc[lab==1])
        fit(0,'climate',n,i)

results=[];support=[]
from analysis.v5.part2_biotic_distribution_response import T,A,N,R,OUT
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

        d=f.loc[f.obs_id.isin(ids)].sort_values('obs_id').dropna(subset=list(A.AXES))
        dn,di=[d[d.range_state==k] for k in ['native','introduced']]
        tr,edges,nat,_=N._pca_env_2d(env[env._range=='native'],env[env._range=='introduced'],dn,di,return_grid=True)
        dn,di=R.eligible(dn),R.eligible(di)
        coords=tr(di)
        uv=np.column_stack([np.searchsorted(e,coords[:,j],side="right")-1 for j,e in enumerate(edges)])
        for j,e in enumerate(edges):uv[coords[:,j]==e[-1],j]=len(e)-2
        inside=np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
        dl=np.full(len(di),-1)
        dl[inside]=(~N._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
        analyse(sp,'legacy',dn,di,dl,cols)
        analyse(sp,'full',sn,si,lab,cols)
    assert len(support)==16 and len(results)==108
    pd.DataFrame(results).to_csv('hv.csv',index=False)
    pd.DataFrame(support).to_csv('support.csv',index=False)
if __name__=='__main__':main()
