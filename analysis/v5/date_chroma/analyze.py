"""Paired out-of-range and within-range climate prediction on the same records.
No measurement, record identifier, block identifier or observer is exported.
"""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
AX=['chelsa_bio01','chelsa_bio04','chelsa_bio12','chelsa_bio15','chelsa_rsds_mean']
SP=['Cirsium arvense','Cirsium vulgare']
YEAR=365.2425
D=Path(__file__).resolve().parent/'output'
B=2999
def rng(*x):
    return np.random.default_rng(int.from_bytes(hashlib.sha256(str(x).encode()).digest()[:8],'little'))
def ph(x):
    return np.arctan2(x[...,1],x[...,0])
def offset(x,y):
    return np.angle(np.exp(1j*(ph(x)-ph(y))))*YEAR/(2*np.pi)
def spatial(x,size=5):
    r=np.minimum(np.floor((x.latitude.to_numpy()+90)/size),180/size-1)
    c=np.floor(((x.longitude.to_numpy()+180)%360)/size)
    return (r*(360/size)+c).astype(int)
def foldid(k):
    return int.from_bytes(hashlib.sha256(f'2026121431|spatial_fold|{k}'.encode()).digest()[:8],'little')%3
def addvars(x,sz=5):
    x=x.copy()
    x['block']=spatial(x,sz)
    x['fold']=x.block.map({k:foldid(k) for k in x.block.unique()})
    x['year']=x.date.dt.year
    a=2*np.pi*((x.date.dt.dayofyear-.5)/(365+x.date.dt.is_leap_year.astype(int))+.5*(x.latitude<0))
    x['cs']=np.cos(a)
    x['sn']=np.sin(a)
    return x
Y=['cs','sn','chroma']
def features(g,geo=False):
    if geo:
        return np.column_stack([abs(g.latitude),g.year])
    return g[AX].to_numpy(float)
def predict(train,test,extra=False):
    assert not set(train.block).intersection(test.block)
    assert not set(train.user_id).intersection(test.user_id)
    assert train.user_id.notna().all() and test.user_id.notna().all()
    yt=train[Y].to_numpy(float)
    m=yt.mean(0)
    base=np.broadcast_to(m,(len(test),3))
    xc,zc=features(train),features(test)
    def scale(x,z):
        sd=x.std(0); sd[sd<1.e-10]=1
        return (x-x.mean(0))/sd,(z-x.mean(0))/sd
    xc,zc=scale(xc,zc)
    n=len(train)
    k=min(n,512,max(15,int(np.ceil(.10*n))))
    depth=min(512,n) if extra else k
    # Average each distinct profile once. Limit peak neighbour storage.
    tree=cKDTree(xc)
    unique,rev=np.unique(zc,axis=0,return_inverse=True)
    rev=rev.reshape(-1)
    cache={}
    nearest=np.zeros(len(unique))
    source=yt
    if extra:
        # The last 2 columns support a scalar-day comparison and a synthetic
        # gradient check by linearity, all with the same training weights.
        source=np.c_[yt,offset(yt,m),xc[:,0]]
    estimates={d:np.empty((len(unique),source.shape[1])) for d in {depth,k}}
    for start in range(0,len(unique),1024):
        sl=slice(start,start+1024)
        q=unique[sl]
        ds,near=tree.query(q,k=min(n,depth+1),workers=2)
        nearest[sl]=ds[:,0]
        for count,buf in estimates.items():
            buf[sl]=source[near[:,:count]].mean(1)
            if count<n:
                r=ds[:,count-1]+1.e-10
                ties=np.flatnonzero(ds[:,count]<=r)
                if len(ties):
                    groups=tree.query_ball_point(q[ties],r[ties],return_sorted=True)
                    for i,ix in zip(ties,groups):
                        buf[start+i]=source[ix].mean(0)
    if extra:
        a=estimates[k][rev]
        ytest=test[Y].to_numpy(float)
        cache=pd.DataFrame(dict(
            date0=(offset(ytest,m)-source[:,3].mean())**2,
            date1=(offset(ytest,m)-a[:,3])**2,
            c0=ytest[:,2]-m[2],c1=ytest[:,2]-a[:,2],
            z0=yt[:,2].std()*(zc[:,0]-xc[:,0].mean()),
            z1=yt[:,2].std()*(zc[:,0]-a[:,4]),scale=yt[:,2].std()))

    def nn(k):
        return estimates[k][rev,:3]
    def ridge(x,z):
        return m+z@np.linalg.solve(x.T@x+.1*n*np.eye(x.shape[1]),x.T@(yt-m))
    xg,zg=scale(features(train,True),features(test,True))
    geo=ridge(xg,zg)
    res={'analog':(base,nn(k)),'ridge':(base,ridge(xc,zc)),
         'beyond_lat_year':(geo,ridge(np.c_[xg,xc],np.c_[zg,zc]))}
    if extra:
        res['k512']=(base,nn(depth))
        for j,v in enumerate(['temp','temp_season','rain','rain_season','radiation']):
            res['ridge_no_'+v]=(base,ridge(np.delete(xc,j,1),np.delete(zc,j,1)))
    return res,nearest[rev],k,cache
def runmodel(x,recipient=None,extra=False):
    # When testing another range, hold out the entire destination at once.
    splits=[(x[x.fold!=i],x[x.fold==i]) for i in sorted(x.fold.unique())] if recipient is None else [(x,recipient)]
    store={}; frames=[]; meta=[]
    for orig,te in splits:
        tr=orig[~orig.user_id.isin(te.user_id)&~orig.block.isin(te.block)]
        if len(tr)<15 or tr.block.nunique()<2:
            return None
        res,dist,k,aux=predict(tr,te,extra)
        meta.append([len(tr),len(orig)-len(tr),k])
        frames.append(te.assign(d_nn=dist,**({i:aux[i].values for i in aux} if extra else {})))
        for name,(base,pr) in res.items():
            store.setdefault(name,[]).append(np.stack([base,pr],axis=1))
    f=pd.concat(frames,ignore_index=True)
    assert len(f)==(len(x) if recipient is None else len(recipient)) and f.obs_id.is_unique
    return f,{m:np.concatenate(a) for m,a in store.items()},np.array(meta)
def losses(y,b,p):
    a=(y-b)**2; c=(y-p)**2
    return np.c_[a[:,:2].sum(1),a[:,2],c[:,:2].sum(1),c[:,2]]
def scores(q):
    v=100*(1-q[...,2:]/q[...,:2])
    return np.concatenate([v,(v[...,0]-v[...,1])[...,None]],axis=-1)
def totals(x,inv):
    return np.array([np.bincount(inv,weights=c) for c in x.T]).T
def ci(d):
    return np.quantile(d,[.025,.975],axis=0)
def resamp(data,blocks,seed):
    u,inv=np.unique(blocks,return_inverse=True)
    a=totals(data,inv)
    c=np.bincount(inv)
    w=rng(*seed).multinomial(len(u),np.ones(len(u))/len(u),size=B)
    return (w@a)/(w@c)[:,None],(a/c[:,None]).mean(0)
S=['timing','chroma','gap']
def compare(f,pred,tag,boot=True):
    y=f[Y].to_numpy(float); b=pred[:,0]; p=pred[:,1]
    loss=losses(y,b,p); a=loss.mean(0)
    s=scores(a)
    d=tag|dict(n=len(y),blocks=f.block.nunique(),observers=f.user_id.nunique())
    for i,k in enumerate(S):d[k]=s[i]
    for k,v in zip(['loss0_date','loss0_C','loss1_date','loss1_C'],a):d[k]=v
    if boot:
        draws,eq=resamp(loss,f.block.to_numpy(),(tag['species'],tag['sample'],tag['test']))
        low,high=ci(scores(draws))
        for i,k in enumerate(S):
            d[k+'_low']=low[i]; d[k+'_high']=high[i]; d[k+'_equal_block']=scores(eq)[i]
    return d
def diffs(a):
    y=a[...,0:3]; b=a[...,3:6]; p=a[...,6:9]
    return np.stack([offset(y,b),offset(p,b),offset(y,p),y[...,2]-b[...,2],p[...,2]-b[...,2],y[...,2]-p[...,2]],axis=-1)
def shift(f,pred,tag):
    y=f[Y].to_numpy(float);b=pred[:,0];p=pred[:,1]
    assert np.allclose(b,b[:1])
    a=np.column_stack([y,b,p]); q=diffs(a.mean(0))
    draws,_=resamp(a,f.block.to_numpy(),(tag['species'],tag['sample'],tag['test']))
    lo,hi=ci(diffs(draws))
    d=tag|dict(n=len(y),blocks=f.block.nunique())
    for i,k in enumerate(['days_obs','days_pred','days_resid','C_obs','C_pred','C_resid']):
        d[k]=q[i];d[k+'_low']=lo[i];d[k+'_high']=hi[i]
    for e,t in zip(['target','train','pred'],[y,b,p]):
        d['R_'+e]=np.linalg.norm(t.mean(0)[:2]);d['C_level_'+e]=t[:,2].mean()
    l=losses(y,b,p).mean(0)
    lm=losses(*(v.mean(0,keepdims=True) for v in (y,b,p)))[0]
    lc=losses(*(v-v.mean(0) for v in (y,b,p))).mean(0)
    np.testing.assert_allclose(lm+lc,l,rtol=1e-9)
    for i,k in enumerate(S[:2]):
        d[k+'_mean_pp']=100*(lm[i]-lm[i+2])/l[i]
        d[k+'_within_pp']=100*(lc[i]-lc[i+2])/l[i]
        d[k+'_total']=scores(l)[i]
        d[k+'_centered']=scores(lc)[i]
    return d
def part1(x,sample):
    rows=[];counts=[]
    keys=set(x.loc[x.taxon_name.isin(SP),'accepted_key'])
    u=x[x.native_primary]
    for key,g in u.groupby('accepted_key'):

        if len(g)<40: status='n_lt40'
        elif g.block.nunique()<5:status='blocks_lt5'
        elif g.fold.nunique()!=3:status='incomplete_folds'
        else:
            run=runmodel(g)
            if run is None:status='thin_training'
            else:
                status='tested'
                h,res,meta=run
                for m,p in res.items():
                    lab=dict(sample=sample,key=int(key),taxon=g.taxon_name.value_counts().index[0],focal=key in keys,model=m,
                             min_training=meta[:,0].min(),min_k=meta[:,2].min(),max_k=meta[:,2].max())
                    rows.append(compare(h,p,lab,False))
        counts.append((status,len(g)))
    flow=pd.DataFrame(counts,columns=['status','n']).groupby('status').n.agg(['size','sum']).reset_index().assign(sample=sample)
    a=pd.DataFrame(rows); summary=[]
    for m,w in a.groupby('model'):
        for group,h in [('eligible',w),('nonfocal',w[~w.focal])]:
            t=h[S].to_numpy()
            boot=rng('taxa',sample,group).integers(len(h),size=(B,len(h)))
            row=dict(sample=sample,model=m,group=group,taxa=len(h),n=h.n.sum())
            for i,k in enumerate(S):
                low,high=ci(np.median(t[boot,i],axis=1))
                row.update({k+'_med':np.median(t[:,i]),k+'_low':low,k+'_high':high,k+'_pos':sum(t[:,i]>0),k+'_mean':t[:,i].mean()})
            summary.append(row)
    return a,flow,pd.DataFrame(summary)
def part2(x,sample,calibration):
    scores_out=[];shifts=[];support=[]
    for sp in SP:
        h=x[x.taxon_name==sp]
        a=h[h.native_primary];j=h[~h.native_primary]
        detail=sample=='joint'
        native=runmodel(a,extra=detail)
        q95=np.quantile(native[0].d_nn,.95)
        for test,res0 in [('native',native),('introduced',runmodel(j,extra=detail)),('transfer',runmodel(a,j,detail))]:
            f,res,meta=res0
            if detail:
                for slope in [-.30,-.20,-.10,0,.10,.20,.30]:
                    m0=((f.c0+slope*f.z0)**2).mean()
                    m1=((f.c1+slope*f.z1)**2).mean()
                    calibration.append(dict(species=sp,test=test,n=len(f),synthetic_slope_sd=slope,
                        units_per_training_temp_sd=slope*f.scale.mean(),chroma_loss0=m0,chroma_loss1=m1,
                        chroma_skill=100*(1-m1/m0),linear_days_skill=100*(1-f.date1.mean()/f.date0.mean())))

            support.append(dict(sample=sample,species=sp,test=test,n=len(f),blocks=f.block.nunique(),min_train=min(meta[:,0]),max_train=max(meta[:,0]),excluded_sum=sum(meta[:,1]),min_k=min(meta[:,2]),max_k=max(meta[:,2]),distance_q95=q95,inside=int((f.d_nn<=q95).sum())))
            sub={'all':np.ones(len(f),bool)}
            if test=='transfer' and detail:
                sub.update(close=(f.d_nn<=q95).to_numpy(),far=(f.d_nn>q95).to_numpy(),north=(f.latitude>=0).to_numpy(),south=(f.latitude<0).to_numpy(),NorthAmerica=(f.tdwg1==7).to_numpy())
            for part,ix in sub.items():
                if sum(ix)<40:continue
                for m,p in res.items():
                    if part!='all' and m not in ('analog','ridge'):continue
                    lab=dict(sample=sample,species=sp,test=test,subset=part,model=m)
                    scores_out.append(compare(f[ix],p[ix],lab,not m.startswith('ridge_no_')))
                    if test=='transfer' and m in ('analog','ridge','k512'):
                        shifts.append(shift(f[ix],p[ix],lab))
    return map(pd.DataFrame,(scores_out,shifts,support))
def main(x,out=D):
    out.mkdir(exist_ok=True,parents=True)
    assert x.tdwg1.notna().all() and x.obs_id.is_unique and x.date.notna().all()
    calibration=[]
    tables={k:[] for k in ['native_taxa','native_flow','native_summary','scores','shifts','design']}
    for sample,df,sz in [('joint',x[x.joint_valid],5),('color',x,5),('recent',x[x.joint_valid & x.date.dt.year.between(2018,2025)],5),('large_blocks',x[x.joint_valid],10),('EU_NA',x[x.joint_valid & ((x.native_primary & (x.tdwg1==1)) | (~x.native_primary & (x.tdwg1==7)))],5)]:
        f=addvars(df,sz)
        print(sample,len(f),flush=True)
        if sample!='EU_NA':
            for k,v in zip(list(tables)[:3],part1(f,sample)):tables[k].append(v)
        for k,v in zip(list(tables)[3:],part2(f,sample,calibration)):tables[k].append(v)
    tables['calibration']=[pd.DataFrame(calibration)]
    for k,v in tables.items():
        pd.concat(v,ignore_index=True).to_csv(out/(k+'.csv'),index=False,float_format='%.13g')
