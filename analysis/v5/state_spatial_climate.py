"""PR251 fixed standardized climate moments. Output aggregate diagnostics only."""
from pathlib import Path
import numpy as np
import pandas as pd
from zipfile import ZipFile
DRAWS=999

def moments(L,f):
    # Shift coordinates to zero at the lattice origin. Scale ratios into [0,1].
    def adj(x):
        return C.adjoint(L,f*x)*L.w
    scale=max(L.shape)*G.STEP
    grid=np.ogrid[tuple(slice(n) for n in L.shape)]
    v=[x*G.STEP/scale for x in grid]
    return np.column_stack([adj(1),*[adj(x)*scale for x in v],
                            adj(sum(x*x for x in v)/3)*3*scale**2])

def sums(M,lab,k=27):
    return np.column_stack([np.bincount(lab,weights=x,minlength=k) for x in M.T])

def calc(q):
    z=q.sum(axis=0)
    mu=z[1:4]/z[0]
    t=z[4]/z[0]-mu@mu
    m=q[:,0]
    assert min(m)>0
    u=q[:,1:4]/m[:,None]
    b=m@np.sum((u-mu)**2,axis=1)/z[0]
    return np.r_[t,b,100*b/t,q[:,4]/m-np.sum(u*u,axis=1)]

def contrast(n,i):
    dt=i[0]-n[0];db=i[1]-n[1]
    r=i[3:]/n[3:]
    return np.r_[dt,db,dt-db,n[2],i[2],i[2]-n[2],r.min(),sum(r>1),db-.01*dt]
names='dT dB dW RN RI dR min_ratio positive_states dB_minus_1pct_dT'.split()

def arm(M,l,xy,size,seed):
    rng=np.random.default_rng(seed)
    blocks,ids=np.unique(np.floor(xy/size),axis=0,return_inverse=True)
    ids=ids.ravel()
    k=len(blocks)
    agg=sums(M,ids*27+l,k*27).reshape(k,135)
    boot=np.array([calc((rng.exponential(size=k)@agg).reshape(27,5)) for _ in range(DRAWS)])
    order=np.argsort(ids,kind="stable")
    counts=np.bincount(ids)
    idx=np.cumsum(counts)-counts
    groups=[order[a:a+b] for a,b in zip(idx,counts) if b>1]
    labs=l.copy()
    null=[]
    for _ in range(DRAWS):
        for g in groups:
            labs[g]=rng.permutation(l[g])
        null.append(calc(sums(M,labs)))
    mass=agg[:,::5].sum(axis=1)
    return boot,np.array(null),k,mass.sum()**2/(mass@mass)

def audit(sp,bg,mode,arrays,bench,rows):
    obs=[calc(sums(m,l)) for m,l,_ in arrays]
    for a,key in zip(obs,['reference','target']) if bench is not None else ():
        np.testing.assert_allclose(a[3:],bench[key+'_climate_breadth'],atol=1e-7,rtol=0)
        np.testing.assert_allclose(a[0]-a[1],a[3:]@bench[key+'_mass'],atol=1e-7,rtol=0)
    point=contrast(*obs)
    for size in [5,10]:
        p,q=[arm(*v,size,20261216+j) for j,v in enumerate(arrays)]
        boot,null=[np.array([contrast(x,y) for x,y in zip(p[j],q[j])]) for j in [0,1]]
        for j,name in enumerate(names):
            a,b=np.quantile(boot[:,j],[.025,.975])
            lo,med,hi=np.quantile(null[:,j],[.025,.5,.975])
            rows.append(dict(species=sp,background=bg,weight=mode,deg=size,metric=name,
                 blocks_N=p[2],blocks_I=q[2],effective_N=p[3],effective_I=q[3],
                 point=point[j],low=a,high=b,null_low=lo,null_median=med,null_high=hi,
                 p_upper=(1+sum(null[:,j]>=point[j]-1e-10))/(1+DRAWS),
                 p_lower=(1+sum(null[:,j]<=point[j]+1e-10))/(1+DRAWS),
                 boot_all_positive=np.mean(boot[:,7]==27)))
        print(sp,bg,mode,size,'complete',flush=True)

def species(sp,sn,si,x,t,env,wild,ref,out,replays,states):
    a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(a,[.2,.8],axis=0)
    labels=[np.ravel_multi_index(categories(y,cut).T,(3,3,3)) for y in (a,b)]
    e,env=D.scale_annual(sn,si,env,x,t)
    frames=[sn,si]
    users=[np.unique(v.user_id.astype(str).to_numpy(),return_inverse=True)[1].ravel() for v in frames]
    for bg in D.BACKGROUNDS:
        bgdata=[]
        for tag in ['native','introduced']:
            h=env[env._range.eq(tag)]
            bgdata.append(D.buffer(h,wild[wild.range_state.eq(tag)]) if bg=='buffer200km' else h)
        X=[h[['pc0','pc1','pc2']].to_numpy(float) for h in bgdata]
        extent=bounds(np.vstack([e,*X]))
        B=[Lattice(z,h._area_weight.to_numpy(float),extent).p for z,h in zip(X,bgdata)]
        fs=D.analog(*B)[2:]
        for mode in U.MODES:
            arrays=[]
            for data,uid,f,l,frame in zip(np.split(e,[len(sn)]),users,fs,labels,frames):
                L=Lattice(data,G.weight(uid,mode),extent)
                M=moments(L,f)
                arrays.append((M,l,frame[['latitude','longitude']].to_numpy(float)))
            bench=ref[(ref.species==sp)&(ref.background==bg)&(ref.weight==mode)]
            assert len(bench)==27
            audit(sp,bg,mode,arrays,bench,out)

def main():
    OUT.mkdir(parents=True,exist_ok=False);T.OUT=OUT
    with ZipFile(A.ROOT/'private/pr251.zip') as z:
        ref=pd.read_csv(z.open('states.csv')).query('comparison=="introduced_vs_native" and adjustment=="common_availability" and subset=="chroma+angle+outline"')
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    total=0;out=[];replays=[];states=[]
    for sp,g in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values("obs_id",kind="stable"),env,ref_ids)
        assert (len(sn),len(si))=={"Cirsium arvense":(45875,40577),"Cirsium vulgare":(30560,44077)}[sp]
        total+=len(sn)+len(si)
        species(sp,sn,si,x,t,env,g,ref,out,replays,states)
    assert total==161089
    assert len(out)==144
    pd.DataFrame(out).to_csv(OUT/'spatial.csv',index=False)

def sensitivity():
    from analysis.v5.seasonal_exposure import normals
    w=pd.read_csv(A.ROOT/'private/focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(w)==297622 and w.obs_id.is_unique
    v=A.load_three_axis(A.ROOT/'private/original-measured.csv.gz')
    w=w.drop(columns=[k for k in v if k!='obs_id'],errors='ignore').merge(v,on='obs_id',validate='one_to_one')
    cols=list(R.cols())
    ok=np.isfinite(w[cols].to_numpy(float)).all(1)
    for c in cols:
        if 'angle' in c or 'orientation' in c:ok &= w[c].between(0,180).to_numpy()
    w=w.loc[ok & w.range_state.isin(['native','introduced'])].sort_values('obs_id').reset_index(drop=True)
    data=normals(w,A.ROOT/'temp')
    t,p,s=[data[a].astype(float) for a in ['tavg','prec','srad']]
    x=np.column_stack([t.mean(1),t.std(1),p.sum(1),100*p.std(1)/(1+p.mean(1)),s.mean(1)])
    valid=np.isfinite(x).all(1)
    result=[];support=[]
    for sp in sorted(w.taxon_name.unique()):
        ids=[np.flatnonzero((w.taxon_name==sp)&(w.range_state==r)&valid) for r in ['native','introduced']]
        n,i=ids
        xn=x[n]
        z=(x-xn.mean(0))/xn.std(0)
        _,_,V=np.linalg.svd(z[n],full_matrices=False)
        pc=z@V[:3].T
        pc/=pc[n].std(0)
        cut=np.quantile(w.loc[n,cols].to_numpy(float),[.2,.8],axis=0)
        labs=[np.ravel_multi_index(categories(w.loc[ix,cols].to_numpy(float),cut).T,(3,3,3)) for ix in ids]
        for r,ix,l in zip(['native','introduced'],ids,labs):
            support.append(dict(species=sp,arm=r,trait_complete=sum((w.taxon_name==sp)&(w.range_state==r)),valid=len(ix),min_state=min(np.bincount(l,minlength=27)),traits='|'.join(cols)))
        for bg,X in [('WorldClim_PC3',pc),('WorldClim_precip_CV',z[:,3:4])]:
            for mode in U.MODES:
                arrays=[]
                for ix,l in zip(ids,labs):
                    y=X[ix]
                    u=w.loc[ix,'user_id'].to_numpy()
                    weights=G.weight(u,mode)
                    M=np.zeros((len(ix),5));M[:,0]=1;M[:,1:1+y.shape[1]]=y;M[:,4]=(y*y).sum(1)
                    M*=weights[:,None]
                    np.testing.assert_allclose(calc(sums(M,l))[0],weights@((y-weights@y)**2).sum(1),atol=1e-9)
                    arrays.append((M,l,w.loc[ix,['latitude','longitude']].to_numpy(float)))
                audit(sp,bg,mode,arrays,None,result)
    assert len(result)==144
    pd.DataFrame(result).to_csv(OUT/'worldclim.csv',index=False)
    pd.DataFrame(support).to_csv(OUT/'support.csv',index=False)

if __name__=='__main__':
    from analysis.v5.part2_fixed_phenotype_state_niches import (A,C,G,D,T,R,F,N,U,Lattice,bounds,categories)
    OUT=A.ROOT/'state_spatial'
    try:
        main()
    except RuntimeError as exc:
        if 'Full official source CHELSA acquisition unavailable' not in str(exc):raise
        print('Original rasters unavailable. Running independent WorldClim only.',flush=True)
    sensitivity()
