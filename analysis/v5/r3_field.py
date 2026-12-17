"""Photo-level spatial dispersion and potential visitor turnover. Aggregates only."""
import numpy as np,pandas as pd,geopandas as gp
from scipy.stats import rankdata,wasserstein_distance
from scipy.spatial.distance import cdist
from analysis.v5.r3_context import P,download,T
from analysis.v5.r3_field_grid import load_grid
from analysis.v5.r3_bridge import density
from analysis.v5.r3_structure import signs,score,adjust
from analysis.v5.seasonal_exposure import normals,HASHES
from pathlib import Path
import hashlib,requests,tarfile,io,pyreadr
O=P.parent/'field'
def traits():
    for url in ['https://codeload.github.com/cran/pollimetry/tar.gz/refs/heads/master','https://codeload.github.com/cran/pollimetry/tar.gz/refs/heads/main']:
        r=requests.get(url,timeout=60)
        if r.ok:break
    r.raise_for_status()
    with tarfile.open(fileobj=io.BytesIO(r.content)) as z:
        a=next(a for a in z.getmembers() if 'data/pollimetry_dataset.' in a.name)
        raw=z.extractfile(a).read()
    path=P/'trait.rda';path.write_bytes(raw)
    d=next(iter(pyreadr.read_r(str(path)).values()))
    print('pollimetry',hashlib.sha256(raw).hexdigest(),d.shape,list(d),flush=True)
    assert len(d)==4434
    g=d.Genus.astype(str).str.strip();s=d.Species.astype(str).str.strip()
    assert hashlib.sha256(raw).hexdigest()=='ad3bbeded37c28977f94c9a0cac52fd265cc9448d425e5f0bb14c667965d3ca0'
    import re
    def canon(gen,sp):
        gen=gen.strip().capitalize()
        tok=re.findall('[a-z]+',sp.lower())
        if tok and tok[0]==gen.lower():tok=tok[1:]
        if len(tok)!=1 or tok[0] in ('sp','spp','nan'):return None
        return gen+' '+tok[0]
    name=pd.Series([canon(a,b) for a,b in zip(g,s)],index=d.index)
    print('Public names',list(zip(g,s,name))[:3],s.unique()[:10],flush=True)
    size=pd.to_numeric(d.IT,errors='coerce')
    return size[size>0].groupby(name).median()
def roster(t):
    a=pd.read_csv('analysis/v5/results/r3_context/bee_names.csv')
    rows=[]
    for sp,z in a[a['mode']=='same_ecoregion'].groupby('species'):
        for u,v in [('native','novel'),('matched_analog','matched_novel')]:
            for omit in [False,True]:
                A,B=[set(z.loc[z.cohort==k,'bee']) for k in (u,v)]
                if omit:A,B=A-B,B-A
                X,Y=[sorted(S&set(t.index)) for S in (A,B)]
                if not X or not Y:continue
                pool=sorted(set(X+Y));ix,iy=[[pool.index(k) for k in K] for K in (X,Y)]
                val=t.loc[pool].to_numpy()
                def dist(w):return wasserstein_distance(w[ix],w[iy])
                rng=np.random.default_rng(178);obs=dist(val)
                null=np.array([dist(rng.permutation(val)) for _ in range(4999)])
                rows.append([sp,u,v,omit,len(A),len(B),len(X),len(Y),len(set(X)&set(Y)),np.mean(val[ix]),np.mean(val[iy]),obs,null.mean(),(1+(null<=obs+1e-10).sum())/5000])
    pd.DataFrame(rows,columns='species ref target remove_shared all_ref all_target measured_ref measured_target shared mean_ref mean_target W1_mm null_mean p_lower'.split()).to_csv(O/'itd.csv',index=False)
def xyz(a):
    p,l=np.deg2rad(a.latitude.to_numpy()),np.deg2rad(a.longitude.to_numpy())
    return 6371*np.c_[np.cos(p)*np.cos(l),np.cos(p)*np.sin(l),np.sin(p)]
def residualize(A,w,X):
    b=np.linalg.lstsq(X*np.sqrt(w[:,None]),A*np.sqrt(w[:,None]),rcond=1e-8)[0]
    return A-X@b
def demean(A,w,h):
    ix=pd.factorize(h)[0]
    return A-np.column_stack([np.bincount(ix,w*y)/np.bincount(ix,w) for y in A.T])[ix]
def model(sp,a,Y,C,bee,mode,k,rows):
    w=1/a.groupby('user_id').user_id.transform('size').to_numpy() if mode!='photo' else np.ones(len(a))
    w=w/w.mean()
    pos=xyz(a)
    g=np.floor((a.latitude.to_numpy()+90)/20)*18+np.floor((a.longitude.to_numpy()+180)/20)
    keys,gi=np.unique(g,return_inverse=True)
    # Deterministic farthest-point radial basis over observed locations.
    D=[];d=np.full(len(a),np.inf)
    for _ in range(120):
        j=d.argmax()
        if d[j]<k*.65:break
        r=np.linalg.norm(pos-pos[j],axis=1);d=np.minimum(d,r);D.append(np.exp(-.5*(r/k)**2))
    H=np.column_stack([np.eye(len(keys))[gi],np.array(D).T])
    Z=np.column_stack([C,bee])
    Z=(Z-np.average(Z,weights=w,axis=0))/np.sqrt(np.average((Z-np.average(Z,weights=w,axis=0))**2,weights=w,axis=0))
    X=np.c_[H,Z,Z**2]
    # Observer-fold cross-fit mean with weak ridge regularization.
    ids=pd.factorize(a.user_id)[0]
    fold=np.random.default_rng(175).integers(0,5,ids.max()+1)[ids]
    E=np.zeros_like(Y)
    for j in range(5):
        tr=fold!=j;A=X[tr];B=A.T*w[tr]
        coef=np.linalg.solve(B@A+np.eye(X.shape[1]),B@Y[tr])
        E[~tr]=Y[~tr]-X[~tr]@coef
    R=(E**2).sum(1)
    F=signs(len(keys))
    for spec in (['climate','same_grid'] if mode=='all_grids' else ['climate','joint','same_grid']):
        Q=np.c_[R,Z]
        if spec=='climate':Q=Q[:,:2]
        if spec=='same_grid':
            V=demean(np.c_[Q[:,:2],H],w,a.hexid)
            Q=residualize(V[:,:2],w,V[:,2:])
        else:Q=residualize(Q,w,H)
        for j,term in enumerate(['rarity','taxonomic','size_W1','coverage'][:Q.shape[1]-1],1):
            if term=='coverage':continue
            y,x=residualize(Q[:,[0,j]],w,np.delete(Q,[0,j],axis=1)).T
            den=np.dot(w*x,x)
            if den<1e-6:continue
            S=np.bincount(gi,w*x*y);B=np.bincount(gi,w*x*x)
            loo=(S.sum()-S)/(den-B)
            rows.append(dict(species=sp,mode=mode,km=k,spec=spec,term=term,n=len(a),observers=len(set(ids)),blocks=len(keys),grids=a.hexid.nunique(),basis=len(D),disp=np.average(R,weights=w),slope=S.sum()/den,loo_min=loo.min(),loo_max=loo.max(),p=score(S,F),residual_x_fraction=den/w.sum()))
def main():
    O.mkdir(exist_ok=True,parents=True)
    t=traits();roster(t)
    print('ITD names',t.index[:6],len(t),flush=True)
    grid,v=load_grid(download,P)
    print(v.species.unique()[:5],len(set(v.species)&set(t.index)),flush=True)
    W=pd.read_csv(P/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    M=pd.read_csv(P/'original-measured.csv.gz',dtype={'obs_id':str},usecols=['obs_id',*T])
    W=W.drop(columns=T,errors='ignore').merge(M,on='obs_id',validate='one_to_one')
    W=W[W[T[0]].between(0,180)].dropna(subset=T).reset_index(drop=True)
    HASHES.pop('tmax',None)
    m=normals(W,P);a=m['tavg'];b=m['prec']
    climate=np.c_[a.mean(1),a.std(1),b.sum(1),b.std(1)/(1+b.mean(1)),m['srad'].mean(1)]
    W=W[np.isfinite(climate).all(1)].copy()
    points=gp.GeoDataFrame(index=W.index,geometry=gp.points_from_xy(W.longitude,W.latitude),crs=4326).to_crs(grid.crs)
    join=points.sjoin(grid,predicate='within')
    W['hexid']=join.loc[~join.index.duplicated(keep=False),'siteid']
    mat=pd.crosstab(v.siteid,v.species).clip(upper=1)
    sizes=v.assign(it=v.species.map(t)).dropna(subset=['it']).groupby('siteid').it.apply(list).to_dict()
    print('ITD coverage',len(set(v.species)&set(t.index)),len(sizes),flush=True)
    rows=[];audit=[]
    for sp,f in W.groupby('taxon_name'):
        n=f[f.range_state=='native'];i=f[f.range_state=='introduced'].copy()
        A=climate[n.index];B=climate[i.index]
        un,ct=np.unique(A,axis=0),np.unique(B,axis=0,return_inverse=True)
        r=np.zeros(len(ct[0]));rng=np.random.default_rng(105)
        for _ in range(12):
            ref=un[rng.choice(len(un),256,replace=False)]
            mu=ref.mean(0);sd=ref.std(0)
            r-=density((ref-mu)/sd,(ct[0]-mu)/sd)[0]
        i['cl']=rankdata(r[ct[1].ravel()])/len(i)
        h=i.dropna(subset=['hexid']).copy()
        model(sp,h,(h[T].to_numpy()-n[T].mean().to_numpy())/n[T].std().to_numpy(),h.cl.to_numpy(),np.zeros((len(h),0)),'all_grids',300,rows)
        pd.DataFrame(rows).to_csv(O/'partial.csv',index=False)
        ids=[j for j in n.hexid.dropna().unique() if len(sizes.get(j,[]))>=3]
        dest=[j for j in i.hexid.dropna().unique() if len(sizes.get(j,[]))>=3]
        if not ids or not dest:continue
        X=mat.loc[ids].to_numpy(float);Y=mat.loc[dest].to_numpy(float)
        tax=(1-Y@X.T/np.minimum(Y.sum(1)[:,None],X.sum(1))).mean(1)
        dist=[np.mean([wasserstein_distance(sizes[u],sizes[j]) for j in ids]) for u in dest]
        cov=[len(sizes[u])/l for u,l in zip(dest,Y.sum(1))]
        print(sp,len(ids),len(dest),len(i),flush=True)
        i['tax']=i.hexid.map(dict(zip(dest,tax)));i['size']=i.hexid.map(dict(zip(dest,dist)));i['coverage']=i.hexid.map(dict(zip(dest,cov)))
        scale=n[T].std().to_numpy()
        for mode,k in [('observer',300),('observer',600),('photo',300),('five',300)]:
            q=i.dropna(subset=['tax','size','coverage']).copy()
            if mode=='five':q=q[q.hexid.map(lambda u:len(sizes[u]))>=5]
            if len(q)<100:continue
            audit.append([sp,mode,k,len(n),len(i),len(ids),len(q),q.hexid.nunique(),q.coverage.median(),q.tax.mean(),q['size'].mean(),q.cl.corr(q['size'])])
            model(sp,q,(q[T].to_numpy()-n[T].mean().to_numpy())/scale,q.cl.to_numpy(),q[['tax','size','coverage']].to_numpy(),mode,k,rows)
    for mode,k in set((r['mode'],r['km']) for r in rows):
        adjust([r for r in rows if r['mode']==mode and r['km']==k])
    pd.DataFrame(rows).to_csv(O/'field.csv',index=False)
    (O/'partial.csv').unlink()
    assert len(audit)>0
    pd.DataFrame(audit,columns='species mode km native introduced native_grids usable grids median_size_coverage mean_tax mean_W1 corr_rarity_W1'.split()).to_csv(O/'coverage.csv',index=False)
if __name__=='__main__':main()
