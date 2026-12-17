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
O=P.parent/'joint'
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
def main():
    O.mkdir(exist_ok=True,parents=True)
    t=traits()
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
    from analysis.v5.r3_joint import run
    out={k:[] for k in ['effects','partition','validation']}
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
        q=i.dropna(subset=['tax','size','coverage']).copy()
        assert len(q)=={'Cirsium arvense':37644,'Cirsium vulgare':38762}[sp]
        for km in [300,600]:
            run(sp,q,(q[T].to_numpy()-n[T].mean().to_numpy())/scale,km,out)
            for field in ['mean','logvar']:
                adjust([r for r in out['effects'] if r['km']==km and r['field']==field])
            for k,rows in out.items():pd.DataFrame(rows).to_csv(O/(k+'.csv'),index=False)
if __name__=='__main__':main()
