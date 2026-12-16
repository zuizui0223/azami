"""Original core95 cohorts. Only aggregate context counts leave the runner."""
from analysis.v5.r3_bridge import ROOT,OUT,T,angular_cells,make_cells,make_model,eval_scaled,SEED
from scipy.spatial import cKDTree
import numpy as np,pandas as pd,geopandas as gp,requests,hashlib
from pathlib import Path
from itertools import combinations
P=ROOT/'private'
def download(name,url,algo,digest):
    path=P/name
    h=hashlib.new(algo)
    with requests.get(url,stream=True,timeout=(40,240)) as r,path.open('wb') as w:
        r.raise_for_status()
        for b in r.iter_content(2**20):w.write(b);h.update(b)
    assert h.hexdigest()==digest
    return path
def assign(d,eco):
    a=gp.GeoDataFrame(d.reset_index(drop=True),geometry=gp.points_from_xy(d.longitude,d.latitude),crs=4326)
    z=a.sjoin(eco,how='left',predicate='within')
    z=z[~z.index.duplicated(keep=False)].reindex(a.index)
    for col in ['REALM','ECO_NAME','BIOME_NAME']:z[col]=z[col].fillna('Unknown')
    return z
def records(sp,state,w,scale):
    c=make_cells(w[(w.taxon_name==sp)&(w.range_state==state)].copy(),True)
    s=scale[(scale.species==sp)&(scale.space=='trait')]
    assert list(s.axis)==['angle','chroma','outline']
    z=(c[T].to_numpy()-s.center.to_numpy())/s.sd.to_numpy()
    return c,cKDTree(np.c_[z,c.block])
def recover(ref,pool):
    c,tree=pool
    d,idx=tree.query(ref[['x1','x2','x3','block']].to_numpy(),k=2)
    ok=(d[:,0]<1e-7)&(d[:,1]>1e-7)
    a=c.iloc[idx[ok,0]].copy()
    assert not a.duplicated(['i','j']).any()
    a['pairorder']=np.where(ok)[0]
    return a
def key(d):
    return np.minimum(np.floor(d.latitude+90),179)*360+np.floor((d.longitude+180)%360)
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    r,=(P/'archive').rglob('block_alignment_receipt.json')
    f=pd.read_csv(r.parent/'r_hypervolume_inputs.csv')
    scale=pd.read_csv('analysis/v5/results/r3_structure/scales.csv')
    w=pd.read_csv(P/'focal_wild.csv.gz',dtype={'obs_id':str},low_memory=False)
    w['_cell']=angular_cells(w.latitude,w.longitude)
    w=w.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id'])
    m=pd.read_csv(P/'original-measured.csv.gz',dtype={'obs_id':str},usecols=['obs_id',*T])
    w=w.drop(columns=T,errors='ignore').merge(m,on='obs_id',how='left',validate='one_to_one')
    cohorts={}
    for sp,a in f[f.space=='trait'].groupby('species'):
        n=a[(a.design=='native_all')&(a.group=='native')]
        v=a[(a.design=='native_novel')&(a.group=='novel')]
        q=a[a.design=='matched_native_core95']
        cols=['x1','x2','x3']
        rare=~eval_scaled(make_model(n[cols].to_numpy(),60000,SEED+2),v[cols].to_numpy())['inside']
        assert rare.sum()==(13 if sp.endswith('vulgare') else 0)
        pool=records(sp,'introduced',w,scale)
        groups={'native':n,'novel':v,'matched_novel':q[q.group=='novel'],'matched_analog':q[q.group=='analogous']}
        if rare.any():groups['both']=v[rare]
        for tag,u in groups.items():
            c=recover(u,records(sp,'native',w,scale) if tag=='native' else pool)
            print(sp,tag,len(u),len(c),flush=True)
            cohorts[sp,tag]=(len(u),c)
        for k,k2 in [('matched_analog','matched_novel'),('matched_novel','matched_analog')]:
            N,c=cohorts[sp,k]
            cohorts[sp,k]=N,c[c.pairorder.isin(cohorts[sp,k2][1].pairorder)].copy()
        assert np.array_equal(cohorts[sp,'matched_analog'][1].block.to_numpy(),cohorts[sp,'matched_novel'][1].block.to_numpy())
    path=download('resolve.zip','https://storage.googleapis.com/teow2016/Ecoregions2017.zip','sha256','be36d6209e443038d02e309f0447c6e7f2a62f5fe60c605ffe90d064952f2a60')
    eco=gp.read_file('zip://'+str(path.resolve())).to_crs(4326)
    eco=eco[eco.BIOME_NUM.astype(float).between(1,14)&(pd.to_numeric(eco.ECO_ID)>0)][['REALM','BIOME_NUM','BIOME_NAME','ECO_NAME','ECO_ID','geometry']]
    assert eco.ECO_ID.nunique()==846 and eco.REALM.nunique()==8 and eco.BIOME_NUM.nunique()==14
    eco['geometry']=eco.geometry.make_valid()
    geo=[];mapped={};over=[]
    for (sp,tag),(N,c) in cohorts.items():
        z=assign(c,eco)
        mapped[sp,tag]=z
        for level in ['REALM','BIOME_NAME','ECO_NAME']:
            for name,count in z[level].value_counts().items():
                geo.append([sp,tag,N,len(z),level,name,count])
        if tag!='native':
            for ref in (['native','matched_analog'] if tag=='matched_novel' else ['native']):
                for l in ['REALM','BIOME_NAME','ECO_NAME']:
                    A=mapped[sp,ref][l] if ref!='matched_analog' else assign(cohorts[sp,ref][1],eco)[l]
                    B=z[l]
                    A=A[A!='Unknown'];B=B[B!='Unknown']
                    D=pd.concat([A.value_counts(normalize=True),B.value_counts(normalize=True)],axis=1).fillna(0)
                    over.append([sp,ref,tag,l,A.nunique(),B.nunique(),len(set(A)&set(B)),B.isin(A).mean(),D.min(axis=1).sum()])
    pd.DataFrame(geo,columns='species cohort original linked level name count'.split()).to_csv(OUT/'geography.csv',index=False)
    pd.DataFrame(over,columns='species reference target level n_ref n_target shared target_in_ref overlap'.split()).to_csv(OUT/'overlap.csv',index=False)
    from analysis.v5.r3_beepool import compare
    import traceback
    try:compare(mapped,download,P,OUT)
    except Exception:traceback.print_exc()
    path=download('links.csv','https://zenodo.org/records/18303036/files/GloBI_Curated.csv?download=1','md5','a8e280aad62f2f6d99ff00f84ef30cd1')
    links=[]
    for df in pd.read_csv(path,encoding='latin-1',chunksize=100000,dtype=str,keep_default_na=False,usecols=['plant_species','bee_species','interactionTypeName','x','y']):
        links.append(df[df.plant_species.isin(f.species.unique())&df.interactionTypeName.str.lower().str.replace('[^a-z]','',regex=True).isin(['visitsflowersof','pollinates'])])
    b=pd.concat(links)
    assert len(b)==2283
    b['longitude']=pd.to_numeric(b.x,errors='coerce');b['latitude']=pd.to_numeric(b.y,errors='coerce')
    b=assign(b[b.longitude.between(-180,180)&b.latitude.between(-90,90)],eco)
    b['genus']=b.bee_species.str.split().str[0]
    rows=[];lists=[];comp=[]
    for sp in f.species.unique():
        B=b[b.plant_species==sp]
        for mode in ['same_cell','same_ecoregion']:
            sets={}
            for (species,tag),z in mapped.items():
                if species!=sp:continue
                a,h=(key(z),key(B)) if mode=='same_cell' else (z.ECO_ID,B.ECO_ID)
                t=B[h.isin(a.dropna())]
                rows.append([sp,mode,tag,len(z),a.isin(h.dropna()).sum(),len(t),t.bee_species.nunique(),t.genus.nunique(),t.genus.isin(['Apis','Bombus']).sum()])
                sets[tag]=t
                for name,k in t.bee_species.value_counts().items():lists.append([sp,mode,tag,name,k])
            for u,v in [('native','novel'),('matched_analog','matched_novel')]:
                for field in ['bee_species','genus']:
                    S,T2=[set(sets[k][field]) for k in (u,v)]
                    comp.append([sp,mode,u,v,field,len(S),len(T2),len(S&T2),2*len(S&T2)/(len(S)+len(T2)) if S and T2 else None])
    for name,data,cols in [('bees',rows,'species mode cohort linked covered records names genera apis_bombus'),('bee_names',lists,'species mode cohort bee count'),('bee_overlap',comp,'species mode source target level n1 n2 shared sorensen')]:
        pd.DataFrame(data,columns=cols.split()).to_csv(OUT/(name+'.csv'),index=False)
    assert (OUT/'bee_pool.csv').exists()
if __name__=='__main__':main()
