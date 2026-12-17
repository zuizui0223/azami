"""Potential assemblages, independent of the focal link inventory."""
import zipfile,io
import numpy as np,pandas as pd,geopandas as gp
from Bio import Phylo

def load_grid(download,P):
    root='https://zenodo.org/api/records/20525240/files/'
    with zipfile.ZipFile(download('pa.zip',root+'data.zip/content','md5','4bfd250a66d21c791d0a55db08b5ada6')) as z:
        pa=pd.read_csv(z.open('data/bee_presence_only_matrix_15deg.csv'),dtype=str,keep_default_na=False)
        tree=Phylo.read(io.StringIO(z.read('data/BEE_mat7_fulltree_tplo35_sf20lp.nwk').decode()),'newick')
    with zipfile.ZipFile(download('grid.zip',root+'Hexgon_shapefile.zip/content','md5','999c8c9eb6688628588d0d794ac390e1')) as z:
        for suf in ('.shp','.shx','.dbf','.prj'):
            (P/('hexgrid'+suf)).write_bytes(z.read('Hexgon_shapefile/hexgrid'+suf))
    grid=gp.read_file(P/'hexgrid.shp')
    grid['siteid']=grid.siteid.astype(str)
    grid['geometry']=grid.geometry.make_valid()
    tips={' '.join(str(t.name).split('_')[:2]) for t in tree.get_terminals()}
    v=pa.loc[pa.species.isin(tips),['species','siteid']].drop_duplicates()
    v=v[v.groupby('siteid').species.transform('size')>=6].copy()
    assert (len(pa),v.species.nunique(),v.siteid.nunique())==(396703,3369,2647)
    grid=grid[grid.siteid.isin(v.siteid)][['siteid','geometry']]
    return grid,v

def compare(mapped,download,P,OUT):
    grid,v=load_grid(download,P)
    rows=[]
    for sp in sorted(set(k[0] for k in mapped)):
        loc={}
        for (s,k),a in mapped.items():
            if s!=sp:continue
            z=gp.GeoDataFrame(geometry=gp.points_from_xy(a.longitude,a.latitude),crs=4326).to_crs(grid.crs)
            b=z.sjoin(grid,how='inner',predicate='within')
            loc[k]=b.loc[~b.index.duplicated(keep=False),'siteid']
        for level in ['species','genus']:
            v['genus']=v.species.str.split().str[0]
            M=pd.crosstab(v.siteid,v[level]).clip(upper=1).astype(float)
            for ref,target in [('native','novel'),('native','matched_analog'),('native','matched_novel'),('matched_analog','matched_novel'),('native','both')]:
                if target not in loc:continue
                a,b=loc[ref],loc[target]
                if a.empty or b.empty:continue
                X=M.loc[a.unique()].to_numpy();Y=M.loc[b.unique()].to_numpy()
                common=Y@X.T
                i=X.sum(1);j=Y.sum(1)
                D=1-common/np.minimum(j[:,None],i[None,:])
                S=1-2*common/(j[:,None]+i[None,:])
                rows.append([sp,level,ref,target,len(a),len(b),len(X),len(Y),i.mean(),j.mean(),D.mean(),D.min(1).mean(),S.mean(),len(set(a)&set(b))])
    pd.DataFrame(rows,columns='species level reference target cells_ref cells_target grids_ref grids_target richness_ref richness_target mean_simpson nearest_simpson mean_sorensen_distance common_grids'.split()).to_csv(OUT/'bee_pool.csv',index=False)
