"""Regional sensitivity of PR326. Aggregate output only."""
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

EARTH = 6371.0088

# PR329 / PR282 occupied-cell partition, computed before climate filtering.
def occupied_components(lat, lon, distance=500):
    """Exact original 0.5-degree occupied-cell graph, spherical distance."""
    lat, lon = np.asarray(lat, float), np.asarray(lon, float)
    if lat.shape != lon.shape or lat.ndim != 1 or not len(lat) or not np.isfinite(lat).all() or not np.isfinite(lon).all():
        raise ValueError('invalid geographic arrays')
    if (abs(lat) > 90).any() or (abs(lon) > 180).any() or not 0 < distance < np.pi * EARTH:
        raise ValueError('invalid geographic range')
    row = np.minimum(np.floor((lat + 90) * 2).astype(int), 359)
    col = np.floor(((lon + 180) % 360) * 2).astype(int)
    cells, inv = np.unique(np.column_stack((row, col)), axis=0, return_inverse=True)
    y = np.deg2rad((cells[:, 0] + .5) / 2 - 90)
    x = np.deg2rad((cells[:, 1] + .5) / 2 - 180)
    xyz = np.column_stack((np.cos(y) * np.cos(x), np.cos(y) * np.sin(x), np.sin(y)))
    pairs = cKDTree(xyz).query_pairs(2 * np.sin(distance / (2 * EARTH)), output_type='ndarray')
    graph = coo_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(len(cells), len(cells))).tocsr()
    k, lab = connected_components(graph, directed=False)
    size = np.bincount(lab[inv], minlength=k)
    order = np.lexsort((np.arange(k), -size))
    ids = np.empty(k, int)
    ids[order] = np.arange(k)
    return ids[lab[inv]], inv


def partition(species, range_state, indices, frame, observer):
    """Same original component >=100 records / >=20 observers gate."""
    ix = np.asarray(indices, int)
    labels, cells = occupied_components(frame.latitude.to_numpy(float)[ix], frame.longitude.to_numpy(float)[ix])
    groups, rows, sparse_records = {}, [], 0
    for label in np.unique(labels):
        local = np.flatnonzero(labels == label)
        g = ix[local]
        o = len(np.unique(observer[g]))
        if len(g) < 100 or o < 20:
            sparse_records += len(g)
            continue
        gid = ('N' if range_state == 'native' else 'I') + f'{int(label) + 1:03d}'
        groups[gid] = g
        rows.append(dict(species=species, distance_km=500, range_state=range_state, component=gid,
                         records=len(g), observers=o, occupied_cells=len(np.unique(cells[local]))))
    represented = sum(len(g) for g in groups.values())
    if represented + sparse_records != len(ix):
        raise ValueError('geographic component accounting failure')
    coverage = dict(species=species, distance_km=500, range_state=range_state, records=len(ix),
                    all_components=len(np.unique(labels)), supported_components=len(groups),
                    supported_records=represented, sparse_components=len(np.unique(labels)) - len(groups), sparse_records=sparse_records)
    return groups, rows, coverage



def measure(y, high, weights):
    mean = weights @ y
    cov = ((y-mean).T * weights) @ (y-mean)
    return (100 * (weights @ high), mean[1], cov[1,1],
            np.sqrt(max(0., np.linalg.det(cov))),
            np.sqrt(max(0., np.linalg.det(cov[::2,::2]))))


def compare(arms, ctx, block, y, high):
    # Eligibility and climate weighting exactly as in PR326.score
    sets = [[np.flatnonzero(a & (ctx == j)) for j in np.unique(ctx)] for a in arms]
    counts = np.array([[len(u) for u in group] for group in sets])
    blocks = np.array([[len(np.unique(block[u])) for u in group] for group in sets])
    keep = np.flatnonzero(((counts >= 30) & (blocks >= 3)).all(0))
    info = dict(contexts=len(keep), mass=0., status='unsupported')
    for i, a in enumerate(arms):
        info[f'n{i}'] = int(a.sum())
        info[f'blocks{i}'] = len(np.unique(block[a]))
        info[f'kept{i}'] = counts[i,keep].sum()
    if not len(keep):
        return info
    w = (counts[:,keep]/counts.sum(1)[:,None]).min(0)
    info.update(mass=w.sum(), status='supported')
    w /= w.sum()
    values = []
    for i, group in enumerate(sets):
        ix = np.concatenate([group[j] for j in keep])
        wt = np.repeat(w/counts[i,keep],counts[i,keep])
        assert abs(wt.sum()-1)<1e-9
        stats = measure(y[ix],high[ix],wt)
        values.append(stats)
        for k,v in zip(('high','mean','var','hv','without_color'),stats):
            info[f'{k}{i}'] = v
    if len(arms)==4:
        info['native_pp'] = values[1][0]-values[0][0]
        info['introduced_pp'] = values[3][0]-values[2][0]
        info['interaction_pp'] = info['introduced_pp']-info['native_pp']
    else:
        info['gap_pp'] = values[1][0]-values[0][0]
        for j,key in [(3,'volume_pct'),(4,'area_pct')]:
            if values[0][j]>1e-12:
                info[key] = 100*(values[1][j]/values[0][j]-1)
    return info


def sensitivity(arms, ctx, block, y, high, users, grid, info):
    """Fixed PR330 support and context masses, reweight inside each arm/context."""
    if not info['contexts']:
        return {}
    groups = [[np.flatnonzero(a & (ctx == j)) for a in arms] for j in np.unique(ctx)]
    groups = [g for g in groups if all(len(x)>=30 and len(np.unique(block[x]))>=3 for x in g)]
    assert len(groups)==info['contexts']
    w = np.array([min(len(x)/a.sum() for x,a in zip(g,arms)) for g in groups])
    np.testing.assert_allclose(w.sum(),info['mass'])
    w /= w.sum()
    used = np.unique(np.concatenate([x for g in groups for x in g]))
    _, ix = np.unique(grid[used],return_inverse=True)
    grid_idx = np.full(len(grid),-1,dtype=int)
    grid_idx[used] = ix
    k = ix.max()+1
    rng = np.random.default_rng(330)
    draws = np.vstack([np.ones((1,k)),1.-np.eye(k),rng.exponential(size=(999,k))])
    meta = {}
    if len(arms)==4:
        data = high[:,None]*100
        name = 'interaction_pp'
    else:
        data = np.column_stack([y,(y[:,:,None]*y[:,None,:]).reshape(-1,9)])
        name = 'volume_pct'
    # Deletions with empty strata are unavailable. Keep all other weights fixed.
    metrics = []
    for i in range(len(arms)):
        values = 0.
        for weight,g in zip(w,groups):
            x = g[i]
            points = data[x]
            a = grid_idx[x]
            counts = np.bincount(a,minlength=k)
            sums = np.zeros((k,data.shape[1]))
            np.add.at(sums,a,points)
            denom = draws @ counts
            sample = (draws @ sums)/np.where(denom>0,denom,np.nan)[:,None]
            summaries = []
            for unit in (users[x],a):
                _,j,ns = np.unique(unit,return_inverse=True,return_counts=True)
                summaries.append(np.average(points,axis=0,weights=1./ns[j]))
            values = values + weight*np.vstack([sample,summaries])
        if len(arms)==4:
            metrics.append(values[:,0])
        else:
            means = values[:,:3]
            cov = values[:,3:].reshape(-1,3,3)-means[:,:,None]*means[:,None,:]
            with np.errstate(invalid='ignore'):
                metrics.append(np.sqrt(np.maximum(0,np.linalg.det(cov))))
    if len(arms)==4:
        result = metrics[3]-metrics[2]-metrics[1]+metrics[0]
    else:
        result = 100*(metrics[1]/np.where(metrics[0]>1e-12,metrics[0],np.nan)-1)
    np.testing.assert_allclose(result[0],info[name],atol=1e-7,rtol=1e-7)
    deletions = result[1:k+1]
    sims = result[1+k:-2]
    assert len(sims)==999 and np.isfinite(sims).all()
    lo,hi = np.quantile(sims,[.025,.975])
    return dict(metric=name,grid_count=k,valid_deletes=int(np.isfinite(deletions).sum()),
                delete_min=np.nanmin(deletions),delete_max=np.nanmax(deletions),
                spatial_lo=lo,spatial_hi=hi,observer_equal=result[-2],grid_equal=result[-1])


def run(species, f, common, x0, xs, ref, rs, n, b, p):
    from analysis.v5 import part2_thermal_water_response as J
    assert J.D.TRAITS == ('angle','chroma','outline')
    t,_ = J.bins(x0[:,J.T],ref[:,J.T])
    rain,_ = J.bins(x0[:,J.P],ref[:,J.P])
    bg = J.background(xs,rs)
    y = p[:,27:30]
    high = p[:,:27].reshape(-1,3,3,3)[:,:,2,:].sum((1,2))
    ii = np.flatnonzero(f.range_state.to_numpy()=='introduced')
    regions, roster, _ = partition(species,'introduced',ii,f,f.user_id.astype(str).to_numpy())
    assert len(regions['I001']) == dict(vulgare=35982,arvense=39551)[species]
    tag = np.full(len(f),'other',dtype='U8')
    for gid,ix in regions.items():
        tag[ix] = gid
    tag = tag[common]
    scopes = {'all':~n,'ex_NA':(~n)&(tag!='I001')}
    scopes.update({k:tag==k for k in regions})
    users = f.user_id.astype(str).to_numpy()[common]
    grid = (np.floor((f.latitude.to_numpy()[common]+90)/5)*100
            +np.floor((f.longitude.to_numpy()[common]+180)/5)).astype(int)
    from analysis.v5.part2_four_arm import collect
    collect(species,x0,ref,n,b,y,users,grid,tag=='I001',high,p)
    rows = []
    for region,target in scopes.items():
        for mode,ctx in [('marginal',np.zeros(len(n),int)),('background_PC2',bg)]:
            for water in (0,1,2,3):
                wet = (rain==water) if water<3 else np.ones(len(n),bool)
                # Pooled rainfall also reported as an explicitly unstratified check.
                for band in (0,1,2,3):
                    if water==3 and band!=3:
                        continue
                    temps = (0,2) if band==3 else (band,)
                    arms = [a & wet & (t==k) for a in [n,target] for k in temps]
                    info = compare(arms,ctx,b,y,high)
                    if region=='I001':
                        info.update(sensitivity(arms,ctx,b,y,high,users,grid,info))
                    rows.append(dict(species=species,region=region,mode=mode,rain=water,temp=band,**info))
    out = pd.DataFrame(rows)
    assert len(out)==26*len(scopes)
    if species=='vulgare':
        for mode,expected in [('marginal',[13.58,15.66,20.16]),('background_PC2',[12.25,17.95,12.86])]:
            m = out[(out.region=='all') & (out['mode']==mode) & (out.temp==3) & (out.rain<3)]
            np.testing.assert_allclose(m.interaction_pp,expected,atol=.025,rtol=0)
    path = J.D.ROOT/'regional_thermal_hv'
    path.mkdir(exist_ok=True)
    out.to_csv(path/(species+'.csv'),index=False)
    print(out[(out.temp==3)&(out['mode']=='marginal')][['region','rain','n2','n3','status','introduced_pp','interaction_pp']].round(3).to_string(index=False))
