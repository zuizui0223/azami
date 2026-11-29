"""Rebuild the two C. vulgare panels. Keep all record-level outputs private."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from analysis.v5 import part2_matched_continuous as r, phenotype_continuous_enrichment as n
from analysis.v5.phenotype_redistribution import eligible
D = Path('frame_private')
S = 'Cirsium vulgare'
C = list(n.COLS)
centers = {}
frames = []
def add(panel, group, side, frame, ix, ids, valid, values):
    np.testing.assert_allclose(frame[C].to_numpy(), values, rtol=0, atol=0)
    mapping = {int(j): i for i, j in enumerate(ids)}
    keep = valid & np.isin(ix, ids)
    f = frame.loc[keep, ['obs_id', *C]].copy()
    f['panel'], f['side'], f['group'] = panel, side, group
    f['pair'] = [mapping[j] for j in ix[keep]]
    frames.append(f)
def store_ref(panel, center, scale, qq):
    centers[panel] = dict(center=center.tolist(), scale=scale.tolist(), quantiles=qq.tolist(), columns=C)
def main():
    wild = pd.read_pickle(D/'wild_climate.pkl')
    wild = wild[wild.taxon_name==S]
    meas = n.load_three_axis(D/'original-measured.csv')
    wild = wild.drop(columns=[c for c in meas if c != 'obs_id'], errors='ignore').merge(meas, on='obs_id', how='left', validate='one_to_one')
    parts = [wild[wild.range_state==s] for s in r.RANGES]
    data = [r.cell_data(p.dropna(subset=list(r.AXES)),1) for p in parts]
    (a,va,ia),(b,vb,ib) = data
    ca, cb = a[list(r.AXES)].to_numpy(),b[list(r.AXES)].to_numpy()
    mu, sd = ca.mean(0),ca.std(0)
    l,h = r.match_one((ca-mu)/sd, (cb-mu)/sd, tuple(range(5)))
    store_ref('5a',*n.native_reference(va,ia,1/a['count'].to_numpy()[ia],len(a)))
    for side, (p,(cells,v,ix),ids) in enumerate(zip(parts,data,(l,h))):
        f = eligible(p)
        f = f.loc[np.isfinite(f[list(r.AXES)+C]).all(axis=1)]
        add('5a',r.RANGES[side], side, f,ix,ids,np.ones(len(ix),bool),v)
    land = pd.read_pickle(D/'land_climate.pkl')
    auth = n.authority_source((D/'authority350.zip').read_bytes())
    env,_ = n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),S,land)
    sn,si = [p.dropna(subset=list(n.VARIABLES)) for p in parts]
    transform,edges,nat,inv = n._pca_env_2d(env[env._range=='native'],env[env._range=='introduced'],sn,si,return_grid=True)
    coords = transform(si)
    uv = np.column_stack([np.searchsorted(e,coords[:,k],side='right')-1 for k,e in enumerate(edges)])
    for k,e in enumerate(edges):
        uv[coords[:,k]==e[-1],k] = len(e)-2
    inside = np.all((uv>=0)&(uv<np.array([len(e)-1 for e in edges])),axis=1)
    labelled = si.loc[inside].copy()
    labelled['novel'] = (~n._probability_content(nat,.95)[uv[inside,0],uv[inside,1]]).astype(int)
    a = n.make_cells(sn,True)
    c = n.make_cells(labelled)
    c = c.loc[c.novel!=.5].reset_index(drop=True)
    pairs = n.match_cells(c)
    l,h = [np.concatenate(x) for x in zip(*pairs)]
    fn,fi = eligible(sn),eligible(si)
    nv,ni,nw = n.joint_records(fn,a,C,False)
    cuts,lo,hi = n.native_cuts(nv,nw)
    nc,_ = n.rank_codes(nv,cuts,lo,hi)
    support = np.bincount(nc,minlength=n.K)>0
    iv,ii,_ = n.joint_records(fi,c,C,False)
    ix = pd.Index(c.i*360+c.j).get_indexer(fi.cellkey)
    use = (ix>=0)&np.isfinite(fi[C]).all(axis=1)
    f = fi.loc[use]
    np.testing.assert_array_equal(ii,ix[use])
    code,valid = n.rank_codes(iv,cuts,lo,hi)
    valid &= support[code]
    store_ref('5b',*n.native_reference(nv,ni,nw,len(a)))
    for side,(name,ids) in enumerate(zip(('analogous','novel'),(l,h))):
        add('5b',name,side,f,ii,ids,valid,iv)
    both = pd.concat(frames,ignore_index=True)
    counts = both.groupby(['panel','side']).size().tolist()
    print(C,counts,flush=True)
    assert counts==[2645,7180,2188,2071],counts
    assert both.groupby('panel').pair.nunique().tolist()==[338,146]
    both.to_pickle(D/'matched_frame.pkl')
    (D/'centers.json').write_text(json.dumps(centers,indent=2))
    rng=np.random.default_rng(20261129)
    sampled=[]
    for (panel, side),sub in both.groupby(['panel','side'],sort=True):
        q30,q70=np.array(centers[panel]['quantiles'])[0,[2,4]]
        strata=np.searchsorted([q30,q70],sub[C[0]].to_numpy(),side='right')
        for i in range(3):
            s=sub.loc[strata==i].sort_values('obs_id')
            row=s.iloc[int(rng.integers(len(s)))].to_dict()
            sampled.append(dict(**row,stratum=i,n_stratum=len(s)))
    pilot=pd.DataFrame(sampled)
    pilot.to_csv(D/'pilot_key_private.csv',index=False)
    heads=pd.read_csv(D/'vulgare_heads.csv.gz',dtype={'obs_id':str,'photo_id':str})
    use=heads.colour_status.eq('usable') & np.isfinite(heads.corolla_lab_chroma)
    usable=heads[use]
    selected=usable[usable.obs_id.isin(pilot.obs_id)].sort_values('annotation_unit_id')
    selected=selected.iloc[np.random.default_rng(941743).permutation(len(selected))].copy()
    selected['blind_id']=['H%03d'%(i+1) for i in range(len(selected))]
    fields=['blind_id','annotation_unit_id','photo_id','obs_id','medium_image_url','bbox_x1','bbox_y1','bbox_x2','bbox_y2']
    selected[fields].to_csv(D/'pilot_blind_fetch.csv',index=False)
    counts=usable.groupby('obs_id').agg(usable_heads=('photo_id','size'),usable_photos=('photo_id','nunique'),replayed_median=('corolla_lab_chroma','median'))
    agg=both.merge(counts,on='obs_id',how='left',validate='many_to_one')
    np.testing.assert_allclose(agg[C[0]],agg.replayed_median,atol=1e-10,rtol=0)
    agg['multiple_photos']=agg.usable_photos>1
    agg['multiple_heads']=agg.usable_heads>1
    out=agg.groupby(['panel','group']).agg(observations=('obs_id','size'),contributing_heads=('usable_heads','sum'),contributing_photos=('usable_photos','sum'),multi_photo_obs=('multiple_photos','sum'),multi_head_obs=('multiple_heads','sum'))
    out.to_csv('verification10/figure5_photo_contributions.csv')
    pilot.groupby(['panel','group','stratum']).n_stratum.sum().to_csv('verification10/figure5_pilot_sampling.csv')
    print(out, 'PILOT',len(pilot),len(selected),selected.photo_id.nunique(),flush=True)
if __name__=='__main__':
    main()
