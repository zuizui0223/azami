"""Compare Cirsium corolla chroma differences within a week around the same records.

All edges are directed from a focal observation to a different observer.
Only cohort-level counts, means, sensitivity ranges and ratios are released.
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_r4_chroma_influence as r

OUT = Path('work/submission/part2_r4_near')
A, V = 'Cirsium arvense', 'Cirsium vulgare'
# All-time, unordered links from the prior three-trait S2 distance census.
CENSUS = {(A,'native'):(45875,91909,1146140), (A,'introduced'):(40577,161781,1396955),
          (V,'native'):(30560,31214,380681), (V,'introduced'):(44077,96811,1010606)}
VARIANTS = ('week','partner_date','day','days_1_7','days_30','no_colocation','accuracy100',
            'all_bands','inner','outer')
RAD = 6371.0088
C = 2*np.sin(np.asarray([.1,1.,10.,100.])/(2*RAD))


def unit(y, x):
    b, a = np.radians(y), np.radians(x)
    return np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],axis=1)


def counts(z):
    ij = cKDTree(z).query_pairs(C[2],output_type='ndarray')
    dist = np.linalg.norm(z[ij[:,0]]-z[ij[:,1]],axis=1)
    return int((dist<C[1]).sum()), int(((dist>=C[1])&(dist<C[2])).sum())


def enumerate_edges(z, year, day, user):
    # Pre-screen in 4D, then use exact day differences and spherical distances.
    diff = []
    for y in np.unique(year):
        ids = np.flatnonzero(year==y)
        q = np.column_stack([z[ids],(day[ids]-day[ids].min())*(C[-1]/30.)])
        pairs = cKDTree(q).query_pairs(C[-1]*1.415,output_type='ndarray')
        i,j = ids[pairs[:,0]],ids[pairs[:,1]]
        ok = (np.abs(day[i]-day[j])<=30)&(user[i]!=user[j])
        i,j = i[ok],j[ok]
        distance = np.linalg.norm(z[i]-z[j],axis=1)
        ok = distance<C[-1]
        band = np.searchsorted(C,distance[ok],side='right')
        diff.append((i[ok],j[ok],band))
    left, right, bands = [np.concatenate(q).astype(np.int32) for q in zip(*diff)]
    return np.r_[left,right],np.r_[right,left],np.tile(bands,2)


def means(k, v, n):
    z = np.bincount(k,minlength=n)
    return np.bincount(k,v,minlength=n)/np.maximum(z,1)


def same_date(i, j, b, day):
    # For each focal observation, require near and far partners on the same date.
    h = (day[j]-day[i]+7).astype(np.int64)+15*i.astype(np.int64)
    good = np.intersect1d(h[b<2],h[b==3])
    return np.isin(h,good),h


def balance(groups):
    _,inverse,ct = np.unique(groups,return_inverse=True,return_counts=True)
    return 1/(len(ct)*ct[inverse])


def estimates(x, observer, cell, block, day, i, j, band, variant, accuracy, inner):
    n = len(x)
    lag = np.abs(day[i]-day[j])
    ok = lag <= (30 if variant=='days_30' else 7)
    if variant=='no_colocation':
        ok &= band>=1  # The nearest arm is now 100 m to <1 km.
    if variant=='accuracy100':
        ok &= accuracy[i]&accuracy[j]
    if variant=='day':
        ok &= lag==0
    if variant=='days_1_7':
        ok &= lag>0
    if variant in ('inner','outer'):
        m = inner if variant=='inner' else ~inner
        ok &= m[i]&m[j]
    if variant!='all_bands':
        ok &= band!=2
    a, p, b = i[ok], j[ok], band[ok]
    date_match = variant=='partner_date'
    if date_match:
        both, _ = same_date(a,p,b,day)
        a,p,b = a[both],p[both],b[both]
    near = np.unique(a[b<2])
    far = np.unique(a[b==3])
    focal = np.intersect1d(near,far)
    if variant=='all_bands':
        focal = np.intersect1d(focal,np.unique(a[b==2]))
    keep = np.zeros(n,dtype=bool)
    keep[focal] = True
    use = keep[a]
    a,p,b = a[use],p[use],b[use]
    users = len(np.unique(observer[focal]))
    blocks = len(np.unique(block[focal]))
    out = dict(variant=variant,near_available=len(near),far_available=len(far),focals=len(focal),
               focal_users=users, focal_cells=len(np.unique(cell[focal])), focal_blocks=blocks,
               near_links=int((b<2).sum()),far_links=int((b==3).sum()),
               middle_links=int((b==2).sum()),unique_records=len(np.unique(np.r_[a,p])))
    # Skip sparse aggregate summaries. Links sharing observations are dependent.
    if len(focal)<20 or users<10 or blocks<2:
        out['reported'] = 0
        return out, []
    out['reported'] = 1
    assert (a!=p).all() and (observer[a]!=observer[p]).all()
    use_bands = [('near',b<2),('far',b==3)]
    if variant=='all_bands':
        use_bands.append(('middle',b==2))
    values = {}
    for label, subset in use_bands:
        g,t = a[subset],p[subset]
        assert np.array_equal(focal,np.unique(g))
        h = np.abs(day[g]-day[t])
        d = np.abs(x[g]-x[t])
        if date_match:
            code, inv = np.unique(15*g.astype(np.int64)+day[t]-day[g]+7,return_inverse=True)
        for field, v in [('msd',d*d),('mad',d),('lag',h)]:
            if date_match:
                z = means(code//15,means(inv,v,len(code)),n)
            else:
                z = means(g,v,n)
            values[label+'_'+field] = z[focal]
    if date_match:
        np.testing.assert_allclose(values['near_lag'],values['far_lag'],atol=1.e-9)
    rows = []
    for weighting, weight in [('focal',np.ones(len(focal))/len(focal)),
                              ('observer',balance(observer[focal])), ('cell',balance(cell[focal]))]:
        summary = {k: weight@v for k,v in values.items()}
        group = {'focal':np.arange(n),'observer':observer,'cell':cell}[weighting][focal]
        summary.update(variant=variant,weighting=weighting,focals=len(focal),units=len(np.unique(group)))
        for metric in ('msd','mad'):
            for which in ('near','middle'):
                if which+'_'+metric in summary:
                    summary[which+'_'+metric+'_ratio'] = summary[which+'_'+metric]/summary['far_'+metric]
        # Omit one 5° block of focal observations, keeping partner pools fixed.
        # Use the same partner pools for the remaining records.
        if weighting=='focal':
            _, index = np.unique(block[focal],return_inverse=True)
            v1,v2 = (values[arm+'_msd'] for arm in ('near','far'))
            omitted = (v1.sum()-np.bincount(index,v1))/(v2.sum()-np.bincount(index,v2))
            summary.update(omit_min=omitted.min(),omit_max=omitted.max(),
                           omit_below_one=int((omitted<1).sum()),max_block_share=np.bincount(index).max()/len(focal))
        rows.append(summary)
    return out,rows


def cohort():
    from analysis.v5 import part2_matched_continuous as B
    from analysis.v5 import v143_part2_raw_observations as R
    focus = pd.read_csv(r.PRIV/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(focus)==297622 and focus.obs_id.is_unique and focus.user_id.notna().all()
    focus['_cell'] = B.angular_cells(focus.latitude,focus.longitude)
    land = B.background_mesh(B.authority_source((r.PRIV/'authority350.zip').read_bytes()))
    focus,_,_ = B.apply_original_five_CHELSA(focus,land,
        source_meta=Path('analysis/v4/environment_source_metadata.json'),work=r.PRIV/'rasters')
    measured = B.load_three_axis(r.PRIV/'original-measured.csv.gz')
    accuracy = pd.read_csv(r.PRIV/'precision.csv.gz',dtype={'obs_id':str})
    assert accuracy.obs_id.is_unique and focus.obs_id.isin(accuracy.obs_id).all()
    f = focus.drop(columns=[k for k in measured if k!='obs_id'],errors='ignore').merge(
        measured,on='obs_id',how='left',validate='one_to_one').merge(
        accuracy[['obs_id','precision_m']],on='obs_id',how='left',validate='one_to_one')
    assert list(B.AXES)==r.AXES and R.TRAITS[0]=='chroma'
    data = {}
    for key,g in f.groupby(['taxon_name','range_state']):
        keep = R.eligible(g).sort_values('obs_id').reset_index(drop=True)
        assert len(keep)==CENSUS[key][0]
        keep['x'] = keep[R.cols()[0]].astype(float)
        data[key]=keep
    assert set(data)==set(CENSUS)
    return data


def climate(native,recipient):
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    from analysis.v5.part2_disjunct_local_frequency_redistribution import core, grid_lookup
    a,b = U.F.zscale(native[r.AXES].to_numpy(float),recipient[r.AXES].to_numpy(float))
    x,y,_ = U.pca3(a,b)
    origin,mask,_ = core(U,x,np.ones(len(x))/len(x),.95)
    return grid_lookup(y,origin,mask).astype(bool)


def run():
    data = cohort()
    tables = dict(census=[],support=[],contrasts=[])
    for species in (A,V):
        for status in ('native','introduced'):
            key = species,status
            f = data[key]
            meta = dict(species=species,status=status)
            z = unit(f.latitude.values,f.longitude.values)
            stat = counts(z)
            assert stat==CENSUS[key][1:],(key,stat)
            dates = pd.to_datetime(f.observed_on,format='mixed',errors='coerce',utc=True)
            valid = dates.notna()
            total = len(f)
            inner = climate(data[species,'native'],f) if status=='introduced' else np.ones(len(f),bool)
            inner = inner[valid.to_numpy()]
            z = z[valid.to_numpy()]
            f = f.loc[valid].reset_index(drop=True)
            dates = dates[valid]
            year = dates.dt.year.to_numpy(int)
            day = dates.dt.dayofyear.to_numpy(int)
            user = np.unique(f.user_id.values,return_inverse=True)[1]
            accurate = (f.precision_m.gt(0)&f.precision_m.le(100)).values
            cell,block = [r.grid(f.latitude.values,f.longitude.values,d) for d in (1,5)]
            left,right,band = enumerate_edges(z,year,day,user)
            week = (np.abs(day[left]-day[right])<=7)
            assert ((year[left]==year[right])&(user[left]!=user[right])).all()
            census = dict(**meta,records=total,missing_dates=total-len(f),under_one_km=stat[0],one_to_ten_km=stat[1],
                          accuracy100=int(accurate.sum()),week_pairs=int((week&(band<2)).sum()//2),
                          day_pairs=int(((day[left]==day[right])&(band<2)).sum()//2))
            tables['census'].append(census)
            for variant in VARIANTS:
                if status=='native' and variant in ('inner','outer'):
                    continue
                s,rows = estimates(f.x.to_numpy(),user,cell,block,day,left,right,band,variant,accurate,inner)
                tables['support'].append(dict(**meta,**s))
                tables['contrasts'].extend(dict(**meta,**q) for q in rows)
            if key==(V,'introduced'):
                region = r.regions(data[key])[valid.to_numpy()]
                for no,label in [(1,'north_america'),(3,'southern_africa')]:
                    use = (region[left]==no)&(region[right]==no)
                    s,rows = estimates(f.x.to_numpy(),user,cell,block,day,left[use],right[use],
                                       band[use],label,accurate,inner)
                    tables['support'].append(dict(**meta,**s))
                    tables['contrasts'].extend(dict(**meta,**q) for q in rows)
            print('Verified census and matching for',species,status,flush=True)
    OUT.mkdir(parents=True,exist_ok=False)
    r.save(tables,OUT)
    meta = dict(aggregate_only=True,source=161089,min_focals=20,min_focal_users=10,min_focal_blocks=2,
                rows={k:len(v) for k,v in tables.items()})
    (OUT/'receipt.json').write_text(json.dumps(meta,indent=2)+'\n')
    validate()


def validate():
    assert {p.name for p in OUT.iterdir()}=={'census.csv','support.csv','contrasts.csv','receipt.json'}
    c,s,d = [pd.read_csv(OUT/(k+'.csv')) for k in ('census','support','contrasts')]
    allowed = dict(species={A,V},status={'native','introduced'},variant=set(VARIANTS)|{'north_america','southern_africa'},
                   weighting={'focal','observer','cell'})
    for df in (c,s,d):
        assert not set(df)&{'latitude','longitude','user_id','obs_id','cell','observed_on','day','year','block'}
        for col in df.select_dtypes(exclude='number'):
            assert col in allowed and set(df[col])<=allowed[col]
    assert len(c)==4 and c.records.sum()==161089 and c.under_one_km.sum()+c.one_to_ten_km.sum()==4316097
    assert len(s)==38 and len(d)==3*s.reported.sum() and not d.duplicated(['species','status','variant','weighting']).any()
    assert len(d[d.variant=='week'])==12 and (s.focals<=s.near_available).all() and (s.focals<=s.far_available).all()
    assert (s.near_links>=s.focals).all() and (s.far_links>=s.focals).all()
    for k in ('msd','mad'):
        np.testing.assert_allclose(d['near_'+k]/d['far_'+k],d['near_'+k+'_ratio'],atol=1.e-8)
    m = d[d.variant=='partner_date']
    np.testing.assert_allclose(m.near_lag,m.far_lag,atol=1.e-8)
    print('PASS exact near-pair census, focal coverage, aggregate-only schema and paired arithmetic')


def self_test():
    rng = np.random.default_rng(1216)
    n = 420
    z = unit(rng.uniform(-.06,.06,n),rng.uniform(-.15,.15,n))
    days = rng.integers(1,46,n)
    year = rng.integers(2019,2021,n)
    u = rng.integers(0,60,n)
    a,p,b = enumerate_edges(z,year,days,u)
    assert np.all(a!=p)
    d = np.linalg.norm(z[:,None]-z[None,:],axis=2)
    ok = (d<C[-1])&(year[:,None]==year)&(u[:,None]!=u)&(np.abs(days[:,None]-days)<=30)
    i,j = np.nonzero(ok)
    assert np.array_equal(np.sort(a*n+p),np.sort(i*n+j))
    assert np.array_equal(b,np.searchsorted(C,d[a,p],side='right'))
    x = rng.normal(25,7,n)
    for variant in ('week','partner_date'):
        s,rows = estimates(x,u,np.arange(n)%13,np.arange(n)%4,days,a,p,b,variant,np.ones(n,bool),np.ones(n,bool))
        raw=[]
        for k in range(n):
            same = ok[k]&(np.abs(days[k]-days)<=7)
            close = same&(d[k]<C[1])
            far = same&(d[k]>=C[2])
            if variant=='week':
                if close.any() and far.any():
                    raw.append([np.mean((x[k]-x[t])**2) for t in (close,far)])
            else:
                shared = np.intersect1d(days[close],days[far])
                if len(shared):
                    raw.append([np.mean([np.mean((x[k]-x[t&(days==h)])**2) for h in shared]) for t in (close,far)])
        assert len(raw)==s['focals'] and len(rows)==3
        np.testing.assert_allclose(np.mean(raw,axis=0),[rows[0]['near_msd'],rows[0]['far_msd']],atol=1.e-8)
    print('PASS full square-matrix enumeration, matched date and focal means')


if __name__=='__main__':
    if '--self-test' in sys.argv:
        self_test()
    elif '--validate' in sys.argv:
        validate()
    else:
        run()
