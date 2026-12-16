"""Spatial refits for the difference between two regional chroma residuals."""
import hashlib
import json
import os
import sys
from pathlib import Path
from multiprocessing import Pool
import numpy as np
import pandas as pd
from ..date_chroma.source import load_frame
from ..date_chroma.analyze import AX, SP, Y, addvars, predict, rng
from ..date_chroma.accelerated import train_knn
from ..date_chroma.refit import train_ridge

ROOT = Path('date_contrast_aggregates')
PRIVATE = Path('work/submission/private')
REPS = 499
MODELS = ('analog','ridge','season_ridge')
WEIGHTS = ('records','blocks')
NAMES = ['native','na_observed','other_observed','na_prediction','other_prediction',
         'na_residual','other_residual','observed_difference','predicted_difference','contrast']


def inputs(x, species, cohort):
    d = x[x.taxon_name.eq(species)]
    if cohort == 'joint':
        d = d[d.joint_valid]
    dest = d.loc[~d.native_primary].copy()
    train = d.loc[d.native_primary & ~d.user_id.isin(dest.user_id) & ~d.block.isin(dest.block)].copy()
    assert train.obs_id.is_unique and dest.obs_id.is_unique
    assert set(train.user_id).isdisjoint(dest.user_id)
    assert set(train.block).isdisjoint(dest.block)
    na = dest.tdwg1.eq(7)
    assert set(dest[na].block).isdisjoint(dest[~na].block)
    return train, dest


def pack(g):
    _, inv, n = np.unique(g.block, return_inverse=True, return_counts=True)
    return (g[AX].to_numpy(float), g[Y].to_numpy(float),
            g[['cs','sn','year']].to_numpy(float), inv.reshape(-1), n, g.tdwg1.to_numpy(int))


def setup(data, tag):
    global GROUPS, TAG
    GROUPS, TAG = data, tag


def sample_group(g, random, full):
    x,y,s,inv,n,zone = g
    counts = np.ones(len(n),dtype=int) if full else np.bincount(
        random.integers(len(n),size=len(n)),minlength=len(n))
    reps = counts[inv]
    return x,y,s,reps,reps/n[inv],zone


def adjusted(x,z,y):
    mu = x.mean(0)
    sd = x.std(0)
    sd[sd < 1.e-10] = 1.
    a,b = (x-mu)/sd,(z-mu)/sd
    return y.mean()+b@np.linalg.solve(a.T@a+.1*len(x)*np.eye(x.shape[1]),a.T@(y-y.mean()))


def one(i):
    # One training draw shared by both regions, models, and evaluation weights.
    rnd = rng('paired-chroma', *TAG, i)
    train, left, right = [sample_group(g,rnd,i<0) for g in GROUPS]
    idx = np.repeat(np.arange(len(train[0])), train[3])
    x = train[0][idx]
    y = train[1][idx]
    xt = np.column_stack((x,train[2][idx]))
    sides = []
    for side in (left, right):
        z,t,s,w,b,zone = side
        mask = w>0
        sides.append((z[mask],t[mask,2],s[mask],w[mask],b[mask],zone[mask]))
    z,obs,season,wr,wb,zone = [np.concatenate(pair,axis=0) for pair in zip(*sides)]
    profiles, rev = np.unique(z,axis=0,return_inverse=True)
    a = train_knn(x,profiles,y)[rev.reshape(-1),2]
    r = train_ridge(x,z,y)[:,2]
    s = adjusted(xt,np.column_stack((z,season)),y[:,2])
    outcomes = np.column_stack((obs,a,r,s))
    inside = zone==7
    assert inside.sum()==len(sides[0][0])
    estimates = []
    for w in (wr,wb):
        na, other = [np.average(outcomes[m],weights=w[m],axis=0) for m in (inside,~inside)]
        for k in range(1,len(MODELS)+1):
            raw, pred = na[0]-other[0], na[k]-other[k]
            estimates.append([y[:,2].mean(),na[0],other[0],na[k],other[k],
                              na[0]-na[k],other[0]-other[k],raw,pred,raw-pred])
    return np.array(estimates)


def refits(train, dest, species, cohort, reps=REPS, cores=4):
    g = dest.tdwg1==7
    parts = [train,dest[g],dest[~g]]
    data = [pack(h) for h in parts]
    tag = (species,cohort)
    setup(data, tag)
    point = one(-1)
    # Verify both original models and both weighting schemes via SciPy.
    original = predict(train,dest)[0]
    for j, w in enumerate(WEIGHTS):
        for k, model in enumerate(MODELS[:2]):
            b,p = original[model]
            expected = []
            for ix in (g,~g):
                e = dest.loc[ix]
                weights = np.ones(len(e)) if w=='records' else 1/e.groupby('block').block.transform('size').to_numpy()
                expected.append(np.average(e.chroma.to_numpy()-p[ix.to_numpy(),2],weights=weights))
            np.testing.assert_allclose(point[j*3+k,5:7],expected,atol=1e-9)
    with Pool(cores,initializer=setup,initargs=(data,tag)) as pool:
        results=[]
        for n,row in enumerate(pool.imap(one,range(reps),chunksize=2),1):
            results.append(row)
            if n%100==0:
                print(species,cohort,n,'paired spatial resamples',flush=True)
    arr = np.stack([point]+results)
    assert np.isfinite(arr).all()
    np.testing.assert_allclose(arr[:,:,9],arr[:,:,5]-arr[:,:,6],atol=1e-9)
    np.testing.assert_allclose(arr[:,:,9],arr[:,:,7]-arr[:,:,8],atol=1e-9)
    info = dict(species=species,cohort=cohort)
    for area,h in zip(['native','na','other'],parts):
        freq = h.groupby('block').size().to_numpy()
        info[area+'_n']=len(h)
        info[area+'_blocks']=len(freq)
        info[area+'_effective_blocks']=float(len(h)**2/(freq@freq))
        info[area+'_largest_fraction']=float(freq.max()/len(h))
    info['shared_destination_observers']=len(set(parts[1].user_id)&set(parts[2].user_id))
    tables=[]
    for j, w in enumerate(WEIGHTS):
        for k, model in enumerate(MODELS):
            table=pd.DataFrame(arr[:,j*3+k,:],columns=NAMES)
            table=table.assign(species=species,cohort=cohort,model=model,weight=w,draw=np.arange(-1,reps))
            tables.append(table)
    return pd.concat(tables,ignore_index=True),info


def prepare():
    from .overlap import overlap
    x, receipt=load_frame()
    for k in ['AZAMI_METADATA_KEY','AZAMI_MEASUREMENTS_KEY']:
        os.environ.pop(k,None)
    cols=AX+['date','latitude','longitude','chroma','native_primary','joint_valid','tdwg1',
             'user_id','obs_id','taxon_name']
    d=addvars(x.loc[x.taxon_name.isin(SP),cols])
    d.to_pickle(PRIVATE/'contrast_frame.pkl')
    rows=[]
    for species in SP:
        for cohort in ['joint','color']:
            _, dest=inputs(d,species,cohort)
            rows.extend(overlap(dest,species,cohort))
    assert len(rows)==24
    ROOT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(ROOT/'overlap.csv',index=False,float_format='%.13g')
    receipt.update(commit=os.environ['GITHUB_SHA'],replicates=REPS)
    (ROOT/'source.json').write_text(json.dumps(receipt,indent=2,default=int)+'\n')


def run(species,cohort):
    x=pd.read_pickle(PRIVATE/'contrast_frame.pkl')
    tr,te=inputs(x,species,cohort)
    t,m=refits(tr,te,species,cohort,cores=min(4,os.cpu_count() or 1))
    stem=species.split()[-1]+'_'+cohort
    t.to_csv(ROOT/(stem+'.csv'),index=False,float_format='%.13g')
    (ROOT/(stem+'.json')).write_text(json.dumps(m,indent=2,default=int)+'\n')
    print(species,cohort,'completed')


def audit():
    tables={}
    for p in sorted(ROOT.iterdir()):
        if p.suffix=='.csv':
            t=pd.read_csv(p)
            assert {'latitude','longitude','user_id','obs_id','block','date','observed_on'}.isdisjoint(t.columns)
            if p.name!='overlap.csv':
                assert len(t)==(REPS+1)*len(MODELS)*len(WEIGHTS)
                assert np.isfinite(t[NAMES]).all().all()
                assert not t.duplicated(['weight','model','draw']).any()
                np.testing.assert_allclose(t.contrast,t.na_residual-t.other_residual,atol=1e-8)
        tables[p.name]=hashlib.sha256(p.read_bytes()).hexdigest()
    assert len(tables)==10
    (ROOT/'receipt.json').write_text(json.dumps(dict(commit=os.environ['GITHUB_SHA'],
        status='COMPLETE',tables=tables),indent=2)+'\n')


if __name__=='__main__':
    arg=sys.argv[1]
    if arg=='prepare':
        prepare()
    elif arg=='audit':
        audit()
    else:
        run(SP[int(arg)],sys.argv[2])
