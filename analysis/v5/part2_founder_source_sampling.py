"""Fixed aggregate source-sampling reference simulation, PR234, 2026-12-10.
No raw observations, no genetic founder inference, no fitted recipient weights.
"""
from pathlib import Path
import argparse
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd

SHA = '02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2'
SEED = 20261210
REPS = 20000
K_VALUES = (1, 2, 4, 8)
F_VALUES = (10, 50, 200)
TRAITS = ('chroma', 'angle', 'outline')
END = [f'{kind}_{t}' for kind in ('mean','variance','low','high') for t in TRAITS] + ['trace']
MET = END + ['between_trace', 'total_trace']
LOW = END.index('low_chroma')
TRACE = END.index('trace')
BETWEEN = len(END)
COUNTS = {'Cirsium arvense': (40, 50), 'Cirsium vulgare': (37, 74)}
KEY = ['species','comparison','scale','region','continent','weight']


def mix(x):
    """x: (..., source regions, 13). Equal mixture of distributions, not average variances."""
    out = x.mean(axis=-2)
    out[...,3:6] = (x[...,3:6] + x[...,:3]**2).mean(axis=-2) - out[...,:3]**2
    out[...,3:6] = np.maximum(out[...,3:6],0.)
    out[...,TRACE] = out[...,3:6].sum(axis=-1)
    return out


def combined(x, w):
    """Region (or source-group) weights; within and between moments on common scale."""
    avg = np.einsum('...gm,g->...m',x,w)
    b = np.einsum('...g,g->...', np.sum((x[...,:3]-avg[...,None,:3])**2, axis=-1), w)
    return np.concatenate([avg,b[...,None],(avg[...,TRACE]+b)[...,None]],axis=-1)


def bounds(a, obs):
    q = np.quantile(a,[.025,.5,.975]);
    return dict(q025=float(q[0]),median=float(q[1]),q975=float(q[2]),
                fraction_le=float(np.mean(a<=obs+1e-12)),fraction_ge=float(np.mean(a>=obs-1e-12)),
                in_central95=bool(q[0]-1e-12<=obs<=q[2]+1e-12))


def self_test():
    a = np.zeros((2,13));a[1,:3]=2.;a[:,3:6]=1.;a[:,TRACE]=3.
    m=mix(a);np.testing.assert_allclose(m[:6],[1,1,1,2,2,2]);assert m[TRACE]==6
    c=combined(a,np.array([.5,.5]));np.testing.assert_allclose(c[-3:],[3,3,6])
    np.testing.assert_allclose(combined(m[None,:],np.ones(1))[-3:],[6,0,6])
    assert bounds(np.array([0.,1.]),0.)['fraction_le']==.5


def read_source(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('regional.csv'),dtype={'region':str,'continent':str})
        draws=pd.read_csv(z.open('draws.csv'),dtype={'region':str,'continent':str})
        s=pd.read_csv(z.open('summary.csv'))
    assert len(d)==7839 and len(draws)==10452 and len(s)==78
    assert not d.duplicated(KEY+['endpoint']).any()
    assert set(d.endpoint)==set(END) and d[KEY].drop_duplicates().shape[0]==603
    np.testing.assert_allclose(d.delta,d.target-d.reference,atol=1e-12)
    for w in ('record','observer','depth16'):
        assert len(d[d.weight==w])==201*13
    piv=d.pivot(index=KEY,columns='endpoint',values='target')[END]
    assert np.isfinite(piv).all().all()
    assert (piv.iloc[:,3:6]>=0).all().all()
    assert ((piv.iloc[:,6:12]>=0)&(piv.iloc[:,6:12]<=1)).all().all()
    np.testing.assert_allclose(piv.trace,piv.iloc[:,3:6].sum(axis=1),atol=1e-10)
    # Replay the four original depth draws, not use them as independent regions.
    dd=draws.groupby(KEY[:-1]+['endpoint'],sort=True).target.mean().sort_index()
    pp=d[d.weight=='depth16'].set_index(KEY[:-1]+['endpoint']).target.sort_index()
    np.testing.assert_allclose(dd,pp,atol=1e-12)
    return piv


def simulate(piv):
    rng=np.random.default_rng(SEED)
    obsrows=[]; freqs=[]; moments=[]; joints=[]; source_rows=[]
    for species, (nn,ni) in COUNTS.items():
        for weight in ('observer','record','depth16'):
            p=piv.xs((species,weight),level=('species','weight')).reset_index()
            n=p[p.comparison=='native_leave_region_out'].sort_values(['continent','region'])
            i=p[p.comparison=='introduced_vs_native'].sort_values(['continent','region'])
            assert (len(n),len(i))==(nn,ni)
            x=n[END].to_numpy();y=i[END].to_numpy()
            on=combined(x,np.repeat(1/nn,nn));oi=combined(y,np.repeat(1/ni,ni))
            for j,e in enumerate(MET):
                obsrows.append(dict(species=species,weight=weight,endpoint=e,native=on[j],introduced=oi[j],difference=oi[j]-on[j]))
            for code,g in n.groupby('continent',sort=True):
                for j,e in enumerate(END):
                    source_rows.append(dict(species=species,weight=weight,native_category=code,regions=len(g),endpoint=e,equal_region_mean=g[e].mean(),min_region=g[e].min(),max_region=g[e].max()))
            if weight=='depth16':
                continue
            # All-native-region mixture is deterministic and identical at every recipient region.
            mm=combined(mix(x)[None,:],np.ones(1))
            for j,e in enumerate(MET):
                moments.append(dict(species=species,weight=weight,sharing='all_native_shared',K=nn,endpoint=e,observed=oi[j],**bounds(np.full(REPS,mm[j]),oi[j])))
            for share in ('independent_TDWG3','shared_TDWG1','shared_all'):
                if share=='independent_TDWG3': counts=np.ones(ni)
                elif share=='shared_TDWG1': counts=i.groupby('continent',sort=True).size().to_numpy()
                else: counts=np.array([ni])
                w=counts/counts.sum();ng=len(w)
                assert counts.sum()==ni
                # Chunk to bound memory. Use the same random donor permutations for nested K.
                ms={k:[] for k in K_VALUES}; fs={(k,f):[] for k in K_VALUES for f in F_VALUES}
                for lo in range(0,REPS,500):
                    b=min(500,REPS-lo)
                    idx=np.argsort(rng.random((b,ng,nn)),axis=-1)[...,:max(K_VALUES)]
                    for k in K_VALUES:
                        g=mix(x[idx[...,:k]])
                        result=combined(g,w)
                        ms[k].append(result)
                        for f in F_VALUES:
                            q=rng.binomial(f,np.clip(g[...,LOW],0,1))/f
                            fs[k,f].append(q@w)
                for k in K_VALUES:
                    a=np.concatenate(ms[k]);assert a.shape==(REPS,len(MET))
                    np.testing.assert_allclose(a[:,TRACE]+a[:,BETWEEN],a[:,-1],atol=1e-10)
                    if share=='shared_all':np.testing.assert_allclose(a[:,BETWEEN],0,atol=1e-12)
                    for j,e in enumerate(MET):
                        moments.append(dict(species=species,weight=weight,sharing=share,K=k,endpoint=e,observed=oi[j],**bounds(a[:,j],oi[j])))
                    joints.append(dict(species=species,weight=weight,sharing=share,K=k,
                                       all_three_lower_fraction=float(np.mean((a[:,LOW]<=oi[LOW]+1e-12)&(a[:,TRACE]<=oi[TRACE]+1e-12)&(a[:,BETWEEN]<=oi[BETWEEN]+1e-12))),
                                       all_three_in_central95=all(bounds(a[:,j],oi[j])['in_central95'] for j in (LOW,TRACE,BETWEEN))))
                    for f,values in [('infinite',a[:,LOW])]+[(str(f),np.concatenate(fs[k,f])) for f in F_VALUES]:
                        freqs.append(dict(species=species,weight=weight,sharing=share,K=k,F=f,observed=oi[LOW],**bounds(values,oi[LOW])))
    return {'observed':pd.DataFrame(obsrows),'frequency_reference':pd.DataFrame(freqs),'moment_reference':pd.DataFrame(moments),'joint_lower_reference':pd.DataFrame(joints),'native_categories':pd.DataFrame(source_rows)}


def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    self_test();piv=read_source(a.archive);results=simulate(piv)
    assert len(results['observed'])==90 and len(results['frequency_reference'])==192 and len(results['moment_reference'])==780 and len(results['joint_lower_reference'])==48
    a.out.mkdir(parents=True,exist_ok=True)
    for n,d in results.items(): d.to_csv(a.out/(n+'.csv'),index=False)
    (a.out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE_AGGREGATE_REFERENCE_ONLY',source_sha256=SHA,reps=REPS,seed=SEED,source_regions=201,source_weights=['observer','record','depth16_context'],result_rows={k:len(v) for k,v in results.items()},finite_founder_low_chroma_only=True,genetic_inference=False),indent=2)+'\n')
    print('PASS', {k:len(v) for k,v in results.items()})
if __name__=='__main__':main()
