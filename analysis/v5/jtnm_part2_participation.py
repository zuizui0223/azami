"""Inverse-condition PR241 excess climate mass on the original floral tails."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

SHA='1781289d828125eaccadc39f1478e2d4ba94c74d3e07e659eb34f855fe3a0681'
KEY=['species','comparison','scale','region','continent','weight','replicate','domain']
TRAITS=('chroma','angle','outline')
STATES=('low','middle','high')
TOL=1e-9


def calc(full,excess,alpha):
    full=np.asarray(full,float);excess=np.asarray(excess,float)
    beta=1-alpha
    assert abs(full.sum()-1)<TOL and abs(excess.sum()-1)<TOL
    jx=beta*excess;js=full-jx
    assert min(full.min(),jx.min(),js.min())>=-TOL
    assert abs(jx.sum()-beta)<TOL and abs(js.sum()-alpha)<TOL
    jx=np.maximum(jx,0);js=np.maximum(js,0)
    cond=np.divide(jx,full,out=np.full(3,np.nan),where=full>TOL)
    rel=cond/beta if beta>TOL else np.full(3,np.nan)
    if beta>TOL:
        conc=float(np.abs(excess-full).sum()/2)
        if alpha>TOL:
            np.testing.assert_allclose(conc,alpha*np.abs(excess-js/alpha).sum()/2,atol=TOL,rtol=0)
        np.testing.assert_allclose(conc,np.sum(np.abs(jx-beta*full))/(2*beta),atol=TOL,rtol=0)
    else:conc=np.nan
    z=np.column_stack((js,jx));base=np.outer(full,[alpha,beta]);ok=z>0
    assert np.all(base[ok]>0)
    mi=float(np.sum(z[ok]*np.log2(z[ok]/base[ok])))
    assert mi>=-TOL
    valid=np.isfinite(cond);assert valid.any()
    return dict(full=full,excess=excess,shared_joint=js,excess_joint=jx,conditional=cond,relative=rel,
        concentration_TV=conc,shared_excess_TV=conc/alpha if alpha>TOL and beta>TOL else np.nan,conditional_range=float(np.ptp(cond[valid])),
        weighted_absolute_deviation=float(np.abs(jx-beta*full).sum()),MI_bits=max(0.,mi),defined_states=int(valid.sum()))


def trinary(low,high):
    p=np.array([low,1-low-high,high],float)
    assert np.isfinite(p).all() and p.min()>=-TOL and p.max()<=1+TOL
    return np.clip(p,0,1)


def selftest():
    v=calc([.2,.6,.2],[.2,.6,.2],.25)
    np.testing.assert_allclose(v['conditional'],.75,atol=TOL)
    np.testing.assert_allclose([v['concentration_TV'],v['MI_bits']],0,atol=TOL)
    v=calc([.5,0,.5],[0,0,1],.5)
    np.testing.assert_allclose(v['conditional'][[0,2]],[0,1],atol=TOL)
    np.testing.assert_allclose([v['conditional_range'],v['concentration_TV'],v['MI_bits']],[1,.5,1],atol=TOL)
    assert np.isnan(v['conditional'][1]);print('PASS broad participation, separated states, zero-state handling')


def run(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('effect_draws.csv'),dtype={'region':str,'continent':str})
        g=pd.read_csv(z.open('geometry_draws.csv'),dtype={'region':str,'continent':str})
        r=json.load(z.open('receipt.json'))
    assert len(d)==33540 and len(g)==2580 and not g.duplicated(KEY).any()
    chk=d[KEY+['alpha']].drop_duplicates().merge(g[KEY+['alpha','excess_mass']],on=KEY,validate='one_to_one',suffixes=('_effect','_geometry'))
    assert len(chk)==2580
    np.testing.assert_allclose(chk.alpha_effect,chk.alpha_geometry,atol=TOL,rtol=0)
    np.testing.assert_allclose(1-chk.alpha_geometry,chk.excess_mass,atol=TOL,rtol=0)
    assert not d.duplicated(KEY+['endpoint']).any()
    x=d[d.endpoint.str.startswith(('low_','high_'))].copy()
    assert len(x)==15480
    states=[];metrics=[];maxerr=0.
    for k,v in x.groupby(KEY,sort=True,dropna=False):
        meta=dict(zip(KEY,k));assert len(v)==6
        a=float(v.alpha.iloc[0]);assert np.max(abs(v.alpha-a))<TOL
        assert -TOL<=a<=1+TOL;a=float(np.clip(a,0,1));beta=1-a
        vv=v.set_index('endpoint');flag=bool(v.low_ESS.any())
        for t in TRAITS:
            lo,hi=vv.loc['low_'+t],vv.loc['high_'+t]
            for arm in ('reference','target'):
                full=trinary(lo[arm+'_full'],hi[arm+'_full'])
                excess=trinary(lo[arm+'_excess'],hi[arm+'_excess'])
                m=calc(full,excess,a)
                if np.isfinite(lo[arm+'_shared']) and np.isfinite(hi[arm+'_shared']):
                    shared=trinary(lo[arm+'_shared'],hi[arm+'_shared'])
                    err=float(np.max(abs(m['shared_joint']-a*shared)));maxerr=max(maxerr,err);assert err<TOL
                else:assert a<TOL
                base=dict(**meta,trait=t,arm=arm,alpha=a,excess_mass=beta,low_ESS=flag)
                metrics.append(dict(**base,**{q:m[q] for q in ('concentration_TV','shared_excess_TV','conditional_range','weighted_absolute_deviation','MI_bits','defined_states')}))
                for i,s in enumerate(STATES):
                    states.append(dict(**base,state=s,full_frequency=m['full'][i],excess_frequency=m['excess'][i],
                        conditional_excess=m['conditional'][i],excess_deviation=m['conditional'][i]-beta,relative_excess=m['relative'][i]))
    st=pd.DataFrame(states);mt=pd.DataFrame(metrics)
    assert len(st)==2580*3*2*3 and len(mt)==2580*3*2
    groupkey=[k for k in KEY if k!='replicate']
    def consolidate(v,extra,fields):
        k=groupkey+extra;g=v.groupby(k,sort=True,dropna=False)
        q=g[fields].mean();q['draws']=g.size();q['low_ESS']=g.low_ESS.max()
        for col in fields:q[col+'_defined_draws']=g[col].count()
        q=q.reset_index();assert np.all(q.draws==np.where(q.weight=='depth16',4,1));return q
    sf=['alpha','excess_mass','full_frequency','excess_frequency','conditional_excess','excess_deviation','relative_excess']
    mf=['alpha','excess_mass','concentration_TV','shared_excess_TV','conditional_range','weighted_absolute_deviation','MI_bits','defined_states']
    a=consolidate(st,['trait','arm','state'],sf);b=consolidate(mt,['trait','arm'],mf)
    def summary(v,extra,fields):
        k=['species','comparison','scale','weight','domain','trait','arm']+extra
        g=v.groupby(k,sort=True,dropna=False);rows=[]
        for ix,q in g:
            row=dict(zip(k,ix));row.update(groups=len(q),low_ESS_groups=int(q.low_ESS.sum()))
            for c in fields:
                s=q[c].dropna();row[c+'_defined_groups']=len(s)
                row[c+'_mean']=s.mean();row[c+'_median']=s.median()
            rows.append(row)
        return pd.DataFrame(rows)
    ss=summary(a,['state'],sf);ms=summary(b,[],mf)
    out.mkdir(parents=True,exist_ok=True)
    for n,v in [('state_groups',a),('trait_groups',b),('state_summary',ss),('trait_summary',ms)]:v.to_csv(out/(n+'.csv'),index=False)
    rec=dict(source_sha256=SHA,original_records=161089,source_geometry_draws=len(g),source_effect_draws=len(d),state_draws=len(st),trait_draws=len(mt),state_groups=len(a),trait_groups=len(b),max_original_shared_joint_replay_error=maxerr,retrospective=True,aggregate_only=True,no_pvalues=True)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(rec)
    keep=(a.scale=='all')&(a.comparison=='introduced_vs_native')&(a.weight=='record')&(a.domain=='annual3')&(a.arm=='target')
    print(a.loc[keep,['species','trait','state','full_frequency','excess_frequency','excess_mass','conditional_excess','excess_deviation']].to_string(index=False))
    keep=(b.scale=='all')&(b.comparison=='introduced_vs_native')&(b.weight.isin(['record','observer']))&(b.domain=='annual3')
    print(b.loc[keep,['species','weight','trait','arm','concentration_TV','conditional_range','MI_bits']].to_string(index=False))
    keep=(ms.scale=='TDWG3')&(ms.weight.isin(['record','observer']))&(ms.domain=='annual3')&(ms.arm=='target')
    print(ms.loc[keep,['species','comparison','weight','trait','groups','concentration_TV_mean','conditional_range_mean','MI_bits_mean']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--source',type=Path);p.add_argument('--out',type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.out)
