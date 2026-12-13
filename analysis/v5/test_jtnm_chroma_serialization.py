"""Source-free end-to-end regression of the real aggregate collector and replay gate."""
import copy
import json
import tempfile
import zipfile
from pathlib import Path
import numpy as np
from analysis.v5 import jtnm_cell_moments as M
from analysis.v5 import jtnm_runner_integration as I
from analysis.v5 import jtnm_chroma_variance as V
from analysis.v5 import jtnm_chroma_pairwise as P
from analysis.v5 import jtnm_high_chroma_quantiles as Q

def main():
    rng=np.random.default_rng(316317)
    k=2
    c=np.repeat(np.arange(k),240)
    g=np.tile(np.repeat(np.arange(3),80),k)
    f=np.tile(np.repeat([0,1],40),6)
    uid=np.arange(len(c)).astype(str)
    y=np.column_stack((g*3+rng.normal(0,.2,len(c)),g,g))
    lab=np.column_stack((g,g,g))
    a=(c,np.ones(len(c)),y,lab,uid,f)
    b=(c,np.choose(g,[1.,2.,4.]),y,lab,uid,f)
    arms=M.analyze([a,b],k)
    assert all(r['status']=='descriptive' for r in arms)
    assert all(r['chroma_variance']['strict']['status']=='descriptive' for r in arms)
    assert all(r['chroma_variance']['high_quantiles']['deep']['status']=='descriptive' for r in arms)
    for r in arms:
        Q.close(r['chroma_variance']['high_quantiles']['deep']['delta_quantiles'],0)
    no=M.analyze([a,(c+2,b[1],y,lab,uid,f)],4)
    assert all(r['status']=='no_common_support' for r in no)
    sparse_b=(c,np.where(g==2,0.,1.),y,lab,uid,f)
    sparse=M.analyze([a,sparse_b],k)
    assert all(r['chroma_variance']['strict']['status']=='no_state_support' for r in sparse)
    assert all(r['chroma_variance']['high_quantiles']['moderate']['status']=='no_quantile_support' for r in sparse)
    for kind in ('pr259','pr310'):
        for n,rows in enumerate((arms,no,sparse)):
            ses=object.__new__(I.Session)
            ses.kind=kind;ses.keys=I.KEYS[kind];ses.result={}
            meta={q:'synthetic' for q in ses.keys};meta['comparison']='introduced_vs_native'
            if kind=='pr310':meta['panel']='all_years'
            key=ses.key(meta)
            def wrapped(rows):return [dict(meta,**r) if 'panel' not in meta else {**meta,**r} for r in rows]
            ses.collect(key,meta,wrapped(rows))
            new={'results':[ses.result[key]]}
            old=copy.deepcopy(new)
            for r in old['results'][0]['summaries']:r.pop('chroma_variance',None)
            with tempfile.TemporaryDirectory() as d:
                p=Path(d);z=p/'old.zip';j=p/'new.json'
                with zipfile.ZipFile(z,'w') as fz:fz.writestr('jtnm_direct.json',json.dumps(old))
                j.write_text(json.dumps(new))
                V.verify_replay(z,j)
                pair_prior=Q.strip(copy.deepcopy(new))
                with zipfile.ZipFile(z,'w') as fz:fz.writestr('jtnm_direct.json',json.dumps(pair_prior))
                Q.verify(z,j)
                prior=copy.deepcopy(pair_prior)
                for rr in prior['results'][0]['summaries']:
                    if rr['status']=='descriptive':
                        for gate in ('positive','strict'):
                            rr['chroma_variance'][gate].pop('pairwise',None)
                with zipfile.ZipFile(z,'w') as fz:fz.writestr('jtnm_direct.json',json.dumps(prior))
                P.verify(z,j)
                with zipfile.ZipFile(z,'w') as fz:fz.writestr('jtnm_direct.json',json.dumps(old))
                if n!=1:
                    lost=copy.deepcopy(new);lost['results'][0]['summaries'][0].pop('chroma_variance')
                    j.write_text(json.dumps(lost))
                    try:V.verify_replay(z,j)
                    except ValueError as e:assert str(e)=='missing new decomposition'
                    else:raise AssertionError('lost decomposition passed')
                    malformed=copy.deepcopy(wrapped(rows))
                    malformed[0]['chroma_variance']['strict']['obs_id']='forbidden'
                    try:ses.collect(key,meta,malformed)
                    except ValueError:pass
                    else:raise AssertionError('unexpected field accepted')
                    malformed=copy.deepcopy(wrapped(rows))
                    malformed[0]['chroma_variance']['high_quantiles']['deep']['obs_id']='forbidden'
                    try:ses.collect(key,meta,malformed)
                    except ValueError:pass
                    else:raise AssertionError('unexpected quantile field accepted')
        if kind=='pr259':
            meta={q:'synthetic' for q in ses.keys};meta['comparison']='native_split_observer'
            pa=M.profile(*a[:5],k);pb=M.profile(*b[:5],k)
            r=dict(meta,support='bilateral_full',panel='native_split_0_vs_1',**M.summarize(pa,pb,M.common([pa,pb])))
            ses.collect(ses.key(meta),meta,[r])
            assert 'chroma_variance' in ses.result[ses.key(meta)]['summaries'][0]
    print('PASS collector/replay integration: global, regional, native split, absent support, dropped and forbidden fields')

if __name__=='__main__':main()
