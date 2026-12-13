"""Aggregate-only retrospective checkpoint; no source restoration or refitting."""
import argparse
import hashlib
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

PINS = {
    16650315193: '2e079778bb5a67d80b940ea84a0be0867218b5989f961d547f457507b3f21979',
    16649872627: '5916356500b2953951c2c57afd72614dbe28a4ffc44d166587b24754eb29fcca',
    16649773457: '539b336a7a4125339030da5338e9b40cf6f46e785c8920949244427ca83c2468',
    16649499938: 'b0a973c40b6ed36e036923d5b51537d848dfdd908b3952f7e179cc5b0c017f0a',
}

def run(source, out):
    data = []
    for i, sha in PINS.items():
        p = source / f'github-actions-artifact-{i}.zip'
        assert hashlib.sha256(p.read_bytes()).hexdigest() == sha
        with ZipFile(p) as z:
            assert z.testzip() is None
            data.append(pd.read_csv(z.open('tail_predictions.csv')))
    p = pd.concat(data, ignore_index=True)
    assert len(p) == 2916
    # Scope-specific observer weights are not additive; use records only.
    q = p[(p.weight == 'record') & p.scope.isin(['all', 'extended_supported', 'extended_unsupported'])]
    rows = []
    error = 0.0
    for (sp, arm, ep), g in q.groupby(['species', 'arm', 'endpoint']):
        a = g.pivot(index='model', columns='scope', values=['observed','predicted','brier','records'])
        b = a.loc['M0_native']
        n = int(b['records']['all'])
        w = b['records']['extended_supported'] / n
        assert b['records']['extended_supported'] + b['records']['extended_unsupported'] == n
        for name, r in a.iterrows():
            for k in ['observed','predicted','brier']:
                e = abs(r[k]['all']-w*r[k]['extended_supported']-(1-w)*r[k]['extended_unsupported'])
                error = max(error, e)
                assert e < 1e-12
            obs = r['observed']['all']
            b0 = b['predicted']['all']
            hybrid = w*r['predicted']['extended_supported']+(1-w)*b['predicted']['extended_unsupported']
            bl = w*r['brier']['extended_supported']+(1-w)*b['brier']['extended_unsupported']
            gap = abs(obs-b0)
            closure = gap-abs(obs-hybrid)
            rows.append(dict(species=sp,arm=arm,endpoint=ep,model=name,n=n,supported_fraction=w,
                observed=obs,baseline=b0,hybrid=hybrid,full_forecast=r['predicted']['all'],
                baseline_gap=gap,hybrid_gap=abs(obs-hybrid),hybrid_gap_closure=closure,
                hybrid_relative_gap_closure=closure/gap if gap>=.02 else np.nan,
                hybrid_brier_gain=b['brier']['all']-bl,
                full_gap_closure=gap-abs(obs-r['predicted']['all']),
                full_brier_gain=b['brier']['all']-r['brier']['all']))
    d = pd.DataFrame(rows)
    assert len(d)==216
    summary=[]
    for (sp,arm,name),g in d.groupby(['species','arm','model']):
        assert len(g)==6
        old=g.baseline_gap.sum()
        new=g.hybrid_gap.sum()
        summary.append(dict(species=sp,arm=arm,model=name,tail_absolute_error_sum_baseline=old,
            tail_absolute_error_sum_hybrid=new,relative_reduction=1-new/old,
            mean_tail_brier_gain=g.hybrid_brier_gain.mean(),improved_endpoints=int((g.hybrid_gap_closure>1e-10).sum())))
    out.mkdir(parents=True,exist_ok=True)
    d.to_csv(out/'support_restricted_all_range.csv',index=False)
    pd.DataFrame(summary).to_csv(out/'all_six_tail_summary.csv',index=False)
    print('rows',len(d),'summary',len(summary),'max_replay_error',error)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('source',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    run(args.source,args.out)
