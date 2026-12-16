"""Refit climate overlap on both ranges in each spatial reweighting."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace
import os
import sys

import numpy as np
import pandas as pd
from .fit import fit, AXES

ROOT = Path('work/submission/private')
SPECIES = ('Cirsium vulgare','Cirsium arvense')
SIZES = {'global': [(37104,52706), (53155,46365)], 'EU_NA': [(35258,42922),(48271,45152)]}


def evaluate(t):
    return fit(t, t['spatial_group'].to_numpy(), reps=199)


def run(panel):
    cache=ROOT/'two_species.pkl'
    if panel=='global':
        from ..part2_vulgare_overlap import restore, P
        frame=restore(SimpleNamespace(original=ROOT/'original.zip.enc',
                      measurements=ROOT/'measurements.zip.enc',authority=ROOT/'authority.zip'))
        frame['spatial_group']=P.physical_blocks(frame)
        for key in ['AZAMI_METADATA_KEY','AZAMI_MEASUREMENTS_KEY']:
            os.environ.pop(key,None)
        frame=frame[AXES+['corolla_lab_chroma_median','range_state','tdwg_level3_code','latitude','longitude',
                          'observed_on','tdwg1','taxon_name','spatial_group']].copy()
        frame.to_pickle(cache)
    else:
        frame=pd.read_pickle(cache)
        frame=frame[((frame.range_state=='native') & frame.tdwg1.eq(1)) |
                    ((frame.range_state=='introduced') & frame.tdwg1.eq(7))]
    subsets=[frame[frame.taxon_name==sp].reset_index(drop=True) for sp in SPECIES]
    assert [(sum(t.range_state=='native'),sum(t.range_state=='introduced')) for t in subsets]==SIZES[panel]
    out=Path('date_slopes')/panel
    out.mkdir(exist_ok=True,parents=True)
    prior=pd.read_csv(Path(__file__).with_name('prior.csv'))
    a,b=[],[]
    with ProcessPoolExecutor(max_workers=2) as pool:
        for sp,(est,support) in zip(SPECIES,pool.map(evaluate,subsets)):
            a.append(est.assign(species=sp,panel=panel))
            b.append(support.assign(species=sp,panel=panel))
    scores=pd.concat(a,ignore_index=True)
    support=pd.concat(b,ignore_index=True)
    anchor=prior[prior.panel==panel]
    keys=['panel','species','weight','metric','arm']
    checks=anchor.merge(scores[scores.axis=='BIO4'],on=keys,validate='one_to_one')
    assert len(checks)==len(anchor)==36
    np.testing.assert_allclose(checks.estimate,checks.reference,atol=1e-4,rtol=1e-5)
    assert len(scores)==600 and len(support)==8
    for name,df in [('slopes',scores),('support',support),('checks',checks)]:
        df.to_csv(out/(name+'.csv'),index=False,float_format='%.13g')
    with open(os.environ.get('GITHUB_STEP_SUMMARY',os.devnull),'a') as summary:
        print(f'## {panel} · temperature seasonality (BIO4) and chroma',file=summary)
        print('Climate overlap weights. Chroma units per pooled SD. Difference is introduced minus native.\n',file=summary)
        print('| Species | Comparison | Native | Introduced | Difference | 95% interval |',file=summary)
        print('|---|---|---:|---:|---:|---:|',file=summary)
        for sp in SPECIES:
            f=scores[(scores.species==sp)&(scores.axis=='BIO4')&(scores.weight=='overlap')]
            for metric in ['between','between_month_adjusted','within','within_month','within_month_year','grid_month','balanced_july','balanced_august','balanced_change']:
                t=f[f.metric==metric].set_index('arm')
                d=t.loc['difference']
                line=(f"| {sp} | {metric} | {t.at['native','estimate']:.3f} | {t.at['introduced','estimate']:.3f} "
                      f"| {d.estimate:.3f} | [{d.lo:.3f}, {d.hi:.3f}] |")
                print(line,file=summary)
                print(line)
        print('\nObservation months are aligned by hemisphere. Differences between ranges do not estimate introduction dates.\n',file=summary)


if __name__=='__main__':
    run(sys.argv[1])
