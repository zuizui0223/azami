"""Separate seasonal phase and observation year in the same block resamples."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from ..date_chroma.analyze import AX, SP, addvars, rng
from ..date_chroma.source import load_frame
from ..date_contrast.run import inputs, REPS, WEIGHTS, adjusted

OUT = Path('date_term_aggregates')
TERMS = AX + ['cs','sn','year']
SETS = {'climate':[0,1,2,3,4], 'season':[0,1,2,3,4,5,6],
        'year':[0,1,2,3,4,7], 'both':list(range(8))}


def moments(g, reference, train=False):
    x=g[TERMS].to_numpy(float)-reference
    y=g.chroma.to_numpy(float)
    _,inv,n=np.unique(g.block,return_inverse=True,return_counts=True)
    inv=inv.reshape(-1)
    u=np.column_stack((np.ones(len(x)),x,y))
    if train:
        total=np.stack([u[inv==j].T@u[inv==j] for j in range(len(n))])
    else:
        total=np.array([np.bincount(inv,weights=a) for a in u.T]).T
    return x,y,inv,n,total


def fit(cross):
    means=cross[0,1:]/cross[0,0]
    cov=cross[1:,1:]/cross[0,0]-np.outer(means,means)
    sd=np.sqrt(np.maximum(np.diag(cov)[:-1],0))
    sd[sd<1.e-10]=1
    coefs={}
    for name,sub in SETS.items():
        d=sd[sub]
        xx=cov[np.ix_(sub,sub)]/np.outer(d,d)
        v=np.zeros(8)
        v[sub]=np.linalg.solve(xx+.1*np.eye(len(sub)),cov[sub,-1]/d)/d
        coefs[name]=v
    return coefs


def run_cell(tr,te,species,cohort,reps=REPS):
    center=tr[TERMS].to_numpy(float).mean(0)
    src=moments(tr,center,True)
    na=te.tdwg1==7
    left,right=[moments(te[m],center) for m in (na,~na)]
    rows=[]
    for j in range(-1,reps):
        rnd=rng('paired-chroma',species,cohort,j)
        def counts(a):
            n=len(a[3])
            return np.ones(n,dtype=int) if j<0 else np.bincount(rnd.integers(n,size=n),minlength=n)
        ct,cl,cr=[counts(a) for a in (src,left,right)]
        coefs=fit(np.tensordot(ct,src[4],axes=1))
        def ave(a,c,method):
            w=c if method=='records' else c/a[3]
            totals=w@a[4]
            return totals[1:]/totals[0]
        for method in WEIGHTS:
            delta=ave(left,cl,method)-ave(right,cr,method)
            obs=delta[-1]
            pred={tag:delta[:-1]@b for tag,b in coefs.items()}
            coef=coefs['both']
            direct=delta[:-1]*coef
            if j in (-1,0,4):
                idx=np.repeat(np.arange(len(src[0])),ct[src[2]])
                for tag,sub in SETS.items():
                    xp=src[0][idx][:,sub]
                    yp=src[1][idx]
                    test=np.array([ave(a,c,method)[:-1][sub] for a,c in [(left,cl),(right,cr)]])
                    a,b=adjusted(xp,test,yp)
                    np.testing.assert_allclose(a-b,pred[tag],atol=1.e-8)
            rows.append(dict(species=species,cohort=cohort,weight=method,draw=j,
                observed=obs,**{tag:obs-p for tag,p in pred.items()},
                direct_climate=direct[:5].sum(),direct_season=direct[5:7].sum(),
                direct_year=direct[7],year_difference=delta[7],year_coef=coef[7]))
    df=pd.DataFrame(rows)
    np.testing.assert_allclose(df.observed-df.both,df.direct_climate+df.direct_season+df.direct_year,atol=1.e-9)
    assert np.isfinite(df.select_dtypes('number')).all().all()
    return df


def main():
    x, src=load_frame()
    for var in ['AZAMI_METADATA_KEY','AZAMI_MEASUREMENTS_KEY']:
        os.environ.pop(var,None)
    d=addvars(x[x.taxon_name.isin(SP)])
    out=[]
    for species in SP:
        for cohort in ['joint','color']:
            out.append(run_cell(*inputs(d,species,cohort),species,cohort))
            print('Passed row-level prediction check',species,cohort)
    t=pd.concat(out,ignore_index=True)
    assert len(t)==4*len(WEIGHTS)*(REPS+1)
    assert {'latitude','longitude','date','block','user_id','obs_id'}.isdisjoint(t.columns)
    OUT.mkdir(exist_ok=True)
    p=OUT/'terms.csv'
    t.to_csv(p,index=False,float_format='%.13g')
    src.update(commit=os.environ['GITHUB_SHA'],status='COMPLETE',replicates=REPS,
               tables={'terms.csv':hashlib.sha256(p.read_bytes()).hexdigest()})
    (OUT/'receipt.json').write_text(json.dumps(src,indent=2,default=int)+'\n')


if __name__=='__main__':
    main()
