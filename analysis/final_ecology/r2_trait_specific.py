"""Exploratory R2 sensitivity. Preserve climate matching in historical and keyed
draws. All-cell equal-taxon within-species slopes have a different target.
Only aggregate quantities leave the runner. No endpoint selection."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from analysis.v4 import s1_climate_trait_hypervolume as H
from final_bridge import S1,FIELDS,read_final
import r2_stable_rarefaction_1deg as R
M=R.M

def equal(taxa):
    W=[(t["x"]-t["x"].mean(0)).T/len(t["x"]) for t in taxa]
    A=sum(w@t['x'] for w,t in zip(W,taxa))
    assert np.linalg.cond(A)<1e8
    L=[np.linalg.solve(A,w) for w in W]
    np.testing.assert_allclose(sum(w@t['x'] for w,t in zip(L,taxa)),np.eye(5),atol=1e-9)
    return sum(w@t['y'] for w,t in zip(L,taxa)),L

def main(source,receipt,new,out):
    out.mkdir(parents=True,exist_ok=True)
    old,_=M.load_source(source,receipt,M.EXTRA)
    assert len(old)==157822
    d=pd.read_csv(source,usecols=[*H._required_cols(),*M.EXTRA,'taxon_name'],dtype={'obs_id':str},low_memory=False)
    v=read_final(new).set_index('obs_id').reindex(d.obs_id.to_numpy()).set_index(d.index)
    base=np.isfinite(d[list(H.CLIMATE+M.EXTRA)+['latitude','longitude']].to_numpy(float)).all(1)
    angle=d[S1[0]].where(d[S1[0]+'__eligible'].fillna(False).eq(True)&d[S1[0]].between(0,180))
    values=[angle,v[FIELDS[1]],v[FIELDS[2]]]
    common=base&np.isfinite(np.column_stack(values)).all(1)
    assert common.sum()==158607
    mp=pd.read_csv(M.S.MAP)
    mapping=dict(zip(mp.species,mp.scheme+":"+mp.section))
    results=[]
    for k,trait in enumerate(M.TRAITS):
        mask=base&np.isfinite(values[k])
        # Historical setup expects three slots. Identical copies only for
        # univariate scaling, with no multivariate operation on responses.
        panel=d.loc[mask,old.columns].copy()
        for p in S1: panel[p]=values[k].loc[mask]
        c,taxa,keys,ck=R.setup(panel)
        lab=M.resolve(d,keys,mapping)
        info=dict(trait=trait,eligible=len(panel),taxa=len(keys),cells=len(c),observations=int(c.n_photos.sum()),unmapped=int((lab=='unmapped').sum()))
        print("COVERAGE",info,flush=True)
        b,L,_=M.projection(taxa)
        plans={'historical24':(b,L),'equal_all':equal(taxa)}
        acc=[R.snapshots(taxa,R.keyed_draws(seed,ck),(R.N,))[R.N] for seed in R.SEEDS]
        b,L,s=R.finalise(taxa,R.combine(acc))
        print('SUPPORT',trait,s,flush=True)
        plans['keyed3000']=(b,L)
        seed=20261208+10000*k
        T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in taxa],lab,seed,M.H.M)
        theta,det,dg,_,_=M.H.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all() and np.isfinite(det['nugget'])
        for method,(beta,L) in plans.items():
            cv,_=M.projection_cov(T,L,theta,det['nugget'],seed)
            se=np.sqrt(np.diag(cv))
            assert np.isfinite(se).all() and min(se)>0
            for j,a in enumerate(M.B.AXES):
                b=beta[j,k];u=se[j]
                results.append(dict(**info,method=method,axis=a,beta=b,se=u,lo=b-norm.ppf(.975)*u,hi=b+norm.ppf(.975)*u,p=2*norm.sf(abs(b/u))))
        pd.DataFrame(results).to_csv(out/'estimates.csv',index=False)
    df=pd.DataFrame(results)
    assert len(df)==45 and df.p.notna().all()
    df['holm15']=df.groupby('method').p.transform(lambda p:multipletests(p,method='holm')[1])
    df.to_csv(out/'estimates.csv',index=False)
    print('R2_RESULTS',df.to_csv(index=False,float_format='%.8g'),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for key in ['source','receipt','new','out']:p.add_argument('--'+key,type=Path,required=True)
    main(**vars(p.parse_args()))
