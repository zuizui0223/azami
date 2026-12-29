"""Check the production projection against direct contrasts and locked inference."""
import numpy as np
import pandas as pd
from scipy.stats import norm
from analysis.v5 import part1_v143_v18_regional_covariance as M

def verify(taxa,z,source,ref_path,beta,L,sup):
    raw=pd.read_csv(source,dtype={'obs_id':str},usecols=['obs_id','accepted_key','taxon_name'],low_memory=False)
    m=pd.read_csv(M.S.MAP)
    keys=[]
    for t,(key,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        keys.append(key)
        t['geo']=g[['latitude','longitude']].to_numpy()
    lab=M.resolve(raw,keys,dict(zip(m.species,m.scheme+":"+m.section)))
    old,O,s=M.projection(taxa,check_direct=True)
    assert s==sup and s['represented_taxa']==56 and s['qualified_draws']==24
    np.testing.assert_allclose(np.hstack(L),np.hstack(O),atol=1e-10,rtol=0)
    np.testing.assert_allclose(beta,old,atol=1e-10,rtol=0)
    locked=pd.read_csv(ref_path).query("cohort=='axis_only_matched'").set_index(['trait','axis'])
    assert len(locked)==15 and locked.index.is_unique
    diag=[]
    for k,trait in enumerate(M.TRAITS):
        seed=20261208+10000*k
        T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in taxa],lab,seed,M.H.M)
        theta,det,dg,var,scale=M.H.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all()
        diag.append(dict(trait=trait,range_km=float(scale),boundaries=int(dg['boundaries']),start_gap=float(dg['start_objective_gap']),converged=True))
        print('DIAG',diag[-1],flush=True)
        cov,_=M.projection_cov(T,L,theta,det['nugget'],seed)
        ref,_=M.projection_cov(T,O,theta,det['nugget'],seed)
        np.testing.assert_allclose(cov,ref,atol=1e-10,rtol=0)
        for j,axis in enumerate(M.B.AXES):
            def stats(beta,v):
                se=np.sqrt(v[j,j])
                delta=norm.ppf(.975)*se
                return np.array([beta,se,beta-delta,beta+delta,2*norm.sf(abs(beta/se))])
            a=stats(beta[j,k],cov)
            original=stats(old[j,k],ref)
            np.testing.assert_allclose(a,original,atol=1e-10,rtol=0)
            assert (a[-1]<.05)==(original[-1]<.05)
            expected=locked.loc[(trait,axis),['beta','se','lo','hi','p']].to_numpy(float)
            np.testing.assert_allclose(a,expected,atol=1e-6,rtol=0)
            assert (a[-1]<.05)==(expected[-1]<.05)
            print(trait,axis,*a)
    print('PASS 15 slopes, covariance matrices, intervals and probabilities')
