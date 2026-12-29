"""Fixed 1,000-seed diagnostic. Original seed used only for validation."""
from collections import defaultdict,Counter
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
import json
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from analysis.v5 import part1_v143_v18_regional_covariance as M
from r2_compact import projection
from axis_join import pair, read_axis


def variances(inputs,matrices):
    T,theta,nugget,seed=inputs
    ratios=np.exp(theta[:4])
    ratio,scale=np.exp(theta[4:6])
    n=len(matrices)*5
    out=np.zeros(n)
    sections=defaultdict(lambda:np.zeros((n,5)))
    for i,t in enumerate(T):
        order=np.random.default_rng(seed+i).permutation(t['n'])
        so=np.vstack([L[i] for L in matrices])[:,order]
        np.testing.assert_allclose(so.sum(1),0,atol=1e-10)
        f=so@t['A'][:,6:11]
        out+=np.diag(M.projected_gp(t,so,ratio,scale))+ratios[1]*(f*f).sum(1)
        if t['group'][0]=='known':sections[t['group']]+=f
    for f in sections.values():out+=ratios[3]*(f*f).sum(1)
    result=nugget*out.reshape(-1,5)
    assert (result>0).all()
    ref,_=M.projection_cov(T,matrices[0],theta,nugget,seed)
    np.testing.assert_allclose(result[0],np.diag(ref),atol=1e-12,rtol=1e-10)
    return result

def main():
    ap=argparse.ArgumentParser()
    for k in ('source','receipt','out'):ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=M.load_source(a.source,a.receipt,M.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=['obs_id'],dtype={'obs_id':str},low_memory=False)
    _,d,coverage=pair(d,raw.loc[d.index,'obs_id'],read_axis(Path("work/bio18_geo/private/axis")))
    assert (len(d),d.accepted_key.nunique())==(157493,241)
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    z,scales=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z)
    for t,(k,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        assert t['taxon']==str(k)
        t['x']=np.column_stack([t['x'],g[['_z6','_z7']].to_numpy()])
    assert (len(taxa),len(z),int(c.n_photos.sum()))==(63,7112,153527)
    source=a.source
    ref_path=a.out/'r2_axis_only_pointwise_1deg.csv'
    raw=pd.read_csv(source,dtype={'obs_id':str},usecols=['obs_id','accepted_key','taxon_name'],low_memory=False)
    m=pd.read_csv(M.S.MAP)
    keys=[]
    for t,(key,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        keys.append(key)
        t['geo']=g[['latitude','longitude']].to_numpy()
    lab=M.resolve(raw,keys,dict(zip(m.species,m.scheme+":"+m.section)))
    locked=pd.read_csv(ref_path).query("cohort=='axis_only_matched'").set_index(['trait','axis'])
    assert len(locked)==15 and locked.index.is_unique
    fits=[];diag=[]
    for k,trait in enumerate(M.TRAITS):
        seed=20261208+10000*k
        T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in taxa],lab,seed,M.H.M)
        theta,det,dg,var,scale=M.H.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all()
        diag.append(dict(trait=trait,range_km=float(scale),boundaries=int(dg['boundaries']),start_gap=float(dg['start_objective_gap']),converged=True))
        print('DIAG',diag[-1],flush=True)
        fits.append((T,theta,det['nugget'],seed))
    rows=[]
    base=20261109
    for first in range(1,1001,50):
        seeds=([base] if first==1 else [])+list(range(first,first+50))
        items=[projection(taxa,draw_seed=r) for r in seeds]
        if first==1:
            old=projection(taxa)
            np.testing.assert_array_equal(old[0],items[0][0])
        se=np.sqrt(np.stack([variances(f,[q[1] for q in items]) for f in fits],axis=-1))
        for r,(beta,L,sup),sd in zip(seeds,items,se,strict=True):
            p=2*norm.sf(abs(beta/sd))
            adj=multipletests(p.ravel(),method='holm')[1].reshape(p.shape)
            for j,axis in enumerate(M.B.AXES):
                for k,trait in enumerate(M.TRAITS):
                    b,e=beta[j,k],sd[j,k]
                    if r==base:
                        np.testing.assert_allclose([b,e,p[j,k]],locked.loc[(trait,axis),['beta','se','p']].to_numpy(float),atol=1e-6,rtol=0)
                    rows.append(dict(seed=r,trait=trait,axis=axis,beta=b,se=e,p=p[j,k],holm15=adj[j,k],**sup))
        print('completed',first+49)
    df=pd.DataFrame(rows)
    assert len(df)==15015 and not df.isna().any().any()
    df.to_csv(a.out/'all_seeds.csv.gz',index=False)
    f=df[df.seed!=base]
    target=[('angle','annual_rain'),('angle','radiation'),('chroma','precipitation_seasonality')]
    def wide(k):return f.pivot(index='seed',columns=['trait','axis'],values=k)
    B=wide('beta')
    same=B[target]*np.array([1,-1,1])>0
    results={'all_directions':int(same.all(axis=1).sum()),'min_draws':int(f.qualified_draws.min()),'max_draws':int(f.qualified_draws.max())}
    counts=pd.DataFrame(index=B.index)
    for col in ['p','holm15']:
        hits=wide(col)<.05
        yes=hits[target]&same
        extra=hits.drop(columns=target).sum(axis=1)
        counts[col+'_count']=yes.sum(axis=1)
        counts[col+'_extra']=extra
        results[col]=dict(all3=int(yes.all(axis=1).sum()),only3=int((yes.all(axis=1)&(extra==0)).sum()),any_extra=int((extra>0).sum()),patterns=dict(Counter(''.join(map(str,z)) for z in yes.astype(int).values.tolist())))
    counts.to_csv(a.out/'joint.csv')
    print('JOINT',json.dumps(results))
    (a.out/'joint.json').write_text(json.dumps(results,indent=2))
    total=[]
    for (trait,axis),g in f.groupby(['trait','axis']):
        x=g.beta
        b0=df[(df.seed==base)&(df.trait==trait)&(df.axis==axis)].beta.iloc[0]
        total.append([trait,axis,b0,*x.quantile([.025,.5,.975]),(x*b0>0).sum(),(g.p<.05).sum(),((g.p<.05)&(x*b0>0)).sum(),(g.holm15<.05).sum(),(abs(x)>=abs(b0)).sum()])
    tab=pd.DataFrame(total,columns='trait axis original_beta q025 median q975 same_sign significant same_sign_significant holm15 abs_ge_original'.split())
    tab.to_csv(a.out/'summary.csv',index=False)
    for line in tab.to_csv(index=False).splitlines():print('SUMMARY',line)

if __name__=='__main__':main()
