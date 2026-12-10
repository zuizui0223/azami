"""Contemporary-region moment mixture feasibility, not genetic ancestry inference."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog

SHA = '02615e39ee78e2e775d924c4cf0e9a2370cae81139a21614944c73bd2bb866a2'
SPECIES = 'Cirsium arvense'
TRAITS = ('chroma', 'angle', 'outline')
END = [f'{k}_{t}' for k in ('mean','variance','low','high') for t in TRAITS] + ['trace']
FEATURES = [f'{k}_{t}' for k in ('mean','second','low','high') for t in TRAITS]
FAMILIES = {'low_chroma':['low_chroma'], 'linear9': [f'{k}_{t}' for k in ('mean','low','high') for t in TRAITS], 'all12': FEATURES}
KEY = ['species','comparison','scale','region','continent']
TOL = 1e-8


def moment_vectors(piv):
    x = piv.copy()
    for t in TRAITS:
        x['second_'+t] = x['variance_'+t]+x['mean_'+t]**2
    np.testing.assert_allclose(x['trace'], x[[f'variance_{t}' for t in TRAITS]].sum(axis=1), atol=1e-10)
    return x[FEATURES]


def load(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        r = pd.read_csv(z.open('regional.csv'), dtype={'region':str,'continent':str})
        d = pd.read_csv(z.open('draws.csv'), dtype={'region':str,'continent':str})
    assert len(r)==7839 and len(d)==10452
    assert not r.duplicated(KEY+['weight','endpoint']).any()
    assert not d.duplicated(KEY+['draw','endpoint']).any()
    np.testing.assert_allclose(r.target-r.reference,r.delta,atol=1e-12)
    p = r.pivot(index=KEY+['weight'],columns='endpoint',values='target')[END]
    q = d.pivot(index=KEY+['draw'],columns='endpoint',values='target')[END]
    np.testing.assert_allclose(q.groupby(level=KEY).mean().sort_index(),p.xs('depth16',level='weight').sort_index(),atol=1e-12)
    # Average raw moments *after* computing second moment for each finite-depth draw.
    a = moment_vectors(p.drop(index='depth16',level='weight')).reset_index()
    b = moment_vectors(q).groupby(level=KEY).mean().reset_index(); b['weight']='depth16'
    x = pd.concat([a,b],ignore_index=True)
    assert len(x)==603 and np.isfinite(x[FEATURES]).all().all()
    assert ((x[[f'{k}_{t}' for k in ('low','high') for t in TRAITS]]>=0)&(x[[f'{k}_{t}' for k in ('low','high') for t in TRAITS]]<=1)).all().all()
    return x[x.species==SPECIES].copy()


def solve(s,y,width):
    # Range-scaled L-infinity distance, no historical weights inferred.
    A=(s-y[None,:]).T/width[:,None]
    n=len(s); k=len(y)
    res=linprog(np.r_[np.zeros(n),1.],A_ub=np.column_stack([np.vstack([A,-A]),-np.ones(2*k)]), b_ub=np.zeros(2*k),A_eq=np.r_[np.ones(n),0.][None,:],b_eq=[1.],bounds=(0,None),method='highs', options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    if not res.success: raise RuntimeError(res.message)
    w=res.x[:-1]; fit=w@s; delta=fit-y; dist=float(np.max(np.abs(delta/width)))
    dual=float(res.eqlin.marginals[0]); err=max(abs(w.sum()-1),max(0.,-w.min()),abs(dist-res.fun),abs(dual-res.fun))
    assert err<1e-7,(err,dist,res.fun,dual)
    return dist,fit,err


def run(x):
    rows=[]; coords=[]
    for weight in ('observer','record','depth16'):
        p=x[x.weight==weight]
        n=p[p.comparison=='native_leave_region_out'].sort_values('region')
        i=p[(p.comparison=='introduced_vs_native')&(p.continent=='7')].sort_values('region')
        assert len(n)==40 and len(i)==46
        for panel,sources in (('europe',n[n.continent=='1']),('all_native',n)):
            assert len(sources)>12
            for family,cols in FAMILIES.items():
                s=sources[cols].to_numpy(); yy=i[cols].to_numpy(); width=np.ptp(s,axis=0); width=np.where(width>1e-12,width,1.)
                cases=[('recipient_pool','NA_equal_region',yy.mean(axis=0),s)]
                cases += [('recipient_region',r,y,s) for r,y in zip(i.region,yy)]
                cases += [('native_loo',r,s[k],np.delete(s,k,axis=0)) for k,r in enumerate(sources.region)]
                for kind,label,y,ss in cases:
                    dist,fit,err=solve(ss,y,width)
                    row=dict(species=SPECIES,weight=weight,panel=panel,family=family,comparison=kind,region=label,n_sources=len(ss),distance=dist,feasible=dist<=TOL,solver_error=err)
                    rows.append(row)
                    for j,c in enumerate(cols):
                        coords.append(dict(**{k:v for k,v in row.items() if k not in ('distance','feasible','solver_error')},endpoint=c,observed=y[j],closest_mixture=fit[j],residual=fit[j]-y[j],source_min=ss[:,j].min(),source_max=ss[:,j].max(),equal_source_mix=ss[:,j].mean(),range_width=width[j]))
    r=pd.DataFrame(rows);c=pd.DataFrame(coords)
    group=['weight','panel','family','comparison']
    s=r.groupby(group,sort=False).agg(n=('distance','size'),n_feasible=('feasible','sum'),median_distance=('distance','median'),min_distance=('distance','min'),max_distance=('distance','max'),max_solver_error=('solver_error','max')).reset_index()
    assert not r.duplicated(group+['region']).any()
    assert not c.duplicated(group+['region','endpoint']).any()
    return {'compatibility':r,'coordinate_residuals':c,'summary':s}


def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    s=np.array([[0.,1.],[1.,0.],[2.,2.]])
    d,_,_=solve(s,np.array([.25,.25,.5])@s,np.ptp(s,axis=0));assert d<TOL
    d,_,_=solve(s,np.array([3.,3.]),np.ptp(s,axis=0));np.testing.assert_allclose(d,.5,atol=1e-8)
    result=run(load(a.archive));a.out.mkdir(parents=True,exist_ok=True)
    for name,v in result.items():v.to_csv(a.out/(name+'.csv'),index=False)
    (a.out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE_AGGREGATE_COMPATIBILITY_ONLY',source_sha256=SHA,recipient_regions=46,all_native_regions=40,features=FEATURES,families=FAMILIES,tolerance=TOL,outputs={k:len(v) for k,v in result.items()},no_ancestry_inference=True,no_significance_tests=True),indent=2)+'\n')
    print(result['summary'].to_string(index=False))
    print('PASS', {k:len(v) for k,v in result.items()})
if __name__=='__main__':main()
