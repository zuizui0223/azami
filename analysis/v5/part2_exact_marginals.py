"""Exact empirical marginal CRPS with shared regional reweighting."""
import numpy as np, pandas as pd, os, json, ctypes as ct, argparse
from pathlib import Path
from scipy.spatial import cKDTree
from analysis.v5 import part2_prediction_marginal_diagnostic as D
T,M=D.T,D.M
load_reference,prepare_species,fixed_metrics,COUNTS=D.load_reference,D.prepare_species,D.fixed_metrics,D.COUNTS
lib=ct.CDLL(str(Path(__file__).with_suffix('.kernel.so').resolve()))
calc=lib.evaluate
calc.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*6
calc.restype=None
def local(y,w,b,m,t):
    out=np.zeros((3,m.shape[1]))
    arrays=[np.ascontiguousarray(z,dtype=np.int32 if i==2 else np.float64) for i,z in enumerate([y,w,b,m,t,out])]
    assert y.shape==(len(w),3) and len(w)==len(b) and t.shape==(3,)
    calc(len(w),m.shape[1],*[z.ctypes.data for z in arrays])
    return out

def base(y,w,b,m,t,ew):
    # Shared forecast for all test observations. Prefix sums evaluate E|X-y|.
    out=np.empty((3,m.shape[1]))
    for a in range(3):
        order=np.argsort(y[:,a])
        x=y[order,a]
        u=t[:,a]
        k=np.searchsorted(x,u)
        for j in range(m.shape[1]):
            v=w[order]*m[b[order],j]
            v/=v.sum()
            F=np.r_[0.,np.cumsum(v)]
            H=np.r_[0.,np.cumsum(v*x)]
            half=(v*x)@(2*F[:-1]+v-1)
            out[a,j]=ew[:,j]@(u*(2*F[k]-1)+H[-1]-2*H[k]-half)
    return out

def check():
    rng=np.random.default_rng(44)
    y=rng.normal(size=(19,3))
    y[1:5]=y[0]
    t=rng.normal(size=(7,3))
    t[0]=y[0]
    w=rng.random(len(y))
    b=np.arange(len(y))%4
    m=np.exp(rng.normal(size=(4,13)))
    m[:,0]=1
    ew=rng.random((len(t),13))
    ans=np.zeros((3,13))
    for i,obs in enumerate(t):
        actual=local(y,w,b,m,obs)
        for j in range(13):
            p=w*m[b,j]
            p/=p.sum()
            exact=p@abs(y-obs)-.5*np.einsum('i,j,ija->a',p,p,abs(y[:,None]-y[None,:]))
            np.testing.assert_allclose(actual[:,j],exact,atol=1e-12,rtol=1e-12)
            ans[:,j]+=ew[i,j]*exact
    np.testing.assert_allclose(base(y,w,b,m,t,ew),ans,atol=1e-12,rtol=1e-12)
    print('Direct finite-sum check passed')

def conditional(x,y,w,b,m,xt,yt,ew):
    tree=cKDTree(x)
    k=T.K_NEIGHBORS
    d,idx=tree.query(xt,k=k+1)
    tie=np.isclose(d[:,k-1],d[:,k],rtol=2e-14,atol=1e-12)
    total=np.zeros((3,m.shape[1]))
    for i in range(len(xt)):
        h=d[i,k-1]
        if tie[i]:
            inds=np.asarray(tree.query_ball_point(xt[i],np.nextafter(h+1e-12+2e-14*abs(h),np.inf)))
            dist=np.linalg.norm(x[inds]-xt[i],axis=1)
        else:
            inds,dist=idx[i,:k],d[i,:k]
        v=w[inds].copy()
        if h>1e-15:
            v*=np.exp(-.5*(dist/h)**2)
        v/=v.sum()
        total+=local(y[inds],v,b[inds],m,yt[i])*ew[i]
    return total

def verify(path):
    assert {p.name for p in path.iterdir()}=={'receipt.json','loss.csv'}
    r=json.loads((path/'receipt.json').read_text())
    assert r['sha']==D.sha_file(path/'loss.csv') and r['records']==161089
    f=pd.read_csv(path/'loss.csv')
    assert len(f)==14400 and list(f)==['species','arm','fold','trait','rep','count','mass','base','climate']
    assert not f.duplicated(list(f)[:5]).any()
    assert np.isfinite(f.iloc[:,4:]).all().all() and (f.iloc[:,5:]>0).all().all()
    print('Verified aggregate loss ledger')

def main(args):
    check()
    reference, reference_receipt = load_reference(args.reference_preflight, args.reference_receipt)
    from analysis.v5 import part2_coordinate_trait_distance as source_distance
    from analysis.v5 import part2_coordinate_trait_inventory as INV
    from analysis.v4 import native_introduced_opportunity as SOURCE
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    import scipy
    import sklearn

    args.output.mkdir(parents=True, exist_ok=False)
    joint, source_counts, inconsistencies = source_distance.restored_joint(args, INV, SOURCE)
    source_counts = T.safe(source_counts)
    if source_counts != COUNTS or len(joint) != 161089:
        raise ValueError('The original 161089-record cohort was not restored')
    authority = SOURCE.authority_source(args.authority.read_bytes())
    land = U.A.background_mesh(authority)
    joint, land, climate_receipt = U.A.apply_original_five_CHELSA(joint, land,
        source_meta=Path('analysis/v4/environment_source_metadata.json'), work=args.original.parent/'rasters')
    del land, authority
    if list(U.A.AXES) != reference['climate_axes']:
        raise ValueError('Original climate axis ordering changed')
    if climate_receipt != reference_receipt['original_CHELSA_sources']:
        raise ValueError('Original climate source identities/extraction counts changed')
    if inconsistencies != reference_receipt['source_metadata_inconsistencies']:
        raise ValueError('Original metadata consistency counts changed')
    prepared = [prepare_species(sp, joint, U.A.AXES, reference) for sp in T.SPECIES]
    physical = np.unique(np.concatenate([p['physical_blocks'] for p in prepared]))
    if len(physical) != reference['physical_block_count']:
        raise ValueError('Original physical block roster changed')
    trait_columns = [INV.TRAITS[name][0] for name in M.MARGINAL_NAMES]
    training_scale_checks = []
    for p in prepared:
        p['blocks'] = np.searchsorted(physical, p['physical_blocks'])
        p['scales'], checks = fixed_metrics(p, trait_columns, reference_receipt)
        training_scale_checks.extend(checks)
    weights=np.vstack([np.ones(len(physical)),np.random.default_rng(T.seed('global_block_multipliers')).exponential(size=(399,len(physical)))])
    assert T.digest(weights.astype('<f8').tobytes())==reference['bootstrap_hash']
    m=np.ascontiguousarray(weights.T)
    rows=[]
    for p in prepared:
        q,b,fold,dom=[p[key] for key in ('q','blocks','folds','domain')]
        for a,arm in enumerate(('native','introduced')):
            for k in range(3):
                train=(dom==a)&(fold!=k)
                test=(dom==a)&(fold==k)
                assert not np.intersect1d(b[train],b[test]).size
                x,y=p['scales'][k]['climate'],p['scales'][k]['traits']
                ew=q[test,None]*m[b[test]]
                mass=ew.sum(axis=0)
                bb=base(y[train],q[train],b[train],m,y[test],ew)
                cc=conditional(x[train],y[train],q[train],b[train],m,x[test],y[test],ew)
                for j,trait in enumerate(M.MARGINAL_NAMES):
                    for r in range(400):
                        rows.append([p['species'],arm,k,trait,r,int(test.sum()),mass[r],bb[j,r],cc[j,r]])
                print('Complete',p['species'],arm,k,flush=True)
    dest=args.output
    pd.DataFrame(rows,columns='species arm fold trait rep count mass base climate'.split()).to_csv(dest/'loss.csv',index=False)
    T.write_json(dest/'receipt.json',dict(commit=os.getenv('GITHUB_SHA'),records=len(joint),counts=source_counts,climate_sources=climate_receipt,scales=training_scale_checks,reference=D.REFERENCE_COMMIT,bootstrap_hash=reference['bootstrap_hash'],sha=D.sha_file(dest/'loss.csv'),observer_input=False,thinning=False,posthoc=True,bootstrap_train_and_test=True,refit_climate=False))
    verify(dest)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for n in ['reference-preflight','reference-receipt','original','measurements','authority','output','verify']:
        parser.add_argument('--'+n,type=Path)
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test: check()
    elif args.verify: verify(args.verify)
    else: main(args)
