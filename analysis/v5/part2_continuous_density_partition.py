"""Fixed continuous HDR density partition, reusing PR218 A and PR285.
No new estimator or raw export. Only aggregate comparisons are retained.
"""
import sys, json, hashlib, zipfile
from pathlib import Path
import numpy as np

REGIONS=('outside_both','reference_only','target_only','shared')
FIELDS=('reference_mass','target_mass','overlap','loss_mass','gain_mass','TV')
EXTRA=tuple(f'{r}_{k}' for r in REGIONS for k in FIELDS)
TOL=1e-8

def partition(a,b):
    # Each lattice density is probability MASS per cell. Its bounds are integer
    # grid indices, with an exclusive upper bound; HDR mask is fixed by source.
    pa,pb=a[2],b[2];ma,mb=a[3],b[3]
    np.testing.assert_allclose([pa.sum(),pb.sum()],1,atol=TOL,rtol=0)
    p=np.array([pa[~ma].sum(),pa[ma].sum(),0.,0.])
    q=np.array([pb[~mb].sum(),0.,pb[mb].sum(),0.])
    r=np.zeros(4)
    lo=np.maximum(a[0],b[0]);hi=np.minimum(a[1],b[1])
    if np.all(lo<hi):
        ia=tuple(slice(int(l),int(h)) for l,h in zip(lo-a[0],hi-a[0]))
        ib=tuple(slice(int(l),int(h)) for l,h in zip(lo-b[0],hi-b[0]))
        x,y=pa[ia],pb[ib];u,v=ma[ia],mb[ib]
        # Replace the intersection of lattice supports with its actual two-mask classification.
        p[:2]-=np.bincount(u.ravel().astype(int),weights=x.ravel(),minlength=2)
        q[[0,2]]-=np.bincount(v.ravel().astype(int),weights=y.ravel(),minlength=2)
        k=u.astype(np.int8)+2*v.astype(np.int8);k=k.ravel()
        p+=np.bincount(k,weights=x.ravel(),minlength=4)
        q+=np.bincount(k,weights=y.ravel(),minlength=4)
        r=np.bincount(k,weights=np.minimum(x,y).ravel(),minlength=4)
    loss=p-r;gain=q-r
    assert min(p.min(),q.min(),r.min(),loss.min(),gain.min())>=-TOL
    p,q,r,loss,gain=(np.maximum(z,0) for z in (p,q,r,loss,gain))
    tv=.5*(loss+gain)
    np.testing.assert_allclose([p.sum(),q.sum(),r.sum()+tv.sum(),loss.sum()-gain.sum()], [1,1,1,0],atol=TOL,rtol=0)
    np.testing.assert_allclose([p[1]+p[3],q[2]+q[3]],[a[5],b[5]],atol=TOL,rtol=0)
    return {f'{name}_{field}':float(z[i]) for i,name in enumerate(REGIONS) for field,z in zip(FIELDS,(p,q,r,loss,gain,tv))}

def checked_partition(a,b,old):
    x=partition(a,b)
    def total(field,regions=REGIONS):return sum(x[f'{r}_{field}'] for r in regions)
    np.testing.assert_allclose([total('TV'),total('overlap'),total('target_mass',('reference_only','shared')),total('reference_mass',('target_only','shared'))],
        [old['TV'],old['overlap'],old['target_mass_in_reference_HDR'],old['reference_mass_in_target_HDR']],atol=TOL,rtol=0)
    return dict(**old,**x)

def self_test():
    # Independent explicit union-lattice reference, including shifted/disjoint grids,
    # masks that overlap but have different boundaries, dimensions 1–3, and ties.
    rng=np.random.default_rng(20261212)
    for dim in (1,2,3):
        for j in range(150):
            a0=rng.integers(-4,5,dim);b0=rng.integers(-4,5,dim)
            sh1=tuple(rng.integers(1,7,dim));sh2=tuple(rng.integers(1,7,dim))
            def make(lo,shape):
                p=rng.random(shape);p/=p.sum();s=np.sort(p.ravel())[::-1];m=p>=s[np.searchsorted(np.cumsum(s),.95)]
                return lo,lo+shape,p,m,int(m.sum()),float(p[m].sum())
            a,b=make(a0,sh1),make(b0,sh2);lo=np.minimum(a[0],b[0]);hi=np.maximum(a[1],b[1]);shape=tuple(hi-lo)
            def pad(z):
                p=np.zeros(shape);m=np.zeros(shape,bool);sl=tuple(slice(int(l),int(h)) for l,h in zip(z[0]-lo,z[1]-lo));p[sl]=z[2];m[sl]=z[3];return p,m
            p,m=pad(a);q,n=pad(b);out=partition(a,b);mn=np.minimum(p,q);k=m.astype(int)+2*n.astype(int)
            for i,name in enumerate(REGIONS):
                ix=k==i
                want=[p[ix].sum(),q[ix].sum(),mn[ix].sum(),np.maximum(p-q,0)[ix].sum(),np.maximum(q-p,0)[ix].sum(),.5*np.abs(p-q)[ix].sum()]
                np.testing.assert_allclose([out[f'{name}_{f}'] for f in FIELDS],want,atol=1e-12,rtol=0)
    # Same lattice and same mask; all nonzero TV is in shared HDR if the two
    # distributions are supported wholly in that mask.
    p=np.array([.6,.4]);q=np.array([.4,.6]);mask=np.ones(2,bool);lo=np.array([0]);hi=np.array([2]);a=(lo,hi,p,mask,2,1.);b=(lo,hi,q,mask,2,1.)
    assert abs(partition(a,b)['shared_TV']-.2)<1e-12
    print('PASS 451 independent density-partition synthetic cases',flush=True)

def replay_and_export(newpath,zpath,sha,member,keys,destination,selector=None):
    import pandas as pd
    assert hashlib.sha256(zpath.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(zpath) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open(member),dtype={k:str for k in keys})
    new=pd.read_csv(newpath,dtype={k:str for k in keys})
    if selector is not None:old=selector(old);new=selector(new)
    old=old.set_index(keys).sort_index();new=new.set_index(keys).sort_index()
    assert old.index.is_unique and new.index.is_unique and old.index.equals(new.index)
    assert old.status.equals(new.status)
    ok=old.status=='descriptive';err=0.
    metrics=('overlap','TV','reference_HDR_mass','target_HDR_mass','reference_HDR_cells','target_HDR_cells','intersection_cells','target_shared_volume','reference_shared_volume','HDR_Jaccard','volume_ratio','target_mass_in_reference_HDR','reference_mass_in_target_HDR','target_unshared_volume','reference_unshared_volume')
    for field in metrics:
        v=new.loc[ok,field].to_numpy();w=old.loc[ok,field].to_numpy()
        np.testing.assert_allclose(v,w,atol=TOL,rtol=TOL);err=max(err,float(np.max(np.abs(v-w))))
    # All quantities are additive per draw, so averaged depth16 rows retain these identities.
    for field,expected in [('reference_mass',1.),('target_mass',1.),('TV',new.loc[ok,'TV']),('overlap',new.loc[ok,'overlap']),('gain_mass',new.loc[ok,'TV']),('loss_mass',new.loc[ok,'TV'])]:
        np.testing.assert_allclose(new.loc[ok,[f'{r}_{field}' for r in REGIONS]].sum(axis=1),expected,atol=TOL,rtol=0)
    for r in REGIONS:
        a=new.loc[ok];np.testing.assert_allclose(a[f'{r}_reference_mass']-a[f'{r}_overlap'],a[f'{r}_loss_mass'],atol=TOL,rtol=0)
        np.testing.assert_allclose(a[f'{r}_target_mass']-a[f'{r}_overlap'],a[f'{r}_gain_mass'],atol=TOL,rtol=0)
    keep=['status',*metrics,*EXTRA]
    out=new[keep].reset_index();out.to_csv(destination,index=False)
    return dict(rows=len(out),supported=int(ok.sum()),max_geometry_replay_error=err)

def main(mode):
    self_test()
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    root=U.A.ROOT;private=root/'private';out=root/'part2_continuous_density_partition';out.mkdir(parents=True,exist_ok=True)
    original=U.geometry
    U.geometry=lambda a,b:checked_partition(a,b,original(a,b))
    U.METRICS=U.METRICS+EXTRA # preserve the four original depth draws, average per-draw contributions
    stats={}
    if mode=='A':
        U.OUT=private/'density_replay_A';U.main()
        stats['unconditioned']=replay_and_export(U.OUT/'comparison.csv',private/'pr218a_reference.zip','ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f','comparison.csv',U.KEY+['space','weight'],out/'unconditioned.csv')
        assert stats['unconditioned']['rows']==2013
    elif mode=='H':
        from analysis.v5 import part2_disjunct_hard_climate_repertoire as H
        H.OUT=private/'density_replay_H';H.main()
        base=H.CASE+['assignment'];sha='dba89dbaf1054fedf99017db3fbd805c893656bddf3c62214ed4169ff725edf5';z=private/'pr285_reference.zip'
        stats['head_joint']=replay_and_export(H.OUT/'metrics.csv',z,sha,'metrics.csv',base+['contrast','module'],out/'head_joint.csv',lambda d:d[d.dimensions==3])
        stats['climate']=replay_and_export(H.OUT/'climate_geometry.csv',z,sha,'climate_geometry.csv',base+['arm'],out/'climate.csv')
        assert stats['head_joint']['rows']==1040 and stats['climate']['rows']==832
    else:raise ValueError(mode)
    (out/f'receipt_{mode}.json').write_text(json.dumps(dict(status='COMPLETE',source=161089,aggregate_only=True,mode=mode,stats=stats),indent=2)+'\n')
    print(stats,flush=True)

if __name__=='__main__':
    if '--self-test' in sys.argv:self_test()
    else:main(sys.argv[1])
