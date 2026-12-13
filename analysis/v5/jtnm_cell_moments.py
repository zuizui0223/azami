"""JTNM direct fixed-bin moments; caller supplies already-authorized arrays.
No source restoration, file loading, observer IDs or cell-level export.
Reuse original PR259/310 labels, weights and globally fixed observer folds.
"""
import numpy as np

TOL=1e-8
MIN_RECORDS=20
MIN_OBSERVERS=10

def profile(code,w,y,lab,uid,k):
    code=np.asarray(code);w=np.asarray(w,float);y=np.asarray(y,float)
    lab=np.asarray(lab);uid=np.asarray(uid,str)
    if not (code.ndim==w.ndim==uid.ndim==1 and y.shape==lab.shape==(len(w),3) and len(code)==len(uid)==len(w)):
        raise ValueError('input shape')
    if not (np.isfinite(w).all() and np.isfinite(y).all() and (w>=0).all() and (code==code.astype(int)).all() and (lab==lab.astype(int)).all() and (code>=0).all() and (code<k).all() and (lab>=0).all() and (lab<=2).all()):
        raise ValueError('invalid input')
    hit=w>0
    if not hit.any():return None
    c=code[hit].astype(int);w=w[hit]/w[hit].sum();y=y[hit];lab=lab[hit].astype(int);uid=uid[hit]
    p=np.bincount(c,w,minlength=k);n=np.bincount(c,minlength=k)
    pairs=np.unique(np.column_stack((c.astype(str),uid)),axis=0)
    o=np.bincount(pairs[:,0].astype(int),minlength=k)
    a=np.zeros((k,3));b=np.zeros((k,3,3))
    np.add.at(a,c,w[:,None]*y);np.add.at(b,c,w[:,None,None]*y[:,:,None]*y[:,None,:])
    state=np.ravel_multi_index(lab.T,(3,3,3));j=np.bincount(c*27+state,w,minlength=k*27).reshape(k,27)
    np.testing.assert_allclose(j.sum(1),p,atol=TOL,rtol=0)
    counts=np.bincount(c*27+state,minlength=k*27).reshape(k,27)
    np.testing.assert_array_equal(counts.sum(1),n)
    return dict(p=p,n=n,o=o,first=a,second=b,joint=j,state_counts=counts)

def fields(x,m):
    keep=m>0;w=m[keep]/m.sum();p=x['p'][keep]
    mu=x['first'][keep]/p[:,None];M=x['second'][keep]/p[:,None,None]
    cov=M-mu[:,:,None]*mu[:,None,:];mean=w@mu;d=mu-mean
    within=np.einsum('i,ijk->jk',w,cov);between=(d*w[:,None]).T@d
    pooled=np.einsum('i,ijk->jk',w,M)-np.outer(mean,mean)
    np.testing.assert_allclose(within+between,pooled,atol=TOL,rtol=0)
    if np.linalg.eigvalsh(within).min()<-TOL:raise ValueError('invalid covariance')
    h=x['joint'][keep]/p[:,None];j=w[:,None]*h
    np.testing.assert_allclose(h.sum(1),1,atol=TOL,rtol=0)
    return dict(mean=mean,within=within,between=between,pooled=pooled,h=h,j=j,f=j.sum(0))

def tv(a,b):return .5*np.abs(a-b).sum(axis=-1)

def reverse(a,b):
    # Standardized E|T; integrate on the common trait mass. Undefined if zero.
    f,g=a.sum(0),b.sum(0);u=np.minimum(f,g);ok=u>0
    if not ok.any():return None,0.
    p=a[:,ok]/f[ok];q=b[:,ok]/g[ok]
    return float(u[ok]@(.5*np.abs(p-q).sum(0))/u.sum()),float(u.sum())

def summarize(a,b,m,depth_gate=None):
    if m.sum()<=0:return dict(status='no_common_support',common_mass=0.)
    x,z=fields(a,m),fields(b,m);w=m[m>0]/m.sum()
    row=dict(status='descriptive',common_mass=float(m.sum()),eligible_cells=int((m>0).sum()),
             reference_retained=float(a['p'][m>0].sum()),target_retained=float(b['p'][m>0].sum()),
             forward_conditional_TV=float(w@tv(x['h'],z['h'])),pooled_joint_TV=float(tv(x['f'],z['f'])))
    assert row['pooled_joint_TV']<=row['forward_conditional_TV']+TOL
    row['reverse_standardized_TV'],row['reverse_common_trait_mass']=reverse(x['j'],z['j'])
    # Actual observed joint occupancy restricted to exactly the same eligible bins.
    u=a['joint'][m>0];v=b['joint'][m>0]
    row['reverse_own_TV'],row['reverse_own_common_trait_mass']=reverse(u/u.sum(),v/v.sum())
    for k in ('mean','within','between','pooled','f'):
        row['reference_'+k]=x[k].tolist();row['target_'+k]=z[k].tolist();row['delta_'+k]=(z[k]-x[k]).tolist()
    try:
        from . import jtnm_trait_diversity as V
    except ImportError:
        import jtnm_trait_diversity as V
    row['trait_diversity']=V.summarize(a,b,m,x,z)
    try:
        from . import jtnm_diversity_depth as DD
    except ImportError:
        import jtnm_diversity_depth as DD
    row['depth_diversity']=DD.summarize(a,b,m,depth_gate)
    return row

def common(profiles):
    if any(x is None for x in profiles):return None
    ok=np.logical_and.reduce([(x['n']>=MIN_RECORDS)&(x['o']>=MIN_OBSERVERS)&(x['p']>0) for x in profiles])
    return np.minimum.reduce([x['p'] for x in profiles])*ok

def analyze(arms,k):
    """Each arm = (climate codes, weights, 3 traits, 3 category labels, observer IDs, global observer fold).
    Only summary outputs. Full bilateral and four-way common-support comparisons
    separate; panels use exactly the same four-way normalized climate measure.
    """
    if len(arms)!=2 or k<1:raise ValueError('two arms and fixed bin count required')
    user_fold={}
    full=[];panels=[[],[]]
    for code,w,y,lab,uid,fold in arms:
        uid=np.asarray(uid,str);fold=np.asarray(fold);w=np.asarray(w,float)
        if fold.shape!=uid.shape or not np.isin(fold,[0,1]).all():raise ValueError('invalid observer fold')
        for u,h in zip(uid,fold):
            if u in user_fold and user_fold[u]!=h:raise ValueError('observer crosses panels')
            user_fold[u]=h
        full.append(profile(code,w,y,lab,uid,k))
        for h in (0,1):
            take=fold==h;panels[h].append(profile(np.asarray(code)[take],w[take],np.asarray(y)[take],np.asarray(lab)[take],uid[take],k))
    out=[];m=common(full)
    out.append(dict(support='bilateral_full',panel='all',**(summarize(*full,m) if m is not None else dict(status='no_common_support',common_mass=0.))))
    m=common(panels[0]+panels[1])
    depth_gate=np.minimum.reduce([v['n'] for v in panels[0]+panels[1]]) if m is not None else None
    for tag,a in [('all',full),('0',panels[0]),('1',panels[1])]:
        out.append(dict(support='four_way',panel=tag,**(summarize(*a,m,depth_gate=depth_gate) if m is not None else dict(status='no_common_support',common_mass=0.))))
    return out

if __name__=='__main__':
    rng=np.random.default_rng(814);c=np.repeat(np.arange(3),48);n=len(c)
    y=rng.normal(size=(n,3));w=rng.uniform(.5,2,n);uid=np.array([str(i) for i in range(n)]);f=np.tile(np.repeat([0,1],24),3)
    lab=np.where(y<-.8,0,np.where(y>.8,2,1));a=(c,w,y,lab,uid,f)
    rows=analyze([a,a],3);assert all(x['status']=='descriptive' for x in rows)
    for x in rows:
        np.testing.assert_allclose(x['delta_within'],0,atol=TOL);np.testing.assert_allclose(x['forward_conditional_TV'],0,atol=TOL);np.testing.assert_allclose(x['reverse_standardized_TV'],0,atol=TOL)
    shift=np.array([2.,-1.,.5]);b=(c,w,2*y+shift,lab,uid,f)
    for x in analyze([a,b],3):
        np.testing.assert_allclose(x['target_within'],4*np.asarray(x['reference_within']),atol=TOL)
        np.testing.assert_allclose(x['target_mean'],2*np.asarray(x['reference_mean'])+shift,atol=TOL)
        np.testing.assert_allclose(x['delta_f'],0,atol=TOL)
    b=(c+3,w,y,lab,uid,f);assert all(x['status']=='no_common_support' for x in analyze([a,b],6))
    b=(c,w,y,lab,uid,1-f)
    try:analyze([a,b],3)
    except ValueError as e:assert str(e)=='observer crosses panels'
    else:raise AssertionError('fold leak accepted')
    print('PASS identical, affine mean/covariance, fixed category, disjoint support, global fold leakage')
