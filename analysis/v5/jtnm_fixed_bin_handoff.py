"""In-run bridge for existing PR259/PR310 callers, with aggregate replay gates.
This module does not acquire data or launch workflows. Call only inside an
already authorized runner. All returned results are integrated summaries.
"""
import numpy as np
try:
    from . import jtnm_cell_moments as M
except ImportError:
    import jtnm_cell_moments as M

ATOL=1e-8
TRAITS=('chroma','angle','outline')
LEVELS=('low','middle','high')

def close(a,b):
    np.testing.assert_allclose(a,b,atol=ATOL,rtol=0)

def categories(y,cut):
    y=np.asarray(y,float);cut=np.asarray(cut,float)
    if cut.shape!=(2,3) or not np.isfinite(cut).all() or (cut[0]>cut[1]).any():
        raise ValueError('invalid native thresholds')
    return np.where(y<cut[0],0,np.where(y>cut[1],2,1))

def check_arm(code,w,y,lab,uid,fold,k,cut):
    code,w,y,lab,uid,fold=map(np.asarray,(code,w,y,lab,uid,fold))
    if (fold.shape!=uid.shape or uid.ndim!=1 or not np.isin(fold,[0,1]).all()
            or any(str(u).strip().lower() in ('','nan','none','<na>') for u in uid)):
        raise ValueError('invalid observer metadata')
    np.testing.assert_array_equal(lab,categories(y,cut))
    return (code,w,y,lab,uid,fold)

def validate_fold(arms):
    seen={}
    for a in arms:
        for u,h in zip(a[4].astype(str),a[5]):
            if seen.setdefault(u,int(h))!=h:raise ValueError('observer crosses panels')

def margins(j):
    a=np.asarray(j).reshape(-1,3,3,3)
    return np.stack((a.sum((2,3)),a.sum((1,3)),a.sum((1,2))),axis=1)

def conditional(j,p):
    return np.divide(j,p[:,None],out=np.zeros_like(j),where=p[:,None]>0)

def legacy259(arms,k):
    """Exact pre-gate PR259 shared and native-represented functionals.
    Not the bilateral estimand. All joint masses retain original normalization.
    """
    a,b=[M.profile(*v[:5],k) for v in arms]
    if a is None or b is None:raise ValueError('original comparison has empty arm')
    p,q=a['p'],b['p'];m=np.minimum(p,q)
    hn=conditional(a['joint'],p);hi=conditional(b['joint'],q)
    ok=(p>0)&(a['n']>=20)&(a['o']>=10)
    return dict(alpha=float(m.sum()),climate_bins=k,native_occupied_bins=int((p>0).sum()),
                target_occupied_bins=int((q>0).sum()),represented_native_bins=int(ok.sum()),
                reference_full=a['joint'].sum(0),target_full=b['joint'].sum(0),
                reference_shared=m@hn,target_shared=m@hi,
                reference_represented_shared=(m*ok)@hn,
                supported_target_mass=float(q[ok].sum()))

def verify259(got,expected):
    if set(got)!=set(expected):raise ValueError('incomplete PR259 benchmark')
    for key in got:close(got[key],expected[key])

def run259(meta,codes,weights,y,lab,uid,fold,k,cut,expected):
    """Call after original PR259 evaluate, using exactly the same arrays.
    lab can be original ravel_multi_index codes (0..26) or 3 columns.
    expected = one frozen benchmark case (see build_benchmarks.py).
    """
    if meta['representation'] not in ('original5','PC3') or meta['resolution'] not in ('coarse','quintile'):
        raise ValueError('outside frozen handoff scope')
    if k!=(3 if meta['resolution']=='coarse' else 5)**(5 if meta['representation']=='original5' else 3):
        raise ValueError('bin count mismatch')
    arms=[]
    for c,w,t,l,u,f in zip(codes,weights,y,lab,uid,fold):
        l=np.asarray(l)
        if l.ndim==1:l=np.column_stack(np.unravel_index(l,(3,3,3)))
        arms.append(check_arm(c,w,t,l,u,f,k,cut))
    if len(arms)!=2:raise ValueError('expected two arms')
    validate_fold(arms)
    verify259(legacy259(arms,k),expected)
    if meta['comparison']=='native_split_observer':
        # Each arm is already one global observer half. Splitting again creates empty panels.
        if not ((np.asarray(arms[0][5])==0).all() and (np.asarray(arms[1][5])==1).all()):
            raise ValueError('native split differs from archived convention')
        a,b=[M.profile(*v[:5],k) for v in arms];m=M.common([a,b])
        rows=[dict(support='bilateral_full',panel='native_split_0_vs_1',**M.summarize(a,b,m))]
    elif meta['comparison']=='introduced_vs_native':rows=M.analyze(arms,k)
    else:raise ValueError('unexpected comparison')
    return [dict(meta,**r) for r in rows]

def run310(meta,pc,weights,y,lab,uid,fold,component,years,cut,expected):
    """Existing PR310 full-arm arrays, exact pc_bins(arms) values and year labels.
    Compare N001 to I001 only. Expected aggregates include all PC3 suffix bins,
    not the previous three-arm eligible set. No habitat or biome restriction.
    """
    if meta.get('species')!='Cirsium vulgare' or meta.get('comparison')!='introduced_vs_native':
        raise ValueError('regional handoff scope is CV N001/I001')
    masks=[]
    for c,yr,w,label,n in zip(component,years,weights,('N001','I001'),(30552,35982)):
        c=np.asarray(c);yr=np.asarray(yr,float);w=np.asarray(w,float)
        if int((c==label).sum())!=n:raise ValueError('original component roster mismatch')
        panel=meta['panel']
        if panel=='all_years':date=np.ones(len(c),bool)
        elif panel=='2018_2021':date=(yr>=2018)&(yr<=2021)
        elif panel=='2022_2025':date=(yr>=2022)&(yr<=2025)
        else:raise ValueError('unknown original date panel')
        masks.append((c==label)&date&(w>0))
    if len(masks)!=2:raise ValueError('expected two full-range arrays')
    keys=np.unique(np.concatenate([np.asarray(v,str)[m] for v,m in zip(pc,masks)]))
    if keys.tolist()!=expected['bins']:raise ValueError('original PC3 bins mismatch')
    k=len(keys);arms=[]
    for i,m in enumerate(masks):
        code=np.searchsorted(keys,np.asarray(pc[i],str)[m])
        a=check_arm(code,np.asarray(weights[i])[m],np.asarray(y[i])[m],np.asarray(lab[i])[m],np.asarray(uid[i])[m],np.asarray(fold[i])[m],k,cut)
        p=M.profile(*a[:5],k)
        if p is None:raise ValueError('unexpected empty original arm')
        close(p['p'],expected['mass'][i]);close(margins(p['joint']),expected['margins'][i])
        # Observer-union bounds from finer archived cells, not reconstructed identities.
        if not (np.all(p['o']>=np.asarray(expected['observer_lower'][i])) and np.all(p['o']<=np.asarray(expected['observer_upper'][i]))):
            raise ValueError('observer count outside archived union bounds')
        arms.append(a)
    validate_fold(arms)
    return [dict(meta,**r) for r in M.analyze(arms,k)]
