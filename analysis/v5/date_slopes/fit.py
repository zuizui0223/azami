"""Seasonality and photographic chroma across and within botanical regions."""
import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import SplineTransformer

AXES = ['chelsa_bio04', 'chelsa_bio01', 'chelsa_bio12', 'chelsa_bio15', 'chelsa_rsds_mean']
TESTS = {'BIO4': 0, 'BIO15': 3}


def encode(*keys):
    return pd.MultiIndex.from_arrays(keys).factorize()[0]


def prepare(t, x, y, block):
    dates = pd.to_datetime(t.observed_on, format='mixed', errors='raise')
    assert dates.notna().all()
    month = (dates.dt.month.to_numpy(int)-1 + 6*(t.latitude.to_numpy(float)<0)) % 12
    year = dates.dt.year.to_numpy(int)
    r = encode(t.tdwg_level3_code.to_numpy())
    rm, rmy = encode(r, month), encode(r, month, year)
    grid = encode(block, month)
    # Same set of regions in July and August. No selection on the outcome.
    keep = np.minimum(*[np.bincount(r[month==m], minlength=r.max()+1) for m in (6,7)]) >= 10
    months = [(month==m) & keep[r] for m in (6,7)]
    z = np.ascontiguousarray(np.column_stack([x, y-y.mean()]))
    support = {'records': len(t), 'regions': len(keep), 'blocks': len(np.unique(block)),
               'region_month_strata': rm.max()+1, 'region_month_year_strata': rmy.max()+1,
               'matched_regions': keep.sum(), 'july_n': months[0].sum(), 'august_n': months[1].sum()}
    for k,group in [('region_month',rm),('region_month_year',rmy),('grid_month',grid)]:
        support[k+'_repeated_n'] = int((np.bincount(group)[group] >= 2).sum())
    cell = encode(np.floor(t.latitude),np.floor(t.longitude),year)
    which = np.isin(month,[6,7])
    pair = cell[which]*2+month[which]-6
    counts = np.bincount(pair,minlength=2*(cell.max()+1)).reshape(-1,2)
    both = np.min(counts,axis=1)>0
    support['matched_cell_years']=int(both.sum())
    support['matched_cell_year_records']=int(counts[both].sum())
    support['matched_cell_year_blocks']=len(np.unique(block[which][both[pair//2]]))
    return (z, r, rm, rmy, grid, month, months, which, pair), support


def gram(z, w, g):
    m = np.bincount(g, weights=w)
    sums = np.column_stack([np.bincount(g, weights=w*v) for v in z.T])
    live = m>0
    return sums[live].T @ (sums[live] / m[live, None])


def coefficient(c):
    return np.linalg.lstsq(c[:-1, :-1], c[:-1, -1], rcond=1e-10)[0]


def by_arm(data, weights):
    z,r,rm,rmy,grid,m,months,which,pair = data
    w = weights/weights.sum()
    mu = w@z
    all2 = (z.T*w)@z
    reg2 = gram(z,w,r)
    rm2 = gram(z,w,rm)
    rmy2 = gram(z,w,rmy)
    total = all2 - np.outer(mu,mu)
    between = reg2 - np.outer(mu,mu)
    within = all2-reg2
    fixed = all2-rm2
    year = all2-rmy2
    grid_month = all2-gram(z,w,grid)

    # Estimate common month offsets within each range, controlling for climate
    # and region. Keep the observed regional climate means and masses fixed.
    table = np.bincount(12*r+m, weights=w, minlength=12*(r.max()+1)).reshape(-1,12)
    share = table/table.sum(1,keepdims=True)
    zz = np.column_stack([np.bincount(r,weights=w*v) for v in z.T])
    rz = np.column_stack([np.bincount(m,weights=w*v,minlength=12) for v in z.T]) - share.T@zz
    mm = np.diag(table.sum(0)) - share.T@table
    climate_fit = np.linalg.lstsq(within[:5,:5],rz[:,:5].T,rcond=1e-10)[0]
    month_fit = np.linalg.lstsq(mm-rz[:,:5]@climate_fit,
                               rz[:,-1]-climate_fit.T@within[:5,-1],rcond=1e-10)[0]
    month_component = share@month_fit
    adjusted = between.copy()
    adjusted[:-1,-1] -= (zz[:,:5]-table.sum(1)[:,None]*mu[:5]).T @ month_component
    fits = {k:coefficient(c) for k,c in [('pooled',total),('between',between),('within',within),
            ('within_month',fixed),('within_month_year',year),('grid_month',grid_month),
            ('between_month_adjusted',adjusted)]}
    mass=np.minimum(*[np.bincount(r[mask],weights=w[mask],minlength=r.max()+1) for mask in months])
    for label,mask in zip(('july','august'),months):
        zs, ws, rs = z[mask], w[mask], r[mask]
        fits[label] = coefficient((zs.T*ws)@zs - gram(zs,ws,rs))
        # Give each region equal mass in the two months.
        matched = ws * mass[rs] / np.bincount(rs,weights=ws)[rs]
        fits['balanced_'+label] = coefficient((zs.T*matched)@zs - gram(zs,matched,rs))
    fits['balanced_change'] = fits['balanced_august']-fits['balanced_july']
    for k,after,before in [('month_change_between','between_month_adjusted','between'),
                           ('month_change_within','within_month','within'),
                           ('year_change_within','within_month_year','within_month'),
                           ('august_minus_july','august','july')]:
        fits[k] = fits[after]-fits[before]
    ans = {}
    for axis,j in TESTS.items():
        out = {k:v[j] for k,v in fits.items()}
        # Exact partition of the original pooled partial slope with one common
        # denominator. Unlike the slopes above these contributions are additive.
        other = [i for i in range(5) if i != j]
        v = np.eye(6)[:,[j,5]]
        v[other,:] = -np.linalg.solve(total[np.ix_(other,other)],total[np.ix_(other,[j,5])])
        denom = (v.T@total@v)[0,0]
        for name,component in [('between',between),('months',rm2-reg2),('years',rmy2-rm2),('local',year)]:
            part = v.T@component@v
            out['contrib_'+name] = part[0,1]/denom
            out['variance_'+name] = part[0,0]/denom
        if abs(sum(v for k,v in out.items() if k.startswith('contrib_'))-out['pooled'])>1e-7:
            raise ValueError('slope partition')
        if abs(sum(v for k,v in out.items() if k.startswith('variance_'))-1)>1e-7:
            raise ValueError('variance partition')
        ans.update({(axis,k):val for k,val in out.items()})
    # Same 1-degree cell and calendar year. Each cell-year has the same
    # weight in both months, proportional to the smaller monthly mass.
    mmass=np.bincount(pair,weights=w[which])
    if len(mmass)%2:
        mmass=np.append(mmass,0.)
    paired=mmass.reshape(-1,2).min(axis=1)
    if paired.sum()>0:
        standardized=(paired/paired.sum())[pair//2]*w[which]/mmass[pair]
        ans['Cstar','same_cell_year_august_minus_july']=(standardized*(2*(pair%2)-1))@z[which,-1]
        ans['Cstar','cell_year_ess']=paired.sum()**2/(paired@paired)
    return ans


def fit(t, block, reps=199):
    x=t[AXES].to_numpy(float)
    y=t.corolla_lab_chroma_median.to_numpy(float)
    arm=t.range_state.eq('introduced').to_numpy(int)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    prior=.5/np.bincount(arm)[arm]
    def standard(a):
        a=a-prior@a
        sd=np.sqrt(prior@(a*a))
        return a[:,sd>1e-10]/sd[sd>1e-10]
    units=np.sqrt(prior@((x-prior@x)**2))
    x=standard(x)
    spline=SplineTransformer(n_knots=5,degree=3,knots='quantile',include_bias=False,extrapolation='linear')
    features=np.ascontiguousarray(standard(np.column_stack(
        [x,spline.fit_transform(x)]+[x[:,i]*x[:,j] for i in range(5) for j in range(i+1,5)])))
    block=np.unique(block,return_inverse=True)[1].reshape(-1)
    idx=[arm==i for i in (0,1)]
    data,support=zip(*(prepare(t.loc[ix],x[ix],y[ix],block[ix]) for ix in idx))
    model=LogisticRegression(C=1e6,solver='newton-cholesky',max_iter=200,tol=1e-8,warm_start=True)
    rng=np.random.default_rng(20261216)
    values=[]
    diagnostics=[]
    for b in range(-1,reps):
        w=np.ones(len(t)) if b==-1 else rng.exponential(size=block.max()+1)[block]
        w=w/np.bincount(arm,weights=w)[arm]
        with warnings.catch_warnings():
            warnings.simplefilter('error', ConvergenceWarning)
            try:
                model.fit(features,arm,sample_weight=w*(len(arm)/2))
            except (ConvergenceWarning, ValueError, np.linalg.LinAlgError):
                model.warm_start=False
                if b==-1:
                    raise
                continue
        p=model.predict_proba(features)[:,1].clip(1e-8,1-1e-8)
        q=w*np.where(arm==0,p,1-p)
        q/=np.bincount(arm,weights=q)[arm]
        balance=np.max(abs((q*(2*arm-1))@features))
        if balance>.001:
            if b==-1:
                raise ValueError('insufficient balance')
            continue
        estimates={}
        for kind,weights in [('raw',w),('overlap',q)]:
            n,i=[by_arm(a,weights[ix]) for a,ix in zip(data,idx)]
            for k in n:
                estimates[(kind,*k,'native')]=n[k]
                estimates[(kind,*k,'introduced')]=i[k]
                estimates[(kind,*k,'difference')]=i[k]-n[k]
            if b==-1:
                for label,s,ix in zip(('native','introduced'),support,idx):
                    v=weights[ix]
                    mass=np.bincount(block[ix],weights=v)
                    diagnostics.append(dict(**s,arm=label,weight=kind,obs_ess=1/(v@v),
                        block_ess=1/(mass@mass),top_block=mass.max(),
                        imbalance=np.max(abs((weights*(2*arm-1))@features))))
        values.append(estimates)
        if b>=0 and b%50==49:
            print('Refits',b+1,flush=True)
    frame=pd.DataFrame(values)
    assert len(frame)-1>=reps*.95 and np.isfinite(frame.values).all()
    rows=[]
    for k,series in frame.items():
        weight,axis,metric,side=k
        lo,hi=np.quantile(series.values[1:],[.025,.975])
        rows.append(dict(weight=weight,axis=axis,metric=metric,arm=side,estimate=series.iloc[0],
                         lo=lo,hi=hi,refits=len(series)-1,sd=units[TESTS[axis]] if axis in TESTS else 1.))
    return pd.DataFrame(rows),pd.DataFrame(diagnostics)
