"""R4. Partition the same photographic variance into three empirical components.

Within a cell and calendar month, between observed months within cells, and
between cell means. Recompute the matched population after each block omission.
All three terms are descriptive. Cross-observer pairs are an extra check.
"""
from pathlib import Path
import sys
import json

import numpy as np
import pandas as pd

from analysis.v5 import part2_r4_chroma_influence as r
from analysis.v5 import part2_r4_chroma_month as m

OUT = Path('work/submission/part2_r4_components')
MAIN = 'matched_month'
ORDER = ('within', 'months', 'places')
EG = (*ORDER, 'total', 'cross', 'pool', 'distinct')
STATS = ('variance_pct', 'within_pp', 'months_pp', 'places_pp',
         'within_pct', 'cross_pct', 'distinct_pct', 'inside_cross_fraction', 'outside_cross_fraction')
KEY = m.KEY + ['step']


def grouped(x, w, g):
    mass = np.bincount(g, w)
    assert (mass > 0).all()
    mean = np.bincount(g, w*x)/mass
    var = np.bincount(g, w*(x-mean[g])**2)/mass
    return mass, mean, var


def different(x, p, g, u, var):
    """Half the squared difference for two draws conditional on distinct users.

    p is normalized separately in each stratum. Remove equal-user pairs from
    both numerator and denominator. Works for one pooled stratum too.
    """
    base = int(u.max())+1
    code, idx = np.unique(g.astype(np.int64)*base + u, return_inverse=True)
    q = np.bincount(idx, p)
    a = np.bincount(idx, p*x)
    b = np.bincount(idx, p*x*x)
    equal = np.bincount(code//base, q*q)
    same = np.bincount(code//base, q*b-a*a)
    assert (equal < 1-1.e-8).all()
    ans = (var-same)/(1-equal)
    assert (ans > -1.e-7).all()
    return ans


def arm(x, u, g, j, w):
    np.testing.assert_allclose(w.sum(), 1., atol=1.e-10)
    y = x-w@x
    m0, a0, v0 = grouped(y, w, g)
    p, a, v = grouped(y, w, j)
    pw = w/p[j]
    within = p@v
    months = w@((a[j]-a0[g])**2)
    places = m0@(a0*a0)
    total = w@(y*y)
    np.testing.assert_allclose([within+months+places, within+months], [total, m0@v0], atol=1.e-8)
    d = different(y, pw, j, u, v)
    pool = different(y, w, np.zeros_like(j), u, np.array([total]))[0]
    distinct = p@(v/(1-np.bincount(j, pw*pw)))
    return dict(within=within, months=months, places=places, total=total, cross=p@d,
                pool=pool, distinct=distinct, cross_fraction=(p@d)/pool,
                within_fraction=within/total), (p, v, d, pw)


def partition(x, u, g, j, weights):
    on = weights.sum(axis=0) > 0
    x, u = x[on], u[on]
    g, j = (np.unique(q[on], return_inverse=True)[1] for q in (g, j))
    w = weights[:, on]
    result = dict(records=len(x), observers=len(np.unique(u)), n_places=len(np.unique(g)),
                  strata=len(np.unique(j)), same_photo_mass=np.minimum(*w).sum())
    a, b = [arm(x, u, g, j, side) for side in w]
    for name, (values, aux) in zip(('inside', 'outside'), (a, b)):
        result.update({name+'_'+k: val for k, val in values.items()})
    for k in ORDER:
        result[k+'_pp'] = 100*(b[0][k]-a[0][k])/a[0]['total']
    for k in ('within', 'cross', 'distinct', 'total'):
        result[('variance' if k=='total' else k)+'_pct'] = 100*(b[0][k]/a[0][k]-1)
    np.testing.assert_allclose(sum(result[k+'_pp'] for k in ORDER), result['variance_pct'], atol=1.e-8)
    result['narrower'] = int((b[1][1] < a[1][1]-1.e-8).sum())
    result['wider'] = int((b[1][1] > a[1][1]+1.e-8).sum())
    result['cross_narrower'] = int((b[1][2] < a[1][2]-1.e-8).sum())
    result['cross_wider'] = int((b[1][2] > a[1][2]+1.e-8).sum())
    result['mass_gap'] = .5*np.abs(a[1][0]-b[1][0]).sum()
    return result, np.stack([a[1][-1], b[1][-1]])


def evaluate(x, users, cell, month, mem, block, mode, nested):
    u, g, z = (np.unique(q, return_inverse=True)[1] for q in (users, cell, block))
    j = 13*g+month
    coarse = 13*z+month
    raw = r.groupweights(u, mode)*np.stack([mem, 1-mem])
    if np.min(raw.sum(axis=1)) < .05-m.EPS or not m.good(raw, u):
        return {}, None, 0.
    arms = raw/raw.sum(axis=1, keepdims=True)
    diagnostic, w = m.distribution(u, j, arms)
    if w is None:
        return {}, None, diagnostic['shared']
    on = w.sum(axis=0) > 0
    full, conditional = partition(x, u, g, j, w)
    assert full['mass_gap'] < m.EPS
    out = {MAIN:full}
    controls = [('before_month', g)]
    if nested:
        assert np.unique(np.stack([g,z]), axis=1).shape[1] == len(np.unique(g))
        controls.append(('fine_records', coarse))
    for name, parent in controls:
        target = np.bincount(parent, w[0])
        test = m.fix_cells(arms, on, parent, target)
        if not m.good(test, u):
            continue
        assert np.array_equal(w>0, test>0)
        row, check = partition(x, u, g, j, test)
        np.testing.assert_allclose(conditional, check, atol=1.e-10, rtol=0.)
        out[name] = row
    return out, on, diagnostic['shared']


def sensitivity(args, full, on):
    block = args[5]
    touched = np.unique(block[on])
    trials = []
    for b in touched:
        keep = block != b
        if keep.any():
            trials.append(evaluate(*[v[keep] for v in args[:6]], *args[6:])[0])
    output = []
    for step in full:
        for field in STATS:
            def derive(d):
                if step == MAIN:
                    return d[MAIN][field]
                return d[MAIN][field]-d[step][field]
            point = derive(full)
            vals = np.array([derive(t) for t in trials if step in t])
            row = dict(step=step, measure=field, estimate=point, attempted=len(touched),
                       supported=len(vals), positive=int((vals>0).sum()), negative=int((vals<0).sum()))
            if len(vals):
                row.update(minimum=vals.min(), maximum=vals.max(), reversals=int((vals*point<0).sum()))
            output.append(row)
    return output


def run():
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    from analysis.v5.part2_disjunct_local_frequency_redistribution import core, membership, grid_lookup
    native, primary, wide = r.read_cohort()
    assert len(wide) == 52706
    idx = wide.obs_id.isin(primary.obs_id).to_numpy()
    assert np.array_equal(wide.obs_id.values[idx], primary.obs_id.values)
    a, b = r.regions(primary), r.regions(wide)
    scaled = U.F.zscale(native[r.AXES].to_numpy(float), wide[r.AXES].to_numpy(float))
    x, y, _ = U.pca3(*scaled)
    data = dict(support=[], components=[], omissions=[])
    for mode in ('record', 'observer'):
        w = r.groupweights(native.user_id.values, mode)
        origin, mask, mass = core(U, x, w, .95)
        np.testing.assert_allclose(w@membership(x, origin, mask), mass, atol=m.EPS)
        for assignment, prob in [('soft', membership(y, origin, mask)),
                                 ('hard_grid', grid_lookup(y, origin, mask).astype(float))]:
            for reg, number in [(r.SA, 3), (r.NA, 1)]:
                original = a == number
                linked = np.unique(b[idx][original])
                assert len(linked) == 1
                for sample, frame, mem in [('S2', primary.loc[original], prob[idx][original]),
                                            ('chroma', wide.loc[b == linked[0]], prob[b == linked[0]])]:
                    dates = pd.to_datetime(frame.observed_on, format='mixed', errors='coerce', utc=True)
                    ok = dates.notna().values
                    assert ok.all()
                    month = dates.dt.month.to_numpy(int)
                    block = r.grid(frame.latitude.values, frame.longitude.values, 5)
                    for deg in (1, 5):
                        case = dict(sample=sample, region=reg, degrees=deg, mode=mode, assignment=assignment)
                        cell = r.grid(frame.latitude.values, frame.longitude.values, deg)
                        args = [frame.x.to_numpy(), frame.user_id.to_numpy(), cell, month, mem, block,
                                mode, reg==r.SA and deg==1 and assignment=='soft']
                        full, on, shared = evaluate(*args)
                        # Compare with the previous implementation before reporting any partition.
                        old, values, old_on = m.estimate(*args[:5], mode, 0., 1.)
                        assert bool(full) == (old['status']=='paired')
                        np.testing.assert_allclose(old['joint_mass'], shared, atol=1.e-9)
                        data['support'].append(dict(**case, available=int(bool(full)), shared=shared, n=len(frame)))
                        if not full:
                            continue
                        assert np.array_equal(on, old_on)
                        if args[-1]:
                            path, _ = m.spatial_path(*args[:3], block, month, mem, mode, 0., 1.)
                            values['fine_records'] = path['fine_records']
                        for key, row in full.items():
                            v = values[key]
                            np.testing.assert_allclose([row['inside_total'],row['outside_total'],row['variance_pct']],
                                                       [v['inside_var'],v['outside_var'],v['variance_pct']], atol=1.e-8)
                            data['components'].append(dict(**case, step=key, **row))
                        data['omissions'].extend(dict(**case, **q) for q in sensitivity(args, full, on))
            print('Completed', mode, assignment, flush=True)
    OUT.mkdir(parents=True, exist_ok=False)
    r.save(data, OUT)
    receipt = dict(native=len(native), introduced=len(primary), introduced_chroma=len(wide),
                   aggregate_only=True, min_shared=m.LIMIT, local_ess=5, total_ess=20,
                   rows={k:len(v) for k,v in data.items()})
    (OUT/'receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    validate()


def validate():
    assert {p.name for p in OUT.iterdir()} == {'support.csv','components.csv','omissions.csv','receipt.json'}
    s, d, o = [pd.read_csv(OUT/(f+'.csv')) for f in ['support','components','omissions']]
    allowed = dict(region={r.SA,r.NA}, sample={'S2','chroma'}, mode={'record','observer'},
                   assignment={'soft','hard_grid'}, step={MAIN,'fine_records','before_month'}, measure=set(STATS))
    for df in (s,d,o):
        assert not set(df) & {'obs_id','user_id','latitude','longitude','cell','month','siteid','cell_id'}
        for k in df.select_dtypes(exclude='number'):
            assert k in allowed and set(df[k]) <= allowed[k]
    assert len(s)==32 and not s.duplicated(m.KEY).any() and s.available.sum()==20
    assert len(d)==44 and not d.duplicated(KEY).any() and len(o)==len(d)*len(STATS)
    assert not o.duplicated(KEY+['measure']).any() and (o.attempted>=o.supported).all()
    assert np.isfinite(d.select_dtypes(include='number')).all().all()
    np.testing.assert_allclose(d.within_pp+d.months_pp+d.places_pp,d.variance_pct,atol=1.e-7)
    assert d.loc[d.step==MAIN,'mass_gap'].max() < 1.e-8
    assert d.loc[d.assignment=='hard_grid','same_photo_mass'].max()==0
    anchor = d[(d.region==r.SA)&(d['sample']=='S2')&(d['mode']=='record')&
               (d.assignment=='soft')&(d.degrees==1)].set_index('step')
    np.testing.assert_allclose(anchor.loc[['fine_records',MAIN],'variance_pct'],
                               [-7.07948917696,-2.80695831081],atol=1.e-7)
    print('PASS matched contrasts, support, empirical variance partition and export audit')


def self_test():
    g, h, f, rep = np.indices((4,3,2,10)).reshape(4,-1)
    u = np.arange(len(g))//2
    x = 30+3*g+2*h+(-1.)**rep
    prob = .9-.8*f
    rows, _, _ = evaluate(x, u, g, h+1, prob, g//2, 'record', True)
    a = rows[MAIN]
    np.testing.assert_allclose([a['inside_within'],a['inside_months'],a['inside_places']],
                               [1, 8/3, 11.25],atol=1.e-9)
    np.testing.assert_allclose([a['variance_pct'],a['cross_pct']],0.,atol=1.e-8)
    # Independent pair enumeration for unequal weights with repeated users.
    rng = np.random.default_rng(814)
    for _ in range(10):
        y = rng.normal(size=24)
        w = rng.random(24)
        w /= w.sum()
        k = rng.integers(0,6,len(w))
        pairs = w[:,None]*w[None,:]*(k[:,None]!=k[None,:])
        expected = (pairs*(y[:,None]-y[None,:])**2).sum()/pairs.sum()/2
        v = np.array([w@((y-w@y)**2)])
        np.testing.assert_allclose(different(y,w,np.zeros_like(k),k,v), expected, atol=1.e-9)
    # One deliberately narrower band, exactly the same inter-cell and month differences.
    y = x+(-1.)**rep*(1-f)
    c = evaluate(y, u, g, h+1, 1.-f, g//2, 'record', True)[0][MAIN]
    np.testing.assert_allclose([c['within_pct'], c['cross_pct'], c['months_pp'], c['places_pp']],
                               [-75.,-75.,0.,0.],atol=1.e-8)
    print('PASS controlled variance components and distinct-observer pair enumeration')


if __name__ == '__main__':
    if '--self-test' in sys.argv:
        self_test()
    elif '--validate' in sys.argv:
        validate()
    else:
        run()
