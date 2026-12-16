"""Does matching the observation month change the R4 corolla chroma contrast?

The before/after comparison fixes the supported photographs and the spatial
weights. The reference distribution is always native S2. Only aggregates leave
the runner. A calendar month is an observation date, not a flowering stage.
"""
from pathlib import Path
import sys
import json

import numpy as np
import pandas as pd

from analysis.v5 import part2_r4_chroma_influence as r

OUT = Path("work/submission/part2_r4_month")
EPS = 1e-8
LEVELS = ("spatial", "fixed_place", "before_month", "matched_month")
KEY = ["region", "sample", "mode", "degrees", "assignment"]
LIMIT = 0.10


def distribution(u, group, arms):
    """Match two bands on shared support with >=5 effective photos and users per side."""
    labels, g = np.unique(group, return_inverse=True)
    pair, i = np.unique(g.astype(np.int64)*(len(g)+1)+u, return_inverse=True)
    pc = pair//(len(g)+1)
    masses = np.array([np.bincount(g, weights=w) for w in arms])
    eligible = (masses > 0).all(axis=0)
    for w, m in zip(arms, masses):
        counts = np.bincount(i, weights=w)
        ss_user = np.bincount(pc, weights=counts**2, minlength=len(m))
        ss_row = np.bincount(g, weights=w**2)
        eligible &= (m**2 >= (5-EPS)*ss_user) & (m**2 >= (5-EPS)*ss_row)
    mass = np.min(masses, axis=0)*eligible
    total = mass.sum()
    out = dict(eligible=int(eligible.sum()), shared=float(total), supported=False)
    if total < LIMIT-EPS:
        return out, None
    weights = mass/total
    ratio = np.divide(weights, masses, out=np.zeros_like(masses), where=masses > 0)
    result = arms*ratio[:, g]
    for w in result:
        np.testing.assert_allclose(np.bincount(g, weights=w), weights, atol=1e-10)
    if good(result, u):
        out['supported'] = True
        return out, result
    return out, None


def good(weights, u):
    return all(min(r.ess(w), r.ess(np.bincount(u, weights=w))) >= 20-EPS for w in weights)


def fix_cells(weights, mask, g, target):
    """Keep conditional weights across observed months in each band."""
    a = weights*mask
    m = np.array([np.bincount(g, weights=w) for w in a])
    assert (m[:, target > 0] > 0).all()
    ratio = np.divide(target, m, out=np.zeros_like(m), where=m > 0)
    return a*ratio[:, g]


def describe(x, u, g, j, weights, lo, hi):
    positive = weights.sum(axis=0) > 0
    mu = weights@x
    var = np.sum(weights*(x-mu[:, None])**2, axis=1)
    assert np.all(var > 0)
    high = 100*(weights@(x > hi))
    middle = 100*(weights@((x >= lo) & (x <= hi)))
    m = np.array([np.bincount(j, weights=w) for w in weights])
    return dict(records=int(positive.sum()), observers=len(np.unique(u[positive])),
                places=len(np.unique(g[positive])), place_months=len(np.unique(j[positive])),
                min_record_ess=min(r.ess(w) for w in weights),
                min_observer_ess=min(r.ess(np.bincount(u, weights=w)) for w in weights),
                within_place_month_gap_pp=50*np.abs(m[0]-m[1]).sum(),
                same_photo_mass=np.minimum(*weights).sum(),
                inside_mean=mu[0], outside_mean=mu[1], inside_var=var[0], outside_var=var[1],
                variance_pct=100*(var[1]/var[0]-1), high_pp=high[1]-high[0],
                middle_pp=middle[1]-middle[0], high_inside=high[0], high_outside=high[1])


def estimate(x, users, cell, month, membership, mode, lo, hi):
    """Use the same region-wide denominator before all completeness filters."""
    u = np.unique(users, return_inverse=True)[1]
    g = np.unique(cell, return_inverse=True)[1]
    j = g*13 + month
    w = r.groupweights(u, mode)
    raw = w*np.stack([membership, 1-membership])
    if np.min(raw.sum(axis=1)) < .05-EPS or not good(raw, u):
        return dict(status="region_support"), {}, None
    arms = raw/raw.sum(axis=1, keepdims=True)
    geo, aw = distribution(u, g, arms)
    joint, cw = distribution(u, j, arms)
    status = dict(status='joint_support', geo_eligible=geo['eligible'], geo_mass=geo['shared'],
                  joint_eligible=joint['eligible'], joint_mass=joint['shared'])
    rows = {}
    if aw is not None:
        rows['spatial'] = describe(x, u, g, j, aw, lo, hi)
    if cw is None:
        return status, rows, None
    target = np.bincount(g, weights=cw[0])
    active = cw.sum(axis=0) > 0
    # A month-specific stratum can qualify in a cell that fails a pooled ESS screen.
    # Never drop such cells from the exact reproduction of joint support.
    selected = fix_cells(arms, active, g, target)
    all_months = fix_cells(arms, target[g] > 0, g, target)
    mult = np.bincount(np.unique(j[active])//13, minlength=len(target)) > 1
    status.update(multi_month_places=int(mult.sum()), multi_month_mass=float(target[mult].sum()))
    assert np.array_equal(selected > 0, cw > 0)
    for name, array in [('fixed_place', all_months), ('before_month', selected), ('matched_month', cw)]:
        for v in array:
            np.testing.assert_allclose(np.bincount(g, weights=v), target, rtol=0, atol=1e-10)
        if good(array, u):
            rows[name] = describe(x, u, g, j, array, lo, hi)
    assert rows['matched_month']['within_place_month_gap_pp'] < EPS
    status['status'] = 'paired' if 'before_month' in rows else 'pre_support'
    return status, rows, active


def check_replay(case, status, rows, n):
    """Check published S2 anchor values for spatial and month-matched estimates."""
    if case['assignment'] != 'soft' or case['sample'] != 'S2':
        return
    reg, mode, deg = [case[k] for k in ('region', 'mode', 'degrees')]
    a = rows['spatial']
    ref = r.BENCHMARK[reg, mode, deg]
    np.testing.assert_allclose([n, a['places'], a['variance_pct'], a['high_pp']], ref[:4],
                               rtol=0, atol=1e-6)
    if deg != 1:
        return
    if reg == r.NA:
        old = (808, .0876060092399) if mode == 'record' else (745, .0947277249572)
        assert 'matched_month' not in rows
        np.testing.assert_allclose([status['joint_eligible'], status['joint_mass']], old, atol=1e-8)
    else:
        b = rows['matched_month']
        expected = ((51, .233992138238, -2.80695831081, -1.4654514232, 1.4540997629)
                    if mode == 'record' else
                    (39, .244390106339, -4.40531868784, -3.3252487731, 3.2364452454))
        np.testing.assert_allclose([status['joint_eligible'], status['joint_mass'],
                                    b['variance_pct'], b['high_pp'], b['middle_pp']],
                                   expected, atol=1e-6, rtol=0)


def influence(case, args, block, active, rows):
    """Omit whole 5-degree blocks from the original region, then repeat all weighting."""
    results = []
    estimates = []
    touched = np.unique(block[active])
    for k in touched:
        keep = block != k
        if not keep.any():
            continue
        partial = [x[keep] for x in args[:5]]+args[5:]
        status, b, _ = estimate(*partial)
        if status['status'] == 'paired':
            estimates.append(b)
    for field in ('variance_pct', 'high_pp', 'middle_pp'):
        for name in ('matched_month', 'change'):
            def value(b):
                y = b['matched_month'][field]
                return y if name == 'matched_month' else y-b['before_month'][field]
            v = np.array([value(b) for b in estimates])
            row = dict(**case, outcome=field, test=name, estimate=value(rows),
                       attempted=len(touched), supported=len(v), unsupported=len(touched)-len(v))
            if len(v):
                row.update(minimum=v.min(), maximum=v.max(), positive=int((v > 0).sum()),
                           negative=int((v < 0).sum()), reversals=int((v*value(rows) < 0).sum()))
            results.append(row)
    return results


def spatial_path(x, users, cell, block, month, mem, mode, lo, hi):
    """Carry the fine grid's monthly totals back to its parent five-degree cells.

    Once totals are fixed, restrict the records before rebalancing fine geography.
    The path is descriptive. The intermediate steps are counterfactual weights.
    """
    u = np.unique(users, return_inverse=True)[1]
    g = np.unique(cell, return_inverse=True)[1]
    z = np.unique(block, return_inverse=True)[1]
    assert np.unique(np.stack([g, z]), axis=1).shape[1] == len(np.unique(g))
    fine = g*13 + month
    coarse = z*13 + month
    w = r.groupweights(u, mode)
    arms = np.stack([w*mem, w*(1-mem)])
    if np.min(arms.sum(axis=1)) < .05-EPS or not good(arms, u):
        return {}, None
    arms /= arms.sum(axis=1, keepdims=True)
    _, a = distribution(u, coarse, arms)
    _, d = distribution(u, fine, arms)
    if a is None or d is None:
        return {}, None
    target = np.bincount(coarse, weights=d[0])
    original = np.bincount(coarse, weights=a[0], minlength=len(target))
    fine_support = d.sum(axis=0) > 0
    shared = (target > 0) & (original > 0)
    diagnostic = dict(common_parent_months=int(shared.sum()),
                      coarse_mass_shared=original[shared].sum(),
                      fine_mass_shared=target[shared].sum())
    # Hold coarse-place by month targets constant throughout b -> c -> d.
    b = fix_cells(arms, target[coarse] > 0, coarse, target)
    c = fix_cells(arms, fine_support, coarse, target)
    assert np.array_equal(c > 0, d > 0)
    assert np.array_equal((c+d).sum(axis=0) > 0, fine_support)
    for weights in (b, c, d):
        for v in weights:
            np.testing.assert_allclose(np.bincount(coarse, weights=v), target, atol=1e-10)
    result = {}
    for label, weights in [('coarse', a), ('parent_mix', b), ('fine_records', c), ('fine_match', d)]:
        if not good(weights, u):
            continue
        values = describe(x, u, g, fine, weights, lo, hi)
        values['fine_composition_gap_pp'] = values.pop('within_place_month_gap_pp')
        pos = weights.sum(axis=0) > 0
        values['parent_cells'] = len(np.unique(z[pos]))
        values['parent_months'] = len(np.unique(coarse[pos]))
        values.update(diagnostic)
        result[label] = values
    assert result['fine_match']['fine_composition_gap_pp'] < EPS
    return result, fine_support


def spatial_omissions(args):
    full, active = spatial_path(*args)
    if len(full) != 4:
        return full, []
    block = args[3]
    trials = np.unique(block[active])
    values = []
    for b in trials:
        keep = block != b
        if not keep.any():
            continue
        partial = [x[keep] for x in args[:6]]+args[6:]
        sub, _ = spatial_path(*partial)
        if len(sub) == 4:
            values.append(sub)
    output = []
    for field in ('variance_pct','high_pp','middle_pp'):
        for first, last in [('coarse','fine_match'), ('coarse','fine_records'), ('fine_records','fine_match')]:
            changes = np.array([z[last][field]-z[first][field] for z in values])
            point = full[last][field]-full[first][field]
            row = dict(outcome=field, first=first, last=last, change=point, attempted=len(trials),
                       supported=len(values), unsupported=len(trials)-len(values))
            if len(values):
                row.update(minimum=changes.min(), maximum=changes.max(),
                           reversals=int((point*changes < 0).sum()))
            output.append(row)
    return full, output


def run():
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    from analysis.v5.part2_disjunct_local_frequency_redistribution import core, membership, grid_lookup
    native, primary, wide = r.read_cohort()
    assert len(wide) == 52706
    lo, hi = native.x.quantile([.2, .8])
    idx = wide.obs_id.isin(primary.obs_id).to_numpy()
    assert np.array_equal(wide.obs_id.values[idx], primary.obs_id.values)
    a, b = r.regions(primary), r.regions(wide)
    scaled = U.F.zscale(native[r.AXES].to_numpy(float), wide[r.AXES].to_numpy(float))
    x, y, _ = U.pca3(*scaled)
    data = dict(support=[], stages=[], sensitivity=[], geography=[], geography_omit=[])
    for mode in ('record', 'observer'):
        w = r.groupweights(native.user_id.values, mode)
        origin, mask, mass = core(U, x, w, .95)
        np.testing.assert_allclose(w@membership(x, origin, mask), mass, atol=EPS)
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
                    if sample == 'S2':
                        assert ok.all()
                    month = dates.loc[ok].dt.month.to_numpy(int)
                    frame = frame.loc[ok]
                    block = r.grid(frame.latitude.values, frame.longitude.values, 5)
                    for deg in (1, 5):
                        case = dict(sample=sample, region=reg, degrees=deg, mode=mode, assignment=assignment)
                        cell = r.grid(frame.latitude.values, frame.longitude.values, deg)
                        args = [frame.x.to_numpy(), frame.user_id.to_numpy(), cell, month, mem[ok], mode, lo, hi]
                        if reg == r.SA and assignment == 'soft' and deg == 1:
                            nested, omitted = spatial_omissions(args[:3]+[block]+args[3:])
                            common = dict(sample=sample, region=reg, mode=mode, assignment=assignment)
                            data['geography'].extend(dict(**common, step=k, **row) for k, row in nested.items())
                            data['geography_omit'].extend(dict(**common, **row) for row in omitted)
                        status, rows, active = estimate(*args)
                        check_replay(case, status, rows, len(frame))
                        data['support'].append(dict(**case, region_n=len(mem), missing_date=int((~ok).sum()), **status))
                        data['stages'].extend(dict(**case, step=key, **rec) for key, rec in rows.items())
                        if status['status'] == 'paired':
                            data['sensitivity'].extend(influence(case, args, block, active, rows))
            print('Completed', mode, assignment, flush=True)
    OUT.mkdir(parents=True, exist_ok=False)
    r.save(data, OUT)
    receipt = dict(source=161089, native=len(native), introduced=len(primary), introduced_chroma=len(wide),
                   aggregate_only=True, thresholds=dict(min_shared=LIMIT, local_ess=5, total_ess=20),
                   rows={k: len(v) for k, v in data.items()})
    (OUT/'receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    validate()


def validate():
    assert {p.name for p in OUT.iterdir()} == {'stages.csv', 'support.csv', 'sensitivity.csv', 'geography.csv', 'geography_omit.csv', 'receipt.json'}
    allowed = dict(region={r.NA, r.SA}, sample={'S2','chroma'}, mode={'record','observer'},
                   assignment={'hard_grid','soft'}, step=set(LEVELS), outcome={'variance_pct','middle_pp','high_pp'},
                   test={'matched_month','change'}, status={'paired','pre_support','joint_support','region_support'})
    tables = {}
    paths = {'coarse','parent_mix','fine_records','fine_match'}
    allowed['step'] = allowed['step'] | paths
    allowed['first'] = paths
    allowed['last'] = paths
    for name in ('support','stages','sensitivity','geography','geography_omit'):
        df = pd.read_csv(OUT/(name+'.csv'))
        for col in df.select_dtypes(exclude='number'):
            assert col in allowed and set(df[col]) <= allowed[col]
        assert not set(df) & {'user_id','latitude','longitude','obs_id','cell_id','cell','month','siteid'}
        tables[name] = df
    s, d, z = (tables[k] for k in ('support', 'stages', 'sensitivity'))
    assert len(s) == 32 and not s.duplicated(KEY).any() and not d.duplicated(KEY+['step']).any()
    assert (z.supported+z.unsupported == z.attempted).all()
    np.testing.assert_allclose(d.variance_pct, 100*(d.outside_var/d.inside_var-1), atol=1e-7)
    assert (d.loc[d.assignment == 'hard_grid', 'same_photo_mass'] < EPS).all()
    before = d[d.step == 'before_month'].set_index(KEY).sort_index()
    after = d[d.step == 'matched_month'].set_index(KEY).loc[before.index]
    assert len(before) == s.status.eq('paired').sum() and len(z) == len(before)*6
    for column in ('records','observers','places','place_months'):
        assert before[column].equals(after[column])
    geo = tables['geography']
    for (sample, mode), df in geo.groupby(['sample','mode']):
        subset = d[(d['sample']==sample) & (d['mode']==mode) & (d.assignment=='soft') &
                   (d.region==r.SA) & (d.step=='matched_month')].set_index('degrees')
        path = df.set_index('step')
        for label, deg in [('coarse',5),('fine_match',1)]:
            for field in ('records','observers','variance_pct','high_pp','middle_pp'):
                np.testing.assert_allclose(path.at[label, field], subset.at[deg, field], atol=1.e-8)
        if 'fine_records' in path.index:
            for field in ('records','observers','places','place_months'):
                assert path.at['fine_records',field] == path.at['fine_match',field]
    print('PASS original study, paired coverage, scope and aggregate checks')


def self_test():
    # Identical within-month means and variances. Shift only the observation months.
    cell = np.repeat([0, 1, 2], 120)
    month = np.tile(np.repeat([3, 7], 60), 3)
    u = np.arange(len(cell))
    x = (month == 7)*10 + np.tile(np.arange(3), 120)
    prob = np.tile(np.r_[np.ones(48),np.zeros(12),np.ones(18),np.zeros(42)], 3)
    for mode in ('record', 'observer'):
        for p in (prob, .8*prob+.1):
            status, rows, _ = estimate(x, u, cell, month, p, mode, 0, 8)
            assert status['status'] == 'paired'
            assert abs(rows['before_month']['high_pp']) > 20
            assert abs(rows['matched_month']['high_pp']) < EPS
            assert abs(rows['matched_month']['variance_pct']) < EPS
            assert rows['matched_month']['within_place_month_gap_pp'] < EPS
            assert rows['before_month']['within_place_month_gap_pp'] > 20
            assert estimate(x, u, cell, np.arange(len(cell))%12+1, p, mode, 0, 8)[0]['status'] in ('paired','joint_support')
            assert estimate(x, u, cell, month, np.ones(len(p)), mode, 0, 8)[0]['status']=='region_support'
    # With identical parent and fine boundaries the two estimates coincide.
    exact, _ = spatial_path(x, u, cell, cell, month, prob, 'record', 0, 8)
    assert len(exact) == 4
    np.testing.assert_allclose([v['variance_pct'] for v in exact.values()], exact['fine_match']['variance_pct'], atol=EPS)
    # A deliberately different mixture across subcells is removed by fine matching.
    mix, summary = spatial_omissions([np.tile(np.arange(3),120)+cell*5, u, cell, cell//2, month,
                                      np.clip(prob*.4 + cell*.2+.1,0,1), 'record', 0, 8])
    assert len(mix)==4 and len(summary)==9
    assert mix['fine_records']['fine_composition_gap_pp'] > 0
    assert abs(mix['fine_match']['variance_pct']) < EPS
    print('PASS observed timing mixture and support tests')


if __name__ == '__main__':
    if '--self-test' in sys.argv:
        self_test()
    elif '--validate' in sys.argv:
        validate()
    else:
        run()
