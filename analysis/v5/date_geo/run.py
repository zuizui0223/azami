"""Paired prediction across regions, densely sampled blocks and matched geography."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from ..date_chroma.analyze import (SP, S, Y, B, addvars, losses, scores, totals,
                                    runmodel, rng, ci, diffs)
from ..date_chroma.source import load_frame

OUT = Path('date_geo_aggregates')
REPEATS = 19
MAIN = 'analog'
MODELS = [MAIN, 'ridge', 'beyond_lat_year']


def regions(x, state):
    """The focal division is North America in introduced and Europe in native ranges."""
    r = x.tdwg1.astype(int)
    yield 'all', np.ones(len(x), dtype=bool)
    main = 7 if state == 'introduced' else 1
    yield f'outside_{main}', (r != main).to_numpy()
    for i in sorted(r.unique()):
        yield f'tdwg_{i}', (r == i).to_numpy()


def eligible(x):
    return len(x) >= 40 and x.block.nunique() >= 5


def block_losses(f, pr):
    raw = losses(f[Y].to_numpy(float), pr[:, 0], pr[:, 1])
    blocks, inv, n = np.unique(f.block, return_inverse=True, return_counts=True)
    return blocks, n, totals(raw, inv.reshape(-1))


def weighted(n, sums):
    return [('records', sums), ('blocks', sums / n[:, None])]


def point(values):
    m = values.sum(axis=0)
    if (m[:2] <= 0).any():
        raise ValueError('No response variation')
    return scores(m)


def summary(tab, tag, f, pr, trim=False, shared=None):
    blocks, n, sums = block_losses(f, pr)
    use = {'all': np.ones(len(n), dtype=bool)}
    if trim:
        order = np.lexsort((blocks, -n))
        cutoff = n[order[int(np.ceil(len(n) * .1)) - 1]]
        use.update(min5=n >= 5, min20=n >= 20, min50=n >= 50,
                   omit_densest_decile=n < cutoff)
    if shared is not None:
        for threshold, common in shared.items():
            use[f'common_min{threshold}'] = np.isin(blocks, common)
    for selection, ix in use.items():
        a, b = n[ix], sums[ix]
        if len(a) < 5 or a.sum() < 40:
            continue
        # Re-use identical block draws across weights, responses, models and, for
        # shared blocks, the two species in their common sorted block order.
        w = rng('region', tag['cohort'], tag['region'], selection, len(a)).multinomial(
            len(a), np.full(len(a), 1 / len(a)), size=B)
        for method, values in weighted(a, b):
            est = point(values)
            draws = w @ values
            assert (draws[:, :2] > 0).all()
            lo, hi = ci(scores(draws))
            deletion = scores(values.sum(0) - values)
            row = dict(**tag, selection=selection, weight=method, n=a.sum(), blocks=len(a),
                       max_block_n=a.max(), effective_blocks=a.sum()**2 / (a @ a),
                       min_delete=deletion[:, 2].min(), max_delete=deletion[:, 2].max())
            for j, k in enumerate(S):
                row.update({k: est[j], k + '_lo': lo[j], k + '_hi': hi[j]})
            for k, v in zip(['date0', 'C0', 'date1', 'C1'], values.sum(0)):
                row[k] = v / (a.sum() if method == 'records' else len(a))
            tab['scores'].append(row)


def decompose(tab, tag, f, pr):
    """Attribute the global gain gap using common denominators for all components."""
    y = f[Y].to_numpy(float)
    residual = np.stack([y - pr[:, 0], y - pr[:, 1]], axis=1)
    def ss(z, w):
        s = np.einsum('i,ijk,ijk->jk', w, z, z)
        return np.column_stack((s[:, :2].sum(1), s[:, 2]))
    freq = f.groupby('block').block.transform('size').to_numpy()
    reg = f.tdwg1.astype(int).to_numpy()
    for method, weight in [('records', np.ones(len(f))), ('blocks', 1. / freq)]:
        total = ss(residual, weight)
        for scale, groups in [('tdwg', reg), ('tdwg_fold', reg * 3 + f.fold.to_numpy())]:
            means = np.empty_like(residual)
            for label in np.unique(groups):
                ix = groups == label
                means[ix] = np.average(residual[ix], axis=0, weights=weight[ix])
            loc, mu = ss(residual - means, weight), ss(means, weight)
            np.testing.assert_allclose(loc + mu, total, rtol=1e-9, atol=1e-9)
            for part, val in [('total', total), ('within', loc), ('mean', mu)]:
                effect = 100 * (val[0] - val[1]) / total[0]
                tab['decomposition'].append(dict(**tag, weight=method, grouping=scale,
                    component=part, timing=effect[0], chroma=effect[1], gap=effect[0]-effect[1]))
        # The signed contributions sum to the original score. This partition
        # retains all observations, including the small secondary continents.
        main = 7 if tag['state']=='introduced' else 1
        for mode, ix in [('central', reg == main), ('other', reg != main)]:
            if ix.sum() < 40:
                continue
            loss = ss(residual[ix], weight[ix])
            impact = 100 * (loss[0] - loss[1]) / total[0]
            tab['contribution'].append(dict(**tag, weight=method, part=mode,
                n=ix.sum(), mass=weight[ix].sum()/weight.sum(),
                timing=impact[0], chroma=impact[1], gap=impact[0]-impact[1]))


def native_taxa(tab, x, cohort):
    names = set(x.loc[x.taxon_name.isin(SP), 'accepted_key'])
    for key, g in x[x.native_primary].groupby('accepted_key'):
        if not eligible(g) or g.fold.nunique() != 3:
            continue
        run = runmodel(g)
        if run is None:
            continue
        f, preds, _ = run
        for model in MODELS:
            _, n, sums = block_losses(f, preds[model])
            for method, vals in weighted(n, sums):
                tab['taxa'].append(dict(cohort=cohort, key=int(key), focal=key in names,
                    model=model, weight=method, blocks=len(n), n=n.sum(),
                    **dict(zip(S, point(vals)))))


def rerun(g, index):
    if index == 0:
        if g.fold.nunique() != 3:
            return None
    else:
        # A permutation of the occupied blocks, allocated in a round-robin order.
        blocks = rng('region-balanced', index).permutation(np.unique(g.block))
        folds = dict(zip(blocks, np.arange(len(blocks)) % 3))
        g = g.assign(fold=g.block.map(folds))
    return runmodel(g)


def region_test(tab, tag, g, res, repeats):
    for index in range(repeats + 1):
        z = res if index == 0 else rerun(g, index)
        if z is None:
            tab['support'].append(dict(**tag, n=len(g), blocks=g.block.nunique(),
                split=index, status='incomplete' if index==0 and g.fold.nunique()!=3 else 'thin_train'))
            continue
        f, pred, meta = z
        tab['support'].append(dict(**tag, n=len(g), blocks=g.block.nunique(), split=index,
                                  status='ok', min_train=meta[:, 0].min()))
        for model in MODELS:
            if index == 0:
                common = shared_regions(g, tag)
                summary(tab, dict(**tag, model=model), f, pred[model],
                        trim=tag['region'] in ('all','tdwg_7'), shared=common)
            _, n, sums = block_losses(f, pred[model])
            for method, vals in weighted(n, sums):
                tab['splits'].append(dict(**tag, model=model, split=index, weight=method,
                    **dict(zip(S, point(vals)))))


def shared_regions(g, tag):
    if tag['region'] != 'tdwg_7' or tag['state'] != 'introduced':
        return None
    return g.attrs['common_blocks']


def transfer(tab, g, cohort, species):
    """One native model, fixed for all geographic evaluations."""
    f, preds, _ = runmodel(g[g.native_primary], g[~g.native_primary])
    for region, ix in regions(f, 'introduced'):
        h = f[ix]
        if not eligible(h):
            continue
        for model in (MAIN, 'ridge'):
            pp = preds[model][ix]
            tag = dict(cohort=cohort, species=species, state='introduced',
                       fit='native_transfer', region=region, model=model)
            summary(tab, tag, h, pp)
            y = h[Y].to_numpy(float)
            assert np.allclose(pp[:, 0], pp[0, 0])
            arr = np.column_stack([y, pp[:, 0], pp[:, 1]])
            _, inv, n = np.unique(h.block, return_inverse=True, return_counts=True)
            sums = totals(arr, inv.reshape(-1))
            w = rng('transfer', cohort, species, region).multinomial(len(n), np.full(len(n),1/len(n)),size=B)
            for method, v in weighted(n, sums):
                means = v.sum(0) / (n.sum() if method == 'records' else len(n))
                estimates = diffs(means)
                draws = (w @ v) / ((w @ n)[:, None] if method == 'records' else len(n))
                lo, hi = ci(diffs(draws))
                row = dict(**tag, n=len(h), blocks=len(n), weight=method)
                for j, key in enumerate(['days_obs','days_pred','days_resid','C_obs','C_pred','C_resid']):
                    row.update({key:estimates[j], key+'_lo':lo[j], key+'_hi':hi[j]})
                tab['shifts'].append(row)


def analyse(frame, destination, repeats=REPEATS):
    tab = {k:[] for k in ['taxa','scores','splits','decomposition','contribution','support','shifts']}
    assert frame.tdwg1.notna().all() and frame.obs_id.is_unique
    for cohort, base in [('joint',frame[frame.joint_valid]), ('color',frame)]:
        x = addvars(base)
        native_taxa(tab, x, cohort)
        na = x[(~x.native_primary) & (x.tdwg1==7) & x.taxon_name.isin(SP)]
        counts = na.groupby(['block','taxon_name']).size().unstack(fill_value=0).min(axis=1)
        common = {k:counts.index[counts >= k].tolist() for k in (1, 5, 20)}
        for species in SP:
            print(cohort, species, flush=True)
            g = x[x.taxon_name == species]
            transfer(tab, g, cohort, species)
            for state, native in [('introduced',False), ('native',True)]:
                d = g[g.native_primary == native]
                tag = dict(cohort=cohort, species=species, state=state)
                run = rerun(d, 0)
                f, pred, _ = run
                for model in MODELS:
                    decompose(tab, dict(**tag,model=model), f, pred[model])
                for region, ix in regions(d, state):
                    h = d.loc[ix].copy()
                    if not eligible(h):
                        tab['support'].append(dict(**tag, region=region, fit='local', split=-1,
                            n=len(h), blocks=h.block.nunique(), status='small'))
                        continue
                    if region != 'all':
                        ix2 = dict(regions(f, state))[region]
                        assert set(h.obs_id)==set(f.loc[ix2, 'obs_id'])
                        for model in MODELS:
                            summary(tab, dict(**tag, fit='pooled', region=region, model=model),
                                    f[ix2],pred[model][ix2])
                    if region=='tdwg_7' and not native:
                        h.attrs['common_blocks'] = common
                    nr = repeats if not native and cohort=='joint' else 0
                    region_test(tab, dict(**tag, region=region, fit='local'), h,
                                run if region=='all' else rerun(h,0), nr)
    destination.mkdir(exist_ok=True,parents=True)
    for name, rows in tab.items():
        a = pd.DataFrame(rows)
        assert len(a) and {'obs_id','latitude','longitude','observed_on','date','user_id','block'}.isdisjoint(a.columns)
        if 'gap' in a:
            assert np.isfinite(a[S]).all().all()
            np.testing.assert_allclose(a.gap, a.timing-a.chroma, atol=1e-8)
        a.to_csv(destination/(name+'.csv'),index=False,float_format='%.14g')
    return {k:pd.DataFrame(v) for k,v in tab.items()}


def main():
    x, receipt = load_frame()
    for var in ('AZAMI_METADATA_KEY','AZAMI_MEASUREMENTS_KEY'):
        os.environ.pop(var, None)
    tab = analyse(x, OUT)
    a = tab['scores'].query("cohort=='joint' & fit=='local' & selection=='all' & region=='all' & model=='analog' & weight=='records'")
    assert len(a)==4 and a.n.sum()==receipt['part2_dated']
    b = tab['taxa'].query("cohort=='joint' & model=='analog' & weight=='records'")
    assert len(b)==37 and b.n.sum()==142122
    receipt.update(commit=os.environ['GITHUB_SHA'], status='COMPLETE', repeats=REPEATS, bootstrap=B,
        tables={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.glob('*.csv')})
    (OUT/'receipt.json').write_text(json.dumps(receipt, indent=2, default=int)+'\n')
    print(a[['species','state','n','gap']].to_string(index=False))


if __name__ == '__main__':
    main()
