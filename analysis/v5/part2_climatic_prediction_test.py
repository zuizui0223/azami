"""Observer-free, spatially held-out test of climatic phenotype prediction.

This is a new finite-data predictive estimand, not a replacement result for
the archived regional information test. Raw observations never leave memory.
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
from pathlib import Path
import time
import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import SplineTransformer
from scipy.special import expit

try:
    from . import part2_climatic_prediction_core as C
except ImportError:
    import part2_climatic_prediction_core as C

SPECIES = ('Cirsium arvense', 'Cirsium vulgare')
COUNTS = {'Cirsium arvense': (45875, 40577), 'Cirsium vulgare': (30560, 44077)}
BASE_SEED = 2026121431
FOLDS = 3
BLOCK_DEGREES = 5
K_NEIGHBORS = 512
MC_DRAWS = 256
BOOTSTRAPS = 399
MC_GUARD = 6.0
MIN_BLOCK_ESS = 8.0
MAX_BALANCE_SMD = .10
MAX_SINGLE_BLOCK_MASS = .10
PROBABILITY_FLOOR = 1e-8
TABLES = ('support', 'diagnostics', 'fold_scores', 'species', 'transfer',
          'bootstrap', 'calibration', 'numerical_check', 'learning_curve')
FORBIDDEN = {'obs_id', 'photo_id', 'user_id', 'observer_id', 'latitude', 'longitude',
             'observed_on', 'record_index', 'chroma', 'angle', 'outline', 'block_id'}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def seed(*parts):
    return int.from_bytes(hashlib.sha256('|'.join(map(str, (BASE_SEED, *parts))).encode()).digest()[:8], 'little')


def safe(value):
    if isinstance(value, dict):
        return {str(k): safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [safe(v) for v in value]
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else '+infinity' if value > 0 else '-infinity' if value < 0 else 'undefined'
    return value


def write_json(path, value):
    path.write_text(json.dumps(safe(value), ensure_ascii=False, indent=2, allow_nan=False)+'\n')


def ess(w):
    w = np.asarray(w, float)
    return float(w.sum()**2 / (w @ w))


def physical_blocks(frame):
    lat, lon = frame.latitude.to_numpy(float), frame.longitude.to_numpy(float)
    if not np.isfinite([lat, lon]).all() or (abs(lat) > 90).any() or (abs(lon) > 180).any():
        raise ValueError('Invalid coordinates')
    r = np.minimum(np.floor((lat+90)/BLOCK_DEGREES).astype(int), 35)
    c = np.floor(((lon+180) % 360)/BLOCK_DEGREES).astype(int)
    return r*72+c


def fixed_folds(blocks):
    return np.array([seed('spatial_fold', int(b)) % FOLDS for b in blocks], int)


def weighted_metric(values, domain, q, training):
    """One common metric, fitted on both domains' training portion only."""
    w = np.zeros(len(values))
    for arm in (0, 1):
        mask = training & (domain == arm)
        if not mask.any() or q[mask].sum() <= 0:
            raise ValueError('Empty domain in training metric')
        w[mask] = .5*q[mask]/q[mask].sum()
    mu = w @ values
    sd = np.sqrt(w @ ((values-mu)**2))
    if not np.isfinite(sd).all() or (sd <= 1e-10).any():
        raise ValueError('Nonvariable or invalid training metric')
    return (values-mu)/sd, mu, sd


def overlap_weights(climate, domain, blocks):
    """Equal-prior logistic overlap target; no outcome enters this fit."""
    prior = np.where(domain == 0, .5/(domain == 0).sum(), .5/(domain == 1).sum())
    mu = prior @ climate
    sd = np.sqrt(prior @ ((climate-mu)**2))
    if (sd <= 0).any() or not np.isfinite(climate).all():
        raise ValueError('Invalid climate inputs')
    x = (climate-mu)/sd
    spline = SplineTransformer(n_knots=5, degree=3, knots='quantile',
                               include_bias=False, extrapolation='linear')
    phi = spline.fit_transform(x)
    cross = np.column_stack([x[:, i]*x[:, j] for i in range(5) for j in range(i+1, 5)])
    feature = np.column_stack((x, phi, cross))
    fm = prior @ feature
    fs = np.sqrt(prior @ ((feature-fm)**2))
    usable = fs > 1e-10
    z = (feature[:, usable]-fm[usable])/fs[usable]
    model = LogisticRegression(C=1e6, class_weight='balanced', solver='lbfgs',
                               max_iter=3000, tol=1e-9, random_state=0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always', ConvergenceWarning)
        model.fit(z, domain)
    converged = not any(issubclass(w.category, ConvergenceWarning) for w in caught)
    def optimality(fitted):
        eta = z @ fitted.coef_[0] + fitted.intercept_[0]
        probability = expit(eta)
        residual = prior*(probability-domain)
        gradient = np.r_[z.T @ residual + fitted.coef_[0]/(1e6*len(domain)), residual.sum()]
        objective = prior @ (np.logaddexp(0, eta)-domain*eta) + (fitted.coef_[0] @ fitted.coef_[0])/(2e6*len(domain))
        return dict(objective=float(objective), maximum_gradient=float(np.max(np.abs(gradient))))
    initial_probability = model.predict_proba(z)[:, 1].copy()
    first_fit = dict(solver='lbfgs', iterations=int(model.n_iter_.max()), converged=converged,
                     warnings=[str(w.message) for w in caught], **optimality(model))
    optimizer_attempts = [first_fit]
    # Numerical repair only: continue the same convex L2 logistic objective.
    # Converged initial fits are retained exactly, including C. vulgare.
    if not converged:
        model.set_params(solver='newton-cholesky', warm_start=True, max_iter=3000)
        with warnings.catch_warnings(record=True) as refined_warnings:
            warnings.simplefilter('always')
            model.fit(z, domain)
        certificate = optimality(model)
        converged = (not any(issubclass(w.category, ConvergenceWarning) for w in refined_warnings)
                     and certificate['maximum_gradient'] <= 1e-9
                     and certificate['objective'] <= first_fit['objective']+1e-12)
        optimizer_attempts.append(dict(solver='newton-cholesky', iterations=int(model.n_iter_.max()),
                                       converged=converged, warnings=[str(w.message) for w in refined_warnings],
                                       **certificate))
        if not converged:
            raise ArithmeticError('Same-objective climate-only numerical refinement failed its optimality certificate')
    raw_p = model.predict_proba(z)[:, 1]
    p = np.clip(raw_p, PROBABILITY_FLOOR, 1-PROBABILITY_FLOOR)
    q = np.where(domain == 0, p, 1-p)
    for arm in (0, 1):
        q[domain == arm] /= q[domain == arm].sum()
    means = [q[domain == arm] @ z[domain == arm] for arm in (0, 1)]
    max_smd = float(np.max(np.abs(means[1]-means[0])))
    info = dict(target='equal-prior harmonic overlap density estimated from climate only',
                model='logistic with raw axes, quantile cubic splines and pair products',
                C=1e6, n_features=int(z.shape[1]), converged=converged,
                iterations=int(model.n_iter_.max()), max_weighted_feature_SMD=max_smd,
                raw_probability_min=float(raw_p.min()), raw_probability_max=float(raw_p.max()),
                computational_probability_floor=PROBABILITY_FLOOR,
                floor_records=int((p != raw_p).sum()), coefficient=model.coef_[0],
                intercept=model.intercept_[0], climate_mean=mu, climate_sd=sd,
                feature_mean=fm[usable], feature_sd=fs[usable],
                spline_knots=[b.t for b in spline.bsplines_],
                optimizer_attempts=optimizer_attempts,
                numerical_refinement_applied=len(optimizer_attempts) > 1,
                raw_probability_change_max=float(np.max(np.abs(raw_p-initial_probability))))
    old_p = np.clip(initial_probability, PROBABILITY_FLOOR, 1-PROBABILITY_FLOOR)
    old_q = np.where(domain == 0, old_p, 1-old_p)
    for arm in (0, 1):
        old_q[domain == arm] /= old_q[domain == arm].sum()
    info['target_weight_L1_change'] = {name:float(np.abs(q[domain == arm]-old_q[domain == arm]).sum())
                                      for arm, name in ((0, 'native'), (1, 'introduced'))}
    support = []
    for arm, name in ((0, 'native'), (1, 'introduced')):
        ix = domain == arm
        mass = np.bincount(blocks[ix], weights=q[ix])
        support.append(dict(range=name, records=int(ix.sum()), positive_weight_records=int((q[ix] > 0).sum()),
                            record_ESS=ess(q[ix]), occupied_blocks=int((mass > 0).sum()), block_ESS=ess(mass),
                            largest_block_mass=float(mass.max()/mass.sum()), max_weighted_feature_SMD=max_smd,
                            propensity_converged=converged,
                            low_overlap_record_fraction=float(np.mean(np.minimum(p[ix], 1-p[ix]) < .05)),
                            low_overlap_target_mass=float(q[ix][np.minimum(p[ix], 1-p[ix]) < .05].sum()/q[ix].sum())))
    return q, info, support


def prepare_species(sp, joint, axes):
    f = joint.loc[joint.taxon_name.eq(sp)].copy()
    n = f.loc[f.range_state.eq('native')].sort_values('obs_id', kind='stable')
    i = f.loc[f.range_state.eq('introduced')].sort_values('obs_id', kind='stable')
    if (len(n), len(i)) != COUNTS[sp]:
        raise ValueError('Joint-valid cohort changed')
    f = pd.concat((n, i), ignore_index=True)
    if not f.obs_id.is_unique or {'user_id', 'observer_id'} & set(f.columns):
        raise ValueError('Unexpected record identity or observer input')
    domain = np.r_[np.zeros(len(n), int), np.ones(len(i), int)]
    climate = f[list(axes)].to_numpy(float)
    blocks = physical_blocks(f)
    folds = fixed_folds(blocks)
    q, target, support = overlap_weights(climate, domain, blocks)
    for row in support:
        row['species'] = sp
    for arm in (0, 1):
        for fold in range(FOLDS):
            if ((domain == arm) & (folds == fold)).sum() < 100:
                raise ValueError('A spatial evaluation fold has fewer than 100 records')
    return dict(species=sp, frame=f, domain=domain, climate=climate, physical_blocks=blocks,
                folds=folds, q=q, target=target, support=support)


def new_accumulator(reps):
    return dict(numerators=np.zeros((reps, MC_DRAWS)), denominators=np.zeros(reps),
                rounding_bound_numerators=np.zeros(reps))


def add(acc, result):
    for name in acc:
        acc[name] += result[name]


def losses(acc):
    if not np.isfinite(acc['denominators']).all() or (acc['denominators'] <= 0).any():
        raise ValueError('Invalid evaluation denominators')
    return acc['numerators']/acc['denominators'][:, None]


def rounding(acc):
    return acc['rounding_bound_numerators']/acc['denominators']


def skill_rounding(stat, base, cond):
    rb, rc = rounding(base), rounding(cond)
    b, c = stat['baseline_loss'], stat['conditional_loss']
    return (rc+np.abs(c)*rb/b)/np.maximum(b-rb, 1e-300)


def summarize(acc):
    result = C.contrast_and_mcse(losses(acc['native_baseline']), losses(acc['native_conditional']),
                                losses(acc['introduced_baseline']), losses(acc['introduced_conditional']))
    for arm in ('native', 'introduced'):
        stat = result[arm]
        stat['rounding_bound'] = skill_rounding(stat, acc[arm+'_baseline'], acc[arm+'_conditional'])
        stat['guarded_mcse'] = stat['mcse']+stat['rounding_bound']/MC_GUARD
    result['rounding_bound'] = result['native']['rounding_bound']+result['introduced']['rounding_bound']
    result['guarded_mcse'] = result['mcse']+result['rounding_bound']/MC_GUARD
    if 'transfer_baseline' in acc:
        result['transfer'] = C.skill_and_mcse(losses(acc['transfer_baseline']), losses(acc['transfer_conditional']))
        result['transfer']['rounding_bound'] = skill_rounding(result['transfer'], acc['transfer_baseline'], acc['transfer_conditional'])
        result['transfer']['guarded_mcse'] = result['transfer']['mcse']+result['transfer']['rounding_bound']/MC_GUARD
    return result


def independent_check(a, b, key):
    value = 'delta' if key == 'delta' else 'skill'
    aa, bb = (a, b) if key == 'delta' else (a[key], b[key])
    gap = abs(float(aa[value][0]-bb[value][0]))
    bound = MC_GUARD*np.hypot(aa['mcse'][0], bb['mcse'][0])+aa['rounding_bound'][0]+bb['rounding_bound'][0]
    return dict(metric=key, estimate=float(aa[value][0]), independent_estimate=float(bb[value][0]),
                mcse=float(aa['mcse'][0]), independent_mcse=float(bb['mcse'][0]), difference=gap,
                tolerance=float(bound), numerical_agreement=bool(gap <= bound))


def analyze_species(p, multipliers, n_blocks, trait_columns):
    sp, f, q, domain, fold = (p[k] for k in ('species', 'frame', 'q', 'domain', 'folds'))
    y = f[trait_columns].to_numpy(float)
    if not np.isfinite(y).all():
        raise ValueError('Nonfinite joint trait cohort')
    names = [scope+'_'+model for scope in ('native', 'introduced', 'transfer') for model in ('baseline', 'conditional')]
    main = {name: new_accumulator(len(multipliers)) for name in names}
    check = {name: new_accumulator(1) for name in names}
    small = {name: new_accumulator(1) for name in names if not name.startswith('transfer')}
    diag, fold_rows = [], []
    metrics = []
    for k in range(FOLDS):
        training = fold != k
        xz, xm, xs = weighted_metric(p['climate'], domain, q, training)
        yz, ym, ys = weighted_metric(y, domain, q, training)
        metrics.append(dict(fold=k, climate_mean=xm, climate_sd=xs, trait_mean=ym, trait_sd=ys))
        for scope, train_arm, test_arm in (('native', 0, 0), ('introduced', 1, 1), ('transfer', 0, 1)):
            test = (fold == k) & (domain == test_arm)
            for mode in ('primary', 'smaller_training'):
                if mode == 'smaller_training' and scope == 'transfer':
                    continue
                train = (domain == train_arm) & (training if mode == 'primary' else fold == (k+1) % FOLDS)
                if np.intersect1d(p['blocks'][train], p['blocks'][test]).size:
                    raise ValueError('Training/evaluation share a physical block')
                for model in ('baseline', 'conditional'):
                    key = scope+'_'+model
                    started = time.monotonic()
                    cache = C.build_predictor(xz[train], yz[train], q[train], p['blocks'][train],
                                              xz[test], yz[test], q[test], p['blocks'][test],
                                              model=model, k=K_NEIGHBORS, draws=MC_DRAWS,
                                              seed=seed(sp, k, scope, 'main_MC'), n_blocks=n_blocks)
                    d = dict(species=sp, fold=k, scope=scope, training_mode=mode, **cache.diagnostics)
                    d['target_mass'] = float(q[test].sum())
                    diag.append(d)
                    def progress(done, total):
                        if done == 1 or done % 100 == 0 or done == total:
                            print(sp, 'fold', k, scope, model, mode, 'resample', done, '/', total, flush=True)
                    result = cache.evaluate(multipliers if mode == 'primary' else multipliers[:1], progress=progress)
                    add(main[key] if mode == 'primary' else small[key], result)
                    point_loss = float(result['numerators'][0].mean()/result['denominators'][0])
                    fold_rows.append(dict(species=sp, fold=k, scope=scope, model=model, training_mode=mode,
                                          train_records=int(train.sum()), test_records=int(test.sum()),
                                          target_mass=float(q[test].sum()), loss=point_loss,
                                          numerical_mcse=float(result['numerators'][0].std(ddof=1)/np.sqrt(MC_DRAWS)/result['denominators'][0]),
                                          elapsed_seconds=float(time.monotonic()-started)))
                    del cache, result
                    gc.collect()
                    if mode == 'primary':
                        audit_cache = C.build_predictor(xz[train], yz[train], q[train], p['blocks'][train],
                                                        xz[test], yz[test], q[test], p['blocks'][test],
                                                        model=model, k=K_NEIGHBORS, draws=MC_DRAWS,
                                                        seed=seed(sp, k, scope, 'independent_MC'), n_blocks=n_blocks)
                        add(check[key], audit_cache.evaluate(multipliers[:1]))
                        del audit_cache
                        gc.collect()
        print(sp, 'completed spatial fold', k, flush=True)
    stats, audit, learning = summarize(main), summarize(check), summarize(small)
    checks = [dict(species=sp, **independent_check(stats, audit, key)) for key in ('native', 'introduced', 'delta', 'transfer')]
    bounds = C.guarded_bounds(stats['delta'][1:], stats['guarded_mcse'][1:], guard=MC_GUARD)
    nb = C.guarded_bounds(stats['native']['skill'][1:], stats['native']['guarded_mcse'][1:], guard=MC_GUARD)
    ib = C.guarded_bounds(stats['introduced']['skill'][1:], stats['introduced']['guarded_mcse'][1:], guard=MC_GUARD)
    tb = C.guarded_bounds(stats['transfer']['skill'][1:], stats['transfer']['guarded_mcse'][1:], guard=MC_GUARD)
    singleton = {}
    for scope in ('native', 'introduced'):
        ds = [d for d in diag if d['scope'] == scope and d['model'] == 'conditional' and d['training_mode'] == 'primary']
        singleton[scope] = sum(d['target_mass']*d['neighborhood_single_block_target_mass'] for d in ds)/sum(d['target_mass'] for d in ds)
    support_ok = (p['target']['converged'] and p['target']['max_weighted_feature_SMD'] <= MAX_BALANCE_SMD
                  and min(r['block_ESS'] for r in p['support']) >= MIN_BLOCK_ESS)
    locality_ok = max(singleton.values()) <= MAX_SINGLE_BLOCK_MASS
    numerical_ok = all(r['numerical_agreement'] for r in checks if r['metric'] != 'transfer')
    primary_sign = -1 if stats['delta'][0]+MC_GUARD*stats['guarded_mcse'][0] < 0 else 1 if stats['delta'][0]-MC_GUARD*stats['guarded_mcse'][0] > 0 else 0
    smaller_sign = -1 if learning['delta'][0]+MC_GUARD*learning['guarded_mcse'][0] < 0 else 1 if learning['delta'][0]-MC_GUARD*learning['guarded_mcse'][0] > 0 else 0
    sign_reversal = primary_sign*smaller_sign == -1
    decision = ('support_limited' if not support_ok else 'numerically_unresolved' if not numerical_ok
                else 'neighborhood_geographic_support_limited' if not locality_ok
                else 'training_coverage_sensitive' if sign_reversal
                else 'native_gain_not_established' if nb['lower'] <= 0
                else 'weaker_climatic_prediction_supported' if bounds['upper'] < 0
                else 'opposite_prediction_supported' if bounds['lower'] > 0 else 'unresolved')
    species_row = dict(species=sp, native_skill=float(stats['native']['skill'][0]), native_lower_05=nb['lower'], native_upper_95=nb['upper'],
                       introduced_skill=float(stats['introduced']['skill'][0]), introduced_lower_05=ib['lower'], introduced_upper_95=ib['upper'],
                       delta=float(stats['delta'][0]), delta_lower_05=bounds['lower'], delta_upper_95=bounds['upper'],
                       delta_mcse=float(stats['mcse'][0]), bootstrap_replicates=BOOTSTRAPS, undefined_replicates=bounds['undefined'],
                       native_single_block_target_mass=singleton['native'], introduced_single_block_target_mass=singleton['introduced'],
                       support_ok=support_ok, locality_ok=locality_ok, numerical_ok=numerical_ok,
                       smaller_training_delta=float(learning['delta'][0]), training_sign_reversal=sign_reversal, decision=decision)
    transfer_row = dict(species=sp, native_to_introduced_skill=float(stats['transfer']['skill'][0]), lower_05=tb['lower'], upper_95=tb['upper'],
                        numerical_ok=next(r['numerical_agreement'] for r in checks if r['metric'] == 'transfer'),
                        native_baseline_on_introduced=float(stats['transfer']['baseline_loss'][0]),
                        native_conditional_on_introduced=float(stats['transfer']['conditional_loss'][0]),
                        introduced_baseline_on_introduced=float(stats['introduced']['baseline_loss'][0]),
                        introduced_conditional_on_introduced=float(stats['introduced']['conditional_loss'][0]),
                        excess_loss_of_native_model=float(stats['transfer']['conditional_loss'][0]-stats['introduced']['conditional_loss'][0]),
                        interpretation='Transfer failure may include marginal trait shifts; not proof of changed climatic response')
    boots = []
    for b in range(1, len(multipliers)):
        boots.append(dict(species=sp, replicate=b, native_skill=stats['native']['skill'][b], introduced_skill=stats['introduced']['skill'][b],
                          delta=stats['delta'][b], delta_mcse=stats['mcse'][b],
                          guarded_lower=stats['delta'][b]-MC_GUARD*stats['guarded_mcse'][b],
                          guarded_upper=stats['delta'][b]+MC_GUARD*stats['guarded_mcse'][b],
                          native_guarded_lower=stats['native']['skill'][b]-MC_GUARD*stats['native']['guarded_mcse'][b],
                          native_guarded_upper=stats['native']['skill'][b]+MC_GUARD*stats['native']['guarded_mcse'][b],
                          introduced_guarded_lower=stats['introduced']['skill'][b]-MC_GUARD*stats['introduced']['guarded_mcse'][b],
                          introduced_guarded_upper=stats['introduced']['skill'][b]+MC_GUARD*stats['introduced']['guarded_mcse'][b],
                          transfer_skill=stats['transfer']['skill'][b]))
    curve = [dict(species=sp, training_folds=count, native_skill=result['native']['skill'][0], introduced_skill=result['introduced']['skill'][0],
                  delta=result['delta'][0], delta_mcse=result['mcse'][0], guarded_delta_lower=result['delta'][0]-MC_GUARD*result['guarded_mcse'][0],
                  guarded_delta_upper=result['delta'][0]+MC_GUARD*result['guarded_mcse'][0]) for count, result in ((2, stats), (1, learning))]
    return dict(species=[species_row], transfer=[transfer_row], bootstrap=boots, diagnostics=diag,
                fold_scores=fold_rows, numerical_check=checks, learning_curve=curve, metrics=metrics)


def write_table(output, name, rows):
    frame = pd.DataFrame(rows)
    if frame.empty or set(frame.columns) & FORBIDDEN:
        raise ValueError('Empty or unsafe aggregate output: '+name)
    frame.to_csv(output/(name+'.csv'), index=False)
    return frame


def self_test():
    # Core's exact-vs-MC and synthetic biological checks are the main gate.
    from importlib import import_module
    try:
        tests = import_module('analysis.v5.part2_climatic_prediction_checks')
    except ModuleNotFoundError:
        tests = import_module('part2_climatic_prediction_checks')
    result = tests.run_checks()
    rng = np.random.default_rng(191)
    x = rng.normal(size=(1600, 5))
    domain = np.r_[np.zeros(800, int), np.ones(800, int)]
    x[domain == 1, 0] += .5
    b = np.arange(1600) % 40
    q, info, support = overlap_weights(x, domain, b)
    assert info['converged'] and info['max_weighted_feature_SMD'] < .01
    assert all(r['positive_weight_records'] == 800 for r in support)
    assert np.all(q > 0)
    np.testing.assert_allclose([q[domain == i].sum() for i in (0, 1)], [1, 1])
    train = b % 3 != 0
    a = rng.normal(size=(1600, 3))
    z1, _, _ = weighted_metric(a, domain, q, train)
    a[~train] += 10000
    z2, _, _ = weighted_metric(a, domain, q, train)
    np.testing.assert_allclose(z1[train], z2[train])
    result.append(dict(check='overlap_and_training_only_metric', status='PASS', value=info['max_weighted_feature_SMD']))
    return result


def verify(output):
    receipt = json.loads((output/'receipt.json').read_text())
    expected = {name+'.csv' for name in TABLES} | {'preflight.json', 'receipt.json'}
    if {p.name for p in output.iterdir()} != expected:
        raise ValueError('Unexpected artifact files')
    frames = {}
    for name in TABLES:
        path = output/(name+'.csv')
        f = pd.read_csv(path)
        if set(f.columns) & FORBIDDEN or len(f) != receipt['tables'][name]['rows'] or digest(path.read_bytes()) != receipt['tables'][name]['sha256']:
            raise ValueError('Aggregate content audit failed: '+name)
        frames[name] = f
    if digest((output/'preflight.json').read_bytes()) != receipt['preflight_sha256']:
        raise ValueError('Preflight changed after fitting traits')
    if len(frames['species']) != 2 or len(frames['bootstrap']) != 2*BOOTSTRAPS:
        raise ValueError('Species/replicate roster changed')
    if not frames['calibration'].status.eq('PASS').all() or not frames['support'].positive_weight_records.eq(frames['support'].records).all():
        raise ValueError('Source-free calibration or record retention failed')
    np.testing.assert_allclose(frames['species'].delta, frames['species'].introduced_skill-frames['species'].native_skill, atol=1e-12)
    if not frames['diagnostics'].training_test_block_overlap.eq(0).all():
        raise ValueError('Spatial holdout leakage')
    if receipt['status'] != 'COMPLETE' or not receipt['aggregate_only'] or receipt['observer_input']:
        raise ValueError('Invalid final receipt')
    return dict(status='VERIFIED', tables={k: len(v) for k, v in frames.items()})


def main(args):
    calibration = self_test()
    print(json.dumps(safe(calibration)), flush=True)
    from analysis.v5 import part2_coordinate_trait_distance as D
    from analysis.v5 import part2_coordinate_trait_inventory as INV
    from analysis.v4 import native_introduced_opportunity as SOURCE
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    import scipy
    import sklearn
    args.output.mkdir(parents=True, exist_ok=False)
    joint, source_counts, inconsistencies = D.restored_joint(args, INV, SOURCE)
    authority = SOURCE.authority_source(args.authority.read_bytes())
    land = U.A.background_mesh(authority)
    joint, land, climate_receipt = U.A.apply_original_five_CHELSA(joint, land,
        source_meta=Path('analysis/v4/environment_source_metadata.json'), work=args.original.parent/'rasters')
    del land, authority
    prepared = [prepare_species(sp, joint, U.A.AXES) for sp in SPECIES]
    physical = np.unique(np.concatenate([p['physical_blocks'] for p in prepared]))
    for p in prepared:
        p['blocks'] = np.searchsorted(physical, p['physical_blocks'])
    multipliers = np.vstack((np.ones(len(physical)), np.random.default_rng(seed('global_block_multipliers')).exponential(size=(BOOTSTRAPS, len(physical)))))
    write_table(args.output, 'support', [r for p in prepared for r in p['support']])
    write_table(args.output, 'calibration', calibration)
    specification = dict(folds=FOLDS, geographic_block_degrees=BLOCK_DEGREES, neighbors=K_NEIGHBORS, kernel=C.KERNEL_DESCRIPTION,
                         main_mc_draws=MC_DRAWS, independent_mc_draws=MC_DRAWS, block_weighted_bootstraps=BOOTSTRAPS,
                         block_weight_distribution='independent Exp(1), shared physical blocks across species/domains/folds',
                         numerical_guard=MC_GUARD, one_sided_limits=[.05, .95], minimum_evaluation_block_ESS=MIN_BLOCK_ESS,
                         maximum_balance_SMD=MAX_BALANCE_SMD, maximum_single_training_block_evaluation_mass=MAX_SINGLE_BLOCK_MASS,
                         training_sensitivity='one other fold versus two other folds; same evaluation/metric/target',
                         observer_input=False, thinning=False, phenotype_bins=False, HDR_severity_gate=False,
                         target_metric_geometry_fixed_for_bootstrap=True,
                         estimand='finite-training-sample climatic joint-distribution predictive skill on an estimated overlap target',
                         biological_claim='association prediction only; not population MI, temporal recovery, or genetic mechanism')
    preflight = dict(status='CLIMATE_TARGET_AND_DECISION_FIXED_BEFORE_TRAIT_FITTING', source_records=len(joint), source_counts=source_counts,
                     code_sha256=digest(Path(__file__).read_bytes()), core_sha256=digest(Path(C.__file__).read_bytes()),
                     commit=os.environ.get('GITHUB_SHA', 'local'), specification=specification,
                     climate_axes=list(U.A.AXES), targets={p['species']: p['target'] for p in prepared},
                     physical_block_count=len(physical), bootstrap_hash=digest(multipliers.astype('<f8').tobytes()),
                     support_sha256=digest((args.output/'support.csv').read_bytes()))
    write_json(args.output/'preflight.json', preflight)
    print('CLIMATE_PREFLIGHT_COMPLETE', json.dumps(safe([r for p in prepared for r in p['support']])), flush=True)
    rows = {name: [] for name in TABLES if name not in ('support', 'calibration')}
    metrics = {}
    for p in prepared:
        result = analyze_species(p, multipliers, len(physical), [INV.TRAITS[name][0] for name in ('chroma', 'angle', 'outline')])
        for name in rows:
            rows[name].extend(result[name])
        metrics[p['species']] = result['metrics']
        print('SPECIES_ANALYSIS_COMPLETE', p['species'], json.dumps(safe(result['species'])), flush=True)
    for name, rr in rows.items():
        write_table(args.output, name, rr)
    tables = {name: dict(rows=len(pd.read_csv(args.output/(name+'.csv'))), sha256=digest((args.output/(name+'.csv')).read_bytes())) for name in TABLES}
    receipt = dict(status='COMPLETE', aggregate_only=True, observer_input=False, thinning=False, source_records=len(joint),
                   source_counts=source_counts, source_metadata_inconsistencies=inconsistencies, original_CHELSA_sources=climate_receipt,
                   tables=tables, preflight_sha256=digest((args.output/'preflight.json').read_bytes()),
                   code_sha256=digest(Path(__file__).read_bytes()), core_sha256=digest(Path(C.__file__).read_bytes()),
                   commit=os.environ.get('GITHUB_SHA', 'local'), specification=specification, training_metrics=metrics,
                   versions=dict(numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__),
                   species_decisions=rows['species'],
                   both_species_support_weaker_prediction=all(r['decision'] == 'weaker_climatic_prediction_supported' for r in rows['species']))
    write_json(args.output/'receipt.json', receipt)
    print(json.dumps(verify(args.output)), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--verify', type=Path)
    for name in ('original', 'measurements', 'authority', 'output'):
        parser.add_argument('--'+name, type=Path)
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(safe(self_test())))
    elif args.verify:
        print(json.dumps(verify(args.verify)))
    else:
        if not all(getattr(args, n) is not None for n in ('original', 'measurements', 'authority', 'output')):
            parser.error('All three source paths and output are required')
        main(args)
