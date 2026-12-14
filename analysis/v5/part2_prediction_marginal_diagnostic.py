"""Post-result marginal diagnostics for the frozen climatic predictor.

The previous fitted climate target and training scales are restored, never
refitted. All three marginals are reported alongside the same-draw joint score.
This file has no biological decision rule, p-value or bootstrap interval.
Protected records remain in memory and only aggregate draw sums are exported.
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.special import expit

try:
    from . import part2_climatic_prediction_core as C
    from . import part2_climatic_prediction_test as T
    from . import part2_prediction_marginal_core as M
except ImportError:
    import part2_climatic_prediction_core as C
    import part2_climatic_prediction_test as T
    import part2_prediction_marginal_core as M

REFERENCE_COMMIT = 'b66d80ce2d99fb68fc12562743602c718e691739'
REFERENCE_PREFLIGHT_SHA = '8b1705fdeaca914f550fbce4bc48269adadc8d86024876766f90d1fe193c4185'
REFERENCE_RECEIPT_SHA = '4af3f1d05206f47bdc9385359ad6371c62fc4e4c2c8627e393e42b0951f1e227'
REFERENCE_CORE_SHA = '0dabdda9fef984cb59ecce26dcac952a58472512e3e64a867cdf9fc95503fbf0'
REFERENCE_RUNNER_SHA = 'e1340f6d589e1573ab7f67d631b873ec51a8cfbe524e3f9bbf9cf36a8bd6a83c'
METRICS = ('joint', 'chroma', 'angle', 'outline')
STREAMS = ('main_MC', 'independent_MC')
TABLES = ('support', 'fold_scores', 'draw_scores', 'marginal_summary',
          'numerical_check', 'calibration', 'reference_comparison')
COUNTS = {sp: list(v) for sp, v in T.COUNTS.items()}
EXPECTED_ROWS = dict(support=4, fold_scores=192, draw_scores=49152,
                     marginal_summary=8, numerical_check=24, calibration=7,
                     reference_comparison=6)


def sha_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_reference(preflight_path, receipt_path):
    if sha_file(preflight_path) != REFERENCE_PREFLIGHT_SHA or sha_file(receipt_path) != REFERENCE_RECEIPT_SHA:
        raise ValueError('The exact frozen reference aggregate files were not supplied')
    preflight, receipt = (json.loads(Path(p).read_text()) for p in (preflight_path, receipt_path))
    for record in (preflight, receipt):
        if record['commit'] != REFERENCE_COMMIT or record['source_records'] != 161089:
            raise ValueError('Reference commit or cohort mismatch')
        if record['code_sha256'] != REFERENCE_RUNNER_SHA or record['core_sha256'] != REFERENCE_CORE_SHA:
            raise ValueError('Reference analysis code fingerprint mismatch')
        if record['source_counts'] != COUNTS:
            raise ValueError('Reference species cohort mismatch')
    if receipt['preflight_sha256'] != REFERENCE_PREFLIGHT_SHA:
        raise ValueError('Reference preflight receipt mismatch')
    if sha_file(T.__file__) != REFERENCE_RUNNER_SHA or sha_file(C.__file__) != REFERENCE_CORE_SHA:
        raise ValueError('A frozen imported analysis source changed')
    if receipt['status'] != 'COMPLETE' or receipt['observer_input'] or receipt['thinning']:
        raise ValueError('The reference is not the completed observer-free test')
    if preflight['physical_block_count'] != 327:
        raise ValueError('Reference physical block roster changed')
    return preflight, receipt


def restored_spline_basis(x, knots):
    """The saved cubic bases with sklearn's linear extrapolation/no bias."""
    x = np.asarray(x, dtype=np.float64)
    if x.ndim != 2 or x.shape[1] != 5 or len(knots) != 5 or not np.isfinite(x).all():
        raise ValueError('Expected five finite climate axes')
    columns = []
    for j, saved_knots in enumerate(knots):
        t = np.asarray(saved_knots, dtype=np.float64)
        if t.ndim != 1 or len(t) != 11 or not np.all(np.diff(t) > 0):
            raise ValueError('Unexpected saved five-knot cubic spline')
        degree = 3
        basis = BSpline(t, np.eye(len(t)-degree-1), degree, extrapolate=True)
        lo, hi = float(t[degree]), float(t[-degree-1])
        values = basis(x[:, j])
        below, above = x[:, j] < lo, x[:, j] > hi
        if below.any():
            values[below] = basis(lo)+(x[below, j]-lo)[:, None]*basis(lo, nu=1)
        if above.any():
            values[above] = basis(hi)+(x[above, j]-hi)[:, None]*basis(hi, nu=1)
        columns.append(values[:, :-1])
    phi = np.column_stack(columns)
    if phi.shape != (len(x), 30) or not np.isfinite(phi).all():
        raise ValueError('Invalid restored spline basis')
    return phi


def restore_target(climate, domain, target):
    """Reconstruct probabilities from saved parameters without fitting."""
    climate = np.asarray(climate, dtype=np.float64)
    domain = np.asarray(domain)
    if climate.ndim != 2 or climate.shape[1] != 5 or len(domain) != len(climate):
        raise ValueError('Climate/domain shape mismatch')
    if not np.isin(domain, (0, 1)).all() or not (domain == 0).any() or not (domain == 1).any():
        raise ValueError('Both ranges are required')
    mu, sd = np.asarray(target['climate_mean']), np.asarray(target['climate_sd'])
    fm, fs = np.asarray(target['feature_mean']), np.asarray(target['feature_sd'])
    coefficient = np.asarray(target['coefficient'])
    if mu.shape != (5,) or sd.shape != (5,) or (sd <= 0).any():
        raise ValueError('Invalid saved climate scale')
    if target['n_features'] != 45 or fm.shape != (45,) or fs.shape != (45,) or coefficient.shape != (45,) or (fs <= 0).any():
        raise ValueError('All 45 frozen climate features must be present')
    x = (climate-mu)/sd
    phi = restored_spline_basis(x, target['spline_knots'])
    cross = np.column_stack([x[:, i]*x[:, j] for i in range(5) for j in range(i+1, 5)])
    features = np.column_stack((x, phi, cross))
    z = (features-fm)/fs
    raw_p = expit(z @ coefficient + float(target['intercept']))
    p = np.clip(raw_p, T.PROBABILITY_FLOOR, 1-T.PROBABILITY_FLOOR)
    q = np.where(domain == 0, p, 1-p)
    for arm in (0, 1):
        q[domain == arm] /= q[domain == arm].sum()
    if not np.isfinite(q).all() or not (q > 0).all():
        raise ValueError('Restored target failed positive-weight retention')
    means = [q[domain == arm] @ z[domain == arm] for arm in (0, 1)]
    metadata = dict(climate_target_refitted=False, all_features_restored=45,
                    maximum_weighted_feature_SMD=float(np.max(np.abs(means[1]-means[0]))),
                    weight_sha256=hashlib.sha256(q.astype('<f8').tobytes()).hexdigest(),
                    raw_probability_min=float(raw_p.min()), raw_probability_max=float(raw_p.max()),
                    floor_records=int((raw_p != p).sum()))
    return q, metadata


def prepare_species(sp, joint, axes, reference):
    f = joint.loc[joint.taxon_name.eq(sp)].copy()
    native = f.loc[f.range_state.eq('native')].sort_values('obs_id', kind='stable')
    introduced = f.loc[f.range_state.eq('introduced')].sort_values('obs_id', kind='stable')
    if (len(native), len(introduced)) != T.COUNTS[sp]:
        raise ValueError('The original joint-valid cohort changed')
    f = pd.concat((native, introduced), ignore_index=True)
    if not f.obs_id.is_unique or {'user_id', 'observer_id'} & set(f.columns):
        raise ValueError('Unexpected record identity or observer input')
    domain = np.r_[np.zeros(len(native), int), np.ones(len(introduced), int)]
    climate = f[list(axes)].to_numpy(float)
    blocks, folds = T.physical_blocks(f), None
    folds = T.fixed_folds(blocks)
    q, restored = restore_target(climate, domain, reference['targets'][sp])
    support = []
    for arm, label in ((0, 'native'), (1, 'introduced')):
        ix = domain == arm
        mass = np.bincount(blocks[ix], weights=q[ix])
        support.append(dict(species=sp, range=label, records=int(ix.sum()),
                            positive_weight_records=int((q[ix] > 0).sum()),
                            record_ESS=T.ess(q[ix]), occupied_blocks=int((mass > 0).sum()),
                            block_ESS=T.ess(mass), largest_block_mass=float(mass.max()/mass.sum()),
                            max_weighted_feature_SMD=restored['maximum_weighted_feature_SMD'],
                            climate_target_refitted=False))
        for k in range(T.FOLDS):
            if ((domain == arm) & (folds == k)).sum() < 100:
                raise ValueError('Spatial evaluation fold roster changed')
    return dict(species=sp, frame=f, domain=domain, climate=climate,
                physical_blocks=blocks, folds=folds, q=q, support=support, restored_target=restored)


def fixed_metrics(prepared, trait_columns, reference_receipt):
    y = prepared['frame'][trait_columns].to_numpy(float)
    if not np.isfinite(y).all():
        raise ValueError('Nonfinite joint trait cohort')
    sp = prepared['species']
    saved = {int(m['fold']): m for m in reference_receipt['training_metrics'][sp]}
    if set(saved) != set(range(T.FOLDS)):
        raise ValueError('The saved fold metric roster changed')
    fixed, checks = {}, []
    for k in range(T.FOLDS):
        training = prepared['folds'] != k
        metric = saved[k]
        for kind, values in (('climate', prepared['climate']), ('trait', y)):
            _, mean_check, sd_check = T.weighted_metric(values, prepared['domain'], prepared['q'], training)
            mean, sd = np.asarray(metric[kind+'_mean']), np.asarray(metric[kind+'_sd'])
            if mean.shape != (values.shape[1],) or sd.shape != mean.shape or (sd <= 0).any():
                raise ValueError('Invalid saved training scale')
            np.testing.assert_allclose(mean_check, mean, rtol=1e-9, atol=1e-10)
            np.testing.assert_allclose(sd_check, sd, rtol=1e-9, atol=1e-10)
            checks.append(dict(species=sp, fold=k, kind=kind,
                               maximum_mean_absolute_difference=float(np.max(np.abs(mean_check-mean))),
                               maximum_sd_absolute_difference=float(np.max(np.abs(sd_check-sd))),
                               restored_scale_used=True, recomputed_scale_used=False))
        fixed[k] = dict(climate=(prepared['climate']-metric['climate_mean'])/metric['climate_sd'],
                        traits=(y-metric['trait_mean'])/metric['trait_sd'])
    return fixed, checks


def numerical_row(sp, metric, stats):
    row = dict(species=sp, metric=metric, uncertainty_kind='numerical_MC_only_no_biological_interval')
    for arm in ('native', 'introduced'):
        s = stats[arm]
        value, se, rounding = (float(s[key][0]) for key in ('skill', 'mcse', 'rounding_bound'))
        guard = T.MC_GUARD*se+rounding
        row.update({arm+'_skill': value, arm+'_mcse': se, arm+'_rounding_bound': rounding,
                    arm+'_numerical_lower': value-guard, arm+'_numerical_upper': value+guard,
                    arm+'_baseline_loss': float(s['baseline_loss'][0]),
                    arm+'_conditional_loss': float(s['conditional_loss'][0])})
    value, se, rounding = (float(stats[key][0]) for key in ('delta', 'mcse', 'rounding_bound'))
    row.update(delta=value, delta_mcse=se, delta_rounding_bound=rounding,
               delta_numerical_lower=value-T.MC_GUARD*se-rounding,
               delta_numerical_upper=value+T.MC_GUARD*se+rounding)
    return row


def analyze_species(prepared, scales, n_blocks, reference_receipt):
    sp, q, domain, fold = (prepared[k] for k in ('species', 'q', 'domain', 'folds'))
    keys = [scope+'_'+model for scope in ('native', 'introduced') for model in ('baseline', 'conditional')]
    accum = {stream: {metric: {name: T.new_accumulator(1) for name in keys}
                      for metric in METRICS} for stream in STREAMS}
    fold_rows, draw_rows = [], []
    for k in range(T.FOLDS):
        xz, yz = scales[k]['climate'], scales[k]['traits']
        for arm, scope in ((0, 'native'), (1, 'introduced')):
            train, test = (domain == arm) & (fold != k), (domain == arm) & (fold == k)
            if np.intersect1d(prepared['blocks'][train], prepared['blocks'][test]).size:
                raise ValueError('Training and evaluation share a physical block')
            for model in ('baseline', 'conditional'):
                for stream in STREAMS:
                    result = M.build_marginal_scores(xz[train], yz[train], q[train], prepared['blocks'][train],
                        xz[test], yz[test], q[test], prepared['blocks'][test], model=model,
                        k=T.K_NEIGHBORS, draws=T.MC_DRAWS, seed=T.seed(sp, k, scope, stream), n_blocks=n_blocks)
                    for metric in METRICS:
                        score = result['scores'][metric]
                        T.add(accum[stream][metric][scope+'_'+model], score)
                        denominator = float(score['denominators'][0])
                        rounding_num = float(score['rounding_bound_numerators'][0])
                        numerators = score['numerators'][0]
                        prefix = dict(species=sp, fold=k, scope=scope, model=model, mc_stream=stream, metric=metric)
                        fold_rows.append(dict(**prefix, train_records=int(train.sum()), test_records=int(test.sum()),
                            target_mass=denominator, loss=float(numerators.mean()/denominator),
                            numerical_mcse=float(numerators.std(ddof=1)/np.sqrt(T.MC_DRAWS)/denominator),
                            numerical_rounding_bound=rounding_num/denominator,
                            training_test_block_overlap=result['diagnostics']['training_test_block_overlap']))
                        for draw, numerator in enumerate(numerators):
                            draw_rows.append(dict(**prefix, draw=draw, numerator=float(numerator),
                                denominator=denominator, rounding_bound_numerator=rounding_num))
                    del result
                    gc.collect()
        print('MARGINAL_DIAGNOSTIC_FOLD_COMPLETE', sp, k, flush=True)
    summaries, checks, comparisons = [], [], []
    reference = next(r for r in reference_receipt['species_decisions'] if r['species'] == sp)
    for metric in METRICS:
        stats, independent = (T.summarize(accum[stream][metric]) for stream in STREAMS)
        summaries.append(numerical_row(sp, metric, stats))
        for contrast in ('native', 'introduced', 'delta'):
            row = T.independent_check(stats, independent, contrast)
            row['contrast'] = row.pop('metric')
            row.update(species=sp, metric=metric)
            checks.append(row)
            if metric == 'joint':
                key = 'delta' if contrast == 'delta' else contrast+'_skill'
                current = float(stats['delta'][0] if contrast == 'delta' else stats[contrast]['skill'][0])
                prior = float(reference[key])
                difference = current-prior
                comparisons.append(dict(species=sp, contrast=contrast, reference_value=prior,
                    current_value=current, difference=difference, bitwise_equal=bool(current == prior),
                    absolute_difference_below_1e_minus_10=bool(abs(difference) < 1e-10),
                    reference_result_replaced=False))
    return dict(fold_scores=fold_rows, draw_scores=draw_rows, marginal_summary=summaries,
                numerical_check=checks, reference_comparison=comparisons)


def self_test():
    from sklearn.preprocessing import SplineTransformer

    checks = M.self_test()
    rng = np.random.default_rng(61215091)
    x = rng.normal(size=(401, 5))
    transformer = SplineTransformer(n_knots=5, degree=3, knots='quantile',
        include_bias=False, extrapolation='linear').fit(x)
    knots = [b.t for b in transformer.bsplines_]
    outside = np.vstack((x, x.min(axis=0)-2, x.max(axis=0)+2))
    expected = transformer.transform(outside)
    restored = restored_spline_basis(outside, knots)
    np.testing.assert_allclose(restored, expected, rtol=2e-13, atol=2e-13)
    checks.append(dict(check='saved_spline_reconstruction_matches_sklearn_including_extrapolation',
        status='PASS', maximum_absolute_difference=float(np.max(np.abs(restored-expected)))))
    climate_mean = rng.normal(size=5)
    climate_sd = rng.uniform(.5, 2, 5)
    climate = outside*climate_sd+climate_mean
    phi = transformer.transform(outside)
    feature = np.column_stack((outside, phi,
        np.column_stack([outside[:, i]*outside[:, j] for i in range(5) for j in range(i+1, 5)])))
    domain = np.arange(len(climate)) % 2
    prior = np.where(domain == 0, .5/(domain == 0).sum(), .5/(domain == 1).sum())
    fm = prior @ feature
    fs = np.sqrt(prior @ ((feature-fm)**2))
    coefficient, intercept = rng.normal(size=45)/5, .13
    target = dict(climate_mean=climate_mean, climate_sd=climate_sd, feature_mean=fm,
        feature_sd=fs, coefficient=coefficient, intercept=intercept, n_features=45, spline_knots=knots)
    restored_q, metadata = restore_target(climate, domain, target)
    p = np.clip(expit(((feature-fm)/fs) @ coefficient+intercept), T.PROBABILITY_FLOOR, 1-T.PROBABILITY_FLOOR)
    expected_q = np.where(domain == 0, p, 1-p)
    for arm in (0, 1):
        expected_q[domain == arm] /= expected_q[domain == arm].sum()
    np.testing.assert_allclose(restored_q, expected_q, rtol=2e-13, atol=2e-15)
    assert not metadata['climate_target_refitted']
    checks.append(dict(check='all_45_features_and_fixed_probability_restoration', status='PASS',
        maximum_weight_absolute_difference=float(np.max(np.abs(restored_q-expected_q))),
        all_positive_weights=bool((restored_q > 0).all())))
    return [dict(check=c['check'], status=c['status'],
                 details=json.dumps(T.safe({k:v for k,v in c.items() if k not in ('check','status')}), sort_keys=True))
            for c in checks]


def verify(output):
    output = Path(output)
    receipt = json.loads((output/'receipt.json').read_text())
    preflight = json.loads((output/'preflight.json').read_text())
    if {p.name for p in output.iterdir()} != {n+'.csv' for n in TABLES} | {'preflight.json','receipt.json'}:
        raise ValueError('Unexpected diagnostic artifact file roster')
    if sha_file(output/'preflight.json') != receipt['preflight_sha256']:
        raise ValueError('Diagnostic preflight changed')
    if receipt['status'] != 'COMPLETE' or not receipt['aggregate_only'] or not receipt['posthoc_diagnostic']:
        raise ValueError('Diagnostic receipt is incomplete')
    if receipt['observer_input'] or receipt['thinning'] or receipt['climate_target_refitted'] or receipt['source_records'] != 161089:
        raise ValueError('Observer/retention/frozen-target contract failed')
    if receipt['source_counts'] != COUNTS or receipt['reference_commit'] != REFERENCE_COMMIT:
        raise ValueError('Diagnostic source/reference identity failed')
    if receipt['frozen_core_sha256'] != REFERENCE_CORE_SHA or receipt['frozen_runner_sha256'] != REFERENCE_RUNNER_SHA:
        raise ValueError('Frozen analysis source fingerprints changed')
    for key, path in (('frozen_core_sha256',C.__file__), ('frozen_runner_sha256',T.__file__),
                      ('diagnostic_core_sha256',M.__file__), ('diagnostic_runner_sha256',__file__)):
        if receipt[key] != sha_file(path) or preflight[key] != receipt[key]:
            raise ValueError('Local diagnostic/source fingerprint does not match its receipt: '+key)
    for key in ('reference_preflight_sha256','reference_receipt_sha256'):
        expected = REFERENCE_PREFLIGHT_SHA if 'preflight' in key else REFERENCE_RECEIPT_SHA
        if receipt[key] != expected or preflight[key] != expected:
            raise ValueError('Reference aggregate identity mismatch')
    frames = {}
    for name in TABLES:
        path = output/(name+'.csv')
        f = pd.read_csv(path)
        if len(f) != EXPECTED_ROWS[name] or len(f) != receipt['tables'][name]['rows'] or sha_file(path) != receipt['tables'][name]['sha256']:
            raise ValueError('Diagnostic row count/hash mismatch: '+name)
        if set(f.columns) & T.FORBIDDEN:
            raise ValueError('Record-level column in aggregate: '+name)
        frames[name] = f
    if not frames['calibration'].status.eq('PASS').all():
        raise ValueError('Source-free diagnostic calibration failed')
    support = frames['support']
    if not support.positive_weight_records.eq(support.records).all() or support.records.sum() != 161089:
        raise ValueError('Positive-weight cohort retention failed')
    if set(support.species) != set(T.SPECIES) or support.duplicated(['species','range']).any():
        raise ValueError('Support roster changed')
    if set(frames['marginal_summary'].metric) != set(METRICS) or frames['marginal_summary'].duplicated(['species','metric']).any():
        raise ValueError('Metric/species roster changed')
    if not frames['fold_scores'].training_test_block_overlap.eq(0).all():
        raise ValueError('Spatial holdout leakage')
    group = ['species','fold','scope','model','mc_stream','metric']
    draws = frames['draw_scores']
    if draws.duplicated(group+['draw']).any() or set(draws['draw']) != set(range(T.MC_DRAWS)):
        raise ValueError('MC draw roster changed')
    roster = draws.groupby(group, sort=False)
    if len(roster) != 192 or not roster.size().eq(T.MC_DRAWS).all():
        raise ValueError('MC draw aggregate count mismatch')
    from itertools import product
    expected_groups = set(product(T.SPECIES, range(T.FOLDS), ('native','introduced'),
                                  ('baseline','conditional'), STREAMS, METRICS))
    if set(roster.groups) != expected_groups or set(frames['fold_scores'][group].itertuples(index=False,name=None)) != expected_groups:
        raise ValueError('Full species/fold/range/model/stream/metric roster changed')
    if not roster.denominator.nunique().eq(1).all() or not roster.rounding_bound_numerator.nunique().eq(1).all():
        raise ValueError('Fold denominator/rounding aggregate must repeat consistently across draws')
    finite = draws[['numerator','denominator','rounding_bound_numerator']].to_numpy(float)
    if not np.isfinite(finite).all() or not draws.denominator.gt(0).all() or not draws.rounding_bound_numerator.ge(0).all():
        raise ValueError('Nonfinite/invalid aggregate draw quantities')
    for name, frame in frames.items():
        if any(c in frame.columns for c in ('p_value','decision','lower_05','upper_95')):
            raise ValueError('A biological decision/interval appeared in diagnostic output: '+name)
    np.testing.assert_allclose(frames['marginal_summary'].delta,
        frames['marginal_summary'].introduced_skill-frames['marginal_summary'].native_skill, rtol=0, atol=1e-12)
    return dict(status='VERIFIED', tables={k:len(v) for k,v in frames.items()},
                reference_replay_within_implementation_tolerance=bool(frames['reference_comparison'].absolute_difference_below_1e_minus_10.all()),
                independent_numerical_agreement=bool(frames['numerical_check'].numerical_agreement.all()))


def main(args):
    calibration = self_test()
    reference, reference_receipt = load_reference(args.reference_preflight, args.reference_receipt)
    from analysis.v5 import part2_coordinate_trait_distance as D
    from analysis.v5 import part2_coordinate_trait_inventory as INV
    from analysis.v4 import native_introduced_opportunity as SOURCE
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    import scipy
    import sklearn

    args.output.mkdir(parents=True, exist_ok=False)
    joint, source_counts, inconsistencies = D.restored_joint(args, INV, SOURCE)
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
    T.write_table(args.output, 'support', [row for p in prepared for row in p['support']])
    T.write_table(args.output, 'calibration', calibration)
    specification = dict(posthoc_diagnostic=True, original_hypothesis_result_replaced=False,
        climate_target_refitted=False, training_scales_refitted=False,
        geographic_block_degrees=T.BLOCK_DEGREES, folds=T.FOLDS, neighbors=T.K_NEIGHBORS,
        metrics=METRICS, mc_draws=T.MC_DRAWS, mc_streams=STREAMS,
        same_joint_samples_for_all_metrics=True, marginal_scores_additive=False,
        numerical_guard=T.MC_GUARD, uncertainty='Monte Carlo numerical error only; no biological CI',
        bootstrap_replicates=0, transfer_evaluation=False, smaller_training_evaluation=False,
        observer_input=False, thinning=False, physical_block_count=len(physical))
    preflight = dict(status='FROZEN_TARGET_AND_SCALES_RESTORED_BEFORE_PREDICTION',
        commit=os.environ.get('GITHUB_SHA','local'), source_records=len(joint), source_counts=source_counts,
        specification=specification, reference_commit=REFERENCE_COMMIT,
        reference_preflight_sha256=REFERENCE_PREFLIGHT_SHA, reference_receipt_sha256=REFERENCE_RECEIPT_SHA,
        frozen_core_sha256=REFERENCE_CORE_SHA, frozen_runner_sha256=REFERENCE_RUNNER_SHA,
        diagnostic_core_sha256=sha_file(M.__file__), diagnostic_runner_sha256=sha_file(__file__),
        climate_axes=list(U.A.AXES), restored_targets={p['species']:p['restored_target'] for p in prepared},
        training_scale_consistency_checks=training_scale_checks,
        original_CHELSA_sources=climate_receipt)
    T.write_json(args.output/'preflight.json', preflight)
    print('FROZEN_MARGINAL_DIAGNOSTIC_PREFLIGHT_COMPLETE', json.dumps(T.safe([r for p in prepared for r in p['support']])), flush=True)
    rows = {name:[] for name in TABLES if name not in ('support','calibration')}
    for p in prepared:
        result = analyze_species(p, p['scales'], len(physical), reference_receipt)
        for name in rows:
            rows[name].extend(result[name])
        print('MARGINAL_DIAGNOSTIC_SPECIES_COMPLETE', p['species'], flush=True)
    for name, values in rows.items():
        T.write_table(args.output, name, values)
    receipt = dict(status='COMPLETE', aggregate_only=True, posthoc_diagnostic=True,
        original_hypothesis_result_replaced=False, observer_input=False, thinning=False,
        climate_target_refitted=False, source_records=len(joint), source_counts=source_counts,
        source_metadata_inconsistencies=inconsistencies, original_CHELSA_sources=climate_receipt,
        source_archive_sha256={name:sha_file(getattr(args,name)) for name in ('original','measurements','authority')},
        reference_commit=REFERENCE_COMMIT, reference_preflight_sha256=REFERENCE_PREFLIGHT_SHA,
        reference_receipt_sha256=REFERENCE_RECEIPT_SHA, frozen_core_sha256=REFERENCE_CORE_SHA,
        frozen_runner_sha256=REFERENCE_RUNNER_SHA, diagnostic_core_sha256=sha_file(M.__file__),
        diagnostic_runner_sha256=sha_file(__file__), commit=os.environ.get('GITHUB_SHA','local'),
        preflight_sha256=sha_file(args.output/'preflight.json'), specification=specification,
        tables={name:dict(rows=len(pd.read_csv(args.output/(name+'.csv'))), sha256=sha_file(args.output/(name+'.csv'))) for name in TABLES},
        versions=dict(numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__, sklearn=sklearn.__version__),
        exact_reference_replay=all(r['bitwise_equal'] for r in rows['reference_comparison']),
        reference_implementation_tolerance_all=all(r['absolute_difference_below_1e_minus_10'] for r in rows['reference_comparison']))
    T.write_json(args.output/'receipt.json', receipt)
    print(json.dumps(verify(args.output)), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--verify', type=Path)
    for name in ('original','measurements','authority','output','reference-preflight','reference-receipt'):
        parser.add_argument('--'+name, type=Path)
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(T.safe(self_test()), indent=2))
    elif args.verify:
        print(json.dumps(verify(args.verify), indent=2))
    else:
        if not all(getattr(args,n) is not None for n in ('original','measurements','authority','output','reference_preflight','reference_receipt')):
            parser.error('All three source paths, output and both frozen reference JSON files are required')
        main(args)
