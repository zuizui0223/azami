"""Point-only diagnostic scores for fixed joint empirical predictions.

The sampling/geometry code follows part2_climatic_prediction_core.build_predictor
at frozen commit b66d80ce2d99fb68fc12562743602c718e691739. The original
three-trait projection, all climate-boundary ties, weights and random draws are
retained. The same sampled trait vectors are assessed jointly and marginally.
Only aggregate Monte Carlo draw sums leave this function. No new scientific
hypothesis decision is implemented here.
"""
from __future__ import annotations

import time
import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

try:
    from . import part2_climatic_prediction_core as C
except ImportError:
    import part2_climatic_prediction_core as C

_real_array = C._real_array
_block_array = C._block_array
_ess = C._ess
weighted_quantile = C.weighted_quantile
EnergyCache = C.EnergyCache
MC_CACHE_DTYPE = C.MC_CACHE_DTYPE
KERNEL_DESCRIPTION = C.KERNEL_DESCRIPTION
MARGINAL_NAMES = ("chroma", "angle", "outline")

def build_marginal_scores(Xtrain, Ytrain, train_q, train_blocks,
                    Xtest, Ytest, test_q, test_blocks, *,
                    model="conditional", k=512, draws=256, seed=20261214,
                    n_blocks=None, workers=1):
    """Score the joint distribution and all three marginals from identical draws.

    Returns only aggregate MC draw sums; record arrays remain local.
    Marginal scores are diagnostics, not additive components of joint ES.

    Climate and trait scales must already be supplied by the caller using the
    training portion only.  Target weights may be zero; those training
    observations have zero probability in both predictor families.  Positive
    probability observations are never thinned or balanced by an observer.

    The k-neighbour boundary is inclusive.  If the kth and (k+1)th distances
    tie, all records at that climate radius are included.  Exact duplicate
    climates therefore cannot be arbitrarily truncated by record order.
    """
    started = time.perf_counter()
    if model not in ("baseline", "conditional"):
        raise ValueError("model must be baseline or conditional")
    for name, value, minimum in (("k", k, 1), ("draws", draws, 2)):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    xtr, ytr = _real_array(Xtrain, "Xtrain", ndim=2), _real_array(Ytrain, "Ytrain", ndim=2)
    xte, yte = _real_array(Xtest, "Xtest", ndim=2), _real_array(Ytest, "Ytest", ndim=2)
    wtr, wte = _real_array(train_q, "train_q", ndim=1), _real_array(test_q, "test_q", ndim=1)
    n, t = len(xtr), len(xte)
    if (n < 1 or t < 1 or len(ytr) != n or len(yte) != t
            or len(wtr) != n or len(wte) != t or xtr.shape[1] != xte.shape[1]
            or ytr.shape[1] != yte.shape[1] or min(xtr.shape[1], ytr.shape[1]) < 1):
        raise ValueError("training/test shapes are incompatible or empty")
    if (wtr < 0).any() or (wte < 0).any() or not (wtr > 0).any() or not (wte > 0).any():
        raise ValueError("weights must be nonnegative with positive train and test mass")
    btr, bte = _block_array(train_blocks, "train_blocks", n), _block_array(test_blocks, "test_blocks", t)
    required_blocks = int(max(btr.max(), bte.max()) + 1)
    if n_blocks is None:
        n_blocks = required_blocks
    if not isinstance(n_blocks, (int, np.integer)) or n_blocks < required_blocks:
        raise ValueError("n_blocks is smaller than a supplied block index")
    n_blocks = int(n_blocks)
    if ytr.shape[1] != 3:
        raise ValueError("Exactly three joint trait columns are required")
    original_train_n = n
    active = wtr > 0
    xtr, ytr, wtr, btr = xtr[active], ytr[active], wtr[active], btr[active]
    n = len(xtr)
    # This ordering is only a variance-reduction coupling for numerical
    # integration.  It does not alter any empirical probabilities or climate
    # neighbours.  Reuse the seed in the paired baseline/conditional calls.
    projection = np.sqrt(np.arange(1, ytr.shape[1] + 1, dtype=np.float64))
    ordering = np.argsort(ytr @ projection, kind="stable")
    xtr, ytr, wtr, btr = xtr[ordering], ytr[ordering], wtr[ordering], btr[ordering]
    wtr = wtr / wtr.max()
    wtr /= wtr.sum()
    cdf_baseline = np.cumsum(wtr)
    cdf_baseline[-1] = 1.0
    base_block_mass = np.bincount(btr, weights=wtr, minlength=n_blocks)
    test_block_mass = np.bincount(bte, weights=wte, minlength=n_blocks)
    block_dtype = np.uint16 if n_blocks <= 2 ** 16 else np.uint32
    a_blocks = np.empty((t, draws), dtype=block_dtype)
    b_blocks = np.empty((t, draws), dtype=block_dtype)
    da = np.empty((t, draws), dtype=MC_CACHE_DTYPE)
    db = np.empty((t, draws), dtype=MC_CACHE_DTYPE)
    dab = np.empty((t, draws), dtype=MC_CACHE_DTYPE)
    marginal_da = np.empty((3, t, draws), dtype=MC_CACHE_DTYPE)
    marginal_db = np.empty((3, t, draws), dtype=MC_CACHE_DTYPE)
    marginal_dab = np.empty((3, t, draws), dtype=MC_CACHE_DTYPE)
    rng = np.random.default_rng(int(seed))
    diagnostic_values = {key: np.empty(t, dtype=np.float64) for key in
                         ("neighborhood_records", "neighborhood_record_ess",
                          "neighborhood_blocks", "neighborhood_block_ess",
                          "neighborhood_largest_block_mass", "kernel_radius")}
    tie_expanded = np.zeros(t, dtype=bool)
    if model == "conditional":
        tree = cKDTree(xtr)
        actual_k = min(int(k), n)
        # One extra neighbour identifies an inclusive-radius boundary tie.
        distance, index = tree.query(xte, k=min(actual_k + 1, n), workers=workers)
        if distance.ndim == 1:
            distance, index = distance[:, None], index[:, None]
        indptr, mass_indices, mass_values = [0], [], []
    else:
        actual_k = n
    for row in range(t):
        uniforms = rng.random((2, draws))
        if model == "baseline":
            aa = np.searchsorted(cdf_baseline, uniforms[0], side="right")
            bb = np.searchsorted(cdf_baseline, uniforms[1], side="right")
        else:
            radius = float(distance[row, actual_k - 1])
            boundary_tie = (n > actual_k and
                            np.isclose(distance[row, actual_k], radius, rtol=2e-14, atol=1e-12))
            if boundary_tie:
                # nextafter handles a record exactly at the floating boundary.
                ball_radius = np.nextafter(radius + 1e-12 + 2e-14 * abs(radius), np.inf)
                indices = np.asarray(tree.query_ball_point(xte[row], ball_radius), dtype=np.int64)
                distances = np.linalg.norm(xtr[indices] - xte[row], axis=1)
                tie_expanded[row] = len(indices) > actual_k
            else:
                indices = index[row, :actual_k].astype(np.int64, copy=False)
                distances = distance[row, :actual_k]
            # Indices already refer to the global training-trait projection
            # order.  Ordering their CDF couples it to the baseline CDF.
            sort = np.argsort(indices)
            indices, distances = indices[sort], distances[sort]
            if radius <= 1e-15:
                kernel = np.ones(len(indices), dtype=np.float64)
            else:
                kernel = np.exp(-.5 * (distances / radius) ** 2)
            probabilities = wtr[indices] * kernel
            probabilities /= probabilities.sum()
            cdf = np.cumsum(probabilities)
            cdf[-1] = 1.0
            aa = indices[np.searchsorted(cdf, uniforms[0], side="right")]
            bb = indices[np.searchsorted(cdf, uniforms[1], side="right")]
            mass = np.bincount(btr[indices], weights=probabilities, minlength=n_blocks)
            blocks = np.flatnonzero(mass)
            mass_indices.extend(blocks.tolist())
            mass_values.extend(mass[blocks].tolist())
            indptr.append(len(mass_indices))
            diagnostic_values["neighborhood_records"][row] = len(indices)
            diagnostic_values["neighborhood_record_ess"][row] = _ess(probabilities)
            diagnostic_values["neighborhood_blocks"][row] = len(blocks)
            diagnostic_values["neighborhood_block_ess"][row] = _ess(mass)
            diagnostic_values["neighborhood_largest_block_mass"][row] = float(mass.max())
            diagnostic_values["kernel_radius"][row] = radius
        a_blocks[row], b_blocks[row] = btr[aa], btr[bb]
        # Keep the original three-trait projection/CDF and sample indices.
        # Only the distance used to assess each marginal changes.
        diff_a = ytr[aa] - yte[row]
        diff_b = ytr[bb] - yte[row]
        diff_ab = ytr[aa] - ytr[bb]
        da[row] = np.linalg.norm(diff_a, axis=1)
        db[row] = np.linalg.norm(diff_b, axis=1)
        dab[row] = np.linalg.norm(diff_ab, axis=1)
        marginal_da[:, row, :] = np.abs(diff_a).T
        marginal_db[:, row, :] = np.abs(diff_b).T
        marginal_dab[:, row, :] = np.abs(diff_ab).T
    if not all(np.isfinite(arr).all() for arr in (da, db, dab, marginal_da, marginal_db, marginal_dab)):
        raise ArithmeticError("trait distances exceeded the finite cache range")
    if model == "baseline":
        training_block_mass = base_block_mass
    else:
        training_block_mass = csr_matrix((np.asarray(mass_values, dtype=np.float64),
                                         np.asarray(mass_indices, dtype=np.int32),
                                         np.asarray(indptr, dtype=np.int64)),
                                        shape=(t, n_blocks))
        if not np.allclose(np.asarray(training_block_mass.sum(axis=1)).ravel(), 1.0,
                           atol=1e-12, rtol=0):
            raise ArithmeticError("conditional probabilities failed normalization")
    diagnostics = dict(model=model, train_records=int(original_train_n),
                       positive_weight_train_records=int(n), test_records=int(t),
                       positive_weight_test_records=int((wte > 0).sum()),
                       train_blocks=int(np.count_nonzero(base_block_mass)),
                       test_blocks=int(np.count_nonzero(test_block_mass)),
                       train_block_ess=_ess(base_block_mass),
                       test_block_ess=_ess(test_block_mass),
                       train_record_ess=_ess(wtr), test_record_ess=_ess(wte),
                       requested_k=int(k), draws=int(draws), seed=int(seed),
                       n_blocks=n_blocks, training_test_block_overlap=int(
                           np.intersect1d(np.flatnonzero(base_block_mass),
                                          np.flatnonzero(test_block_mass)).size),
                       kernel=KERNEL_DESCRIPTION if model == "conditional" else "none",
                       geometry_fixed_for_bootstrap=True,
                       climate_target_weights_fixed_for_bootstrap=True,
                       metric_fixed_for_bootstrap=True)
    if model == "conditional":
        for key, values in diagnostic_values.items():
            quants = weighted_quantile(values, wte, [0.0, .05, .5, .95, 1.0])
            for suffix, value in zip(("min", "q05", "median", "q95", "max"), quants):
                diagnostics[f"{key}_{suffix}"] = float(value)
            diagnostics[f"{key}_weighted_mean"] = float(np.average(values, weights=wte))
        diagnostics["tie_expanded_records"] = int(tie_expanded.sum())
        diagnostics["tie_expanded_target_mass"] = float(np.average(tie_expanded, weights=wte))
        diagnostics["neighborhood_single_block_target_mass"] = float(np.average(
            diagnostic_values["neighborhood_blocks"] == 1, weights=wte))
        diagnostics["neighborhood_block_ess_below_2_target_mass"] = float(np.average(
            diagnostic_values["neighborhood_block_ess"] < 2, weights=wte))
        diagnostics["neighborhood_block_ess_below_4_target_mass"] = float(np.average(
            diagnostic_values["neighborhood_block_ess"] < 4, weights=wte))
    scores = {}
    point_weights = np.ones((1, n_blocks), dtype=np.float64)
    cache = EnergyCache(model, a_blocks, b_blocks, da, db, dab,
                        training_block_mass, wte.copy(), bte.copy(), n_blocks, diagnostics)
    scores["joint"] = cache.evaluate(point_weights)
    diagnostics["joint_cache_bytes"] = cache.cache_bytes
    for j, metric in enumerate(MARGINAL_NAMES):
        marginal_cache = EnergyCache(model, a_blocks, b_blocks,
                                     marginal_da[j], marginal_db[j], marginal_dab[j],
                                     training_block_mass, wte, bte, n_blocks, {})
        scores[metric] = marginal_cache.evaluate(point_weights)
    diagnostics["point_only"] = True
    diagnostics["same_joint_sample_draws_for_all_metrics"] = True
    diagnostics["marginals_are_not_additive_joint_components"] = True
    diagnostics["scored_metrics"] = ("joint",) + MARGINAL_NAMES
    diagnostics["distance_cache_dtype"] = np.dtype(MC_CACHE_DTYPE).name
    diagnostics["distance_cache_bytes"] = sum(a.nbytes for a in
        (da, db, dab, marginal_da, marginal_db, marginal_dab))
    diagnostics["build_and_score_seconds"] = time.perf_counter() - started
    return dict(scores=scores, diagnostics=diagnostics)


def self_test():
    """Risk-targeted source-free validation of the diagnostic extension."""
    import hashlib
    from pathlib import Path

    checks = []
    reference_sha = hashlib.sha256(Path(C.__file__).read_bytes()).hexdigest()
    expected_sha = '0dabdda9fef984cb59ecce26dcac952a58472512e3e64a867cdf9fc95503fbf0'
    if reference_sha != expected_sha:
        raise AssertionError('The frozen reference energy core changed')
    checks.append(dict(check='frozen_reference_core_identity', status='PASS', sha256=reference_sha))

    rng = np.random.default_rng(712021)
    xtr, xte = rng.normal(size=(31, 5)), rng.normal(size=(11, 5))
    # Climate ties can include observations in different physical blocks.
    xtr[1:4] = xtr[0]
    xte[0] = xtr[0]
    ytr, yte = rng.normal(size=(31, 3)), rng.normal(size=(11, 3))
    qtr, qte = rng.uniform(.1, 1, 31), rng.uniform(.1, 1, 11)
    btr, bte = np.arange(31) % 5, 5 + np.arange(11) % 3
    exact_comparisons = 0
    for model in ('baseline', 'conditional'):
        for mc_seed in (17, 29):
            kwargs = dict(model=model, k=2, draws=96, seed=mc_seed, n_blocks=8)
            score = build_marginal_scores(xtr, ytr, qtr, btr, xte, yte, qte, bte, **kwargs)
            reference = C.build_predictor(xtr, ytr, qtr, btr, xte, yte, qte, bte, **kwargs)
            point = reference.evaluate(np.ones((1, 8)))
            for key in ('numerators', 'denominators', 'rounding_bound_numerators'):
                np.testing.assert_array_equal(score['scores']['joint'][key], point[key])
                exact_comparisons += 1
            if model == 'conditional':
                assert score['diagnostics']['tie_expanded_records'] >= 1
            assert set(score['scores']) == {'joint', 'chroma', 'angle', 'outline'}
            assert score['diagnostics']['training_test_block_overlap'] == 0
    checks.append(dict(check='joint_point_matches_frozen_core_bitwise', status='PASS',
                       aggregate_array_comparisons=exact_comparisons,
                       includes_boundary_ties=True))

    # Independent finite-mixture calculation: P(Z=0)=1/4, P(Z=2)=3/4.
    # The weighted exact CRPS is .3*.875 + .7*.375 = .525.
    xtr, xte = np.zeros((2, 5)), np.zeros((2, 5))
    ytr = np.array([[0., 0., 0.], [2., 0., 0.]])
    yte = np.array([[.5, 0., 0.], [1.5, 0., 0.]])
    qtr, qte = np.array([.25, .75]), np.array([.3, .7])
    btr, bte = np.array([0, 1]), np.array([2, 3])
    kwargs = dict(k=1, draws=4096, seed=6131, n_blocks=4)
    result = build_marginal_scores(xtr, ytr, qtr, btr, xte, yte, qte, bte,
                             model='baseline', **kwargs)
    reference_draws = np.zeros(4096)
    r = np.random.default_rng(kwargs['seed'])
    for row, y in enumerate(yte[:, 0]):
        uniform = r.random((2, 4096))
        a, b = 2*(uniform[0] >= .25), 2*(uniform[1] >= .25)
        reference_draws += qte[row]*.5*(np.abs(a-y)+np.abs(b-y)-np.abs(a-b))
    observed = result['scores']['chroma']['numerators'][0]
    np.testing.assert_allclose(observed, reference_draws, rtol=0, atol=3e-15)
    np.testing.assert_array_equal(result['scores']['joint']['numerators'],
                                  result['scores']['chroma']['numerators'])
    for name in ('angle', 'outline'):
        assert np.count_nonzero(result['scores'][name]['numerators']) == 0
    estimate, mcse = float(observed.mean()), float(observed.std(ddof=1)/np.sqrt(len(observed)))
    exact_score = .525
    assert abs(estimate-exact_score) <= 8*mcse
    checks.append(dict(check='one_axis_finite_mixture_independent_draw_ledger', status='PASS',
                       exact_energy_score=exact_score, monte_carlo_score=estimate,
                       monte_carlo_se=mcse, zero_axes_exact=True))

    conditional = build_marginal_scores(xtr, ytr, qtr, btr, xte, yte, qte, bte,
                                   model='conditional', **kwargs)
    for metric in result['scores']:
        for key in result['scores'][metric]:
            np.testing.assert_array_equal(result['scores'][metric][key], conditional['scores'][metric][key])
    assert conditional['diagnostics']['tie_expanded_records'] == len(xte)
    alternate = build_marginal_scores(xtr, ytr, qtr, btr, xte, yte, qte, bte,
                                 model='baseline', **{**kwargs, 'seed':6132})
    assert not np.array_equal(result['scores']['joint']['numerators'],
                              alternate['scores']['joint']['numerators'])
    checks.append(dict(check='paired_cdf_draws_and_inclusive_all_climate_ties', status='PASS',
                       identical_predictor_draws_match=True, changed_seed_changes_draws=True))

    # With monotone proportional axes, coordinate permutation keeps the joint
    # projection ranks fixed. Thus every draw should be exactly relabelled.
    ytr = ytr[:, :1]*np.array([[1., 2., 3.]])
    yte = yte[:, :1]*np.array([[1., 2., 3.]])
    original = build_marginal_scores(xtr, ytr, qtr, btr, xte, yte, qte, bte,
                                model='conditional', **kwargs)
    perm = [2, 0, 1]
    permuted = build_marginal_scores(xtr, ytr[:, perm], qtr, btr, xte, yte[:, perm], qte, bte,
                                model='conditional', **kwargs)
    for j, name in enumerate(MARGINAL_NAMES):
        for key in original['scores'][name]:
            np.testing.assert_array_equal(permuted['scores'][name][key],
                                          original['scores'][MARGINAL_NAMES[perm[j]]][key])
    np.testing.assert_array_equal(original['scores']['joint']['numerators'],
                                  permuted['scores']['joint']['numerators'])
    summed = sum(original['scores'][name]['numerators'] for name in MARGINAL_NAMES)
    assert not np.allclose(original['scores']['joint']['numerators'], summed)
    checks.append(dict(check='axis_relabelling_when_projection_ranks_are_preserved', status='PASS',
                       marginals_are_not_additive_joint_components=True))
    return checks


if __name__ == '__main__':
    import json
    print(json.dumps(self_test(), indent=2))

