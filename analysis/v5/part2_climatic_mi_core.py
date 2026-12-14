"""Weighted climatic mutual information and a fixed-margin null baseline.

This module accepts aggregate climate-cell by phenotype-state counts only.
The reported ``centered`` value is observed MI minus its fixed-margin
independence-null mean. It is not a universally unbiased estimate of the
population MI, and the label-shuffle distribution is not a spatial test.
Negative centered values are retained. All information units are nats.

Public functions: mi_from_counts, centered_mi, conservative_quantile,
and self_test. Only NumPy, SciPy and the Python standard library are used.
"""
from __future__ import annotations

import hashlib
from itertools import combinations
import json
import math
import time

import numpy as np
from scipy.special import xlogy
from scipy.stats import random_table


STATES = 27
TOL = 1e-10
MAX_EXACT_FLOAT_INTEGER = 2**53 - 1
NULL_BATCH_SIZE = 1024


def _validated(counts, weights):
    """Validate without silently normalizing, thinning or filling cells."""
    a = np.asarray(counts)
    w = np.asarray(weights)
    if a.ndim != 2 or a.shape[1] != STATES or a.shape[0] < 1:
        raise ValueError('counts must have shape E by 27 with at least one cell')
    if not np.issubdtype(a.dtype, np.number) or np.iscomplexobj(a) or a.dtype == np.bool_:
        raise ValueError('counts must contain real nonnegative integers')
    if not np.isfinite(a).all() or (a < 0).any() or (a > MAX_EXACT_FLOAT_INTEGER).any():
        raise ValueError('counts must be finite, nonnegative and exactly representable')
    if (a != np.floor(a)).any():
        raise ValueError('fractional state counts are not supported by the fixed-margin null')
    c = np.ascontiguousarray(a, dtype=np.int64)
    # A Python-integer sum avoids an overflow before validation.
    total = sum(int(v) for v in c.ravel())
    if total < 1 or total > MAX_EXACT_FLOAT_INTEGER:
        raise ValueError('invalid or excessively large table total')
    if (c.sum(axis=1) == 0).any():
        raise ValueError('every retained climate cell must contain records')
    if w.ndim != 1 or w.shape[0] != c.shape[0]:
        raise ValueError('weights must have one entry per climate cell')
    if not np.issubdtype(w.dtype, np.number) or np.iscomplexobj(w) or w.dtype == np.bool_:
        raise ValueError('weights must be positive real numbers')
    w = np.ascontiguousarray(w, dtype=np.float64)
    if not np.isfinite(w).all() or (w <= 0).any():
        raise ValueError('weights must be finite and strictly positive')
    if not np.isclose(w.sum(), 1.0, rtol=0.0, atol=1e-12):
        raise ValueError('weights must already sum to one')
    return c, w


def _entropy(probabilities):
    return -xlogy(probabilities, probabilities).sum(axis=-1)


def _mi_batch(counts, weights):
    """MI for (..., E, S) tables; input margins and weights are prevalidated."""
    n = counts.sum(axis=-1)
    p = counts / n[..., :, None]
    pooled = np.sum(p * weights[:, None], axis=-2)
    alpha = np.sum(_entropy(p) * weights, axis=-1)
    gamma = _entropy(pooled)
    mi = gamma - alpha
    # Tiny negative roundoff is a property of entropy subtraction, not an
    # invitation to truncate the separately returned null-centered quantity.
    max_information = float(_entropy(weights))
    if not np.isfinite(mi).all() or np.any(mi < -TOL) or np.any(mi > max_information + TOL):
        raise ArithmeticError('weighted mutual information violated its bounds')
    return np.maximum(mi, 0.0)


def mi_from_counts(counts, weights):
    """Observed weighted MI from an E by 27 integer contingency table."""
    c, w = _validated(counts, weights)
    return float(_mi_batch(c, w))


def _null_seed(row, col, weights, seed):
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)):
        raise ValueError('seed must be an integer')
    # These are precisely the data determining the null distribution. Tables
    # with the same margins and weights share the same numerical null draws,
    # even if their observed climate-phenotype association differs.
    h = hashlib.sha256(b'azami-fixed-margin-mi-v1\0')
    h.update(str(int(seed)).encode('ascii'))
    for value in (row, col):
        value = np.asarray(value, dtype='<i8')
        h.update(np.asarray(value.shape, dtype='<i8').tobytes())
        h.update(value.tobytes())
    h.update(np.asarray(weights, dtype='<f8').tobytes())
    return int.from_bytes(h.digest()[:8], 'big')


def centered_mi(counts, weights, draws, seed):
    """Return observed MI and its fixed-row/column-margin null excess.

    Row margins are the record counts in this comparison's retained climate
    cells; column margins are the phenotype counts within that same support.
    The caller's fixed common-climate weights are applied to every draw.
    No p value is calculated. ``null_mcse`` measures numerical integration
    error in the null mean, not ecological or spatial sampling uncertainty.
    """
    c, w = _validated(counts, weights)
    if isinstance(draws, (bool, np.bool_)) or not isinstance(draws, (int, np.integer)) or draws < 2:
        raise ValueError('draws must be an integer of at least two')
    draws = int(draws)
    row, col = c.sum(axis=1), c.sum(axis=0)
    numeric_seed = _null_seed(row, col, w, seed)
    active = col > 0
    # Zero columns are deterministic under the fixed margins. Omitting them
    # from the temporary numerical table does not change the 27-state model.
    small_col = col[active]
    # With just one climate cell or one occupied phenotype state, every
    # admissible table has exactly zero MI. Patefield's sampler need not
    # support these degenerate shapes, so return their exact distribution.
    if len(row) == 1 or len(small_col) == 1:
        return dict(raw=0.0, null_mean=0.0, null_sd=0.0, null_mcse=0.0,
                    centered=0.0,
                    records=int(row.sum()), climate_cells=len(row),
                    occupied_trait_states=int(active.sum()),
                    draws=draws, numeric_seed=numeric_seed)
    rng = np.random.default_rng(numeric_seed)
    observed = float(_mi_batch(c[:, active], w))
    null_values = np.empty(draws, dtype=np.float64)
    for start in range(0, draws, NULL_BATCH_SIZE):
        stop = min(start + NULL_BATCH_SIZE, draws)
        tables = random_table.rvs(row, small_col, size=stop-start,
                                  method='patefield', random_state=rng)
        if tables.shape != (stop-start, len(row), len(small_col)):
            raise ArithmeticError('unexpected random-table output shape')
        # The null preserves both margins exactly, including zero categories.
        if not np.all(tables.sum(axis=-1) == row) or not np.all(tables.sum(axis=-2) == small_col):
            raise ArithmeticError('random table did not preserve the requested margins')
        null_values[start:stop] = _mi_batch(tables, w)
    baseline = float(null_values.mean())
    null_sd = float(null_values.std(ddof=1))
    return dict(raw=observed, null_mean=baseline, null_sd=null_sd,
                null_mcse=null_sd / math.sqrt(draws),
                centered=observed-baseline,
                records=int(row.sum()), climate_cells=len(row),
                occupied_trait_states=int(active.sum()),
                draws=draws, numeric_seed=numeric_seed)


def conservative_quantile(values, quantile, side='upper'):
    """A rank quantile retaining undefined replicates on the adverse side.

    All nonfinite entries (including NaN/None) represent undefined replicates.
    They become +inf for an upper bound, or -inf for a lower bound, BEFORE
    selecting the rank. Upper bounds use NumPy's method='higher'; lower
    bounds use method='lower'. Ranks are evaluated by indexing rather than
    interpolation, so infinity cannot create a NaN.
    Nothing is dropped; the original number of bootstrap replicates is used.
    """
    a = np.asarray(values, dtype=np.float64)
    if a.ndim != 1 or not len(a):
        raise ValueError('quantiles require a nonempty one-dimensional array')
    if side not in ('upper', 'lower'):
        raise ValueError('side must be upper or lower')
    if isinstance(quantile, (bool, np.bool_)) or not np.isfinite(quantile) or not 0 <= quantile <= 1:
        raise ValueError('quantile must be between zero and one')
    a = a.copy()
    a[~np.isfinite(a)] = np.inf if side == 'upper' else -np.inf
    position = (len(a)-1) * float(quantile)
    rank = int(math.ceil(position) if side == 'upper' else math.floor(position))
    return float(np.partition(a, rank)[rank])


def self_test():
    """Independent finite examples, limits and input contracts; no real data."""
    started = time.perf_counter()
    checks = []

    def pad(a):
        a = np.asarray(a, dtype=np.int64)
        return np.pad(a, ((0, 0), (0, STATES-a.shape[1])))

    def direct_kl(a, weights):
        # Independent scalar KL definition, rather than entropy subtraction.
        probs = [[float(x) / sum(row) for x in row] for row in a]
        pooled = [sum(float(weights[i])*probs[i][j] for i in range(len(a)))
                  for j in range(len(a[0]))]
        return sum(float(weights[i])*p*math.log(p/pooled[j])
                   for i, pr in enumerate(probs) for j, p in enumerate(pr) if p > 0)

    independent = pad([[10, 10, 10], [30, 30, 30]])
    perfect = pad([[20, 0], [0, 20]])
    constant = pad([[20], [40]])
    w = np.array([.2, .8])
    np.testing.assert_allclose(mi_from_counts(independent, w), 0, atol=1e-14)
    np.testing.assert_allclose(mi_from_counts(perfect, w), -sum(w*np.log(w)), atol=1e-14)
    np.testing.assert_allclose(mi_from_counts(constant, w), 0, atol=1e-14)
    np.testing.assert_allclose(mi_from_counts(pad([[1, 2, 3]]), [1.]), 0, atol=1e-14)
    checks.append('independence, deterministic association, constant phenotype and one-cell limits')

    for degenerate, weights in ((constant, w), (pad([[1, 2, 3]]), [1.]),
                                (pad([[1]]), [1.])):
        exact_zero = centered_mi(degenerate, weights, 4096, 20261214)
        assert all(exact_zero[key] == 0.0 for key in
                   ('raw', 'null_mean', 'null_sd', 'null_mcse', 'centered'))
        assert exact_zero['records'] == int(degenerate.sum())
        assert exact_zero['climate_cells'] == len(degenerate)
        assert exact_zero['occupied_trait_states'] == int(np.count_nonzero(degenerate.sum(axis=0)))
        assert exact_zero['draws'] == 4096
        assert exact_zero['numeric_seed'] == _null_seed(
            degenerate.sum(axis=1), degenerate.sum(axis=0), weights, 20261214)
        assert exact_zero == centered_mi(degenerate, weights, 4096, 20261214)
    checks.append('constant phenotype and single-cell centered MI return exact zero nulls')

    # Enumerate all equally likely choices of the three labelled records in
    # the first climate cell; the second gets the remaining three records.
    # This independently produces the fixed-margin permutation distribution.
    labels = np.array([0, 0, 1, 1, 2, 2])
    total = np.bincount(labels, minlength=3)
    exact_values = []
    table_multiplicity = {}
    for chosen in combinations(range(len(labels)), 3):
        first = np.bincount(labels[list(chosen)], minlength=3)
        small = np.vstack((first, total-first))
        exact_values.append(direct_kl(small, w))
        key = tuple(small.ravel())
        table_multiplicity[key] = table_multiplicity.get(key, 0) + 1
    exact_mean = float(np.mean(exact_values))
    pmf_mean = probability_sum = 0.
    for key, multiplicity in table_multiplicity.items():
        small = np.array(key).reshape(2, 3)
        prob = float(random_table.pmf(small, [3, 3], [2, 2, 2]))
        np.testing.assert_allclose(prob, multiplicity/20, atol=1e-14, rtol=0)
        probability_sum += prob
        pmf_mean += prob*direct_kl(small, w)
    np.testing.assert_allclose(probability_sum, 1., atol=1e-14)
    np.testing.assert_allclose(pmf_mean, exact_mean, atol=1e-14)
    toy = pad([[2, 1, 0], [0, 1, 2]])
    result = centered_mi(toy, w, 32768, 20261214)
    np.testing.assert_allclose(result['raw'], direct_kl(toy, w), atol=1e-14)
    if abs(result['null_mean']-exact_mean) > 6*result['null_mcse'] + 1e-12:
        raise AssertionError('fixed-margin Monte Carlo missed independently enumerated expectation')
    checks.append('weighted fixed-margin null agrees with exact labelled-record enumeration and table PMF')

    repeat = centered_mi(toy, w, 32768, 20261214)
    assert result == repeat and result['centered']-repeat['centered'] == 0.
    same_margins = pad([[1, 1, 1], [1, 1, 1]])
    same = centered_mi(same_margins, w, 32768, 20261214)
    assert same['null_mean'] == result['null_mean']
    assert same['centered'] < 0, 'negative null-centered estimates must not be clipped'
    np.testing.assert_allclose(result['centered']-same['centered'],
                               result['raw']-same['raw'], atol=1e-14)
    checks.append('deterministic identical-arm cancellation, same-margin common null, and negative centered value')

    perm = np.random.default_rng(81).permutation(STATES)
    np.testing.assert_allclose(mi_from_counts(toy[:, perm], w), mi_from_counts(toy, w), atol=1e-14)
    np.testing.assert_allclose(mi_from_counts(toy[::-1], w[::-1]), mi_from_counts(toy, w), atol=1e-14)
    small = centered_mi(perfect, [.5, .5], 16384, 13)
    large = centered_mi(perfect*10, [.5, .5], 16384, 13)
    assert small['null_mean'] > large['null_mean'] + 6*(small['null_mcse']+large['null_mcse'])
    np.testing.assert_allclose(small['raw'], large['raw'], atol=1e-14)
    assert large['centered'] > small['centered'], 'finite null centering must not be mislabelled universally unbiased'
    checks.append('raw relabelling invariance and residual sample-size dependence of null-centered MI')

    # One undefined value in twenty is retained in each adverse 5% tail.
    assert np.isposinf(conservative_quantile([-1.]*19+[np.nan], .95, 'upper'))
    assert np.isposinf(conservative_quantile([1.]*19+[np.nan], .95, 'upper'))
    assert np.isneginf(conservative_quantile([-1.]*19+[np.nan], .05, 'lower'))
    assert conservative_quantile([-1.]*999, .95, 'upper') == -1.
    assert np.isneginf(conservative_quantile([np.nan]*20, .05, 'lower'))
    assert np.isposinf(conservative_quantile([None], .95, 'upper'))
    assert conservative_quantile([4., 1., 2., 3.], .5, 'upper') == float(np.quantile([4., 1., 2., 3.], .5, method='higher'))
    assert conservative_quantile([4., 1., 2., 3.], .5, 'lower') == float(np.quantile([4., 1., 2., 3.], .5, method='lower'))
    checks.append('undefined replicates remain adverse quantile mass; no valid-only interval')

    invalid = [(np.ones((2, 26), dtype=int), [.5, .5]),
               (np.zeros((2, 27), dtype=int), [.5, .5]),
               (toy-.5, w), (toy.astype(float)+.25, w),
               (toy, [0., 1.]), (toy, [.4, .4]), (toy, [np.nan, .5]),
               (toy, [[.2, .8]]), (toy.astype(bool), w)]
    nan_table = toy.astype(float); nan_table[0, 0] = np.nan
    invalid.append((nan_table, w))
    for c, ww in invalid:
        try:
            mi_from_counts(c, ww)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid MI input was accepted')
    for bad_draws in (0, 1, 2.5, True):
        try:
            centered_mi(toy, w, bad_draws, 1)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid draw count was accepted')
    checks.append('invalid count, weight and draw contracts are rejected')
    report = dict(status='PASS', check_groups=checks,
                  exact_weighted_null_mean=exact_mean,
                  numerical_null_mean=result['null_mean'],
                  numerical_null_mcse=result['null_mcse'],
                  repeated_roster_raw_mi=small['raw'],
                  null_floor_40_records=small['null_mean'],
                  null_floor_400_records=large['null_mean'],
                  elapsed_seconds=time.perf_counter()-started)
    return report


if __name__ == '__main__':
    import sys
    if sys.argv[1:] not in ([], ['--self-test']):
        raise SystemExit('Usage: part2_climatic_mi_core.py [--self-test]')
    print(json.dumps(self_test(), ensure_ascii=False, indent=2, allow_nan=False))
