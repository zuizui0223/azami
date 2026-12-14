"""Spatially reweighted joint empirical predictions and energy scores.

This module has no data reader and knows nothing about observers.  It accepts
continuous climate/trait arrays and already-fixed climate target weights,
scales and spatial folds.  A conditional predictor is the climate-kernel
weighted *joint* empirical distribution of the training trait vectors; the
baseline is their target-weighted unconditional joint empirical distribution.

The geometry is fixed before resampling.  Block multipliers refit all training
probabilities and reweight the held-out evaluation records.  Thus uncertainty
is conditional on the supplied climate weights, metric, neighbourhoods and
folds; it is not a bootstrap of those nuisance choices.

Energy loss is estimated by independent draws (A_l, B_l) from the original
training distribution.  A resampled distribution is evaluated using exact
normalizing constants and importance multipliers, so the loss numerator is an
unbiased Monte Carlo estimate even after resampling.  No pairwise k-by-k
distance matrix, phenotype bins, row thinning or phenotype mean regression is
used.  Ratio summaries have the usual finite-Monte-Carlo ratio approximation.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
import time
from typing import Callable

import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree


KERNEL_DESCRIPTION = "exp(-0.5*(distance/kth_distance)**2), including all boundary ties"
MC_CACHE_DTYPE = np.float32


def _real_array(value, name, *, ndim):
    out = np.asarray(value)
    if out.ndim != ndim or not np.issubdtype(out.dtype, np.number) or np.iscomplexobj(out):
        raise ValueError(f"{name} must be a real {ndim}-dimensional numeric array")
    out = np.asarray(out, dtype=np.float64)
    if not np.isfinite(out).all():
        raise ValueError(f"{name} must be finite")
    return out


def _block_array(value, name, length):
    a = np.asarray(value)
    if a.ndim != 1 or len(a) != length or not np.issubdtype(a.dtype, np.integer):
        raise ValueError(f"{name} must contain one nonnegative integer per record")
    if len(a) and (a < 0).any():
        raise ValueError(f"{name} must be nonnegative")
    return a.astype(np.int64, copy=False)


def weighted_quantile(values, weights, probabilities):
    """A deterministic weighted empirical inverse CDF, with no interpolation."""
    v = np.asarray(values, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    q = np.asarray(probabilities, dtype=np.float64)
    ok = np.isfinite(v) & np.isfinite(w) & (w > 0)
    if not ok.any():
        return np.full(q.shape, np.nan)
    order = np.argsort(v[ok], kind="stable")
    vals, ww = v[ok][order], w[ok][order]
    cdf = np.cumsum(ww)
    cdf /= cdf[-1]
    return vals[np.minimum(np.searchsorted(cdf, q, side="left"), len(vals) - 1)]


def _ess(weights):
    w = np.asarray(weights, dtype=np.float64)
    return float(w.sum() ** 2 / np.dot(w, w)) if np.dot(w, w) > 0 else 0.0


@dataclass
class EnergyCache:
    """One fitted distribution family for one held-out target subset.

    Arrays involving records stay in memory and are not public deliverables.
    ``evaluate`` returns only sums over the full target subset, one column per
    independent Monte Carlo draw.  Aggregating these arrays across folds
    preserves a direct numerical Monte Carlo error estimate.
    """

    model: str
    block_a: np.ndarray
    block_b: np.ndarray
    distance_a: np.ndarray
    distance_b: np.ndarray
    distance_ab: np.ndarray
    training_block_mass: np.ndarray | csr_matrix
    test_q: np.ndarray
    test_blocks: np.ndarray
    n_blocks: int
    diagnostics: dict

    @property
    def draws(self):
        return int(self.block_a.shape[1])

    @property
    def records(self):
        return int(len(self.test_q))

    @property
    def cache_bytes(self):
        arrays = (self.block_a, self.block_b, self.distance_a,
                  self.distance_b, self.distance_ab, self.test_q, self.test_blocks)
        size = sum(a.nbytes for a in arrays)
        if isinstance(self.training_block_mass, csr_matrix):
            size += sum(a.nbytes for a in (self.training_block_mass.data,
                                          self.training_block_mass.indices,
                                          self.training_block_mass.indptr))
        else:
            size += self.training_block_mass.nbytes
        return int(size)

    def evaluate(self, block_multipliers, progress: Callable | None = None):
        """Refit empirical probabilities for every row of block multipliers.

        ``block_multipliers`` has shape (R, n_blocks).  The first row should be
        all ones when the caller wants a point estimate alongside resamples.
        The same globally indexed block multiplier must be used in training
        and evaluation, in every domain/fold/species, for a joint resample.

        Returns a dict with ``numerators`` (R, draws) and ``denominators`` (R,).
        Divide only after summing folds.  Zero-mass undefined replicates are
        retained as NaN, never discarded.  Exp(1) multipliers are positive and
        do not generate such empty resamples.
        """
        m = np.asarray(block_multipliers, dtype=np.float64)
        if m.ndim == 1:
            m = m[None, :]
        if (m.ndim != 2 or m.shape[1] != self.n_blocks
                or not np.isfinite(m).all() or (m < 0).any()):
            raise ValueError("block_multipliers must be finite, nonnegative R by n_blocks")
        rows = len(m)
        numerator = np.full((rows, self.draws), np.nan, dtype=np.float64)
        denominator = np.zeros(rows, dtype=np.float64)
        # The float32 cache has <= 2**-24 relative rounding error per stored
        # positive distance.  This bound is accumulated before cancellation.
        rounding_bound_num = np.full(rows, np.nan, dtype=np.float64)
        for r, mult in enumerate(m):
            evaluation_weight = self.test_q * mult[self.test_blocks]
            denominator[r] = evaluation_weight.sum()
            if denominator[r] <= 0:
                if progress is not None:
                    progress(r + 1, rows)
                continue
            z = self.training_block_mass @ mult
            if self.model == "baseline":
                z = float(z)
                if z <= 0 or not np.isfinite(z):
                    if progress is not None:
                        progress(r + 1, rows)
                    continue
            else:
                z = np.asarray(z).ravel()
                if ((z <= 0) & (evaluation_weight > 0)).any() or not np.isfinite(z).all():
                    if progress is not None:
                        progress(r + 1, rows)
                    continue
                # Unsupported zero-evaluation-weight records contribute zero.
                z = np.where(z > 0, z, 1.0)
            f1 = evaluation_weight / z
            f2 = f1 / z
            ma, mb = mult[self.block_a], mult[self.block_b]
            a = np.einsum("i,ij,ij->j", f1, ma, self.distance_a, optimize=False)
            b = np.einsum("i,ij,ij->j", f1, mb, self.distance_b, optimize=False)
            ab = np.einsum("i,ij,ij,ij->j", f2, ma, mb, self.distance_ab, optimize=False)
            numerator[r] = .5 * (a + b - ab)
            rounding_bound_num[r] = float(.5 * np.mean(a + b + ab) * (2.0 ** -24))
            if progress is not None:
                progress(r + 1, rows)
        return dict(numerators=numerator, denominators=denominator,
                    rounding_bound_numerators=rounding_bound_num)


def build_predictor(Xtrain, Ytrain, train_q, train_blocks,
                    Xtest, Ytest, test_q, test_blocks, *,
                    model="conditional", k=512, draws=256, seed=20261214,
                    n_blocks=None, workers=1):
    """Build one fixed-geometry joint empirical predictor and score cache.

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
        da[row] = np.linalg.norm(ytr[aa] - yte[row], axis=1)
        db[row] = np.linalg.norm(ytr[bb] - yte[row], axis=1)
        dab[row] = np.linalg.norm(ytr[aa] - ytr[bb], axis=1)
    if not all(np.isfinite(arr).all() for arr in (da, db, dab)):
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
    cache = EnergyCache(model, a_blocks, b_blocks, da, db, dab,
                        training_block_mass, wte.copy(), bte.copy(), n_blocks, diagnostics)
    cache.diagnostics["cache_bytes"] = cache.cache_bytes
    cache.diagnostics["build_seconds"] = time.perf_counter() - started
    return cache


def skill_and_mcse(baseline_draw_losses, conditional_draw_losses):
    """Skill and delta-method numerical MCSE, preserving paired draw columns.

    Inputs have shape (..., independent_draws) and are already aggregated
    across evaluation records/folds.  They must be divided by the common
    evaluation denominator before calling this helper.  For every leading
    index the ratio uses means across columns, not the mean of column ratios.
    """
    baseline = np.asarray(baseline_draw_losses, dtype=np.float64)
    conditional = np.asarray(conditional_draw_losses, dtype=np.float64)
    if baseline.shape != conditional.shape or baseline.ndim < 1 or baseline.shape[-1] < 2:
        raise ValueError("loss arrays must have matching shapes and at least two draw columns")
    b, c = baseline.mean(axis=-1), conditional.mean(axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        skill = 1.0 - c / b
        influence = -conditional / b[..., None] + (c / b ** 2)[..., None] * baseline
        mcse = influence.std(axis=-1, ddof=1) / math.sqrt(baseline.shape[-1])
    valid = np.isfinite(b) & np.isfinite(c) & (b > 0)
    skill, mcse = np.where(valid, skill, np.nan), np.where(valid, mcse, np.nan)
    influence = np.where(valid[..., None], influence, np.nan)
    return dict(skill=skill, mcse=mcse, influence=influence,
                baseline_loss=b, conditional_loss=c,
                baseline_loss_mcse=baseline.std(axis=-1, ddof=1) / math.sqrt(baseline.shape[-1]),
                conditional_loss_mcse=conditional.std(axis=-1, ddof=1) / math.sqrt(baseline.shape[-1]))


def contrast_and_mcse(native_baseline, native_conditional,
                      introduced_baseline, introduced_conditional):
    """Introduced skill minus native skill and its paired numerical MCSE."""
    native = skill_and_mcse(native_baseline, native_conditional)
    introduced = skill_and_mcse(introduced_baseline, introduced_conditional)
    if native["influence"].shape != introduced["influence"].shape:
        raise ValueError("native and introduced loss arrays must have matching shapes")
    influence = introduced["influence"] - native["influence"]
    return dict(delta=introduced["skill"] - native["skill"],
                mcse=influence.std(axis=-1, ddof=1) / math.sqrt(influence.shape[-1]),
                native=native, introduced=introduced, influence=influence)


def guarded_bounds(estimates, mcse, *, guard=6.0, lower=.05, upper=.95):
    """Outward numerical guard followed by noninterpolated bootstrap ranks.

    These are the percentile limits of the supplied block-weighted resamples,
    not a claim of exact finite-sample frequentist coverage.  Undefined
    resamples remain adverse infinities instead of being dropped.
    """
    a, s = np.asarray(estimates, dtype=np.float64), np.asarray(mcse, dtype=np.float64)
    if a.ndim != 1 or a.shape != s.shape or len(a) < 1 or (s[np.isfinite(s)] < 0).any():
        raise ValueError("estimates and mcse must be matching nonempty vectors")
    if not 0 <= lower < upper <= 1 or not np.isfinite(guard) or guard < 0:
        raise ValueError("invalid confidence ranks or numerical guard")
    valid = np.isfinite(a) & np.isfinite(s)
    lo = np.where(valid, a - guard * s, -np.inf)
    hi = np.where(valid, a + guard * s, np.inf)
    ilo = int(math.floor((len(a) - 1) * lower))
    ihi = int(math.ceil((len(a) - 1) * upper))
    return dict(lower=float(np.partition(lo, ilo)[ilo]),
                upper=float(np.partition(hi, ihi)[ihi]),
                lower_rank=ilo, upper_rank=ihi, resamples=int(len(a)),
                undefined=int((~valid).sum()), guard=float(guard))


def self_test():
    """Finite reference examples and scientific failure cases; synthetic only."""
    from scipy.spatial.distance import cdist

    started = time.perf_counter()
    checks = []

    # A two-point distribution has independently enumerable exact losses.
    x = np.zeros((2, 5))
    y = np.array([[0., 0., 0.], [2., 0., 0.]])
    query = np.array([[1., 0., 0.]])
    cfg = dict(k=1, draws=65536, seed=167, n_blocks=3)
    args = (x, y, [.25, .75], np.array([0, 1]), np.zeros((1, 5)),
            query, np.array([1.]), np.array([2]))
    base = build_predictor(*args, model="baseline", **cfg)
    conditional = build_predictor(*args, model="conditional", **cfg)
    # k=1 must include BOTH tied climates, so neither record order nor the
    # requested k can arbitrarily change their joint empirical distribution.
    assert conditional.diagnostics["neighborhood_records_min"] == 2
    multipliers = np.array([[1., 1., 1.], [3., 1., 2.], [6., 2., 4.]])
    baseline_out = base.evaluate(multipliers)
    conditional_out = conditional.evaluate(multipliers)
    np.testing.assert_array_equal(baseline_out["numerators"], conditional_out["numerators"])
    loss = baseline_out["numerators"] / baseline_out["denominators"][:, None]
    exact = np.array([.625, .5, .5])
    se = loss.std(axis=1, ddof=1) / math.sqrt(cfg["draws"])
    assert np.all(np.abs(loss.mean(axis=1) - exact) <= 6 * se + 1e-6)
    np.testing.assert_allclose(loss[1], loss[2], atol=0, rtol=0)
    paired = skill_and_mcse(loss, loss)
    np.testing.assert_allclose(paired["skill"], 0, atol=0)
    np.testing.assert_allclose(paired["mcse"], 0, atol=1e-16)
    checks.append("exact two-point energy, inclusive climate ties, and weighted refitting")

    # General joint vectors and a nonconstant conditional kernel.  This exact
    # reference computes both finite sums directly, without using the cache.
    rng = np.random.default_rng(8001)
    xt, yt, xe, ye = rng.normal(size=(7, 5)), rng.normal(size=(7, 3)), rng.normal(size=(4, 5)), rng.normal(size=(4, 3))
    q = np.arange(1., 8.)
    train_blocks = np.arange(7)
    evaluation_blocks = np.arange(7, 11)
    cache = build_predictor(xt, yt, q, train_blocks, xe, ye, np.ones(4), evaluation_blocks,
                            k=7, draws=65536, seed=572, n_blocks=11)
    mm = np.vstack([np.ones(11), rng.exponential(size=11)])
    got = cache.evaluate(mm)
    got_loss = got["numerators"] / got["denominators"][:, None]
    dydy = cdist(yt, yt)
    expectations = []
    for mult in mm:
        total, weight_sum = 0., 0.
        for j in range(4):
            dd = np.linalg.norm(xt - xe[j], axis=1)
            pp = q * np.exp(-.5 * (dd / dd.max()) ** 2) * mult[train_blocks]
            pp /= pp.sum()
            val = float(pp @ np.linalg.norm(yt - ye[j], axis=1) - .5 * pp @ dydy @ pp)
            total += mult[evaluation_blocks[j]] * val
            weight_sum += mult[evaluation_blocks[j]]
        expectations.append(total / weight_sum)
    se = got_loss.std(axis=1, ddof=1) / math.sqrt(cache.draws)
    assert np.all(np.abs(got_loss.mean(axis=1) - expectations) <= 6 * se + 1e-6)
    checks.append("general multivariate energy matches independent finite double sums")

    # Climate changes only dependence: conditional trait means and every
    # univariate marginal stay the same.  A mean-only model cannot detect it.
    n = 256
    climate = np.repeat([-1., 1.], n // 2)
    sign = np.tile([-1., 1.], n // 2)
    xx = np.column_stack([climate, np.zeros((n, 4))])
    yy = np.column_stack([sign, sign * climate, np.zeros(n)])
    train_block = np.arange(n) % 16
    test_block = 16 + np.arange(n) % 16
    x_eval, y_eval = xx.copy(), yy.copy()
    for value in (-1., 1.):
        np.testing.assert_allclose(yy[climate == value].mean(axis=0), 0, atol=0)
    out = {}
    for model in ("baseline", "conditional"):
        cc = build_predictor(xx, yy, np.ones(n), train_block, x_eval, y_eval,
                             np.ones(n), test_block, model=model,
                             k=32, draws=256, seed=903, n_blocks=32)
        rr = cc.evaluate(np.ones((1, 32)))
        out[model] = rr["numerators"] / rr["denominators"][:, None]
    joint = skill_and_mcse(out["baseline"], out["conditional"])
    assert float(joint["skill"][0] - 6 * joint["mcse"][0]) > .1
    checks.append("zero-mean climate-dependent joint covariance is detected")

    # The independence example has the exact same four joint vectors at each
    # climate.  Coupled empirical predictions must therefore agree exactly.
    independent_y = np.tile(np.array([[-1., -1., 0.], [-1., 1., 0.],
                                      [1., -1., 0.], [1., 1., 0.]]), (n // 4, 1))
    independent_out = {}
    for model in ("baseline", "conditional"):
        cc = build_predictor(xx, independent_y, np.ones(n), train_block,
                             x_eval, independent_y, np.ones(n), test_block,
                             model=model, k=32, draws=256, seed=903, n_blocks=32)
        rr = cc.evaluate(np.ones((1, 32)))
        independent_out[model] = rr["numerators"] / rr["denominators"][:, None]
    np.testing.assert_allclose(independent_out["baseline"], independent_out["conditional"], atol=1e-12, rtol=0)
    checks.append("climate-independent joint distribution yields zero paired skill")

    # A reversed association has strong skill in its own domain but fails
    # native-to-introduced transfer.  Failure of transfer alone is not loss
    # of climatic organization.
    native_y = np.column_stack([climate, np.zeros((n, 2))])
    introduced_y = -native_y
    reversed_out = {}
    for name, training_y, eval_y in (("native", native_y, native_y),
                                       ("introduced", introduced_y, introduced_y),
                                       ("transfer", native_y, introduced_y)):
        scores = {}
        for model in ("baseline", "conditional"):
            cc = build_predictor(xx, training_y, np.ones(n), train_block,
                                 x_eval, eval_y, np.ones(n), test_block,
                                 model=model, k=32, draws=256, seed=988, n_blocks=32)
            rr = cc.evaluate(np.ones((1, 32)))
            scores[model] = rr["numerators"] / rr["denominators"][:, None]
        reversed_out[name] = skill_and_mcse(scores["baseline"], scores["conditional"])
    assert float(reversed_out["native"]["skill"][0]) == 1.0
    assert float(reversed_out["introduced"]["skill"][0]) == 1.0
    assert float(reversed_out["transfer"]["skill"][0]) < -2.0
    checks.append("reversed strong organization is distinguished from failed transfer")

    # Invalid replicates are retained rather than silently deleted.
    guard = guarded_bounds(np.r_[np.zeros(37), np.nan, np.nan], np.zeros(39))
    assert guard["undefined"] == 2 and math.isinf(guard["lower"]) and math.isinf(guard["upper"])
    checks.append("undefined bootstrap values retain adverse rank bounds")
    return dict(status="PASS", checks=checks, elapsed_seconds=time.perf_counter() - started,
                joint_covariance_skill=float(joint["skill"][0]),
                joint_covariance_mcse=float(joint["mcse"][0]),
                reverse_transfer_skill=float(reversed_out["transfer"]["skill"][0]),
                uses_real_phenotypes=False)

