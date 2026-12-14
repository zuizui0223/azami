"""Enumerate all distinct unordered observation pairs below 10 km.

This resolves numerical pair-sampling error in the first two existing distance
bins. It does not change records, traits, native scaling, group definitions,
distance bins, or the relative-semivariance baseline of the parent analysis.
Only aggregates are exported; no observations or individual pairs are written.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import scipy
from scipy.spatial import cKDTree


PARENT_DISTANCE_SHA256 = "bd54558a5e80d461eec5d0942ad8ec4248d694b9c31fb8fe12b5a8e1f709b9cf"
QUERY_BATCH = 256
MAX_DISTANCE_KM = 10.
CHORD_TOLERANCE = 1e-12
EXACT_BINS = (0, 1)
OUTPUTS = {"local_exact.csv", "receipt.json"}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def sphere_coordinates(radians):
    latitude, longitude = radians[:, 0], radians[:, 1]
    return np.column_stack((np.cos(latitude) * np.cos(longitude), np.cos(latitude) * np.sin(longitude), np.sin(latitude)))


def enumerate_local(meta, z, coords, D, batch_size=QUERY_BATCH):
    """Query spatial candidates in batches and evaluate each unordered pair once."""
    records = len(z)
    if not 1 <= batch_size <= QUERY_BATCH or coords.shape != (records, 2) or z.shape != (records, 3):
        raise ValueError("Invalid exact-enumeration input shape or query batch")
    if not np.isfinite(z).all() or not np.isfinite(coords).all():
        raise ValueError("Nonfinite exact-enumeration input")
    baseline = D.variance_baseline(z)
    moments = D.BinnedMoments()
    seen = np.zeros((2, records), dtype=bool)
    same_coordinates = np.zeros(2, dtype=np.int64)
    zero_distances = np.zeros(2, dtype=np.int64)
    candidate_pairs = rejected_pairs = query_batches = largest_compute_chunk = 0
    radians = np.deg2rad(coords)

    def consume(a, b):
        nonlocal candidate_pairs, rejected_pairs, largest_compute_chunk
        if not np.all(b > a):
            raise ValueError("Exact enumeration violated unique unordered-pair order")
        candidate_pairs += len(a)
        largest_compute_chunk = max(largest_compute_chunk, len(a))
        km = D.great_circle_km(radians[a], radians[b])
        keep = km < MAX_DISTANCE_KM
        rejected_pairs += int((~keep).sum())
        a, b, km = a[keep], b[keep], km[keep]
        if not len(a):
            return
        labels = D.distance_bins(km)
        if not np.isin(labels, EXACT_BINS).all():
            raise ValueError("Retained pair escaped the first two fixed distance bins")
        moments.add(labels, D.pair_semivariance(z[a], z[b]), km)
        seen[labels, a] = True
        seen[labels, b] = True
        same = np.all(coords[a] == coords[b], axis=1)
        same_coordinates[:] += np.bincount(labels[same], minlength=2)
        zero_distances[:] += np.bincount(labels[km == 0], minlength=2)

    if records >= 2:
        xyz = sphere_coordinates(radians)
        tree = cKDTree(xyz)
        chord = 2 * np.sin(MAX_DISTANCE_KM / (2 * D.EARTH_KM))
        for start in range(0, records, batch_size):
            stop = min(start + batch_size, records)
            neighborhoods = tree.query_ball_point(xyz[start:stop], chord + CHORD_TOLERANCE, return_sorted=True)
            query_batches += 1
            left, right, buffered = [], [], 0

            def flush():
                nonlocal buffered
                if not buffered:
                    return
                a, b = np.concatenate(left), np.concatenate(right)
                for at in range(0, len(a), D.CHUNK_SIZE):
                    consume(a[at:at + D.CHUNK_SIZE], b[at:at + D.CHUNK_SIZE])
                left.clear()
                right.clear()
                buffered = 0

            for offset, neighbors in enumerate(neighborhoods):
                i = start + offset
                j = np.asarray(neighbors, dtype=np.intp)
                j = j[j > i]
                if not len(j):
                    continue
                left.append(np.full(len(j), i, dtype=np.intp))
                right.append(j)
                buffered += len(j)
                if buffered >= D.CHUNK_SIZE:
                    flush()
            flush()
    retained = int(moments.n.sum())
    possible_pairs = records * (records - 1) // 2
    if candidate_pairs != retained + rejected_pairs or candidate_pairs > possible_pairs or moments.n[2:].any():
        raise ValueError("Exact unordered-pair accounting failure")
    active = moments.n > 0
    np.testing.assert_allclose(moments.mean[active, 3], moments.mean[active, :3].sum(axis=1), rtol=0, atol=D.TOL)
    rows = []
    for k in EXACT_BINS:
        n = int(moments.n[k])
        endpoints = int(seen[k].sum())
        if endpoints > min(records, 2 * n):
            raise ValueError("Exact-bin endpoint accounting failure")
        for j, trait in enumerate(D.ENDPOINTS):
            variance = float(baseline[j])
            valid_scale = bool(np.isfinite(variance) and variance > 0)
            value = float(moments.mean[k, j]) if n else np.nan
            rows.append(dict(**meta, trait=trait, distance_bin=k,
                lower_km=float(D.DISTANCE_EDGES[k]), upper_km=float(D.DISTANCE_EDGES[k + 1]), upper_open_ended=False,
                evaluation_method="all_distinct_unordered_observation_pairs_in_bin", status="exact_enumeration",
                value_status="empty_bin" if not n else "undefined_zero_group_variance" if not valid_scale else "defined",
                exact_unordered_pairs=n, unique_record_endpoints=endpoints,
                mean_km=float(moments.distance_sum[k] / n) if n else np.nan,
                same_coordinate_unordered_pairs=int(same_coordinates[k]), zero_distance_unordered_pairs=int(zero_distances[k]),
                semivariance=value, analytic_random_pair_semivariance=variance,
                relative_semivariance=value / variance if n and valid_scale else np.nan,
                semivariance_mcse=0. if n else np.nan,
                relative_semivariance_mcse=0. if n and valid_scale else np.nan))
    diagnostics = dict(**meta, possible_unordered_pairs=possible_pairs, query_batches=query_batches,
        maximum_query_batch_records=min(batch_size, records) if records >= 2 else 0,
        largest_pair_compute_chunk=largest_compute_chunk, queried_candidate_unordered_pairs=candidate_pairs,
        rejected_pairs_at_or_above_10km=rejected_pairs, exact_unordered_pairs_below_10km=retained,
        exact_unordered_pairs_by_bin={str(k): int(moments.n[k]) for k in EXACT_BINS},
        unique_record_endpoints_by_bin={str(k): int(seen[k].sum()) for k in EXACT_BINS},
        same_coordinate_unordered_pairs_by_bin={str(k): int(same_coordinates[k]) for k in EXACT_BINS},
        analytic_random_pair_semivariance=dict(zip(D.ENDPOINTS, baseline.tolist())))
    return rows, diagnostics


def run(args, D):
    from analysis.v5 import part2_coordinate_trait_inventory as inv
    from analysis.v4 import native_introduced_opportunity as source
    parent_bytes = Path(D.__file__).read_bytes()
    helper_bytes = Path(inv.__file__).read_bytes()
    if digest(parent_bytes) != PARENT_DISTANCE_SHA256:
        raise ValueError("Frozen parent distance analysis changed")
    if D.git_blob(helper_bytes) != D.INVENTORY_BLOB or tuple(inv.TRAITS) != D.AXES:
        raise ValueError("Frozen observer-free inventory helper changed")
    joint, source_counts, inconsistencies = D.restored_joint(args, inv, source)
    columns = [inv.TRAITS[trait][0] for trait in D.AXES]
    rows, group_receipts, scaling = [], [], []
    for species in D.SPECIES:
        frame = joint.loc[joint.taxon_name.eq(species)].copy()
        native = frame.range_state.eq("native")
        raw = frame[columns].to_numpy(float)
        mean = raw[native].mean(axis=0)
        scale = raw[native].std(axis=0, ddof=1)
        if not np.isfinite(raw).all() or not np.isfinite(scale).all() or (scale <= 0).any():
            raise ValueError("Frozen native standardization is undefined")
        z = (raw - mean) / scale
        np.testing.assert_allclose(D.variance_baseline(z[native]), [1., 1., 1., 3.], rtol=0, atol=D.TOL)
        for j, trait in enumerate(D.AXES):
            scaling.append(dict(species=species, trait=trait, native_joint_records=int(native.sum()), native_mean=float(mean[j]), native_sample_sd=float(scale[j]), sd_ddof=1))
        masks = {
            "native_all": native,
            "introduced_all": frame.range_state.eq("introduced"),
            "native_europe": native & frame.tdwg1.eq(1),
            "introduced_north_america": frame.range_state.eq("introduced") & frame.tdwg1.eq(7),
        }
        for group, mask in masks.items():
            data = frame.loc[mask]
            meta = dict(species=species, group=group,
                range_state="native" if group.startswith("native") else "introduced",
                continent_scope="Europe" if group == "native_europe" else "North America" if group == "introduced_north_america" else "all",
                records=len(data))
            values, diagnostic = enumerate_local(meta, z[mask.to_numpy()], data[["latitude", "longitude"]].to_numpy(float), D)
            rows.extend(values)
            group_receipts.append(diagnostic)
            print(json.dumps({"species": species, "group": group, "records": len(data), "exact_unordered_pairs_below_10km": diagnostic["exact_unordered_pairs_below_10km"]}), flush=True)
    table = pd.DataFrame(rows)
    if len(table) != 64 or table.duplicated(["species", "group", "distance_bin", "trait"]).any():
        raise ValueError("Exact-local aggregate roster changed")
    if set(table.group) != set(D.GROUPS) or set(table.distance_bin) != set(EXACT_BINS):
        raise ValueError("Unexpected group or distance bin")
    if D.FORBIDDEN_COLUMNS & set(table.columns):
        raise ValueError("Record-level field in exact aggregate output")
    args.output.mkdir(parents=True, exist_ok=False)
    path = args.output / "local_exact.csv"
    table.to_csv(path, index=False, float_format="%.17g")
    receipt = dict(status="COMPLETE_COORDINATE_TRAIT_LOCAL_EXACT", aggregate_only=True,
        source_observations=source.SOURCE_N, wild_native_introduced_records=297622, joint_valid_records=len(joint),
        native_introduced_joint_counts=source_counts, native_scaling=scaling, groups=group_receipts,
        source_ref=D.SOURCE_REF, parent_distance_sha256=digest(parent_bytes), inventory_helper_git_blob=D.INVENTORY_BLOB,
        source_sha256=dict(metadata_clear=source.ORIGINAL_SHA, measurements_clear=source.MEASUREMENT_SHA, authority_archive=source.AUTHORITY_ARTIFACT_ZIP_SHA),
        metadata_within_observation_disagreements=inconsistencies,
        estimator_unchanged=True, bins_km=[[0, 1], [1, 10]], bin_intervals="Left-closed, right-open; strict recomputed great-circle distance <10 km",
        enumeration="Unit-sphere cKDTree query_ball_point; retain neighbor index j>i, then recompute the parent haversine distance and apply the original bins",
        query_batch_max=QUERY_BATCH, candidate_chord_tolerance=CHORD_TOLERANCE,
        tolerance_scope="Candidate retrieval only; no tolerance is added to the <10 km scientific inclusion rule",
        semivariance="0.5 mean squared native-standardized trait difference; joint sums three axes",
        relative_semivariance="Divide by the same group's sample variance (joint: variance trace), ddof=1. Analytic random distinct-pair expectation remains 1.",
        numerical_uncertainty="No Monte Carlo pair sampling. MCSE is 0 for a defined exact mean; empty-bin means and zero-variance relative quantities remain NA. This is not a biological confidence interval.",
        exact_pair_count_definition="Number of distinct unordered observation pairs, not Monte Carlo draws or independent biological replicates",
        duplicate_coordinates_retained=True, observer_columns_read=False, observer_conditions=False,
        observer_weighting=False, record_thinning=False, coordinate_deduplication=False, climate_inputs_used=False,
        no_minimum_pair_count_gate=True, random_pair_draws=0, biological_confidence_intervals=0, pvalues=0,
        interpretation="Exactness removes numerical pair-sampling error in these bins; it does not remove spatial, observer, photographic, or ecological confounding.",
        rows={"local_exact": len(table)}, numpy_version=np.__version__, scipy_version=scipy.__version__,
        code_sha256=digest(Path(__file__).read_bytes()), github_sha=os.environ.get("GITHUB_SHA"), file_sha256={"local_exact.csv": digest(path.read_bytes())})
    (args.output / "receipt.json").write_text(json.dumps(D.json_clean(receipt), indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    if set(path.name for path in args.output.iterdir()) != OUTPUTS:
        raise ValueError("Unexpected exact-local output filename")
    if D.FORBIDDEN_COLUMNS & set(pd.read_csv(path, nrows=0).columns):
        raise ValueError("Forbidden exact-local exported column")
    print(json.dumps({"status": receipt["status"], "joint_valid_records": len(joint), "rows": len(table), "exact_unordered_pairs_below_10km_summed_over_overlapping_groups": sum(group["exact_unordered_pairs_below_10km"] for group in group_receipts)}), flush=True)


def self_test(D):
    """Compare the spatial index against brute-force unordered enumeration."""
    degree = 180 / (np.pi * D.EARTH_KM)
    coords = np.array([[0., 0.], [0., 0.], [0., .5 * degree], [0., 1. * degree],
        [0., (10. - 1e-9) * degree], [0., (10. + 1e-9) * degree],
        [0., 1.], [0., 179.999], [0., -179.999], [50., 50.]])
    index = np.arange(len(coords), dtype=float)
    z = np.column_stack((index, np.ones(len(index)), index ** 2))
    meta = dict(species="fixture", group="fixture", range_state="fixture", continent_scope="fixture", records=len(z))
    rows, diagnostic = enumerate_local(meta, z, coords, D, batch_size=3)
    a, b = np.triu_indices(len(coords), k=1)
    radians = np.deg2rad(coords)
    km = D.great_circle_km(radians[a], radians[b])
    keep = km < MAX_DISTANCE_KM
    a, b, km = a[keep], b[keep], km[keep]
    labels = D.distance_bins(km)
    values = D.pair_semivariance(z[a], z[b])
    baseline = D.variance_baseline(z)
    assert diagnostic["exact_unordered_pairs_below_10km"] == len(a)
    assert diagnostic["maximum_query_batch_records"] <= 3
    assert diagnostic["queried_candidate_unordered_pairs"] == len(a) + diagnostic["rejected_pairs_at_or_above_10km"]
    for k in EXACT_BINS:
        at = labels == k
        expected_count = int(at.sum())
        endpoints = len(np.unique(np.r_[a[at], b[at]]))
        same = int(np.all(coords[a[at]] == coords[b[at]], axis=1).sum())
        for j, trait in enumerate(D.ENDPOINTS):
            row = next(row for row in rows if row["distance_bin"] == k and row["trait"] == trait)
            assert row["exact_unordered_pairs"] == expected_count and row["unique_record_endpoints"] == endpoints
            assert row["same_coordinate_unordered_pairs"] == same and row["status"] == "exact_enumeration"
            np.testing.assert_allclose(row["mean_km"], km[at].mean(), rtol=0, atol=1e-12)
            np.testing.assert_allclose(row["semivariance"], values[at, j].mean(), rtol=0, atol=1e-10)
            assert row["semivariance_mcse"] == 0
            if baseline[j] > 0:
                np.testing.assert_allclose(row["relative_semivariance"], values[at, j].mean() / baseline[j], rtol=0, atol=1e-12)
                assert row["relative_semivariance_mcse"] == 0
            else:
                assert np.isnan(row["relative_semivariance"])
    far = np.array([[0., 0.], [0., 90.]])
    empty, _ = enumerate_local(dict(meta, records=2), z[:2], far, D)
    assert all(row["exact_unordered_pairs"] == 0 and np.isnan(row["semivariance"]) for row in empty)
    single, _ = enumerate_local(dict(meta, records=1), z[:1], far[:1], D)
    assert all(row["exact_unordered_pairs"] == 0 and np.isnan(row["relative_semivariance"]) for row in single)
    print("PASS exact spatial-index/brute-force pair identity, duplicate coordinates, dateline, strict 10km boundary, constant axis, empty bins and singleton", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path)
    parser.add_argument("--measurements", type=Path)
    parser.add_argument("--authority", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if not __package__:
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from analysis.v5 import part2_coordinate_trait_distance as D
    if args.self_test:
        self_test(D)
        return
    if any(getattr(args, name) is None for name in ("original", "measurements", "authority", "output")):
        parser.error("--original, --measurements, --authority and --output are required")
    run(args, D)


if __name__ == "__main__":
    main()
