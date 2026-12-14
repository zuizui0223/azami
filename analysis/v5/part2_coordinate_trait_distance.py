"""Direct geographic distance and floral semivariance in original observations.

Uniform distinct-observation pair draws retain different observations at the
same coordinates. No observer column, climate input, thinning, geographic
aggregation, or fitted response model enters this descriptive analysis.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd


SOURCE_REF = "f1878a751234fada5d961215864237d164a69884"
INVENTORY_BLOB = "e9c8b64826cdd157700fe045bf7a0658fb800f66"
SPECIES = ("Cirsium arvense", "Cirsium vulgare")
AXES = ("chroma", "angle", "outline")
ENDPOINTS = (*AXES, "joint")
EXPECTED_COUNTS = {"Cirsium arvense": (45875, 40577), "Cirsium vulgare": (30560, 44077)}
GROUPS = ("native_all", "introduced_all", "native_europe", "introduced_north_america")
GROUP_LABELS = {"native_all": "Native: all", "introduced_all": "Introduced: all", "native_europe": "Native: Europe", "introduced_north_america": "Introduced: North America"}
DISTANCE_EDGES = np.array([0., 1., 10., 100., 900., 2000., 5000., 10000., np.inf])
N_BINS = len(DISTANCE_EDGES) - 1
EARTH_KM = 6371.0088
PAIR_DRAWS = 2_000_000
CHUNK_SIZE = 100_000
BASE_SEED = 20261214
TOL = 1e-8
TABLES = ("distance_bins", "sampling_summary", "native_scaling", "group_traits", "group_inventory")
FIGURES = ("joint_distance_curves.png", "trait_distance_curves.png")
FORBIDDEN_COLUMNS = {"obs_id", "photo_id", "user_id", "observer_id", "latitude", "longitude", "observed_on", "record_index", "pair_i", "pair_j"}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def git_blob(raw):
    return hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()


def seed_for(species, group):
    message = f"{BASE_SEED}|coordinate_trait_distance|{species}|{group}".encode()
    return int.from_bytes(hashlib.sha256(message).digest()[:8], "little")


def distinct_pairs(rng, records, count):
    """Uniform ordered i != j; symmetric quantities give uniform unordered pairs."""
    if records < 2:
        raise ValueError("Distinct-observation pairs require at least two observations")
    a = rng.integers(0, records, size=count)
    b = rng.integers(0, records - 1, size=count)
    b += b >= a
    return a, b


def great_circle_km(rad_a, rad_b):
    """Haversine on [latitude, longitude] radians; stable at zero and antipodes."""
    d = rad_b - rad_a
    h = np.sin(d[:, 0] / 2) ** 2 + np.cos(rad_a[:, 0]) * np.cos(rad_b[:, 0]) * np.sin(d[:, 1] / 2) ** 2
    h = np.clip(h, 0., 1.)
    return 2 * EARTH_KM * np.arctan2(np.sqrt(h), np.sqrt(1 - h))


def distance_bins(km):
    if not np.isfinite(km).all() or (km < 0).any():
        raise ValueError("Invalid sampled geographic distance")
    labels = np.searchsorted(DISTANCE_EDGES[1:], km, side="right")
    if (labels >= N_BINS).any():
        raise ValueError("Distance outside fixed bins")
    return labels


def pair_semivariance(a, b):
    axes = .5 * (a - b) ** 2
    values = np.column_stack((axes, axes.sum(axis=1)))
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite standardized squared trait difference")
    return values


def variance_baseline(z):
    """E[half squared distinct-pair difference] equals sample variance, ddof=1."""
    if len(z) < 2:
        return np.full(4, np.nan)
    variances = np.var(z, axis=0, ddof=1)
    # Exact constant columns have zero pair differences even if mean rounding
    # leaves a tiny positive value in a generic variance implementation.
    variances[np.ptp(z, axis=0) == 0] = 0.
    return np.r_[variances, variances.sum()]


class BinnedMoments:
    """Merge centered moments, avoiding cancellation in MC variance estimates."""
    def __init__(self):
        self.n = np.zeros(N_BINS, dtype=np.int64)
        self.mean = np.zeros((N_BINS, 4))
        self.m2 = np.zeros((N_BINS, 4))
        self.distance_sum = np.zeros(N_BINS)

    def merge(self, n, mean, m2, distance_sum):
        total = self.n + n
        delta = mean - self.mean
        fraction = np.divide(n, total, out=np.zeros(N_BINS), where=total > 0)
        cross = np.divide(self.n * n, total, out=np.zeros(N_BINS), where=total > 0)
        self.m2 += m2 + delta ** 2 * cross[:, None]
        self.mean += delta * fraction[:, None]
        self.n = total
        self.distance_sum += distance_sum

    def add(self, labels, values, km):
        n = np.bincount(labels, minlength=N_BINS)
        sums = np.column_stack([np.bincount(labels, weights=values[:, j], minlength=N_BINS) for j in range(4)])
        mean = np.divide(sums, n[:, None], out=np.zeros_like(sums), where=n[:, None] > 0)
        residual = values - mean[labels]
        m2 = np.column_stack([np.bincount(labels, weights=residual[:, j] ** 2, minlength=N_BINS) for j in range(4)])
        self.merge(n, mean, m2, np.bincount(labels, weights=km, minlength=N_BINS))

    def overall(self):
        n = int(self.n.sum())
        if not n:
            return 0, np.full(4, np.nan), np.full(4, np.nan), np.nan
        mean = (self.n[:, None] * self.mean).sum(axis=0) / n
        m2 = (self.m2 + self.n[:, None] * (self.mean - mean) ** 2).sum(axis=0)
        return n, mean, m2, float(self.distance_sum.sum() / n)


def numeric_summary(n, mean, m2, baseline):
    raw = float(mean) if n else np.nan
    se = math.sqrt(max(0., float(m2)) / (n * (n - 1))) if n >= 2 else np.nan
    valid_scale = bool(np.isfinite(baseline) and baseline > 0)
    return dict(pair_draws=int(n), semivariance=raw, analytic_random_pair_semivariance=float(baseline),
        relative_semivariance=raw / baseline if n and valid_scale else np.nan,
        semivariance_mcse=se, relative_semivariance_mcse=se / baseline if valid_scale else np.nan,
        status="no_sampled_pairs" if not n else "undefined_zero_group_variance" if not valid_scale else "descriptive_one_sampled_pair" if n == 1 else "descriptive")


def analyze_group(meta, z, coords):
    records = len(z)
    baseline = variance_baseline(z)
    halves = [BinnedMoments(), BinnedMoments()]
    seen = np.zeros((N_BINS, records), dtype=bool)
    same_coordinates = np.zeros(N_BINS, dtype=np.int64)
    zero_distances = np.zeros(N_BINS, dtype=np.int64)
    seed = seed_for(meta["species"], meta["group"])
    rng = np.random.default_rng(seed)
    half_size = PAIR_DRAWS // 2
    if PAIR_DRAWS % 2 or half_size % CHUNK_SIZE:
        raise ValueError("Frozen chunks must divide each numerical half-stream")
    if records >= 2:
        radians = np.deg2rad(coords)
        for start in range(0, PAIR_DRAWS, CHUNK_SIZE):
            a, b = distinct_pairs(rng, records, CHUNK_SIZE)
            if np.any(a == b):
                raise ValueError("Same observation appeared at both pair endpoints")
            km = great_circle_km(radians[a], radians[b])
            labels = distance_bins(km)
            values = pair_semivariance(z[a], z[b])
            halves[start // half_size].add(labels, values, km)
            seen[labels, a] = True
            seen[labels, b] = True
            same = np.all(coords[a] == coords[b], axis=1)
            same_coordinates += np.bincount(labels[same], minlength=N_BINS)
            zero_distances += np.bincount(labels[km == 0], minlength=N_BINS)
    total = BinnedMoments()
    for half in halves:
        total.merge(half.n, half.mean, half.m2, half.distance_sum)
    expected = PAIR_DRAWS if records >= 2 else 0
    if int(total.n.sum()) != expected or any(int(half.n.sum()) != expected // 2 for half in halves):
        raise ValueError("Pair or half-stream accounting failure")
    active = total.n > 0
    np.testing.assert_allclose(total.mean[active, 3], total.mean[active, :3].sum(axis=1), rtol=0, atol=TOL)
    rows = []
    for k in range(N_BINS):
        n = int(total.n[k])
        unique = int(seen[k].sum())
        if unique > min(records, 2 * n):
            raise ValueError("Invalid sampled endpoint count")
        for j, trait in enumerate(ENDPOINTS):
            row = dict(**meta, trait=trait, distance_bin=k,
                lower_km=float(DISTANCE_EDGES[k]), upper_km=float(DISTANCE_EDGES[k + 1]) if np.isfinite(DISTANCE_EDGES[k + 1]) else np.nan,
                upper_open_ended=bool(k == N_BINS - 1), mean_km=float(total.distance_sum[k] / n) if n else np.nan,
                unique_record_endpoints=unique, same_coordinate_pair_draws=int(same_coordinates[k]), zero_distance_pair_draws=int(zero_distances[k]),
                **numeric_summary(n, total.mean[k, j], total.m2[k, j], baseline[j]))
            for h, half in enumerate(halves, start=1):
                count = int(half.n[k])
                row[f"half{h}_pair_draws"] = count
                row[f"half{h}_mean_km"] = float(half.distance_sum[k] / count) if count else np.nan
                row[f"half{h}_semivariance"] = float(half.mean[k, j]) if count else np.nan
                row[f"half{h}_relative_semivariance"] = float(half.mean[k, j] / baseline[j]) if count and baseline[j] > 0 else np.nan
            rows.append(row)
    n, mean, m2, mean_km = total.overall()
    half_totals = [half.overall() for half in halves]
    overall = []
    for j, trait in enumerate(ENDPOINTS):
        row = dict(**meta, trait=trait, requested_pair_draws=PAIR_DRAWS, seed=seed,
            unique_record_endpoints=int(seen.any(axis=0).sum()), mean_km=mean_km,
            same_coordinate_pair_draws=int(same_coordinates.sum()), zero_distance_pair_draws=int(zero_distances.sum()),
            **numeric_summary(n, mean[j], m2[j], baseline[j]))
        row["sample_mean_minus_analytic_baseline"] = float(mean[j] - baseline[j]) if n else np.nan
        row["numerical_mcse_units_from_baseline"] = row["sample_mean_minus_analytic_baseline"] / row["semivariance_mcse"] if row["semivariance_mcse"] > 0 else np.nan
        for h, (count, hmean, _, _) in enumerate(half_totals, start=1):
            row[f"half{h}_pair_draws"] = count
            row[f"half{h}_semivariance"] = float(hmean[j]) if count else np.nan
        overall.append(row)
    return rows, overall


def restored_joint(args, inv, source):
    """Reuse the authenticated observer-free coordinate/trait inventory loaders."""
    metadata_key = os.environ.get("AZAMI_METADATA_KEY", "")
    measurement_key = os.environ.get("AZAMI_MEASUREMENTS_KEY", "")
    if len(metadata_key) != 64 or len(measurement_key) != 64:
        raise ValueError("Required authenticated original-source keys unavailable")
    clear = source.decrypt_checked(args.original.read_bytes(), metadata_key, source.ORIGINAL_SEALED_SHA, source.ORIGINAL_SHA, source.ORIGINAL_AAD)
    photos, inconsistencies = inv.checked_photos(clear, source)
    del clear, metadata_key
    authority = source.authority_source(args.authority.read_bytes())
    roster = source.source_roster(photos, authority)
    del photos, authority
    focal = roster.loc[roster.taxon_name.isin(SPECIES)].copy()
    del roster
    clear = source.decrypt_checked(args.measurements.read_bytes(), measurement_key, source.MEASUREMENT_SEALED_SHA, source.MEASUREMENT_SHA, source.MEASUREMENT_AAD)
    measured = inv.checked_measurements(clear)
    del clear, measurement_key
    focal = focal.merge(measured, on="obs_id", how="left", validate="one_to_one", indicator=True, sort=False)
    del measured
    focal["has_measurement"] = focal.pop("_merge").eq("both")
    focal = inv.add_validity(focal)
    wild = focal.loc[focal.eligibility_reason.isin(["include", "range_introduced"])].copy()
    del focal
    if len(wild) != 297622 or "user_id" in wild or not wild.obs_id.is_unique:
        raise ValueError("Original observer-free wild cohort changed")
    wild["range_state"] = np.where(wild.native_primary, "native", "introduced")
    wild["continent_name"] = wild.tdwg1.map(source.CONTINENTS).fillna("unassigned")
    joint = wild.loc[wild.joint_valid].sort_values("obs_id", kind="stable").reset_index(drop=True)
    del wild
    for column in ("latitude", "longitude"):
        joint[column] = pd.to_numeric(joint[column], errors="coerce")
    coords = joint[["latitude", "longitude"]].to_numpy(float)
    if not np.isfinite(coords).all() or (abs(coords[:, 0]) > 90).any() or (abs(coords[:, 1]) > 180).any():
        raise ValueError("Joint-valid source coordinates are invalid")
    counts = {}
    for species in SPECIES:
        counts[species] = tuple(int((joint.taxon_name.eq(species) & joint.range_state.eq(state)).sum()) for state in ("native", "introduced"))
        if counts[species] != EXPECTED_COUNTS[species]:
            raise ValueError("Original joint-valid species/range counts changed")
    if len(joint) != 161089:
        raise ValueError("Original joint-valid observation count changed")
    return joint, counts, inconsistencies


def plot_curves(frame, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style = {"native_all": ("#276994", "-"), "introduced_all": ("#c76531", "-"), "native_europe": ("#276994", "--"), "introduced_north_america": ("#c76531", "--")}
    def panel(ax, species, trait):
        for group in GROUPS:
            rows = frame[frame.species.eq(species) & frame.group.eq(group) & frame.trait.eq(trait)].sort_values("distance_bin")
            color, line = style[group]
            n = int(rows.records.iloc[0])
            ax.errorbar(rows.mean_km, rows.relative_semivariance, yerr=rows.relative_semivariance_mcse,
                color=color, linestyle=line, marker="o", markersize=3.5, linewidth=1.3,
                elinewidth=.55, capsize=1.5, label=f"{GROUP_LABELS[group]} (n={n:,})")
        ax.axhline(1, color=".45", linewidth=.8)
        ax.set_xscale("symlog", linthresh=1)
        ax.set(ylim=(0, None), xlabel="Mean separation within fixed distance band (km)", ylabel="Relative semivariance", title=species + (" — " + trait if trait != "joint" else " — joint 3 traits"))
        ax.set_xticks([0, 1, 10, 100, 1000, 10000])
        ax.set_xticklabels(["0", "1", "10", "100", "1,000", "10,000"])
        ax.grid(alpha=.2)
        ax.legend(fontsize=7.5)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for ax, species in zip(axes, SPECIES):
        panel(ax, species, "joint")
    fig.suptitle("Observed floral differences and geographic separation")
    fig.text(.5, .015, "Random distinct-pair expectation = 1. Error bars: numerical ±1 MCSE, not biological CIs. Groups overlap.", ha="center", fontsize=9)
    fig.tight_layout(rect=(0, .05, 1, .94))
    fig.savefig(output / FIGURES[0], dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    for i, species in enumerate(SPECIES):
        for j, trait in enumerate(AXES):
            panel(axes[i, j], species, trait)
    fig.suptitle("Trait-specific spatial semivariance on the same joint-valid records")
    fig.text(.5, .01, "Native sample SD scaling (ddof=1); normalization by each group's variance. Error bars: numerical ±1 MCSE, not biological CIs.", ha="center", fontsize=9)
    fig.tight_layout(rect=(0, .035, 1, .95))
    fig.savefig(output / FIGURES[1], dpi=180)
    plt.close(fig)


def json_clean(value):
    if isinstance(value, dict):
        return {str(key): json_clean(child) for key, child in value.items()}
    if isinstance(value, (tuple, list)):
        return [json_clean(child) for child in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def run(args):
    from analysis.v5 import part2_coordinate_trait_inventory as inv
    from analysis.v4 import native_introduced_opportunity as source
    helper_bytes = Path(inv.__file__).read_bytes()
    if git_blob(helper_bytes) != INVENTORY_BLOB or tuple(inv.TRAITS) != AXES:
        raise ValueError("Pinned coordinate/trait inventory helper changed")
    joint, counts, inconsistencies = restored_joint(args, inv, source)
    columns = [inv.TRAITS[trait][0] for trait in AXES]
    out = {name: [] for name in TABLES}
    for species in SPECIES:
        frame = joint.loc[joint.taxon_name.eq(species)].copy()
        native = frame.range_state.eq("native")
        raw = frame[columns].to_numpy(float)
        mean, scale = raw[native].mean(axis=0), raw[native].std(axis=0, ddof=1)
        if not np.isfinite(raw).all() or not np.isfinite(scale).all() or (scale <= 0).any():
            raise ValueError("Native standardization requires three finite nonconstant axes")
        z = (raw - mean) / scale
        np.testing.assert_allclose(variance_baseline(z[native]), [1., 1., 1., 3.], rtol=0, atol=TOL)
        for j, trait in enumerate(AXES):
            out["native_scaling"].append(dict(species=species, trait=trait, source_column=columns[j], unit=inv.TRAITS[trait][2], native_joint_records=int(native.sum()), native_mean=float(mean[j]), native_sample_sd=float(scale[j]), sd_ddof=1))
        masks = {
            "native_all": native,
            "introduced_all": frame.range_state.eq("introduced"),
            "native_europe": native & frame.tdwg1.eq(1),
            "introduced_north_america": frame.range_state.eq("introduced") & frame.tdwg1.eq(7),
        }
        for group, mask in masks.items():
            data = frame.loc[mask]
            meta = dict(species=species, group=group, range_state="native" if group.startswith("native") else "introduced", continent_scope="Europe" if group == "native_europe" else "North America" if group == "introduced_north_america" else "all", records=len(data))
            coords = data[["latitude", "longitude"]].to_numpy(float)
            rows, overall = analyze_group(meta, z[mask.to_numpy()], coords)
            out["distance_bins"].extend(rows)
            out["sampling_summary"].extend(overall)
            multiplicity = data.groupby(["latitude", "longitude"]).size().to_numpy(int)
            out["group_inventory"].append(dict(**meta, source_photos=int(data.source_photo_count.sum()), unique_coordinate_pairs=len(multiplicity), records_at_repeated_coordinates=int(multiplicity[multiplicity > 1].sum()), largest_coordinate_multiplicity=int(multiplicity.max()) if len(multiplicity) else 0))
            for trait, column in zip(AXES, columns):
                values = data[column].to_numpy(float)
                description = inv.describe(values)
                description["population_sd"] = description.pop("sd")
                out["group_traits"].append(dict(**meta, trait=trait, unit=inv.TRAITS[trait][2], sample_sd=float(values.std(ddof=1)) if len(values) >= 2 else np.nan, **description))
            print(json.dumps({"species": species, "group": group, "records": len(data), "sampled_pairs": overall[0]["pair_draws"]}), flush=True)
    frames = {name: pd.DataFrame(rows) for name, rows in out.items()}
    expected_rows = {"distance_bins": 256, "sampling_summary": 32, "native_scaling": 6, "group_traits": 24, "group_inventory": 8}
    if {name: len(frame) for name, frame in frames.items()} != expected_rows:
        raise ValueError("Aggregate output roster changed")
    args.output.mkdir(parents=True, exist_ok=False)
    for name, frame in frames.items():
        if FORBIDDEN_COLUMNS & set(frame.columns):
            raise ValueError("Record-level field in aggregate output")
        frame.to_csv(args.output / (name + ".csv"), index=False, float_format="%.17g")
    plot_curves(frames["distance_bins"], args.output)
    receipt = dict(status="COMPLETE_COORDINATE_TRAIT_DISTANCE", aggregate_only=True, source_observations=source.SOURCE_N,
        wild_native_introduced_records=297622, joint_valid_records=len(joint), native_introduced_joint_counts=counts,
        source_ref=SOURCE_REF, inventory_helper_git_blob=INVENTORY_BLOB, inventory_helper_sha256=digest(helper_bytes),
        metadata_within_observation_disagreements=inconsistencies,
        source_sha256=dict(metadata_clear=source.ORIGINAL_SHA, measurements_clear=source.MEASUREMENT_SHA, authority_archive=source.AUTHORITY_ARTIFACT_ZIP_SHA),
        observation_unit="Archived trait-specific observation medians; three traits need not measure the same head or independent plant",
        record_order="Stable lexicographic original observation ID; no observations removed by reordering",
        standardization="Per species: mean and sample SD (ddof=1) across all native joint-valid observations",
        group_definition="All native; all introduced; native TDWG1 Europe=1; introduced TDWG1 North America=7. Regional groups overlap their corresponding all-range group.",
        geographic_distance="Haversine great-circle distance; Earth radius 6371.0088 km", distance_bin_edges_km=[0, 1, 10, 100, 900, 2000, 5000, 10000, "inf"],
        bin_intervals="Left-closed, right-open; last bin is >=10000 km; distance zero is retained",
        pair_draws_per_group=PAIR_DRAWS, chunk_size=CHUNK_SIZE, half_stream_draws=PAIR_DRAWS // 2, base_seed=BASE_SEED,
        pair_sampling="With replacement among pairs: i uniform 0..n-1; j uniform 0..n-2 then increment if j>=i. Same observation excluded; same coordinates and repeated unordered pairs retained.",
        semivariance="0.5 * mean squared standardized difference for each axis; joint is the sum over three axes",
        relative_semivariance="Semivariance divided by the corresponding group's sample variance (joint: variance trace), ddof=1; analytic random distinct-pair expectation is 1",
        mcse="Centered sample second moment across pair draws, divided by n*(n-1) then square root. Numerical integration uncertainty conditional on these fixed records; not biological sampling CI.",
        missing_bin_rule="Zero sampled pairs: means/MCSE NA. One pair: mean retained, MCSE NA. Zero group variance: relative quantities NA. No minimum bin count gate.",
        group_sampling_diagnostics=out["sampling_summary"], rows=expected_rows, observer_columns_read=False, observer_conditions=False,
        observer_weighting=False, record_thinning=False, coordinate_deduplication=False, climate_inputs_used=False, geographic_cell_aggregation=False,
        pvalues=0, biological_confidence_intervals=0, extra_similarity_metrics=0, causal_or_genetic_inference=False,
        numpy_version=np.__version__, code_sha256=digest(Path(__file__).read_bytes()), github_sha=os.environ.get("GITHUB_SHA"),
        file_sha256={path.name: digest(path.read_bytes()) for path in sorted(args.output.iterdir())})
    (args.output / "receipt.json").write_text(json.dumps(json_clean(receipt), indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    expected_files = {name + ".csv" for name in TABLES} | set(FIGURES) | {"receipt.json"}
    if set(path.name for path in args.output.iterdir()) != expected_files:
        raise ValueError("Unexpected aggregate output filename")
    for name in TABLES:
        if FORBIDDEN_COLUMNS & set(pd.read_csv(args.output / (name + ".csv"), nrows=0).columns):
            raise ValueError("Forbidden exported column")
    print(json.dumps({"status": receipt["status"], "joint_valid_records": len(joint), "pair_draws": int(frames["sampling_summary"].query("trait == 'joint'").pair_draws.sum()), "rows": expected_rows}), flush=True)


def self_test():
    z = np.array([[0., 2., 5.], [1., 2., 4.], [3., 2., 0.], [2., 2., 3.]])
    a, b = np.where(~np.eye(len(z), dtype=bool))
    values = pair_semivariance(z[a], z[b])
    np.testing.assert_allclose(values.mean(axis=0), variance_baseline(z), rtol=0, atol=1e-12)
    rng = np.random.default_rng(20261214)
    i, j = distinct_pairs(rng, 4, 1000)
    assert (i != j).all() and (i >= 0).all() and (j < 4).all()
    coords = np.deg2rad(np.array([[0., 0.], [0., 0.], [0., 90.], [0., 180.], [0., 179.], [0., -179.]]))
    distance = great_circle_km(coords[[0, 0, 0, 4]], coords[[1, 2, 3, 5]])
    np.testing.assert_allclose(distance, [0., np.pi * EARTH_KM / 2, np.pi * EARTH_KM, np.pi * EARTH_KM / 90], rtol=0, atol=1e-8)
    np.testing.assert_array_equal(distance_bins(np.array([0., 1., 10., 100., 900., 2000., 5000., 10000.])), np.arange(8))
    labels = np.arange(len(values)) % N_BINS
    km = np.arange(len(values), dtype=float)
    all_at_once, split = BinnedMoments(), BinnedMoments()
    all_at_once.add(labels, values, km)
    for subset in (slice(0, 5), slice(5, None)):
        split.add(labels[subset], values[subset], km[subset])
    np.testing.assert_array_equal(all_at_once.n, split.n)
    np.testing.assert_allclose(all_at_once.mean, split.mean, atol=1e-12, rtol=0)
    np.testing.assert_allclose(all_at_once.m2, split.m2, atol=1e-12, rtol=0)
    n, mean, m2, _ = split.overall()
    np.testing.assert_allclose(mean, values.mean(axis=0), atol=1e-12, rtol=0)
    np.testing.assert_allclose(m2 / (n - 1), values.var(axis=0, ddof=1), atol=1e-12, rtol=0)
    assert np.isnan(numeric_summary(0, 0., 0., 1.)["semivariance"])
    assert np.isnan(numeric_summary(1, 2., 0., 1.)["semivariance_mcse"])
    assert np.isnan(numeric_summary(4, 0., 0., 0.)["relative_semivariance"])
    print("PASS exact distinct-pair variance identity, constant axis, distance boundaries, merged MC moments, zero/one-pair reporting", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path)
    parser.add_argument("--measurements", type=Path)
    parser.add_argument("--authority", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if any(getattr(args, name) is None for name in ("original", "measurements", "authority", "output")):
        parser.error("--original, --measurements, --authority and --output are required")
    if not __package__:
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    run(args)


if __name__ == "__main__":
    main()
