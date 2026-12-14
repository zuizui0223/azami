"""Inspect original coordinates and three continuous floral traits, without observers.

Only authenticated, restored original sources are used. No climate extraction,
observer field, observer weights, observer gate, thinning, or coordinate
deduplication enters this inspection. Export contains aggregate tables/figures.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd


SPECIES = ("Cirsium arvense", "Cirsium vulgare")
TRAITS = {
    "chroma": ("corolla_lab_chroma_median", "corolla_lab_chroma_n_usable_heads", "Lab chroma C*"),
    "angle": ("orientation_angle_degrees_median", "orientation_angle_degrees_n_usable_heads", "Image-referenced angle (degrees)"),
    "outline": ("shape_aspect_ratio_median", "shape_aspect_ratio_n_usable_heads", "Rotated-mask height / width"),
}
PHOTO_FIELDS = ["obs_id", "photo_id", "taxon_name", "taxon_rank", "observed_on", "captive", "obscured", "latitude", "longitude", "coordinate_usable_for_environment", "quality_grade", "positional_accuracy", "geoprivacy"]
MEASUREMENT_FIELDS = ["obs_id"] + [field for value, heads, _ in TRAITS.values() for field in (value, heads)]
FORBIDDEN_COLUMNS = {"obs_id", "photo_id", "user_id", "observer_id", "latitude", "longitude", "observed_on"}
GRID_DEGREES = 5
MAP_MIN_RECORDS = 5
TABLES = ("inventory", "range_status", "trait_summary", "trait_correlations", "coordinate_concentration", "spatial_cells")
FIGURES = ("coordinate_trait_maps.png", "trait_histograms.png")
SOURCE_REF = "3333868299d1c3fc76e551a46d88592148199817"


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def checked_photos(clear, source):
    """Match original source_photos, deliberately never reading its observer field."""
    with zipfile.ZipFile(io.BytesIO(clear)) as archive:
        if archive.testzip() is not None:
            raise ValueError("Original metadata archive CRC failure")
        with archive.open("photo_metadata_merged.csv") as stream:
            photos = pd.read_csv(stream, usecols=PHOTO_FIELDS, dtype={"obs_id": str, "photo_id": str}, low_memory=False)
    if len(photos) != source.SOURCE_PHOTOS or photos.obs_id.nunique() != source.SOURCE_N:
        raise ValueError("Original full photo/observation census changed")
    if photos.obs_id.isna().any() or photos.photo_id.isna().any() or not photos.photo_id.is_unique:
        raise ValueError("Original photo/observation identity is invalid")
    fields = ["taxon_name", "latitude", "longitude", "captive", "obscured", "coordinate_usable_for_environment"]
    inconsistency = (photos.groupby("obs_id", sort=False)[fields].nunique(dropna=False) > 1).sum()
    return photos, {name: int(value) for name, value in inconsistency.items()}


def checked_measurements(clear):
    measured = pd.read_csv(io.BytesIO(clear), usecols=MEASUREMENT_FIELDS, dtype={"obs_id": str}, low_memory=False)
    if measured.obs_id.isna().any() or not measured.obs_id.is_unique:
        raise ValueError("Original measurements lack unique observation IDs")
    for column in MEASUREMENT_FIELDS[1:]:
        measured[column] = pd.to_numeric(measured[column], errors="coerce")
    return measured


def add_validity(frame):
    """The existing load_three_axis validity rule; no extra trait cutoffs."""
    frame = frame.copy()
    for trait, (value, heads, _) in TRAITS.items():
        frame[trait + "_finite"] = np.isfinite(frame[value].to_numpy(float))
        valid = frame[trait + "_finite"] & frame[heads].gt(0)
        if trait == "angle":
            valid &= frame[value].between(0, 180)
        frame[trait + "_valid"] = valid
    frame["joint_finite"] = frame[[trait + "_finite" for trait in TRAITS]].all(axis=1)
    frame["joint_valid"] = frame[[trait + "_valid" for trait in TRAITS]].all(axis=1)
    return frame


def inventory(frame, bool_value):
    output = []
    groups = [("all_focal_species", frame)] + list(frame.groupby("taxon_name", sort=True))
    for species, group in groups:
        lat = pd.to_numeric(group.latitude, errors="coerce").to_numpy(float)
        lon = pd.to_numeric(group.longitude, errors="coerce").to_numpy(float)
        coords = np.isfinite(lat) & np.isfinite(lon) & (abs(lat) <= 90) & (abs(lon) <= 180)
        usable = coords & group.coordinate_usable_for_environment.map(bool_value).eq(True).to_numpy()
        visible = usable & group.obscured.map(bool_value).eq(False).to_numpy()
        wild = visible & group.captive.map(bool_value).eq(False).to_numpy()
        known = group.eligibility_reason.isin(["include", "range_introduced"]).to_numpy()
        if np.any(known & ~wild):
            raise ValueError("Source native/introduced classification violates source coordinate/wild rules")
        stages = [
            ("original_focal_observations", "source", np.ones(len(group), bool)),
            ("numeric_coordinates_valid", "original_focal_observations", coords),
            ("source_coordinate_flag_usable", "numeric_coordinates_valid", usable),
            ("source_unobscured", "source_coordinate_flag_usable", visible),
            ("source_wild", "source_unobscured", wild),
            ("wild_native_or_introduced", "source_wild", known),
            ("measurement_row_joined", "wild_native_or_introduced", known & group.has_measurement.to_numpy()),
        ]
        for trait in TRAITS:
            stages.extend([
                (trait + "_finite", "wild_native_or_introduced", known & group[trait + "_finite"].to_numpy()),
                (trait + "_valid", "wild_native_or_introduced", known & group[trait + "_valid"].to_numpy()),
            ])
        stages.extend((field, "wild_native_or_introduced", known & group[field].to_numpy()) for field in ("joint_finite", "joint_valid"))
        for stage, parent, keep in stages:
            output.append(dict(species=species, stage=stage, parent_stage=parent, observations=int(keep.sum()), source_photos=int(group.loc[keep, "source_photo_count"].sum())))
    return pd.DataFrame(output)


def groups(frame):
    for (species, range_state), group in frame.groupby(["taxon_name", "range_state"], sort=True):
        yield dict(species=species, range_state=range_state, scope="global", continent="all"), group
        for continent, regional in group.groupby("continent_name", sort=True, dropna=False):
            yield dict(species=species, range_state=range_state, scope="continent", continent=str(continent)), regional


def describe(values):
    values = np.asarray(values, float)
    if not len(values):
        return dict.fromkeys(("mean", "sd", "min", "q01", "q05", "q25", "median", "q75", "q95", "q99", "max"), np.nan)
    quantiles = np.quantile(values, [0, .01, .05, .25, .5, .75, .95, .99, 1])
    return dict(mean=float(values.mean()), sd=float(values.std(ddof=0)), **dict(zip(("min", "q01", "q05", "q25", "median", "q75", "q95", "q99", "max"), quantiles)))


def summaries(frame):
    traits, pairs, coordinates = [], [], []
    for meta, group in groups(frame):
        n = len(group)
        for trait, (column, heads, unit) in TRAITS.items():
            keep = group[trait + "_valid"]
            values = group.loc[keep, column].to_numpy(float)
            head_values = group.loc[keep, heads].to_numpy(float)
            finite_heads = head_values[np.isfinite(head_values)]
            raw = group[column].to_numpy(float)
            traits.append(dict(**meta, trait=trait, unit=unit, observations=n, measurement_rows=int(group.has_measurement.sum()), finite_values=int(group[trait + "_finite"].sum()), valid_values=len(values), **describe(values),
                usable_heads_sum=float(finite_heads.sum()), usable_heads_median=float(np.median(finite_heads)) if len(finite_heads) else np.nan,
                usable_heads_q95=float(np.quantile(finite_heads, .95)) if len(finite_heads) else np.nan,
                usable_heads_max=float(finite_heads.max()) if len(finite_heads) else np.nan,
                records_with_multiple_usable_heads=int((head_values > 1).sum()), nonfinite_usable_head_counts=int((~np.isfinite(head_values)).sum()),
                raw_negative_values=int((np.isfinite(raw) & (raw < 0)).sum()), raw_zero_values=int((np.isfinite(raw) & (raw == 0)).sum()),
                raw_angle_outside_0_180=int((np.isfinite(raw) & ((raw < 0) | (raw > 180))).sum()) if trait == "angle" else 0))
        for left, right in (("chroma", "angle"), ("chroma", "outline"), ("angle", "outline")):
            keep = group[left + "_valid"] & group[right + "_valid"]
            values = group.loc[keep, [TRAITS[left][0], TRAITS[right][0]]]
            varying = len(values) >= 2 and values.nunique().gt(1).all()
            ranks = values.rank(method="average").to_numpy(float) if varying else None
            rho = float(np.corrcoef(ranks.T)[0, 1]) if varying else np.nan
            pairs.append(dict(**meta, trait_1=left, trait_2=right, pair_valid_records=len(values), spearman_rho=rho, status="descriptive" if varying else "undefined_constant_or_insufficient_pairs"))
        multiplicity = group.groupby(["latitude", "longitude"], dropna=False).size().to_numpy(int)
        coordinates.append(dict(**meta, observations=n, unique_coordinate_pairs=len(multiplicity), repeated_coordinate_pairs=int((multiplicity > 1).sum()),
            records_at_repeated_coordinates=int(multiplicity[multiplicity > 1].sum()), largest_coordinate_multiplicity=int(multiplicity.max()),
            largest_coordinate_record_share=float(multiplicity.max() / n), coordinate_group_median=float(np.median(multiplicity)), coordinate_group_q95=float(np.quantile(multiplicity, .95)),
            joint_valid_records=int(group.joint_valid.sum())))
    return pd.DataFrame(traits), pd.DataFrame(pairs), pd.DataFrame(coordinates)


def map_cells(frame):
    """Coarse display summaries only; the record-level analysis frame is unchanged."""
    copy = frame.copy()
    copy["grid_row"] = np.minimum(np.floor((copy.latitude.to_numpy(float) + 90) / GRID_DEGREES).astype(int), 180 // GRID_DEGREES - 1)
    copy["grid_col"] = np.floor(((copy.longitude.to_numpy(float) + 180) % 360) / GRID_DEGREES).astype(int)
    rows, hidden = [], []
    for (species, range_state), group in copy.groupby(["taxon_name", "range_state"], sort=True):
        suppressed_cells = suppressed_records = 0
        for (i, j), cell in group.groupby(["grid_row", "grid_col"], sort=True):
            if len(cell) < MAP_MIN_RECORDS:
                suppressed_cells += 1
                suppressed_records += len(cell)
                continue
            row = dict(species=species, range_state=range_state, grid_lat_center_deg=(i + .5) * GRID_DEGREES - 90, grid_lon_center_deg=(j + .5) * GRID_DEGREES - 180,
                records=len(cell), joint_valid_records=int(cell.joint_valid.sum()))
            for trait, (column, _, _) in TRAITS.items():
                values = cell.loc[cell[trait + "_valid"], column]
                row[trait + "_valid_records"] = len(values)
                row[trait + "_median"] = float(values.median()) if len(values) >= MAP_MIN_RECORDS else np.nan
            rows.append(row)
        hidden.append(dict(species=species, range_state=range_state, display_suppressed_cells=suppressed_cells, display_suppressed_records=suppressed_records, all_records_used_in_summary=len(group)))
    columns = ["species", "range_state", "grid_lat_center_deg", "grid_lon_center_deg", "records", "joint_valid_records"] + [name for trait in TRAITS for name in (trait + "_valid_records", trait + "_median")]
    return pd.DataFrame(rows, columns=columns), hidden


def figures(frame, cells, output, authority):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize, LogNorm
    from matplotlib.collections import LineCollection
    borders = []
    for feature in authority["geometry"]["features"]:
        geometry = feature["geometry"]
        polygons = [geometry["coordinates"]] if geometry["type"] == "Polygon" else geometry["coordinates"] if geometry["type"] == "MultiPolygon" else []
        for polygon in polygons:
            ring = np.asarray(polygon[0], float)[:, :2]
            # Avoid drawing an artificial world-spanning edge at the dateline.
            for part in np.split(ring, np.flatnonzero(abs(np.diff(ring[:, 0])) > 180) + 1):
                if len(part) >= 2:
                    borders.append(part)
    fig, axes = plt.subplots(2, 4, figsize=(18, 8), sharex=True, sharey=True)
    for i, species in enumerate(SPECIES):
        subset = cells[cells.species.eq(species)]
        for j, trait in enumerate(("records", *TRAITS)):
            ax = axes[i, j]
            if trait == "records":
                column = "records"
                scale = LogNorm(vmin=MAP_MIN_RECORDS, vmax=max(MAP_MIN_RECORDS + 1, int(cells.records.max()) if len(cells) else MAP_MIN_RECORDS + 1))
                title = "Records per display cell"
            else:
                column = trait + "_median"
                all_values = frame.loc[frame[trait + "_valid"], TRAITS[trait][0]]
                lo, hi = (float(all_values.min()), float(all_values.max())) if len(all_values) else (0., 1.)
                scale = Normalize(vmin=lo, vmax=hi if hi > lo else lo + 1.)
                title = TRAITS[trait][2]
            for range_state, marker in (("native", "o"), ("introduced", "s")):
                values = subset[subset.range_state.eq(range_state) & subset[column].notna()]
                points = ax.scatter(values.grid_lon_center_deg, values.grid_lat_center_deg, c=values[column], s=14, marker=marker, cmap="viridis", norm=scale, linewidths=0, alpha=.85)
            ax.add_collection(LineCollection(borders, colors=".78", linewidths=.3, zorder=0))
            fig.colorbar(points, ax=ax, shrink=.65)
            ax.set(xlim=(-180, 180), ylim=(-90, 90), title=title, xticks=(-180, -90, 0, 90, 180), yticks=(-90, 0, 90))
            ax.grid(alpha=.2)
            if j == 0:
                ax.set_ylabel(species + "\nLatitude")
            if i == 1:
                ax.set_xlabel("Longitude")
    fig.suptitle("Original wild observations: 5-degree display cells; circle=native, square=introduced\nCells or trait summaries below 5 records are hidden for display only", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, .92))
    fig.savefig(output / FIGURES[0], dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(2, 3, figsize=(13, 7))
    for j, (trait, (column, _, title)) in enumerate(TRAITS.items()):
        complete = frame.loc[frame[trait + "_valid"], column]
        lo, hi = (float(complete.min()), float(complete.max())) if len(complete) else (0., 1.)
        edges = np.linspace(lo, hi if hi > lo else lo + 1., 61)
        for i, species in enumerate(SPECIES):
            ax = axes[i, j]
            for range_state, color in (("native", "#276994"), ("introduced", "#c76531")):
                keep = frame.taxon_name.eq(species) & frame.range_state.eq(range_state) & frame[trait + "_valid"]
                values = frame.loc[keep, column]
                if len(values):
                    ax.hist(values, bins=edges, density=True, histtype="step", linewidth=1.5, color=color, label=f"{range_state}: n={len(values):,}")
            ax.set(xlabel=title, ylabel="Record density", title=species)
            ax.legend(fontsize=8)
    fig.suptitle("Continuous observation-level medians; all eligible records, no observer weighting or climate filter")
    fig.tight_layout(rect=(0, 0, 1, .95))
    fig.savefig(output / FIGURES[1], dpi=160)
    plt.close(fig)


def run(args):
    # Import only pure source/authority utilities; never call inherited execute/aggregate.
    from analysis.v4 import native_introduced_opportunity as source
    from analysis.v4.native_range_status import bool_value
    metadata_key = os.environ.get("AZAMI_METADATA_KEY", "")
    measurement_key = os.environ.get("AZAMI_MEASUREMENTS_KEY", "")
    if len(metadata_key) != 64 or len(measurement_key) != 64:
        raise ValueError("Required authenticated original-source keys unavailable")
    clear = source.decrypt_checked(args.original.read_bytes(), metadata_key, source.ORIGINAL_SEALED_SHA, source.ORIGINAL_SHA, source.ORIGINAL_AAD)
    photos, inconsistent = checked_photos(clear, source)
    del clear, metadata_key
    authority = source.authority_source(args.authority.read_bytes())
    roster = source.source_roster(photos, authority)
    del photos
    focal = roster.loc[roster.taxon_name.isin(SPECIES)].copy()
    del roster
    clear = source.decrypt_checked(args.measurements.read_bytes(), measurement_key, source.MEASUREMENT_SEALED_SHA, source.MEASUREMENT_SHA, source.MEASUREMENT_AAD)
    measured = checked_measurements(clear)
    del clear, measurement_key
    measurement_rows = len(measured)
    focal = focal.merge(measured, on="obs_id", how="left", validate="one_to_one", indicator=True, sort=False)
    focal["has_measurement"] = focal.pop("_merge").eq("both")
    del measured
    if "user_id" in focal or not focal.obs_id.is_unique:
        raise ValueError("Unexpected observer input or duplicated observation grain")
    focal = add_validity(focal)
    wild = focal.loc[focal.eligibility_reason.isin(["include", "range_introduced"])].copy()
    if len(wild) != 297622:
        raise ValueError("Original all-wild focal native/introduced census changed")
    wild["range_state"] = np.where(wild.native_primary, "native", "introduced")
    wild["continent_name"] = wild.tdwg1.map(source.CONTINENTS).fillna("unassigned")
    for column in ("latitude", "longitude"):
        wild[column] = pd.to_numeric(wild[column], errors="coerce")
    if not np.isfinite(wild[["latitude", "longitude"]].to_numpy(float)).all():
        raise ValueError("Authenticated wild roster unexpectedly contains missing coordinates")
    traits, correlations, concentration = summaries(wild)
    cells, hidden = map_cells(wild)
    frames = {
        "inventory": inventory(focal, bool_value),
        "range_status": focal.groupby(["taxon_name", "native_range_status", "eligibility_reason"], dropna=False).agg(observations=("source_photo_count", "size"), source_photos=("source_photo_count", "sum")).reset_index().rename(columns={"taxon_name": "species"}),
        "trait_summary": traits, "trait_correlations": correlations,
        "coordinate_concentration": concentration, "spatial_cells": cells,
    }
    args.output.mkdir(parents=True, exist_ok=False)
    for name, frame in frames.items():
        if FORBIDDEN_COLUMNS & set(frame.columns):
            raise ValueError("Record-level identity or coordinate column in aggregate export")
        frame.to_csv(args.output / (name + ".csv"), index=False, float_format="%.17g")
    figures(wild, cells, args.output, authority)
    receipt = dict(status="COMPLETE_COORDINATE_TRAIT_INVENTORY", aggregate_only=True,
        source_photos=source.SOURCE_PHOTOS, source_observations=source.SOURCE_N,
        original_focal_observations=len(focal), all_wild_native_introduced_records=len(wild), archived_measurement_rows=measurement_rows,
        data_unit="One original observation with archived trait-specific medians; not one photo, one head, or one unique plant",
        trait_definitions={trait: dict(value_column=column, usable_head_column=heads, unit=unit, valid_rule="finite value and usable heads > 0" + (" and 0 <= angle <= 180" if trait == "angle" else "")) for trait, (column, heads, unit) in TRAITS.items()},
        trait_definition_source=f"https://github.com/zuizui0223/azami/blob/{SOURCE_REF}/analysis/v5/phenotype_three_axis.py",
        trait_contract_source=f"https://github.com/zuizui0223/azami/blob/{SOURCE_REF}/legacy/ch1_global/v2/ontology/ch1_continuous_trait_contract.csv",
        image_measurement_limits="Angle is image-referenced (0 up, 90 horizontal, 180 down), outline is the bounding height/width after PCA-based mask rotation, chroma is image-derived; three medians need not measure the same head.",
        metadata_within_observation_disagreements=inconsistent,
        metadata_disagreement_handling="Diagnostic only; original first-photo metadata rule is retained without new exclusions.",
        observer_columns_read=False, observer_conditions=False, observer_weighting=False, record_thinning=False,
        coordinates_deduplicated=False, climate_inputs_used=False, climate_missingness_filter=False,
        old_161089_climate_complete_roster_required=False, new_pvalues=0,
        coordinate_bounds_exported=False, map_grid_degrees=GRID_DEGREES, map_min_records=MAP_MIN_RECORDS,
        map_rule="5-degree cell centers; a cell requires 5 records, and a trait median requires 5 valid records. This changes display only.",
        map_display_coverage=hidden, rows={name: len(frame) for name, frame in frames.items()},
        source_sha256=dict(metadata_clear=source.ORIGINAL_SHA, measurements_clear=source.MEASUREMENT_SHA, authority_archive=source.AUTHORITY_ARTIFACT_ZIP_SHA),
        code_sha256=digest(Path(__file__).read_bytes()), github_sha=os.environ.get("GITHUB_SHA"),
        file_sha256={path.name: digest(path.read_bytes()) for path in sorted(args.output.iterdir())})
    (args.output / "receipt.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    expected = {name + ".csv" for name in TABLES} | set(FIGURES) | {"receipt.json"}
    if set(path.name for path in args.output.iterdir()) != expected:
        raise ValueError("Unexpected aggregate output file")
    for name in TABLES:
        header = pd.read_csv(args.output / (name + ".csv"), nrows=0).columns
        if FORBIDDEN_COLUMNS & set(header):
            raise ValueError("Forbidden export schema")
    print(json.dumps({"status": receipt["status"], "source_observations": source.SOURCE_N, "all_wild_native_introduced_records": len(wild), "joint_valid_records": int(wild.joint_valid.sum()), "rows": receipt["rows"]}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, required=True)
    parser.add_argument("--measurements", type=Path, required=True)
    parser.add_argument("--authority", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not __package__:
        sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    run(args)


if __name__ == "__main__":
    main()
