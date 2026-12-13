#!/usr/bin/env python3
"""Audit the authenticated PR328 aggregate artifact and export descriptive tables.

This script uses only the supplied real-data aggregate artifacts. It does not
import the original estimators, simulate data, reconstruct absent cell counts,
or independently recompute the rarefaction expectations. Monte Carlo standard
errors remain numerical diagnostics, never sampling confidence intervals.

Usage from any working directory:
    python audit_jtnm_diversity_depth_20261214.py
    python audit_jtnm_diversity_depth_20261214.py --data-dir PATH --output-dir PATH --source-dir PATH

The default data and output directories are adjacent to this script's source
directory. No original input file is modified.
"""

import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys
import zipfile


TOLERANCE = 1e-8
DEPTHS = (20, 50, 100)
MODES = ("weighted", "unweighted", "rarefied")
TRAITS = ("joint", "chroma", "angle", "outline")
COMPONENTS = ("alpha", "beta", "gamma")
METRICS = tuple(f"{family}_{part}" for family in ("H", "D1", "D2") for part in COMPONENTS)
MC_FIELDS = ("beta_MC_SE", "alpha_MC_check", "alpha_MC_SE")
COLLISION_FIELDS = (
    "distinct_alpha_collision",
    "distinct_gamma_collision",
    "distinct_beta_concentration_difference",
)
SPECIES = ("Cirsium arvense", "Cirsium vulgare")
CASE_FIELDS = (
    "species", "comparison", "representation", "resolution", "measure", "weight",
    "background", "continent", "region", "scale",
)
MODE_DESCRIPTIONS = {
    "weighted": "All retained records with original weights on this depth's support",
    "unweighted": "All retained records with uniform within-cell record weights on the same support",
    "rarefied": "Fixed records per retained cell; exact E[H_alpha] and Monte Carlo E[H_beta]; D1 exponentiates expected entropy",
}
PINNED_ARTIFACTS = {
    "azami_pr327_16670504896.zip": "e7b536d43f0a908f09b3236419034b04f9ef6a2ad9ce2d052b46dabfbd971bec",
    "azami_pr328_16672598917.zip": "9cf1a386bd06f389875b48b8c3dfb356cef8c6672c5f26c6871bdc8c69f53fcf",
}
SOURCE_REF = "4c482f14d981a65e1ac21b5ccd2c8f620924fbbc"
PINNED_SOURCE_BLOBS = {
    "jtnm_diversity_depth.py": "3f3e31a6999a809151002816f17b2de3ef08bb27",
    "jtnm_trait_diversity.py": "73008e92f1463a54fe0a0a41c46b645bb3b935d0",
    "jtnm-trait-diversity-depth.yml": "556c424b21140f2d445b0ce7546de1be15e37afb",
}


class AuditError(RuntimeError):
    """A failed real-data invariant or authenticated-input check."""


class Checks:
    def __init__(self):
        self.counts = collections.Counter()
        self.maximum_absolute_error = collections.defaultdict(float)

    def require(self, condition, category, location):
        self.counts[category] += 1
        if not condition:
            raise AuditError(f"{category}: {location}")

    def close(self, actual, expected, category, location):
        error = abs(actual - expected)
        self.maximum_absolute_error[category] = max(self.maximum_absolute_error[category], error)
        self.require(math.isfinite(error) and error <= TOLERANCE, category, location)


def sha256(raw):
    return hashlib.sha256(raw).hexdigest()


def git_blob_sha(raw):
    return hashlib.sha1(b"blob " + str(len(raw)).encode("ascii") + b"\0" + raw).hexdigest()


def parse_json(raw):
    def reject_constant(value):
        raise AuditError(f"Nonfinite JSON constant: {value}")
    return json.loads(raw, parse_constant=reject_constant)


def finite_tree(value, checks, path="root"):
    if isinstance(value, dict):
        for key, child in value.items():
            finite_tree(child, checks, f"{path}.{key}")
    elif isinstance(value, list):
        for index, child in enumerate(value):
            finite_tree(child, checks, f"{path}[{index}]")
    elif isinstance(value, (float, int)) and not isinstance(value, bool):
        checks.require(math.isfinite(value), "finite_numeric", path)


def compare_trees(old, new, checks, path="legacy"):
    """Independently compare every preserved aggregate field with PR327."""
    if isinstance(old, dict):
        checks.require(isinstance(new, dict) and old.keys() == new.keys(), "legacy_schema", path)
        for key in old:
            compare_trees(old[key], new[key], checks, f"{path}.{key}")
    elif isinstance(old, list):
        checks.require(isinstance(new, list) and len(old) == len(new), "legacy_schema", path)
        for index, (left, right) in enumerate(zip(old, new)):
            compare_trees(left, right, checks, f"{path}[{index}]")
    elif isinstance(old, float):
        checks.require(isinstance(new, (float, int)) and not isinstance(new, bool), "legacy_type", path)
        checks.close(new, old, "legacy_numeric", path)
    elif isinstance(old, int) and not isinstance(old, bool):
        checks.require(type(new) is int and old == new, "legacy_integer", path)
    else:
        checks.require(type(new) is type(old) and old == new, "legacy_invariant", path)


def verify_decomposition(value, mode, checks, path, one_cell=False):
    checks.require(set(value) == set(TRAITS) | {"total_correlation"}, "decomposition_roster", path)
    for trait in TRAITS:
        row = value[trait]
        expected = set(METRICS) | (set(MC_FIELDS) | set(COLLISION_FIELDS) if mode == "rarefied" else {"richness"})
        checks.require(set(row) == expected, "metric_roster", f"{path}.{trait}")
        checks.close(row["H_alpha"] + row["H_beta"], row["H_gamma"], "entropy_additivity", f"{path}.{trait}")
        for family in ("D1", "D2"):
            checks.close(row[f"{family}_alpha"] * row[f"{family}_beta"], row[f"{family}_gamma"], "hill_multiplicativity", f"{path}.{trait}.{family}")
            for part in COMPONENTS:
                checks.require(row[f"{family}_{part}"] > 0, "positive_hill", f"{path}.{trait}.{family}_{part}")
        for part in COMPONENTS:
            checks.close(row[f"D1_{part}"], math.exp(row[f"H_{part}"]), "D1_exp_entropy", f"{path}.{trait}.{part}")
            checks.require(row[f"H_{part}"] >= -TOLERANCE, "nonnegative_entropy", f"{path}.{trait}.{part}")
        if mode == "rarefied":
            checks.require(row["beta_MC_SE"] >= 0 and row["alpha_MC_SE"] >= 0, "MC_SE_nonnegative", f"{path}.{trait}")
            checks.close(row["distinct_alpha_collision"] - row["distinct_gamma_collision"], row["distinct_beta_concentration_difference"], "collision_difference", f"{path}.{trait}")
            for field in COLLISION_FIELDS[:2]:
                checks.require(-TOLERANCE <= row[field] <= 1 + TOLERANCE, "collision_range", f"{path}.{trait}.{field}")
        else:
            checks.require(type(row["richness"]) is int and 1 <= row["richness"] <= (27 if trait == "joint" else 3), "richness_range", f"{path}.{trait}")
        if one_cell:
            checks.close(row["H_beta"], 0.0, "one_cell_zero_MI", f"{path}.{trait}")
            checks.close(row["D1_beta"], 1.0, "one_cell_unit_beta", f"{path}.{trait}.D1")
            checks.close(row["D2_beta"], 1.0, "one_cell_unit_beta", f"{path}.{trait}.D2")
    tc = value["total_correlation"]
    checks.require(set(tc) == {f"H_{part}" for part in COMPONENTS}, "TC_roster", path)
    for part in COMPONENTS:
        field = f"H_{part}"
        expected = sum(value[trait][field] for trait in TRAITS[1:]) - value["joint"][field]
        checks.close(tc[field], expected, "TC_from_marginals", f"{path}.{field}")
    checks.close(tc["H_alpha"] + tc["H_beta"], tc["H_gamma"], "TC_additivity", path)


def verify_delta(depth_row, mode, checks, path):
    stored = depth_row["delta"][mode]
    checks.require(set(stored) == set(TRAITS) | {"total_correlation"}, "delta_trait_roster", path)
    for trait in (*TRAITS, "total_correlation"):
        reference = depth_row["reference"][mode][trait]
        target = depth_row["target"][mode][trait]
        fields = {field for field in reference if field.startswith(("H_", "D1_", "D2_", "distinct_"))}
        checks.require(set(stored[trait]) == fields, "delta_metric_roster", f"{path}.{trait}")
        for field in fields:
            checks.close(stored[trait][field], target[field] - reference[field], "stored_delta", f"{path}.{trait}.{field}")
    for part in COMPONENTS:
        reference = depth_row["reference"][mode]["joint"][f"D1_{part}"]
        target = depth_row["target"][mode]["joint"][f"D1_{part}"]
        checks.close(math.log(target / reference), stored["joint"][f"H_{part}"], "log_D1_ratio_delta_H", f"{path}.{part}")


def export_row(case_index, summary_index, case, original, depth, depth_row, mode):
    result = {"case_index": case_index, "summary_index": summary_index, **case}
    result.update({
        "support": original["support"], "observer_panel": str(original["observer_panel"]),
        "original_status": original["status"], "depth_status": depth_row["status"],
        "depth": depth, "mode": mode, "mode_description": MODE_DESCRIPTIONS[mode],
        "source_common_mass": original["common_mass"], "source_eligible_cells": original["eligible_cells"],
        "common_mass": depth_row["common_mass"], "prior_fraction": depth_row["prior_fraction"],
        "contexts": depth_row["contexts"],
        "mi_eligible": depth_row["status"] == "descriptive" and depth_row["contexts"] >= 2,
    })
    for arm in ("reference", "target"):
        for field in METRICS:
            result[f"full_support_{arm}_{field}"] = original["trait_diversity"]["common"][arm]["joint"][field]
        values = depth_row.get(arm, {}).get(mode, {}).get("joint", {})
        for field in (*METRICS, "richness", *MC_FIELDS, *COLLISION_FIELDS):
            result[f"{arm}_{field}"] = values.get(field)
        tc = depth_row.get(arm, {}).get(mode, {}).get("total_correlation", {})
        for part in COMPONENTS:
            result[f"{arm}_TC_H_{part}"] = tc.get(f"H_{part}")
    for field in (*METRICS, *COLLISION_FIELDS):
        result[f"delta_{field}"] = depth_row.get("delta", {}).get(mode, {}).get("joint", {}).get(field)
    for part in COMPONENTS:
        result[f"delta_TC_H_{part}"] = depth_row.get("delta", {}).get(mode, {}).get("total_correlation", {}).get(f"H_{part}")
        for family in ("D1", "D2"):
            field = f"{family}_{part}"
            left, right = result[f"reference_{field}"], result[f"target_{field}"]
            result[f"pct_{field}"] = None if left is None else 100.0 * (right / left - 1.0)
    return result


def describe(values):
    if not values:
        return {"median": None, "min": None, "max": None, "n_positive": 0, "n_negative": 0, "n_zero": 0}
    return {
        "median": statistics.median(values), "min": min(values), "max": max(values),
        "n_positive": sum(value > TOLERANCE for value in values),
        "n_negative": sum(value < -TOLERANCE for value in values),
        "n_zero": sum(abs(value) <= TOLERANCE for value in values),
    }


def make_summary(rows, panels):
    groups = collections.defaultdict(list)
    for row in rows:
        if row["comparison"] == "introduced_vs_native" and row["support"] == "four_way" and row["observer_panel"] in panels:
            key = (row["species"], row["depth"], row["mode"], row["observer_panel"])
            groups[key].append(row)
    summary = []
    metrics = tuple(f"delta_H_{part}" for part in COMPONENTS) + tuple(f"pct_{family}_{part}" for family in ("D1", "D2") for part in COMPONENTS) + tuple(f"delta_TC_H_{part}" for part in COMPONENTS)
    for (species, depth, mode, panel), group in sorted(groups.items()):
        supported = [row for row in group if row["depth_status"] == "descriptive"]
        eligible = [row for row in supported if row["mi_eligible"]]
        entry = {
            "species": species, "depth": depth, "mode": mode, "observer_panel": panel,
            "specifications": len(group), "supported_specifications": len(supported),
            "mi_eligible_specifications": len(eligible),
            "one_cell_specifications": sum(row["contexts"] == 1 for row in supported),
            "direction_zero_tolerance": TOLERANCE,
        }
        for field in ("contexts", "common_mass", "prior_fraction", "reference_H_beta", "target_H_beta"):
            values = [row[field] for row in supported]
            for statistic in ("median", "min", "max"):
                entry[f"{field}_{statistic}"] = describe(values)[statistic]
        for field in metrics:
            entry.update({f"{field}_{key}": value for key, value in describe([row[field] for row in supported]).items()})
        for field in ("delta_H_beta", "pct_D1_beta"):
            entry.update({f"mi_eligible_{field}_{key}": value for key, value in describe([row[field] for row in eligible]).items()})
        summary.append(entry)
    return summary


def write_csv(path, rows):
    if not rows:
        raise AuditError(f"No rows to write: {path.name}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: ("true" if value else "false") if isinstance(value, bool) else value for key, value in row.items()})


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def run(data_dir, output_dir, source_dir):
    checks = Checks()
    artifact_manifest = {}
    archive_data = {}
    for name, expected_hash in PINNED_ARTIFACTS.items():
        path = data_dir / name
        raw = path.read_bytes()
        observed_hash = sha256(raw)
        checks.require(observed_hash == expected_hash, "artifact_SHA256", name)
        with zipfile.ZipFile(path) as archive:
            checks.require(archive.testzip() is None, "archive_CRC", name)
            checks.require(sorted(archive.namelist()) == ["jtnm_direct.json", "receipt.json"], "archive_member_roster", name)
            members = {member: archive.read(member) for member in archive.namelist()}
            archive_data[name] = members
            artifact_manifest[name] = {
                "sha256": observed_hash, "bytes": len(raw), "CRC_verified": True,
                "members": {info.filename: {"CRC32": f"{info.CRC:08x}", "sha256": sha256(members[info.filename]), "bytes": info.file_size} for info in archive.infolist()},
            }
    old_members, new_members = (archive_data[name] for name in PINNED_ARTIFACTS)
    for name, raw in new_members.items():
        checks.require((data_dir / name).read_bytes() == raw, "extracted_member_byte_match", name)
    old = parse_json(old_members["jtnm_direct.json"])
    new = parse_json(new_members["jtnm_direct.json"])
    receipts = []
    for label, data, members in (("prior", old, old_members), ("current", new, new_members)):
        checks.require(data["original_receipt_sha256"] == sha256(members["receipt.json"]), "receipt_SHA256", label)
        receipt = parse_json(members["receipt.json"])
        finite_tree(data, checks, f"{label}.aggregate")
        finite_tree(receipt, checks, f"{label}.receipt")
        receipts.append(receipt)
    checks.require(receipts[0].keys() == receipts[1].keys(), "receipt_schema", "both receipts")
    for key in receipts[0]:
        if key == "PR258_replay_errors":
            checks.require(receipts[0][key].keys() == receipts[1][key].keys(), "receipt_error_roster", key)
            for field in receipts[0][key]:
                for receipt in receipts:
                    checks.require(0 <= receipt[key][field] <= TOLERANCE, "receipt_error_bound", field)
                checks.close(receipts[0][key][field], receipts[1][key][field], "receipt_error_agreement", field)
        else:
            checks.require(receipts[0][key] == receipts[1][key], "receipt_invariant", key)
    legacy_new = {key: value for key, value in new.items() if key != "original_receipt_sha256"}
    legacy_new["results"] = [{"case": case["case"], "summaries": [{key: value for key, value in row.items() if key != "depth_diversity"} for row in case["summaries"]]} for case in new["results"]]
    legacy_old = {key: value for key, value in old.items() if key != "original_receipt_sha256"}
    compare_trees(legacy_old, legacy_new, checks)
    source_manifest = {}
    for name, expected_blob in PINNED_SOURCE_BLOBS.items():
        raw = (source_dir / name).read_bytes()
        checks.require(git_blob_sha(raw) == expected_blob, "source_git_blob", name)
        source_manifest[name] = {"git_blob": expected_blob, "sha256": sha256(raw), "bytes": len(raw)}
    checks.require(new["cases"] == len(new["results"]) == 192, "case_count", "192 cases")
    checks.require(new["summary_rows"] == new["descriptive_rows"] == receipts[1]["complete_conditions"] == 480, "summary_count", "480 descriptive summaries")
    checks.require(new["source"] == receipts[1]["source"] == 161089, "source_count", "161089 original observations")
    case_keys = [json.dumps(case["case"], sort_keys=True) for case in new["results"]]
    checks.require(len(set(case_keys)) == 192, "unique_cases", "case metadata")
    rows = []
    status_roster = collections.Counter()
    context_roster = collections.Counter()
    summary_count = 0
    for case_index, case_object in enumerate(new["results"], start=1):
        case = case_object["case"]
        checks.require(set(case) == set(CASE_FIELDS), "case_field_roster", str(case_index))
        expected_panels = {("bilateral_full", "all"), ("four_way", "all"), ("four_way", "0"), ("four_way", "1")} if case["comparison"] == "introduced_vs_native" else {("bilateral_full", "native_split_0_vs_1")}
        panels = {(row["support"], str(row["observer_panel"])) for row in case_object["summaries"]}
        checks.require(panels == expected_panels and len(panels) == len(case_object["summaries"]), "summary_panel_roster", str(case_index))
        four_way_support = {}
        for summary_index, original in enumerate(case_object["summaries"], start=1):
            summary_count += 1
            prefix = f"case[{case_index}].summary[{summary_index}]"
            checks.require(original["status"] == "descriptive", "original_summary_status", prefix)
            checks.require(set(original["depth_diversity"]) == {str(depth) for depth in DEPTHS}, "depth_roster", prefix)
            previous_mass, previous_contexts = original["common_mass"], original["eligible_cells"]
            for depth in DEPTHS:
                depth_row = original["depth_diversity"][str(depth)]
                path = f"{prefix}.depth[{depth}]"
                mass, contexts = depth_row["common_mass"], depth_row["contexts"]
                status_roster[(depth, depth_row["status"])] += 1
                context_roster[(depth, contexts)] += 1
                checks.require(type(contexts) is int and 0 <= contexts <= previous_contexts, "nested_cell_support", path)
                checks.require(-TOLERANCE <= mass <= previous_mass + TOLERANCE, "nested_mass_support", path)
                checks.close(depth_row["prior_fraction"], mass / original["common_mass"], "prior_fraction", path)
                checks.require(depth_row["status"] == ("descriptive" if mass > 0 else "no_depth_support"), "depth_status", path)
                checks.require((contexts > 0) == (mass > 0), "cell_mass_support_agreement", path)
                if original["support"] == "four_way":
                    if depth not in four_way_support:
                        four_way_support[depth] = (mass, contexts)
                    else:
                        checks.close(mass, four_way_support[depth][0], "four_way_same_mass", path)
                        checks.require(contexts == four_way_support[depth][1], "four_way_same_cells", path)
                if depth == 20:
                    checks.close(mass, original["common_mass"], "depth20_unchanged_mass", path)
                    checks.require(contexts == original["eligible_cells"], "depth20_unchanged_cells", path)
                if mass > 0:
                    checks.require(set(depth_row["reference"]) == set(depth_row["target"]) == set(depth_row["delta"]) == set(MODES), "mode_roster", path)
                    for mode in MODES:
                        for arm in ("reference", "target"):
                            verify_decomposition(depth_row[arm][mode], mode, checks, f"{path}.{arm}.{mode}", contexts == 1)
                            if depth == 20 and mode == "weighted":
                                compare_trees(original["trait_diversity"]["common"][arm], depth_row[arm][mode], checks, f"{path}.{arm}.original_weighted")
                        verify_delta(depth_row, mode, checks, f"{path}.{mode}")
                for mode in MODES:
                    rows.append(export_row(case_index, summary_index, case, original, depth, depth_row, mode))
                previous_mass, previous_contexts = mass, contexts
    checks.require(summary_count == 480, "summary_count", "observed summaries")
    checks.require(len(rows) == 4320, "joint_export_count", "480 summaries x 3 depths x 3 modes")
    checks.require(all(status_roster[(depth, "descriptive")] == 480 for depth in DEPTHS), "supported_depth_roster", "all depth summaries remain descriptive")
    pooled = make_summary(rows, {"all"})
    halves = make_summary(rows, {"0", "1"})
    checks.require(len(pooled) == 18 and len(halves) == 36, "summary_export_count", "18 pooled and 36 observer-half rows")
    for entry in pooled + halves:
        checks.require(entry["specifications"] == 48, "specification_count", str((entry["species"], entry["depth"], entry["mode"], entry["observer_panel"])))
        checks.require(entry["one_cell_specifications"] == (12 if entry["depth"] == 100 else 0), "one_cell_specification_count", str((entry["species"], entry["depth"], entry["mode"], entry["observer_panel"])))
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "joint_rows.csv": rows,
        "pooled_introduced_summary.csv": pooled,
        "observer_halves_summary.csv": halves,
    }
    for name, values in outputs.items():
        write_csv(output_dir / name, values)
    receipt = {
        "status": "PASS", "audit_date_jst": "2026-12-14", "absolute_tolerance": TOLERANCE,
        "checks_total": sum(checks.counts.values()), "checks_by_category": dict(sorted(checks.counts.items())),
        "maximum_absolute_error_by_category": dict(sorted(checks.maximum_absolute_error.items())),
        "cases": 192, "summaries": 480, "joint_rows": len(rows),
        "pooled_summary_rows": len(pooled), "observer_half_summary_rows": len(halves),
        "depth_status_roster": [{"depth": depth, "status": status, "summaries": count} for (depth, status), count in sorted(status_roster.items())],
        "retained_context_roster": [{"depth": depth, "contexts": contexts, "summaries": count} for (depth, contexts), count in sorted(context_roster.items())],
        "one_cell_pooled_specifications_per_species_at_depth100": {species: 12 for species in SPECIES},
        "all_depth20_support_mass_and_cell_counts_unchanged": True,
        "artifact_status_values_preserved": True,
        "mi_eligible_definition": "Existing descriptive status and at least two retained climate cells",
        "rarefaction_values_independently_recomputed": False,
        "rarefaction_recomputation_limit": "Artifacts contain aggregate values, not original per-cell state-count arrays or record rosters.",
        "MC_SE_interpretation": "Numerical Monte Carlo diagnostics from 256 draws; not biological sampling confidence intervals.",
        "inference_limit": "Descriptive specification summaries, not independent regional replicates or a native-geographic calibration test.",
        "sign_count_rule": "Positive > 1e-8; negative < -1e-8; otherwise numerical zero, in each exported metric's units.",
    }
    write_json(output_dir / "audit_receipt.json", receipt)
    script_raw = Path(__file__).read_bytes()
    output_manifest = {}
    for name in (*outputs, "audit_receipt.json"):
        raw = (output_dir / name).read_bytes()
        output_manifest[name] = {"sha256": sha256(raw), "bytes": len(raw)}
        if name in outputs:
            output_manifest[name]["rows"] = len(outputs[name])
    manifest = {
        "status": "PASS", "audit_date_jst": "2026-12-14", "python_version": sys.version.split()[0],
        "input_artifacts": artifact_manifest, "original_source_ref": SOURCE_REF,
        "original_sources": source_manifest, "audit_script": {"filename": Path(__file__).name, "sha256": sha256(script_raw)},
        "outputs": output_manifest, "modes": MODE_DESCRIPTIONS,
        "full_support_columns": "Original PR327 common-support values before the depth-specific support filter; do not substitute them for same-support values at depth50 or depth100.",
        "output_definitions": {
            "joint_rows.csv": "One existing summary, depth, and mode per row; joint metrics for both arms, stored deltas, percent Hill changes, and total-correlation components.",
            "pooled_introduced_summary.csv": "Pooled introduced-versus-native four-way comparisons, 48 dependent specifications per species, depth, and mode.",
            "observer_halves_summary.csv": "The same specification summaries separately for global observer panels 0 and 1.",
            "audit_receipt.json": "Authenticated-input checks, preserved-output replay, numerical identities, roster checks, and interpretation limits.",
        },
    }
    write_json(output_dir / "manifest.json", manifest)
    print(json.dumps({"status": "PASS", "checks": receipt["checks_total"], "joint_rows": len(rows), "pooled_summary_rows": len(pooled), "observer_half_summary_rows": len(halves), "output_directory": str(output_dir.resolve())}))


def main():
    source_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-dir", type=Path, default=source_dir.parent / "data")
    parser.add_argument("--output-dir", type=Path, default=source_dir.parent / "output")
    parser.add_argument("--source-dir", type=Path, default=source_dir, help="Directory containing the three original pinned source files")
    args = parser.parse_args()
    try:
        run(args.data_dir, args.output_dir, args.source_dir)
    except (AuditError, OSError, ValueError, KeyError, TypeError, zipfile.BadZipFile) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
