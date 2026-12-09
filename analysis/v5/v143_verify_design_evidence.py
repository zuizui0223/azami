"""Read-only V14.3 aggregate-evidence verifier; no source data or statistical refit."""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

ARCHIVES = {
    "design": ("v143_frozen_design_audit_20261209.zip", "a5818ac8a609b82f32b1c2ff4bab385d22de9f8c76bfde4b3497321658f804e7"),
    "frozen": ("v143_part1_dec07_frozen.zip", "c03c78742a20434d5f6495a6f03d7882ec150e2dc4fbfd5adbbb18a14a98c0c3"),
    "contrast": ("v143_hierarchical_contrast_20261209.zip", "912505a87953b525b163ae30114efbf16fec1f7123138ce202330491fdd1abcc"),
}
GRAINS = {1: (63, 7117, 153843), 5: (31, 814, 132998)}
FAMILIES = {"B_binary_joint": 4, "C_distance_joint": 12, "C_axis_context_joint": 40, "R2_all_cells_within_pair": 30}
SCOPES = ("all_reference", "mapped", "supported", "section_weighted")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(z, path):
    return list(csv.DictReader(io.StringIO(z.read(path).decode("utf-8"))))


def receipt(z, path="receipt.json"):
    return json.loads(z.read(path))


def holm(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    out, running = [0.] * len(values), 0.
    for i, k in enumerate(order):
        running = max(running, min(1., (len(values)-i)*values[k]))
        out[k] = running
    return out


def check_holm(table, p, adjusted):
    expected = holm([float(r[p]) if r[p] else 1. for r in table])
    for r, value in zip(table, expected):
        if r[p]:
            require(math.isclose(float(r[adjusted]), value, abs_tol=1e-10), "Holm arithmetic drift")


def verify(root):
    for filename, digest in ARCHIVES.values():
        p = root / filename
        require(hashlib.sha256(p.read_bytes()).hexdigest() == digest, "Archive hash mismatch: " + filename)
        with ZipFile(p) as z:
            require(z.testzip() is None, "ZIP CRC failure: " + filename)
    with ZipFile(root / ARCHIVES["design"][0]) as z:
        a = receipt(z, "design_audit/design_receipt.json")
        b = receipt(z, "workflow_receipt.json")
        require(a["status"] == "FROZEN_DESIGN_AUDITED" and a["independent_matrix_checks"] and a["coarse_roster_subset_of_fine"], "Design receipt drift")
        require(b["status"] == "REFINED_WORKFLOW_VERIFIED" and b["original_point_estimates_unchanged"] and b["original_p_and_holm_unchanged"], "Replay receipt drift")
        rr = rows(z, "comparison_receipt.csv")
        require(len(rr) == 7 and sum(int(r["rows"]) for r in rr) == 240 and all(r["status"] == "matched" for r in rr), "Replay inventory drift")
        for r in rows(z, "design_audit/regional_support_audit.csv"):
            d = int(r["degrees"])
            require(tuple(int(r[k]) for k in ("eligible_taxa", "eligible_cells", "eligible_records")) == GRAINS[d], "Cohort drift")
        signed = rows(z, "r2_fixed_support_block_sensitivity.csv")
        require(len(signed) == 30, "R2 sensitivity coverage drift")
    with ZipFile(root / ARCHIVES["frozen"][0]) as z:
        require(receipt(z)["primary_families"] == FAMILIES, "Frozen family drift")
        primary = rows(z, "primary_tests.csv")
        full = rows(z, "all_final_coefficients.csv")
        require(len(primary) == 344 and len(full) == 1684, "Frozen inventory drift")
        require(Counter((r["scope"], r["frozen_family"]) for r in primary) == Counter({(s, f): n for s in SCOPES for f, n in FAMILIES.items()}), "Missing family rows")
        for s in SCOPES:
            for f in FAMILIES:
                check_holm([r for r in primary if r["scope"] == s and r["frozen_family"] == f], "p", "holm_final")
        require(len(rows(z, "unchanged_permutation_5axis.csv")) == 64, "Permutation inventory drift")
        r2 = {(r["degrees"], r["term"], r["endpoint"]): float(r["estimate"]) for r in primary if r["scope"] == "all_reference" and r["frozen_family"] == "R2_all_cells_within_pair"}
        for r in signed:
            require(math.isclose(float(r["beta"]), r2[r["degrees"], r["axis"], r["trait"]], abs_tol=1e-8), "Signed estimate drift")
        old = {(r["degrees"], r["level"], r["term"]): r for r in primary if r["scope"] == "all_reference" and r["frozen_family"] == "C_distance_joint"}
    with ZipFile(root / ARCHIVES["contrast"][0]) as z:
        require(receipt(z)["status"] == "FROZEN_LEVEL_CONTRAST_COMPLETE", "Contrast receipt drift")
        r = rows(z, "historical_replay.csv")
        q = rows(z, "direct_level_contrasts.csv")
        require(len(r) == len(old) == 12 and len(q) == 6, "Contrast inventory drift")
        for a in r:
            b = old[a["degrees"], a["level"], a["term"]]
            for k in ("estimate", "lo", "hi"):
                require(math.isclose(float(a["replayed_"+k]), float(b[k]), abs_tol=1e-8), "Historical marginal drift")
            require((a["taxa"], a["groups"]) == (b["taxa"], b["groups"]), "Historical support drift")
        for a in q:
            require(math.isclose(float(a["within"])-float(a["cross_sector"]), float(a["estimate"]), abs_tol=1e-10), "Contrast arithmetic drift")
        check_holm(q, "p", "holm6")
    return {"status": "AGGREGATE_DESIGN_EVIDENCE_VERIFIED", "archives": 3, "original_tables": 7, "original_rows": 240, "R2_cross_checks": 30, "frozen_coefficients": 1684, "primary_rows_across_scopes": 344, "hierarchy_marginals": 12, "hierarchy_contrasts": 6, "scope": "Hash, CRC, receipt, inventory and aggregate arithmetic checks only; not new statistical inference, independent replication, or raw-data validation."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive_directory", type=Path)
    a = p.parse_args()
    print(json.dumps(verify(a.archive_directory), indent=2))
