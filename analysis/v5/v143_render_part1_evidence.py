"""Render the frozen Part I evidence without refitting or selecting by significance.
Usage: python v143_render_part1_evidence.py ARCHIVE_DIRECTORY > report.md
Run v143_verify_design_evidence.py first for full aggregate consistency checks.
"""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
from zipfile import ZipFile

ARCHIVES = {
    "design": ("v143_frozen_design_audit_20261209.zip", "a5818ac8a609b82f32b1c2ff4bab385d22de9f8c76bfde4b3497321658f804e7"),
    "final": ("v143_part1_dec07_frozen.zip", "c03c78742a20434d5f6495a6f03d7882ec150e2dc4fbfd5adbbb18a14a98c0c3"),
    "contrast": ("v143_hierarchical_contrast_20261209.zip", "912505a87953b525b163ae30114efbf16fec1f7123138ce202330491fdd1abcc"),
}


def load(root, role, member):
    filename, digest = ARCHIVES[role]
    path = root / filename
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Archive identity changed: {filename}")
    with ZipFile(path) as z:
        if z.testzip() is not None:
            raise ValueError(f"CRC failure: {filename}")
        return list(csv.DictReader(io.StringIO(z.read(member).decode("utf-8"))))


def index(rows, *fields):
    result = {tuple(row[f] for f in fields): row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate key: {fields}")
    return result


def fmt(x):
    if x == "" or x is None or not math.isfinite(float(x)):
        return "NA"
    return f"{float(x):.6g}"


def interval(row, lo="lo", hi="hi"):
    return f"[{fmt(row[lo])}, {fmt(row[hi])}]"


def table(header, rows):
    print("| " + " | ".join(header) + " |")
    print("| " + " | ".join(["---"] * len(header)) + " |")
    for row in rows:
        print("| " + " | ".join(str(x) for x in row) + " |")
    print()


def render(root):
    primary = load(root, "final", "primary_tests.csv")
    core = [r for r in primary if r["scope"] == "all_reference"]
    bc = [r for r in core if r["frozen_family"] != "R2_all_cells_within_pair"]
    r2 = [r for r in core if r["frozen_family"] == "R2_all_cells_within_pair"]
    assert (len(primary), len(core), len(bc), len(r2)) == (344, 86, 56, 30)
    original = index([r for r in load(root, "design", "v5_signed_pairs_seasonal.csv")
                      if r["sample"] == "all_cells" and r["scale"] == "within_pair"],
                     "degrees", "axis", "trait")
    blocks = index(load(root, "design", "r2_fixed_support_block_sensitivity.csv"), "degrees", "axis", "trait")
    assert len(original) == len(blocks) == 30
    print("# V14.3 Part I: frozen evidence report\n")
    print("Generated from three SHA-256-pinned aggregate archives. No new tests, model fits, scale selection or recalculation of p values. The two grains have nested but different taxon rosters; they are not independent replications. All-reference is the global primary scope. Other taxonomic scopes are conditional sensitivities.\n")
    print("## A. Regional phenotype variance partition (descriptive)\n")
    trace = [r for r in load(root, "final", "A_covariance.csv") if r["scope"] == "all_reference" and r["metric"] == "trace_share" and r["level"] in ("within_taxon", "between_taxa")]
    assert len(trace) == 4
    table(["Grain", "Level", "Taxa", "Trace share", "Pointwise 95% interval"],
          [(r["degrees"], r["level"], r["taxa"], fmt(r["estimate"]), interval(r)) for r in trace])
    print("## R1. Original climate-analogue permutation tests\n")
    perm = [(level, r) for level, member in (("within", "v5_within_analogue_seasonal.csv"), ("cross-sector", "v5_cross_analogue_seasonal.csv")) for r in load(root, "design", member)]
    assert len(perm) == 4
    table(["Grain", "Comparison", "Excess distance reduction", "Permutation P", "Original Holm P"],
          [(r["degrees"], level, fmt(r["excess"]), fmt(r["p"]), fmt(r["holm"])) for level, r in perm])
    print("## B/C. Complete 56 global primary distance/context rows (December 7 freeze)\n")
    print("Positive or negative coefficients have term-specific interpretations. For the matched analogue-minus-control contrast, a negative value means smaller distances in climate analogues. The bootstrap intervals are pointwise; the Holm families remain exactly as archived.\n")
    table(["Grain", "Level", "Family", "Term", "Taxa", "Groups", "Estimate", "95% interval", "P", "Holm P"],
          [(r["degrees"], r["level"], r["frozen_family"], r["term"], r["taxa"], r["groups"], fmt(r["estimate"]), interval(r), fmt(r["p"]), fmt(r["holm_final"])) for r in bc])
    print("## R2. All 30 signed associations: one estimate, three uncertainty assessments\n")
    print("The original 499-draw interval, December 7 19,999-draw pointwise interval and fixed-support crossed taxon/geographic-block 1,999-draw interval are not interchangeable. The Holm30 column comes only from December 7. No block-adjusted P value was calculated. The pair-centred all-cell estimator pools within-taxon regional covariance over climate-eligible cross-sector taxon pairs, not species-mean differences.\n")
    out = []
    for r in r2:
        key = r["degrees"], r["term"], r["endpoint"]
        a, b = original[key], blocks[key]
        if not all(math.isclose(float(r["estimate"]), float(x["beta"]), rel_tol=1e-8, abs_tol=1e-10) for x in (a, b)):
            raise ValueError(f"R2 estimate mismatch: {key}")
        out.append((*key, r["taxa"], r["groups"], fmt(r["estimate"]), interval(a), interval(r), interval(b, "crossed_lo", "crossed_hi"), fmt(r["holm_final"])))
    table(["Grain", "Climate axis", "Trait", "Taxa", "Pairs", "Beta", "Original 95%", "Dec 7 95%", "Block 95%", "Holm30 P"], out)
    print("## Direct hierarchical contrast (supplement)\n")
    print("Within minus cross-sector in common within-grain units. Different pair supports prevent interpreting this as a causal taxonomic-level effect.\n")
    contrasts = load(root, "contrast", "direct_level_contrasts.csv")
    assert len(contrasts) == 6
    table(["Grain", "Term", "Difference", "95% interval", "Holm6 P"], [(r["degrees"], r["term"], fmt(r["estimate"]), interval(r), fmt(r["holm6"])) for r in contrasts])
    print("## Complete family coverage, including conditional taxonomic sensitivities\n")
    inventory = [r for r in load(root, "final", "final_inventory.csv") if r["primary"] == "True"]
    assert len(inventory) == 16 and sum(int(r["planned"]) for r in inventory) == 344
    table(["Scope", "Family", "Planned", "Estimated", "Holm-supported"], [(r["scope"], r["frozen_family"], r["planned"], r["estimated"], r["supported"]) for r in inventory])
    print("Full-precision source tables and alternative specifications remain in the pinned archives. Part II and manuscript are unchanged. This is an evidence presentation layer, not a new inferential analysis.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive_directory", type=Path)
    render(p.parse_args().archive_directory)
