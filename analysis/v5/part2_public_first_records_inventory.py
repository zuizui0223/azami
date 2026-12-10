"""Public FirstRecords v4.0 source inventory for the two focal thistles.

No protected records, phenotype values, ecological models, source-population
assignment, or country-to-subregion imputation. First records are documentation
dates, not introduction dates. Preserve all verbatim dates and citations.
"""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
import tempfile
from pathlib import Path

BASE = "https://zenodo.org/records/18759840/files/"
FILES = {
    "main": ("FirstRecords_dataset_public_v4.0.csv", "cbba8f2c2c518519674fd4f0540809d4"),
    "taxonomy": ("FirstRecords_taxonomy_table_public_v4.0.csv", "d3e21741364b33fabb3cef3b249543bd"),
    "location": ("FirstRecords_location_table_public_v4.0.csv", "cb69dd1ad613cbfe24db316b89f5884a"),
}
FOCAL = {"cirsium arvense", "cirsium vulgare"}
CANDIDATE = {"ascalea vulgare"}
REQUIRED = {
    "main": {"locationID", "location", "verbatimLocation", "taxonID", "taxon",
             "firstRecordEvent", "verbatimFirstRecordEvent", "confidenceFirstRecordEvent",
             "occurrenceStatus", "establishmentMeans", "degreeOfEstablishment",
             "pathway", "datasetName", "bibliographicCitation", "accessRights"},
    "taxonomy": {"taxonID", "taxon", "scientificName", "originalNameUsage", "species"},
    "location": {"locationID", "location", "verbatimLocation", "region", "continent"},
}


def norm(value):
    return " ".join((value or "").split()).casefold()


def read_table(path, required):
    raw = path.read_bytes()
    try:
        text = raw.decode("utf-8-sig")
        encoding = "utf-8-sig" if raw.startswith(b"\xef\xbb\xbf") else "utf-8"
        assert text.encode(encoding) == raw
    except UnicodeDecodeError:
        # Reversible single-byte mapping, not a claim about the author's
        # intended encoding. No replacement characters or silent byte loss.
        text = raw.decode("latin-1")
        assert text.encode("latin-1") == raw
        encoding = "latin-1-byte-preserving-unverified"
    with io.StringIO(text, newline="") as f:
        first = f.readline()
        f.seek(0)
        choices = [d for d in (";", ",", "\t")
                   if required.issubset(set(next(csv.reader([first], delimiter=d))))]
        if len(choices) != 1:
            raise ValueError("Unexpected public source schema: " + path.name)
        r = csv.DictReader(f, delimiter=choices[0], strict=True)
        if len(r.fieldnames) != len(set(r.fieldnames)):
            raise ValueError("Duplicate source fields: " + path.name)
        rows = list(r)
        if any(None in row or any(v is None for v in row.values()) for row in rows):
            raise ValueError("Ragged source row: " + path.name)
        return r.fieldnames, rows, encoding


def fetch(directory, key):
    name, digest = FILES[key]
    path = directory / name
    subprocess.run(["curl", "--fail", "--location", "--silent", "--show-error",
                    "--retry", "2", "--connect-timeout", "30", "--max-time", "180",
                    "-o", str(path), BASE + name + "?download=1"], check=True)
    actual = hashlib.md5(path.read_bytes()).hexdigest()
    if actual != digest:
        raise ValueError("Published checksum mismatch: " + name)
    fields, rows, encoding = read_table(path, REQUIRED[key])
    print(f"Verified {name}: {len(rows)} rows, {encoding}", flush=True)
    return fields, rows, {"file": name, "md5": actual, "rows": len(rows), "decode": encoding}


def select(main, tax, loc):
    # The standardized main taxon name is the strict primary selector. Keep
    # potentially related alternate names/IDs separately for manual review.
    direct = [r for r in main if norm(r["taxon"]) in FOCAL]
    direct_ids = {r["taxonID"] for r in direct} - {""}
    tax_matches = [
        r for r in tax if r["taxonID"] in direct_ids or
        any(norm(r.get(k)) in FOCAL | CANDIDATE
            for k in ("taxon", "species", "scientificName", "originalNameUsage"))
    ]
    alternate_ids = {r["taxonID"] for r in tax_matches} - direct_ids - {""}
    candidates = [r for r in main if norm(r["taxon"]) not in FOCAL and
                  (r["taxonID"] in alternate_ids or norm(r["taxon"]) in CANDIDATE)]
    locations = [r for r in loc if r["locationID"] and r["locationID"] in
                 {x["locationID"] for x in direct + candidates}]
    if {norm(r["taxon"]) for r in direct} != FOCAL:
        raise ValueError("Missing at least one strict standardized focal name")
    return direct, candidates, tax_matches, locations


def link_audit(rows, tax, loc):
    taxids = {r["taxonID"] for r in tax if r["taxonID"]}
    location_map = {}
    for r in loc:
        if r["locationID"]:
            location_map.setdefault(r["locationID"], set()).add(
                (r.get("location", ""), r.get("region", ""), r.get("continent", "")))
    ans = []
    for idx, r in enumerate(rows):
        t = r["taxonID"]
        l = r["locationID"]
        locs = location_map.get(l, set())
        tf = "blank" if not t else "matched" if t in taxids else "unmatched"
        lf = "blank" if not l else "unmatched" if not locs else "ambiguous" if len(locs) > 1 else "matched"
        a = dict(row_index=idx, taxon=r["taxon"], taxonID=t, locationID=l,
                 verbatimLocation=r.get("verbatimLocation", ""),
                 source_location=r.get("location", ""),
                 firstRecordEvent=r["firstRecordEvent"],
                 verbatimFirstRecordEvent=r.get("verbatimFirstRecordEvent", ""),
                 confidenceFirstRecordEvent=r["confidenceFirstRecordEvent"],
                 taxon_link=tf, location_link=lf,
                 linkage_status="linked" if tf == lf == "matched" else "unresolved")
        # No geographic imputation from text or country names.
        a["location_table_region"] = next(iter(locs))[1] if lf == "matched" else ""
        a["location_table_continent"] = next(iter(locs))[2] if lf == "matched" else ""
        ans.append(a)
    return ans


def describe(rows):
    result = {}
    for name in sorted(FOCAL):
        q = [r for r in rows if norm(r["taxon"]) == name]
        # No invented years or replacement of blank/non-numeric records.
        years = [int(r["firstRecordEvent"]) for r in q
                 if re.fullmatch(r"[0-9]{4}", r["firstRecordEvent"] or "")]
        counts = {}
        for r in q:
            c = r["confidenceFirstRecordEvent"] or "(blank)"
            counts[c] = counts.get(c, 0) + 1
        result[name] = {
            "records": len(q), "locationIDs": len({r["locationID"] for r in q}),
            "numeric_standardized_years": len(years),
            "earliest_standardized_year": min(years) if years else None,
            "latest_standardized_year": max(years) if years else None,
            "confidence_counts": counts,
        }
    return result


def write_csv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def self_test():
    names = ["Cirsium arvense", "Cirsium vulgare", "Ascalea vulgare", "Cirsium x"]
    main = [dict(taxon=n, taxonID=str(i), locationID="a" if i < 2 else "b",
                 firstRecordEvent="1901", confidenceFirstRecordEvent="high confidence")
            for i, n in enumerate(names)]
    tax = [dict(taxon=n, taxonID=str(i), species=n, scientificName=n, originalNameUsage=n)
           for i, n in enumerate(names)]
    loc = [dict(locationID=k) for k in ("a", "b")]
    d, c, t, l = select(main, tax, loc)
    assert len(d) == 2 and len(c) == 1 and len(t) == 3 and len(l) == 2
    assert describe(d)["cirsium vulgare"]["records"] == 1
    z = link_audit(d + [dict(d[0], locationID="")], t, l)
    assert [r["linkage_status"] for r in z] == ["linked", "linked", "unresolved"]
    assert z[-1]["location_link"] == "blank"
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "test.csv"
        path.write_bytes(b"taxon;citation\nCirsium arvense;Ram\xf3n\n")
        fields, rows, encoding = read_table(path, {"taxon", "citation"})
        assert rows[0]["citation"] == "Ram\u00f3n" and encoding.startswith("latin-1")
    print("PASS: strict focal names, separate alternate-name audit, documented-year summary, reversible decoding")


def run(output):
    output.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as d:
        src = {k: fetch(Path(d), k) for k in FILES}
        direct, candidates, tax, loc = select(src["main"][1], src["taxonomy"][1], src["location"][1])
        write_csv(output / "focal_first_records.csv", src["main"][0], direct)
        write_csv(output / "alternate_name_candidates.csv", src["main"][0], candidates)
        write_csv(output / "focal_taxonomy.csv", src["taxonomy"][0], tax)
        write_csv(output / "focal_locations.csv", src["location"][0], loc)
        audit = link_audit(direct, tax, loc)
        write_csv(output / "linkage_audit.csv", list(audit[0]), audit)
        linked = [r for r, a in zip(direct, audit) if a["linkage_status"] == "linked"]
        unresolved = [r for r, a in zip(direct, audit) if a["linkage_status"] != "linked"]
        write_csv(output / "linked_focal_records.csv", src["main"][0], linked)
        write_csv(output / "unresolved_focal_records.csv", src["main"][0], unresolved)
        assert len(linked) + len(unresolved) == len(direct)
        receipt = {
            "status": "PUBLIC_SOURCE_INVENTORY_ONLY",
            "source": "Seebens & Renard Truong (2026), FirstRecords v4.0",
            "doi": "10.5281/zenodo.18759840",
            "files": [src[k][2] for k in FILES],
            "strict_focal": describe(direct),
            "linked_focal": describe(linked),
            "unresolved_focal": describe(unresolved),
            "linkage_status_counts": {k: sum(a["linkage_status"] == k for a in audit) for k in ("linked", "unresolved")},
            "blank_taxon_id": sum(a["taxon_link"] == "blank" for a in audit),
            "blank_location_id": sum(a["location_link"] == "blank" for a in audit),
            "unresolved_are_not_spatial_analysis_ready": True,
            "alternate_name_candidates_not_merged": len(candidates),
            "historical_source_assignment": False, "TDWG_match": False,
            "arrival_or_establishment_date_inferred": False,
            "phenotype_analysis": False,
        }
        (output / "receipt.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
        print(json.dumps(receipt, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    if a.self_test:
        self_test()
    else:
        if a.output is None:
            p.error("--output required")
        run(a.output)
