"""Verify the supplied aggregate tables; does not refit the underlying models."""
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "tables"
COUNTS = {
    "r1_among_five.csv": 2, "r1_within_five.csv": 2,
    "r1_among_three.csv": 2, "r1_within_three.csv": 2,
    "r2_all_coefficients_five.csv": 120, "r2_collinearity.csv": 40,
    "r2_all_coefficients_three.csv": 72, "r3_climatic_occupancy.csv": 6,
    "r3_climate_volume_arvense.csv": 1, "r3_climate_volume_vulgare.csv": 1,
    "r3_trait_volume_intervals.csv": 6, "r4_marginal_endpoints.csv": 4,
    "observation_year_summary.csv": 13, "r4_range_historical_vs_adopted.csv": 12,
    "range_coefficients.csv": 12, "range_chroma_curves.csv": 202,
    "range_fixed_contrasts.csv": 18, "novelty_coefficients.csv": 24,
    "novelty_curves.csv": 1212,
}
A, V = "Cirsium arvense", "Cirsium vulgare"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(x, y, label, atol=1e-8):
    require(math.isclose(float(x), float(y), rel_tol=1e-8, abs_tol=atol), label)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def one(rows, **key):
    selected = [r for r in rows if all(r.get(k) == str(v) for k, v in key.items())]
    require(len(selected) == 1, f"non-unique key {key}")
    return selected[0]


def holm(rows, raw, adjusted):
    ordered = sorted(rows, key=lambda r: float(r[raw]))
    last = 0.0
    for i, r in enumerate(ordered):
        p = float(r[raw])
        require(0 <= p <= 1, "invalid p")
        last = min(1., max(last, (len(ordered) - i) * p))
        close(r[adjusted], last, f"Holm mismatch: {adjusted}")


def verify():
    manifest = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    expected_paths = {"README.txt", "verify.py"} | {"tables/" + k for k in COUNTS}
    listed = {r["path"]: r for r in manifest["files"]}
    require(len(listed) == len(manifest["files"]), "duplicate manifest paths")
    require(set(listed) == expected_paths, "manifest path set")
    found = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    require(found == expected_paths | {"manifest.json"}, "unexpected package member")
    for name, row in listed.items():
        p = ROOT / name
        require(not p.is_symlink() and p.stat().st_size == row["bytes"] and sha(p) == row["sha256"], f"hash/size mismatch: {name}")
    data = {}
    forbidden = {"obs_id", "observation_id", "photo_id", "user_id", "latitude", "longitude", "coordinates", "photo_url", "attribution", "email"}
    for name, count in COUNTS.items():
        with (DATA / name).open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f)
            columns = reader.fieldnames or []
            rows = list(reader)
        require(len(set(columns)) == len(columns) and not forbidden.intersection(c.lower() for c in columns), name + ": unexpected or identifying columns")
        require(len(rows) == count and all(None not in r and all(v is not None for v in r.values()) for r in rows), name + ": malformed rows")
        data[name] = rows

    # Result 1: verify every two-grain Holm family; primary estimates and sensitivities.
    for name, expected in (
        ("r1_among_five.csv", ((.031, .076), (.065, .012))),
        ("r1_within_five.csv", ((.084, .004), (.238, .004))),
        ("r1_among_three.csv", ((.033, .016), (.050, .016))),
        ("r1_within_three.csv", ((.075, .004), (.164, .004))),
    ):
        rows = data[name]
        holm(rows, "p", "holm")
        for grain, (beta, p) in zip((1, 5), expected):
            row = one(rows, degrees=grain)
            close(row["excess"], beta, name + ": rounded excess", .00051)
            close(row["holm"], p, name + ": adjusted p")
            require(int(row["draws"]) == 24, "rarefaction count")

    # Result 2: all primary coefficients retained, four focal pointwise intervals.
    rows = data["r2_all_coefficients_five.csv"]
    primary = [r for r in rows if r["sample"] == "all_cells" and r["scale"] == "within_pair"]
    require(len(primary) == 30, "complete primary coefficient family")
    for grain, axis, trait, b, lo, hi in (
        (1, "annual_rain", "angle", .117, .015, .220),
        (5, "annual_rain", "angle", .183, .022, .339),
        (1, "precipitation_seasonality", "chroma", .206, .067, .348),
        (5, "precipitation_seasonality", "chroma", .226, .046, .375),
    ):
        row = one(primary, degrees=grain, axis=axis, trait=trait)
        for k, v in (("beta", b), ("lo", lo), ("hi", hi)):
            close(row[k], v, "Result 2 rounded " + k, .00051)
        require(float(row["lo"]) > 0, "Result 2 pointwise direction")
    # No familywise confirmation is implied by pointwise intervals.

    # Result 3: occupied-climate mass, raw climate volumes and trait sharing are distinct.
    for species, mass, est, lower, upper, shared, slo, shi, filename in (
        (A, .188, .912, .494, 1.708, .983, .934, .991, "r3_climate_volume_arvense.csv"),
        (V, .440, 2.158, 1.073, 3.466, .815, .731, .920, "r3_climate_volume_vulgare.csv"),
    ):
        row = one(data["r3_climatic_occupancy.csv"], species=species, coverage="0.95")
        close(row["outside_density"], mass, "outside occupancy mass", .00051)
        climate = one(data[filename], species=species, space="climate_raw", metric="volume_ratio")
        trait = one(data["r3_trait_volume_intervals.csv"], species=species, space="trait", metric="shared_fraction")
        for r, values in ((climate, (est, lower, upper)), (trait, (shared, slo, shi))):
            for k, v in zip(("estimate", "q0125", "q9875"), values):
                close(r[k], v, "Result 3 rounded " + k, .00051)
            require(int(r["successful"]) == int(r["attempted"]) == 199, "bootstrap draws")
        require(float(trait["q0125"]) > .5, "majority-sharing threshold")
        require((float(climate["q0125"]) > 1) == (species == V), "climate expansion criterion")
    for row in data["r3_trait_volume_intervals.csv"]:
        require(int(row["successful"]) == int(row["attempted"]) == 199, "trait metric draws")

    # Result 4: check arithmetic, full endpoint family, corrected inference, model-curve formula.
    marginal = data["r4_marginal_endpoints.csv"]
    lows = [r for r in marginal if r["contrast"] == "novel_low_chroma"]
    holm(lows, "p", "holm2")
    for sp, width, pairs, before, after, p, nperm in (
        (A, 1.747, 457, .1844, .1135, .0234375, 512),
        (V, 4.993, 338, .2026, .1087, .0068359375, 16384),
    ):
        r = one(marginal, species=sp, contrast="range_width")
        close(float(r["comparison_q90"]) - float(r["comparison_q10"]), r["comparison"], "width comparison")
        close(float(r["reference_q90"]) - float(r["reference_q10"]), r["reference"], "width reference")
        close(float(r["comparison"]) - float(r["reference"]), r["difference"], "width difference")
        close(float(r["comparison"]) / float(r["reference"]) - 1, r["relative_change"], "width relative change")
        close(r["difference"], width, "width rounded", .00051)
        require(int(r["pairs"]) == pairs and int(r["resamples"]) == 3999, "width counts")
        require((float(r["q0125"]) > 0) == (sp == V), "width interval criterion")
        r = one(lows, species=sp)
        close(r["reference"], before, "reference frequency", .000051)
        close(r["comparison"], after, "comparison frequency", .000051)
        close(float(r["comparison"]) - float(r["reference"]), r["difference"], "frequency difference")
        close(r["holm2"], p, "low-chroma Holm")
        require(int(float(r["permutations"])) == nperm and int(r["resamples"]) == 3999, "frequency test counts")
        require(float(r["q9875"]) < 0, "frequency interval direction")
    ran = data["range_coefficients.csv"]
    nov = data["novelty_coefficients.csv"]
    holm(ran, "p", "holm12")
    holm(nov, "p_score", "holm_all24")
    for definition in ("native_core95", "density_surplus"):
        holm([r for r in nov if r["definition"] == definition], "p_score", "holm_definition12")
    corrected = one(ran, species=V, trait="chroma", term="quadratic")
    historical = one(data["r4_range_historical_vs_adopted.csv"], species=V, trait="chroma", term="quadratic")
    close(corrected["holm12"], .747867, "adopted curvature Holm", 1e-6)
    close(historical["holm12"], corrected["holm12"], "historical table adopted column")
    close(historical["holm12_original"], .002844, "superseded Holm", 1e-6)
    close(one(nov, species=V, definition="native_core95", trait="chroma", term="quadratic")["holm_all24"], .0263671875, "primary novelty curvature")
    close(one(nov, species=V, definition="density_surplus", trait="chroma", term="quadratic")["holm_all24"], 1., "alternative novelty curvature")
    for row in data["range_chroma_curves.csv"]:
        key = dict(species=row["species"], trait=row["trait"])
        b = float(one(ran, **key, term="linear")["beta"])
        c = float(one(ran, **key, term="quadratic")["beta"])
        z = float(row["native_z"])
        close(row["ratio"], math.exp(b*z + c*z*z), "range curve")
    for row in data["novelty_curves.csv"]:
        key = dict(species=row["species"], trait=row["trait"], definition=row["definition"])
        b = float(one(nov, **key, term="directional")["coefficient"])
        c = float(one(nov, **key, term="quadratic")["coefficient"])
        z = float(row["native_z"])
        close(row["relative_enrichment"], math.exp(b*z + c*z*z), "novelty curve")
        close(row["log_relative_enrichment"], b*z + c*z*z, "novelty log curve")

    years = data["observation_year_summary.csv"]
    for row in years:
        require(int(row["records"]) == int(row["dated"]) + int(row["date_missing_or_unparsed"]), "year count")
    for cohort, n in (("part1_native_complete_five_climate_three_trait", 157822),
                      ("part2_focal_complete_climate", 144178),
                      ("part2_focal_complete_climate_and_traits", 79421),
                      ("part1_part2_union_complete_sources", 270380)):
        require(int(one(years, cohort=cohort)["records"]) == n, "cohort count")
    y = one(years, cohort="part1_part2_union_complete_sources")
    require([int(y[k]) for k in ("first_observation_year", "last_observation_year", "year_p05", "median_observation_year", "year_p95")] == [1899, 2026, 2018, 2023, 2026], "observation years")
    return {
        "status": "AGGREGATE_CONSISTENCY_VERIFIED",
        "tables": len(data), "rows": sum(map(len, data.values())),
        "checks": ["manifest SHA-256", "exact table shapes", "Result 1 Holm and rounded effects",
                   "Result 2 four pointwise contrasts and full primary family",
                   "Result 3 distinct estimands and interval thresholds",
                   "Result 4 marginal arithmetic, Holm families and 1414 fitted curve values",
                   "cohort counts and metadata years"],
        "scope": "Aggregate consistency only; no refit, no raw image or input data validation, no rights clearance or guarantee of anonymity.",
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
