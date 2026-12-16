"""Compare a fresh full-data run with the archived aggregates of run 49672728837."""
import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd

REFERENCE = Path(__file__).resolve().parents[1] / "results/date_chroma/full"
OUTPUT = Path("date_full_aggregates")
BOOT = Path("date_boot")
SPECIES = ("arvense", "vulgare")


def compare(name, current, keys):
    original = pd.read_csv(REFERENCE / name)
    if list(current.columns) != list(original.columns):
        raise ValueError(f"{name} column names or order differ")
    left = current.set_index(keys, verify_integrity=True).sort_index()
    right = original.set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(left.index, right.index)
    pd.testing.assert_frame_equal(left.isna(), right.isna())
    for col in left:
        numeric = pd.api.types.is_float_dtype(right[col])
        pd.testing.assert_series_equal(
            left[col], right[col], check_exact=not numeric, atol=1e-8, rtol=1e-8
        )
    result = f"{name} — {len(current)} rows × {len(current.columns)} columns matched"
    if name != "refits.csv":
        def sha(p):
            return hashlib.sha256(p.read_bytes()).hexdigest()
        if sha(REFERENCE / name) == sha(OUTPUT / name):
            result += " (identical SHA-256)"
        else:
            result += " (numerically equivalent, different bytes)"
    print(result)
    return result


def main():
    native = pd.read_csv(OUTPUT / "native_summary.csv")
    scores = pd.read_csv(OUTPUT / "scores.csv")
    boot = pd.concat([pd.read_csv(BOOT / sp / "refits.csv") for sp in SPECIES])
    checks = [
        compare("native_summary.csv", native, ["sample", "model", "group"]),
        compare("scores.csv", scores, ["sample", "species", "test", "subset", "model"]),
        compare("refits.csv", boot, ["species", "model", "metric"]),
    ]
    for sp in SPECIES:
        draws = pd.read_csv(BOOT / sp / "refit_draws.csv")
        np.testing.assert_array_equal(np.sort(draws.draw), np.arange(499))
        np.testing.assert_array_equal(draws.species.unique(), ["Cirsium " + sp])

    a = native.query("sample=='joint' and model=='analog'")
    b = scores.query("sample=='joint' and subset=='all' and model=='analog'")
    primary = b[["species", "test", "n", "timing", "chroma", "gap"]]
    logs = [a.to_string(index=False), primary.to_string(index=False)]
    recorded = (REFERENCE / "log_tables.txt").read_text().strip().split("\n\n")
    if [s.split() for s in logs] != [s.split() for s in recorded]:
        raise ValueError("Primary printed tables differ from the archived job log")
    print(*logs, sep="\n\n")

    report = ["## Full-data replay against run 49672728837", ""]
    report.extend("- " + s for s in checks)
    report.extend(["", "### Part I · Within-taxon spatial prediction", "",
                   "| Group | Taxa | Records | Median timing (%) | Median chroma (%) | Median paired gap (pp) | 95% interval | Positive gaps |",
                   "|---|---:|---:|---:|---:|---:|---:|---:|"])
    for v in a.itertuples():
        report.append(f"| {v.group} | {v.taxa} | {v.n} | {v.timing_med:.4f} | {v.chroma_med:.4f} | "
                      f"{v.gap_med:.4f} | [{v.gap_low:.4f}, {v.gap_high:.4f}] | {v.gap_pos} |")
    report.extend(["", "### Part II · Within-range tests and transfer", "",
                   "| Species | Test | Records | Timing (%) | Chroma (%) | Gap (pp) | 95% interval |",
                   "|---|---|---:|---:|---:|---:|---:|"])
    for v in b.itertuples():
        lo, hi = v.gap_low, v.gap_high
        if v.test == "transfer":
            matches = boot[(boot.species == v.species) & (boot.model == "analog") & (boot.metric == "gap")]
            lo, hi = matches.low.item(), matches.high.item()
            np.testing.assert_allclose(matches.estimate.item(), v.gap, rtol=1e-8, atol=1e-8)
        report.append(f"| *{v.species}* | {v.test} | {v.n} | {v.timing:.4f} | {v.chroma:.4f} | "
                      f"{v.gap:.4f} | [{lo:.4f}, {hi:.4f}] |")
    report.extend(["", "Timing is the seasonal position of the observation date. Gap is timing gain minus chroma gain in percentage points.",
                   "Intervals use resampled taxa in Part I, held-out blocks within ranges, and 499 spatial refits across both ranges per species for transfer.",
                   "This replay checks numerical reproducibility on the same observations. It cannot exclude error in photographic chroma."])
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as out:
            print("\n".join(report), file=out)


if __name__ == "__main__":
    main()
