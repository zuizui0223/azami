"""Private-source provenance gate: replay archived per-trait observation medians.
No photo retrieval, labels, correction, or ecological analysis. Aggregate only.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

TRAITS = {
    "orientation_angle_degrees": "orientation_status",
    "corolla_lab_chroma": "colour_status",
    "shape_aspect_ratio": "shape_status",
}
BOX = ["bbox_x1", "bbox_y1", "bbox_x2", "bbox_y2"]
HEAD = ["obs_id", "photo_id", "annotation_unit_id", "queue_id", "det_index", *BOX,
        *TRAITS, *TRAITS.values()]
STRATA = ["taxon_name", "range_state"]
SAMPLE = ["obs_id", "user_id", *STRATA]
OBS = ["obs_id", *[c + suffix for c in TRAITS for suffix in ("_median", "_n_usable_heads")]]


def require(ok, reason):
    if not bool(ok):
        raise ValueError(reason)


def read_subset(path, columns, ids):
    chunks = []
    for d in pd.read_csv(path, usecols=columns, dtype=str, chunksize=100000):
        q = d[d.obs_id.isin(ids)]
        if len(q):
            chunks.append(q)
    return pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame(columns=columns)


def check_digest(path, expected):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    require(h.hexdigest() == expected.lower().removeprefix("sha256:"), "ARCHIVE_SHA256_MISMATCH")


def audit(sample, heads, observations, photos, n=100):
    require(all(set(c).issubset(d.columns) for c, d in
                [(SAMPLE, sample), (HEAD, heads), (OBS, observations),
                 (["obs_id", "photo_id"], photos)]), "SCHEMA_MISMATCH")
    require(not sample[SAMPLE].isna().any().any() and sample.obs_id.is_unique,
            "INVALID_SAMPLE")
    expected = {(s, r) for s in ("Cirsium arvense", "Cirsium vulgare")
                for r in ("native", "introduced")}
    roster = sample.groupby(STRATA).agg(n=("obs_id", "size"), users=("user_id", "nunique"))
    require(set(roster.index) == expected and (roster == n).all().all(), "SAMPLE_ROSTER_CHANGED")
    ids = set(sample.obs_id)
    for table in (heads, observations, photos):
        require(set(table.obs_id).issubset(ids), "UNEXPECTED_OBSERVATION")
    require(observations.obs_id.is_unique and set(observations.obs_id) == ids,
            "MISSING_OR_DUPLICATE_OBSERVATION")
    require(not photos[["obs_id", "photo_id"]].isna().any().any() and photos.photo_id.is_unique,
            "INVALID_PHOTO_ROSTER")
    key = ["obs_id", "photo_id", "annotation_unit_id", "queue_id", "det_index"]
    require(not heads[key].isna().any().any() and not heads.duplicated(["annotation_unit_id"]).any()
            and not heads.duplicated(["queue_id", "det_index"]).any(), "INVALID_HEAD_KEYS")
    link = heads[["obs_id", "photo_id"]].merge(photos, on=["obs_id", "photo_id"],
                                                   how="left", indicator=True, validate="many_to_one")
    require(link._merge.eq("both").all(), "HEAD_PHOTO_LINK_MISMATCH")
    b = heads[BOX].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    require(np.isfinite(b).all() and (b[:, :2] >= 0).all() and
            (b[:, 2:] > b[:, :2]).all(), "INVALID_DETECTOR_BOX")
    out = []
    measured = observations.set_index("obs_id").loc[sample.obs_id].copy()
    usable = pd.DataFrame(index=heads.index)
    for trait, status in TRAITS.items():
        value = pd.to_numeric(heads[trait], errors="coerce")
        flag = heads[status].eq("usable") & value.notna()
        require(np.isfinite(value[flag]).all(), "NONFINITE_USABLE_MEASUREMENT")
        usable[trait] = flag
        agg = value[flag].groupby(heads.loc[flag, "obs_id"]).agg(["count", "median"])
        count = agg["count"].reindex(measured.index, fill_value=0).to_numpy()
        median = agg["median"].reindex(measured.index).to_numpy(float)
        ref_count = pd.to_numeric(measured[trait + "_n_usable_heads"], errors="coerce").to_numpy(float)
        ref_med = pd.to_numeric(measured[trait + "_median"], errors="coerce").to_numpy(float)
        require(np.isfinite(ref_count).all() and (ref_count > 0).all() and np.isfinite(ref_med).all(),
                "JOINT_COHORT_MEASUREMENT_MISMATCH")
        require(np.array_equal(count, ref_count), "CONTRIBUTOR_COUNT_REPLAY_FAILED")
        require(np.allclose(median, ref_med, rtol=0, atol=1e-9), "OBSERVATION_MEDIAN_REPLAY_FAILED")
        out.append(dict(trait=trait, matched_observations=len(count), contributing_heads=int(flag.sum()),
                        max_absolute_median_difference=float(np.max(np.abs(median-ref_med)))))
    any_u = usable.any(axis=1)
    return dict(status="CONTRIBUTOR_REPLAY_ONLY", sampled_observations=len(sample),
                archived_head_rows=len(heads), contributing_any_heads=int(any_u.sum()),
                contributing_all_three_heads=int(usable.all(axis=1).sum()),
                contributing_photos=int(heads.loc[any_u, "photo_id"].nunique()),
                trait_replays=out, source_photo_not_head_identity=True,
                independent_measurement=False, images_retrieved=False, aggregate_only=True)


def self_test():
    rows = [dict(obs_id=str(i), user_id=str(i), taxon_name=s, range_state=r)
            for i, (s, r) in enumerate((s, r) for s in ("Cirsium arvense", "Cirsium vulgare")
                                       for r in ("native", "introduced"))]
    sample = pd.DataFrame(rows)
    photos = pd.DataFrame([dict(obs_id=str(i), photo_id=f"p{i}") for i in range(4)])
    heads, obs = [], []
    for i in range(4):
        o = dict(obs_id=str(i))
        for trait in TRAITS:
            o[trait + "_median"] = 10.
            o[trait + "_n_usable_heads"] = 2
        obs.append(o)
        for k in range(3):
            h = dict(obs_id=str(i), photo_id=f"p{i}", annotation_unit_id=f"h{i}_{k}",
                     queue_id=f"q{i}", det_index=str(k), **dict(zip(BOX, [0, 0, 2, 2])))
            for j, (t, status) in enumerate(TRAITS.items()):
                h[t] = 10.
                h[status] = "unusable" if j == k else "usable"
            heads.append(h)
    head, observation = pd.DataFrame(heads), pd.DataFrame(obs)
    good = audit(sample, head, observation, photos, n=1)
    require(good["contributing_all_three_heads"] == 0 and good["contributing_any_heads"] == 12,
            "SYNTHETIC_CONTRIBUTOR_UNION_FAILED")
    for bad, expect in [(head.iloc[1:], "CONTRIBUTOR_COUNT_REPLAY_FAILED"),
                        (pd.concat([head, head.iloc[:1]]), "INVALID_HEAD_KEYS"),
                        (head.assign(photo_id="wrong"), "HEAD_PHOTO_LINK_MISMATCH"),
                        (head.assign(bbox_x2=-1), "INVALID_DETECTOR_BOX"),
                        (head.assign(corolla_lab_chroma=11), "OBSERVATION_MEDIAN_REPLAY_FAILED")]:
        try:
            audit(sample, bad, observation, photos, n=1)
        except ValueError as e:
            require(str(e) == expect, "UNEXPECTED_SYNTHETIC_FAILURE")
        else:
            raise AssertionError("SYNTHETIC_GATE_FAILED_OPEN")
    print("PASS exact per-trait counts/medians, disjoint contributors, five failure cases")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--self-test", action="store_true")
    for k in ("sample", "heads", "observations", "photos", "output"):
        p.add_argument("--" + k, type=Path)
    for k in ("heads", "observations", "photos", "sample"):
        p.add_argument("--" + k + "-sha256")
    a = p.parse_args()
    if a.self_test:
        self_test()
        return
    for k in ("heads", "observations", "photos", "sample"):
        require(getattr(a, k) is not None and getattr(a, k + "_sha256"), "PINNED_INPUTS_REQUIRED")
        check_digest(getattr(a, k), getattr(a, k + "_sha256"))
    require(a.output is not None and not a.output.exists(), "NEW_AGGREGATE_OUTPUT_REQUIRED")
    sample = pd.read_csv(a.sample, usecols=SAMPLE, dtype=str)
    ids = set(sample.obs_id)
    result = audit(sample, read_subset(a.heads, HEAD, ids), read_subset(a.observations, OBS, ids),
                   read_subset(a.photos, ["obs_id", "photo_id"], ids))
    a.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
